/*------------------------------------------------------------------------------------------------*/
/*  DFTB+: general package for performing fast atomistic simulations                              */
/*  Copyright (C) 2006 - 2026  DFTB+ developers group                                             */
/*                                                                                                */
/*  See the LICENSE file for terms of usage and distribution.                                     */
/*------------------------------------------------------------------------------------------------*/

/**
 * Dense real generalized eigensolver and density matrix products on one NVIDIA GPU (cuSOLVER and
 * cuBLAS), for a single process holding the whole matrices.
 *
 * The eigenvectors stay on the device after dftbp_extlibs_cudense_solve, so the (energy weighted)
 * density matrix C diag(w) C^T is built there by dftbp_extlibs_cudense_dm without uploading them
 * again. The Cholesky factor of S also stays on the device and is reused when the caller says S is
 * unchanged. All matrices are column major, n x n, with leading dimension ld on the host.
 *
 * The state here (handles, buffers, factor) is process global: one solver
 * instance at a time uses it, and dftbp_extlibs_cudense_final returns it to its initial state.
 * Messages go to stderr only on errors; the caller reports the status of a call.
 */

#define _GNU_SOURCE
#include <pthread.h>
#include <sched.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <cuda_runtime.h>
#include <cublas_v2.h>
#include <cusolverDn.h>

typedef struct {
  int n;                    /* size the buffers are allocated for, 0 if none */
  cusolverDnHandle_t solver;
  cusolverDnParams_t params;
  cublasHandle_t blas;
  double *hh;               /* H, then the eigenvectors */
  double *ss;               /* Cholesky factor of S (lower) */
  double *ww;               /* eigenvalues */
  double *tmp;              /* scaled eigenvectors */
  double *dm;               /* product */
  double *weights;
  /* device workspace of potrf and syevd, allocated on demand (ensureWork) */
  void *work;
  size_t lwork;             /* its size in bytes */
  void *hostWork;           /* host workspace of potrf and syevd */
  size_t lhostWork;
  size_t devPotrf, hostPotrf; /* workspace sizes of potrf and FP64 syevd for the current n */
  size_t devSyevd, hostSyevd;
  int *info;
  int hasFactor;            /* ss holds a valid factor */
  int hasVectors;           /* hh holds the eigenvectors of the last solve */
  const double *hostVectors; /* host array the eigenvectors of the last solve were copied to */
} TCuDense;

static TCuDense ctx = {0};

static int report(const char *where, int code)
{
  if (code != 0) {
    fprintf(stderr, "dftbp_cudense: %s failed with code %d\n", where, code);
  }
  return code;
}

#define CHECK(call) do { int c_ = (int)(call); if (c_ != 0) return report(#call, c_); } while (0)

/* As CHECK, in functions that hold allocations: sets status and jumps to their label cleanup */
#define TRY(call) do { int c_ = (int)(call);\
    if (c_ != 0) { status = report(#call, c_); goto cleanup; } } while (0)


/*
 * Host <-> device copies through two pinned staging buffers: the host-side copy of one chunk (split
 * over threads) overlaps the DMA of the neighbouring chunk. Pageable copies run at about half the
 * PCIe bandwidth.
 */

#define STAGE_BYTES ((size_t)64 << 20)

typedef struct {
  char *buffer[2];
  cudaEvent_t done[2];
  cudaStream_t stream;
  int nThreads;
} TStaging;

static TStaging stage = {{NULL, NULL}, {NULL, NULL}, NULL, 0};

typedef struct {
  char *dst;
  const char *src;
  size_t bytes;
} TCopyPart;

static void *copyPart(void *arg)
{
  TCopyPart *part = (TCopyPart *)arg;
  memcpy(part->dst, part->src, part->bytes);
  return NULL;
}

/**
 * memcpy split over stage.nThreads threads: the CPUs the thread that set up the staging buffers may
 * run on (one with OMP_PROC_BIND, which binds the calling thread to one core; the copy threads
 * inherit that mask)
 */
static void parallelCopy(void *dst, const void *src, size_t bytes)
{
  pthread_t threads[256];
  TCopyPart parts[256];
  int started[256];
  int nn = stage.nThreads, ii;
  size_t chunk = ((bytes + (size_t)nn - 1) / (size_t)nn + 63) & ~(size_t)63;

  for (ii = 0; ii < nn; ii++) {
    size_t start = (size_t)ii * chunk;
    parts[ii].dst = (char *)dst + start;
    parts[ii].src = (const char *)src + start;
    parts[ii].bytes = (start >= bytes) ? 0 : ((bytes - start < chunk) ? bytes - start : chunk);
  }
  for (ii = 1; ii < nn; ii++) {
    started[ii] = (pthread_create(&threads[ii], NULL, copyPart, &parts[ii]) == 0);
    if (!started[ii]) copyPart(&parts[ii]);
  }
  copyPart(&parts[0]);
  for (ii = 1; ii < nn; ii++) {
    if (started[ii]) pthread_join(threads[ii], NULL);
  }
}

static void freeStaging(void);

static int setupStaging(void)
{
  int ii, status = 0;
  cpu_set_t mask;

  if (stage.stream != NULL) {
    return 0;
  }
  TRY(cudaStreamCreate(&stage.stream));
  for (ii = 0; ii < 2; ii++) {
    TRY(cudaMallocHost((void **)&stage.buffer[ii], STAGE_BYTES));
    TRY(cudaEventCreateWithFlags(&stage.done[ii], cudaEventDisableTiming));
  }
  stage.nThreads = 1;
  if (sched_getaffinity(0, sizeof(mask), &mask) == 0) {
    stage.nThreads = CPU_COUNT(&mask);
  }
  if (stage.nThreads < 1) stage.nThreads = 1;
  if (stage.nThreads > 256) stage.nThreads = 256;
  return 0;

cleanup:
  freeStaging();
  return status;
}

static void freeStaging(void)
{
  int ii;

  if (stage.stream == NULL) {
    return;
  }
  for (ii = 0; ii < 2; ii++) {
    cudaFreeHost(stage.buffer[ii]);
    if (stage.done[ii] != NULL) cudaEventDestroy(stage.done[ii]);
    stage.buffer[ii] = NULL;
    stage.done[ii] = NULL;
  }
  cudaStreamDestroy(stage.stream);
  stage.stream = NULL;
  stage.nThreads = 0;
}

/** Copies bytes from host to device; returns once the data is on the device */
static int toDevice(void *dst, const void *src, size_t bytes)
{
  size_t offset, len;
  int ib = 0;

  CHECK(setupStaging());
  for (offset = 0; offset < bytes; offset += len, ib = 1 - ib) {
    len = (bytes - offset < STAGE_BYTES) ? bytes - offset : STAGE_BYTES;
    CHECK(cudaEventSynchronize(stage.done[ib]));
    parallelCopy(stage.buffer[ib], (const char *)src + offset, len);
    CHECK(cudaMemcpyAsync((char *)dst + offset, stage.buffer[ib], len, cudaMemcpyHostToDevice,
        stage.stream));
    CHECK(cudaEventRecord(stage.done[ib], stage.stream));
  }
  CHECK(cudaStreamSynchronize(stage.stream));
  return 0;
}

/** Copies bytes from device to host, after all work queued on the device has finished */
static int toHost(void *dst, const void *src, size_t bytes)
{
  size_t offset, len, next, nextLen;
  int ib = 0;

  CHECK(setupStaging());
  CHECK(cudaDeviceSynchronize());
  len = (bytes < STAGE_BYTES) ? bytes : STAGE_BYTES;
  CHECK(cudaMemcpyAsync(stage.buffer[0], src, len, cudaMemcpyDeviceToHost, stage.stream));
  CHECK(cudaEventRecord(stage.done[0], stage.stream));
  for (offset = 0; offset < bytes; offset = next, ib = 1 - ib) {
    next = offset + len;
    nextLen = (bytes - next < STAGE_BYTES) ? bytes - next : STAGE_BYTES;
    if (next < bytes) {
      CHECK(cudaMemcpyAsync(stage.buffer[1 - ib], (const char *)src + next, nextLen,
          cudaMemcpyDeviceToHost, stage.stream));
      CHECK(cudaEventRecord(stage.done[1 - ib], stage.stream));
    }
    CHECK(cudaEventSynchronize(stage.done[ib]));
    parallelCopy((char *)dst + offset, stage.buffer[ib], len);
    len = nextLen;
  }
  return 0;
}

/** n x n matrix with host leading dimension ld to the device (leading dimension n) */
static int matrixToDevice(double *dst, const double *src, int n, int ld)
{
  if (ld == n) {
    return toDevice(dst, src, sizeof(double) * (size_t)n * (size_t)n);
  }
  CHECK(cudaMemcpy2D(dst, sizeof(double) * (size_t)n, src, sizeof(double) * (size_t)ld,
      sizeof(double) * (size_t)n, n, cudaMemcpyHostToDevice));
  return 0;
}

/** n x n matrix from the device (leading dimension n) to the host with leading dimension ld */
static int matrixToHost(double *dst, int ld, const double *src, int n)
{
  if (ld == n) {
    return toHost(dst, src, sizeof(double) * (size_t)n * (size_t)n);
  }
  CHECK(cudaDeviceSynchronize());
  CHECK(cudaMemcpy2D(dst, sizeof(double) * (size_t)ld, src, sizeof(double) * (size_t)n,
      sizeof(double) * (size_t)n, n, cudaMemcpyDeviceToHost));
  return 0;
}


static void freeBuffers(void)
{
  cudaFree(ctx.hh); cudaFree(ctx.ss); cudaFree(ctx.ww); cudaFree(ctx.tmp); cudaFree(ctx.dm);
  cudaFree(ctx.weights); cudaFree(ctx.work); cudaFree(ctx.info); free(ctx.hostWork);
  ctx.hh = ctx.ss = ctx.ww = ctx.tmp = ctx.dm = ctx.weights = NULL;
  ctx.work = ctx.hostWork = NULL;
  ctx.lwork = ctx.lhostWork = 0;
  ctx.info = NULL;
  ctx.n = 0;
  ctx.hasFactor = ctx.hasVectors = 0;
  ctx.hostVectors = NULL;
}

/**
 * Creates the handles (once) and the device buffers for matrices of size n. The 64-bit cuSOLVER API
 * is used: the 32-bit syevd workspace query fails (CUSOLVER_STATUS_INVALID_VALUE) for n = 30000.
 */
static int setup(int n)
{
  size_t nn = (size_t)n * (size_t)n;

  if (ctx.solver == NULL) {
    CHECK(cusolverDnCreate(&ctx.solver));
    CHECK(cusolverDnCreateParams(&ctx.params));
    CHECK(cublasCreate(&ctx.blas));
  }
  if (ctx.n == n) {
    return 0;
  }
  freeBuffers();
  CHECK(cudaMalloc((void **)&ctx.hh, nn * sizeof(double)));
  CHECK(cudaMalloc((void **)&ctx.ss, nn * sizeof(double)));
  CHECK(cudaMalloc((void **)&ctx.tmp, nn * sizeof(double)));
  CHECK(cudaMalloc((void **)&ctx.dm, nn * sizeof(double)));
  CHECK(cudaMalloc((void **)&ctx.ww, (size_t)n * sizeof(double)));
  CHECK(cudaMalloc((void **)&ctx.weights, (size_t)n * sizeof(double)));
  CHECK(cudaMalloc((void **)&ctx.info, sizeof(int)));
  CHECK(cusolverDnXsyevd_bufferSize(ctx.solver, ctx.params, CUSOLVER_EIG_MODE_VECTOR,
      CUBLAS_FILL_MODE_LOWER, n, CUDA_R_64F, ctx.hh, n, CUDA_R_64F, ctx.ww, CUDA_R_64F,
          &ctx.devSyevd,
      &ctx.hostSyevd));
  CHECK(cusolverDnXpotrf_bufferSize(ctx.solver, ctx.params, CUBLAS_FILL_MODE_LOWER, n, CUDA_R_64F,
      ctx.ss, n, CUDA_R_64F, &ctx.devPotrf, &ctx.hostPotrf));
  ctx.n = n;
  return 0;
}

/**
 * Grows the device and host workspaces to at least dev and host bytes. The syevd workspace (about
 * 4 n^2 doubles) is only allocated by the calls that run syevd.
 */
static int ensureWork(size_t dev, size_t host)
{
  if (dev > ctx.lwork) {
    cudaFree(ctx.work);
    ctx.work = NULL;
    ctx.lwork = 0;
    CHECK(cudaMalloc(&ctx.work, dev));
    ctx.lwork = dev;
  }
  if (host > ctx.lhostWork) {
    free(ctx.hostWork);
    ctx.hostWork = malloc(host);
    ctx.lhostWork = 0;
    if (ctx.hostWork == NULL) return report("malloc of the host workspace", -1);
    ctx.lhostWork = host;
  }
  return 0;
}

static int checkInfo(const char *where)
{
  int info;
  CHECK(cudaMemcpy(&info, ctx.info, sizeof(int), cudaMemcpyDeviceToHost));
  return report(where, info);
}

/**
 * Solves H C = S C diag(eigval) (lowest first). If reuseFactor != 0 and a factor of the same size
 * is held, S is not read. The eigenvectors are copied to eigvec and kept on the device, tagged with
 * the address eigvec. Returns 0 on success.
 */
int dftbp_extlibs_cudense_solve(int n, const double *ham, int ldh, const double *over, int lds,
    int reuseFactor,
    double *eigval, double *eigvec, int ldv)
{
  const double one = 1.0;

  CHECK(setup(n));
  CHECK(ensureWork(ctx.devSyevd > ctx.devPotrf ? ctx.devSyevd : ctx.devPotrf,
      ctx.hostSyevd > ctx.hostPotrf ? ctx.hostSyevd : ctx.hostPotrf));
  ctx.hasVectors = 0;
  if (!(reuseFactor && ctx.hasFactor)) {
    ctx.hasFactor = 0;
    CHECK(matrixToDevice(ctx.ss, over, n, lds));
    CHECK(cusolverDnXpotrf(ctx.solver, ctx.params, CUBLAS_FILL_MODE_LOWER, n, CUDA_R_64F, ctx.ss, n,
        CUDA_R_64F, ctx.work, ctx.lwork, ctx.hostWork, ctx.lhostWork, ctx.info));
    CHECK(checkInfo("Cholesky factorisation of S (potrf)"));
    ctx.hasFactor = 1;
  }
  CHECK(matrixToDevice(ctx.hh, ham, n, ldh));
  /* A = L^-1 H L^-T */
  CHECK(cublasDtrsm(ctx.blas, CUBLAS_SIDE_LEFT, CUBLAS_FILL_MODE_LOWER, CUBLAS_OP_N,
      CUBLAS_DIAG_NON_UNIT, n, n, &one, ctx.ss, n, ctx.hh, n));
  CHECK(cublasDtrsm(ctx.blas, CUBLAS_SIDE_RIGHT, CUBLAS_FILL_MODE_LOWER, CUBLAS_OP_T,
      CUBLAS_DIAG_NON_UNIT, n, n, &one, ctx.ss, n, ctx.hh, n));
  /* A Y = Y diag(eigval) */
  CHECK(cusolverDnXsyevd(ctx.solver, ctx.params, CUSOLVER_EIG_MODE_VECTOR, CUBLAS_FILL_MODE_LOWER,
      n,
      CUDA_R_64F, ctx.hh, n, CUDA_R_64F, ctx.ww, CUDA_R_64F, ctx.work, ctx.lwork, ctx.hostWork,
      ctx.lhostWork, ctx.info));
  CHECK(checkInfo("eigensolver (syevd)"));
  /* C = L^-T Y */
  CHECK(cublasDtrsm(ctx.blas, CUBLAS_SIDE_LEFT, CUBLAS_FILL_MODE_LOWER, CUBLAS_OP_T,
      CUBLAS_DIAG_NON_UNIT, n, n, &one, ctx.ss, n, ctx.hh, n));
  CHECK(cudaMemcpy(eigval, ctx.ww, (size_t)n * sizeof(double), cudaMemcpyDeviceToHost));
  CHECK(matrixToHost(eigvec, ldv, ctx.hh, n));
  ctx.hasVectors = 1;
  ctx.hostVectors = eigvec;
  return 0;
}

/**
 * Columns that contribute: |weight| > 1e-16 max|weight| (kk leading ones), the first nNeg of them
 * negative. Returns -1 if the weights change sign twice.
 */
static int dmColumns(const double *weights, int n, int *kk, int *nNeg)
{
  double wmax = 0.0, cut;
  int ii;

  for (ii = 0; ii < n; ii++) {
    if (fabs(weights[ii]) > wmax) wmax = fabs(weights[ii]);
  }
  cut = 1e-16 * wmax;
  for (*kk = n; *kk > 0 && fabs(weights[*kk - 1]) <= cut; (*kk)--);
  for (*nNeg = 0; *nNeg < *kk && weights[*nNeg] < 0.0; (*nNeg)++);
  for (ii = *nNeg; ii < *kk; ii++) {
    if (weights[ii] < -cut) return -1;
  }
  return 0;
}

/**
 * tmp = C diag(weights) C^T (full n x n matrix) for the kk leading columns C of hh, the first nNeg
 * of them with negative weights (dmColumns). Eigenvalues are ascending and the fillings
 * non-increasing, so the weights (fillings, or fillings times eigenvalues) are negative on one
 * leading block and non-negative on the next: each block is C_b diag(sqrt|w_b|) times its
 * transpose, one DSYRK into dm (half the work of a GEMM, and only the occupied columns), mirrored.
 */
static int weightedProduct(int n, const double *weights, int kk, int nNeg)
{
  const double one = 1.0, mone = -1.0;
  double *root;
  int ii, status;

  if (kk > 0) {
    root = (double *)malloc((size_t)kk * sizeof(double));
    if (root == NULL) return report("malloc of the weight roots", -1);
    for (ii = 0; ii < kk; ii++) root[ii] = sqrt(fabs(weights[ii]));
    status = (int)cudaMemcpy(ctx.weights, root, (size_t)kk * sizeof(double),
        cudaMemcpyHostToDevice);
    free(root);
    if (status != 0) return report("cudaMemcpy of the weight roots", status);
  }
  CHECK(cudaMemset(ctx.dm, 0, (size_t)n * (size_t)n * sizeof(double)));
  if (kk > 0) {
    CHECK(cublasDdgmm(ctx.blas, CUBLAS_SIDE_RIGHT, n, kk, ctx.hh, n, ctx.weights, 1, ctx.tmp, n));
    if (nNeg > 0) {
      CHECK(cublasDsyrk(ctx.blas, CUBLAS_FILL_MODE_LOWER, CUBLAS_OP_N, n, nNeg, &mone, ctx.tmp, n,
          &one, ctx.dm, n));
    }
    if (kk > nNeg) {
      CHECK(cublasDsyrk(ctx.blas, CUBLAS_FILL_MODE_LOWER, CUBLAS_OP_N, n, kk - nNeg, &one,
          ctx.tmp + (size_t)nNeg * (size_t)n, n, &one, ctx.dm, n));
    }
  }
  /* full matrix from the lower triangle (tmp is free again) */
  CHECK(cublasDgeam(ctx.blas, CUBLAS_OP_N, CUBLAS_OP_T, n, n, &one, ctx.dm, n, &one, ctx.dm, n,
      ctx.tmp, n));
  CHECK(cublasDaxpy(ctx.blas, n, &mone, ctx.dm, n + 1, ctx.tmp, n + 1));
  return 0;
}

/**
 * dm = C diag(weights) C^T, where C are the eigenvectors of the last dftbp_extlibs_cudense_solve,
 * provided eigvec is the host array they were copied to and has size n. Only columns with |weight|
 * > 1e-16 max|weight| contribute (weightedProduct). Returns 0 on success, -1 if the device does not
 * hold these eigenvectors.
 */
int dftbp_extlibs_cudense_dm(int n, const double *eigvec, const double *weights, double *dm,
    int ldd)
{
  int kk, nNeg;

  if (!ctx.hasVectors || ctx.n != n || eigvec != ctx.hostVectors) {
    return -1;
  }
  if (dmColumns(weights, n, &kk, &nNeg) != 0) {
    return report("dftbp_extlibs_cudense_dm: weights change sign twice", -1);
  }
  CHECK(weightedProduct(n, weights, kk, nNeg));
  CHECK(matrixToHost(dm, ldd, ctx.tmp, n));
  return 0;
}

/**
 * Releases the device buffers and handles and returns the state to its initial one (no factor), so
 * that a solver instance created afterwards starts as in a new process
 */
void dftbp_extlibs_cudense_final(void)
{
  freeBuffers();
  freeStaging();
  if (ctx.blas != NULL) {
    cublasDestroy(ctx.blas);
    ctx.blas = NULL;
  }
  if (ctx.params != NULL) {
    cusolverDnDestroyParams(ctx.params);
    ctx.params = NULL;
  }
  if (ctx.solver != NULL) {
    cusolverDnDestroy(ctx.solver);
    ctx.solver = NULL;
  }
  memset(&ctx, 0, sizeof(ctx));
}
