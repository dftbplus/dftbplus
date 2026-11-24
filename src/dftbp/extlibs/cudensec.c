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
 * GPU-resident mode (dftbp_extlibs_cudense_set_pattern, _solve_sparse, _dm_sparse): H and S arrive
 * in DFTB+'s sparse storage and are scattered into the dense matrices on the device; the
 * eigenvectors stay there (only the eigenvalues go to the host), are back-transformed only for the
 * weighted columns, and the (energy weighted) density matrix is gathered back into sparse storage
 * on the device.
 *
 * Host/GPU overlap (GPU-resident mode): dftbp_extlibs_cudense_factor_sparse factorises S
 * asynchronously, so the host can do other work (the Ewald coordinate update) before the solve
 * picks up the factor; with dftbp_extlibs_cudense_set_edm_ahead on, the density-matrix call also
 * queues the energy-weighted density matrix (weights = fillings times the eigenvalues of the solve)
 * into pinned host memory, and the energy-weighted call that follows only waits for it if its
 * weights are the same.
 *
 * The state here (handles, buffers, factor, pattern, settings) is process global: one solver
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
#include <cusparse.h>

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
  cusparseHandle_t sparse;  /* GPU-resident mode */
  long long nnz;            /* sparse storage length of the current pattern, 0 if none */
  long long nMirror;        /* entries of off-diagonal atom blocks (also written transposed) */
  long long nnzCap;         /* entries pos and sparseVals are allocated for (grow only) */
  /* entries kMirror, posMirror and mirrorVals are allocated for (grow only) */
  long long mirrorCap;
  long long *pos;           /* dense position (column major) of every sparse entry */
  long long *kMirror;       /* sparse index of the mirrored entries */
  long long *posMirror;     /* their transposed dense position */
  double *sparseVals;       /* sparse values (nnz) */
  double *mirrorVals;       /* gathered mirrored values (nMirror) */
  int patternValid;         /* the pattern belongs to the current geometry */
  int sparseVectors;        /* hh holds L^-T-untransformed eigenvectors of a sparse solve */
  int backCols;             /* leading columns of hh already back-transformed */
  int hasFactor;            /* ss holds a valid factor */
  int hasVectors;           /* hh holds the eigenvectors of the last solve */
  const double *hostVectors; /* host array the eigenvectors of the last solve were copied to */
  /* ss holds a factor queued by dftbp_extlibs_cudense_factor_sparse, info unchecked */
  int factorPending;
  double *eig;              /* host copy of the eigenvalues of the last sparse solve */
  int hasEig;
  int edmAhead;             /* queue the energy-weighted density matrix after the density matrix */
  int edmPending;           /* it is queued: result in edmPrim once edmDone has passed */
  double *edmWeights;       /* its weights (n) */
  /* pinned host buffer, sparse storage (allocated for edmCap entries, grow only) */
  double *edmPrim;
  long long edmCap;
  cudaEvent_t edmDone;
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
  cudaFree(ctx.pos); cudaFree(ctx.kMirror); cudaFree(ctx.posMirror); cudaFree(ctx.sparseVals);
  cudaFree(ctx.mirrorVals);
  free(ctx.eig); free(ctx.edmWeights); cudaFreeHost(ctx.edmPrim);
  ctx.eig = ctx.edmWeights = ctx.edmPrim = NULL;
  ctx.edmCap = 0;
  ctx.hasEig = ctx.edmPending = ctx.factorPending = 0;
  ctx.pos = ctx.kMirror = ctx.posMirror = NULL;
  ctx.sparseVals = ctx.mirrorVals = NULL;
  ctx.nnz = ctx.nMirror = 0;
  ctx.nnzCap = ctx.mirrorCap = 0;
  ctx.sparseVectors = 0;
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
  ctx.eig = (double *)malloc((size_t)n * sizeof(double));
  ctx.edmWeights = (double *)malloc((size_t)n * sizeof(double));
  if (ctx.eig == NULL || ctx.edmWeights == NULL) return report("malloc of the eigenvalue copies",
      -1);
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
 * Discards a queued energy-weighted density matrix (every call that reuses its buffers comes here)
 */
static void dropPending(void)
{
  if (ctx.edmPending) {
    cudaEventSynchronize(ctx.edmDone);
    ctx.edmPending = 0;
  }
}

/**
 * Whether the factor held can be reused: a queued one (dftbp_extlibs_cudense_factor_sparse) is
 * checked here
 */
static int factorUsable(int reuseFactor)
{
  if (!(reuseFactor && ctx.hasFactor)) return 0;
  if (ctx.factorPending) {
    ctx.factorPending = 0;
    if (checkInfo("Cholesky factorisation of S (potrf, queued)") != 0) {
      ctx.hasFactor = 0;
      return 0;
    }
  }
  return 1;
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

  dropPending();
  CHECK(setup(n));
  CHECK(ensureWork(ctx.devSyevd > ctx.devPotrf ? ctx.devSyevd : ctx.devPotrf,
      ctx.hostSyevd > ctx.hostPotrf ? ctx.hostSyevd : ctx.hostPotrf));
  ctx.hasVectors = 0;
  ctx.sparseVectors = 0;
  if (!factorUsable(reuseFactor)) {
    ctx.hasFactor = 0;
    ctx.factorPending = 0;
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
  dropPending();
  if (dmColumns(weights, n, &kk, &nNeg) != 0) {
    return report("dftbp_extlibs_cudense_dm: weights change sign twice", -1);
  }
  CHECK(weightedProduct(n, weights, kk, nNeg));
  CHECK(matrixToHost(dm, ldd, ctx.tmp, n));
  return 0;
}

/* ---------------------------------------------------------------------------------------------- */
/* GPU-resident mode: sparse H/S in, sparse (energy weighted) density matrix out                  */
/* ---------------------------------------------------------------------------------------------- */

/**
 * Spare room when a pattern buffer grows: the sparse length changes every MD step, mostly by little
 */
static long long grownLength(long long needed)
{
  return needed + needed / 20 + 1;
}

/**
 * Sets the sparsity pattern for matrices of size n: entry k (0-based) of the sparse storage goes to
 * the dense position pos[k] (column major, lower atom blocks and diagonal atom blocks); the nMirror
 * entries kMirror[i] of off-diagonal atom blocks go also to posMirror[i]. Returns 0 if the pattern
 * can be used (every entry placed, no dense element hit twice), -2 if two entries share a dense
 * element, -3 if an entry is unplaced, another negative value on an error (the caller then uses
 * the dense path for this geometry). With check == 0 the caller guarantees both
 * (the cell is wider than twice the cutoff and the sparse blocks have no gaps) and the pattern is
 * not checked. The device buffers are kept between calls and only grown.
 */
int dftbp_extlibs_cudense_set_pattern(int n, long long nnz, const long long *pos, long long nMirror,
    const long long *kMirror, const long long *posMirror, int check)
{
  unsigned char *seen;
  long long kk;
  size_t nn = (size_t)n * (size_t)n;

  dropPending();
  CHECK(setup(n));
  if (ctx.sparse == NULL) {
    CHECK(cusparseCreate(&ctx.sparse));
  }
  ctx.sparseVectors = 0;
  ctx.patternValid = 0;
  seen = check ? (unsigned char *)calloc(nn / 8 + 1, 1) : NULL;
  if (check && seen == NULL) return report("calloc of the pattern bitmap", -1);
  for (kk = 0; check && kk < nnz + nMirror; kk++) {
    long long pp = (kk < nnz) ? pos[kk] : posMirror[kk - nnz];
    if (pp < 0 || (size_t)pp >= nn || (seen[pp >> 3] & (1u << (pp & 7)))) {
      free(seen);
      return (pp < 0 || (size_t)pp >= nn) ? -3 : -2;
    }
    seen[pp >> 3] |= (unsigned char)(1u << (pp & 7));
  }
  free(seen);
  ctx.nnz = ctx.nMirror = 0;
  if (nnz > ctx.nnzCap) {
    long long cap = grownLength(nnz);
    cudaFree(ctx.pos); cudaFree(ctx.sparseVals);
    ctx.pos = NULL;
    ctx.sparseVals = NULL;
    ctx.nnzCap = 0;
    CHECK(cudaMalloc((void **)&ctx.pos, (size_t)cap * sizeof(long long)));
    CHECK(cudaMalloc((void **)&ctx.sparseVals, (size_t)cap * sizeof(double)));
    ctx.nnzCap = cap;
  }
  if (nMirror > ctx.mirrorCap || ctx.mirrorCap == 0) {
    long long cap = grownLength(nMirror);
    cudaFree(ctx.kMirror); cudaFree(ctx.posMirror); cudaFree(ctx.mirrorVals);
    ctx.kMirror = ctx.posMirror = NULL;
    ctx.mirrorVals = NULL;
    ctx.mirrorCap = 0;
    CHECK(cudaMalloc((void **)&ctx.kMirror, (size_t)cap * sizeof(long long)));
    CHECK(cudaMalloc((void **)&ctx.posMirror, (size_t)cap * sizeof(long long)));
    CHECK(cudaMalloc((void **)&ctx.mirrorVals, (size_t)cap * sizeof(double)));
    ctx.mirrorCap = cap;
  }
  CHECK(cudaMemcpy(ctx.pos, pos, (size_t)nnz * sizeof(long long), cudaMemcpyHostToDevice));
  if (nMirror > 0) {
    CHECK(cudaMemcpy(ctx.kMirror, kMirror, (size_t)nMirror * sizeof(long long),
        cudaMemcpyHostToDevice));
    CHECK(cudaMemcpy(ctx.posMirror, posMirror, (size_t)nMirror * sizeof(long long),
        cudaMemcpyHostToDevice));
  }
  ctx.nnz = nnz;
  ctx.nMirror = nMirror;
  ctx.patternValid = 1;
  return 0;
}

/**
 * Forgets the pattern and the eigenvectors of the last sparse solve (as a rejected
 * dftbp_extlibs_cudense_set_pattern does): the caller uses the dense path for the current cell.
 */
void dftbp_extlibs_cudense_drop_pattern(void)
{
  dropPending();
  ctx.sparseVectors = 0;
  ctx.patternValid = 0;
}

/** dense (n x n, on the device, zeroed here) <- sparse values on the host, through the pattern */
static int scatterSparse(double *dense, const double *sparseHost, int n)
{
  cusparseSpVecDescr_t vx;
  cusparseDnVecDescr_t vy;
  int64_t nn = (int64_t)n * (int64_t)n;

  CHECK(cudaMemset(dense, 0, (size_t)nn * sizeof(double)));
  CHECK(cudaMemcpy(ctx.sparseVals, sparseHost, (size_t)ctx.nnz * sizeof(double),
      cudaMemcpyHostToDevice));
  CHECK(cusparseCreateDnVec(&vy, nn, dense, CUDA_R_64F));
  CHECK(cusparseCreateSpVec(&vx, nn, ctx.nnz, ctx.pos, ctx.sparseVals, CUSPARSE_INDEX_64I,
      CUSPARSE_INDEX_BASE_ZERO, CUDA_R_64F));
  CHECK(cusparseScatter(ctx.sparse, vx, vy));
  CHECK(cusparseDestroySpVec(vx));
  if (ctx.nMirror > 0) {
    cusparseDnVecDescr_t vs;
    /* mirrored values: gather them from the sparse values, scatter to the transposed positions */
    CHECK(cusparseCreateDnVec(&vs, ctx.nnz, ctx.sparseVals, CUDA_R_64F));
    CHECK(cusparseCreateSpVec(&vx, ctx.nnz, ctx.nMirror, ctx.kMirror, ctx.mirrorVals,
        CUSPARSE_INDEX_64I, CUSPARSE_INDEX_BASE_ZERO, CUDA_R_64F));
    CHECK(cusparseGather(ctx.sparse, vs, vx));
    CHECK(cusparseDestroySpVec(vx));
    CHECK(cusparseDestroyDnVec(vs));
    CHECK(cusparseCreateSpVec(&vx, nn, ctx.nMirror, ctx.posMirror, ctx.mirrorVals,
        CUSPARSE_INDEX_64I,
        CUSPARSE_INDEX_BASE_ZERO, CUDA_R_64F));
    CHECK(cusparseScatter(ctx.sparse, vx, vy));
    CHECK(cusparseDestroySpVec(vx));
  }
  CHECK(cusparseDestroyDnVec(vy));
  return 0;
}

/**
 * Like dftbp_extlibs_cudense_solve, but H and S come in DFTB+'s sparse storage of the current
 * pattern (S only read if reuseFactor is 0 or no factor is held). Only the eigenvalues go to the
 * host; the eigenvectors stay on the device for dftbp_extlibs_cudense_dm_sparse. Returns 0 on
 * success, -1 if no pattern of size n is set.
 */
int dftbp_extlibs_cudense_solve_sparse(int n, const double *ham, const double *over,
    int reuseFactor, double *eigval)
{
  const double one = 1.0;

  if (!ctx.patternValid || ctx.n != n) return -1;
  dropPending();
  ctx.hasVectors = 0;
  ctx.sparseVectors = 0;
  ctx.hasEig = 0;
  if (!factorUsable(reuseFactor)) {
    ctx.hasFactor = 0;
    ctx.factorPending = 0;
    CHECK(scatterSparse(ctx.ss, over, n));
    CHECK(ensureWork(ctx.devPotrf, ctx.hostPotrf));
    CHECK(cusolverDnXpotrf(ctx.solver, ctx.params, CUBLAS_FILL_MODE_LOWER, n, CUDA_R_64F, ctx.ss, n,
        CUDA_R_64F, ctx.work, ctx.lwork, ctx.hostWork, ctx.lhostWork, ctx.info));
    CHECK(checkInfo("Cholesky factorisation of S (potrf)"));
    ctx.hasFactor = 1;
  }
  CHECK(scatterSparse(ctx.hh, ham, n));
  CHECK(cublasDtrsm(ctx.blas, CUBLAS_SIDE_LEFT, CUBLAS_FILL_MODE_LOWER, CUBLAS_OP_N,
      CUBLAS_DIAG_NON_UNIT, n, n, &one, ctx.ss, n, ctx.hh, n));
  CHECK(cublasDtrsm(ctx.blas, CUBLAS_SIDE_RIGHT, CUBLAS_FILL_MODE_LOWER, CUBLAS_OP_T,
      CUBLAS_DIAG_NON_UNIT, n, n, &one, ctx.ss, n, ctx.hh, n));
  CHECK(ensureWork(ctx.devSyevd, ctx.hostSyevd));
  CHECK(cusolverDnXsyevd(ctx.solver, ctx.params, CUSOLVER_EIG_MODE_VECTOR, CUBLAS_FILL_MODE_LOWER,
      n, CUDA_R_64F, ctx.hh, n, CUDA_R_64F, ctx.ww, CUDA_R_64F, ctx.work, ctx.lwork, ctx.hostWork,
      ctx.lhostWork, ctx.info));
  CHECK(checkInfo("eigensolver (syevd)"));
  CHECK(cudaMemcpy(eigval, ctx.ww, (size_t)n * sizeof(double), cudaMemcpyDeviceToHost));
  memcpy(ctx.eig, eigval, (size_t)n * sizeof(double));
  ctx.hasEig = 1;
  ctx.sparseVectors = 1;
  ctx.backCols = 0;
  return 0;
}

/**
 * Factorises S (sparse storage of the current pattern) on the device without waiting for it: the
 * next dftbp_extlibs_cudense_solve_sparse with reuseFactor set uses this factor (and reports a
 * failed factorisation then). Invalidates the eigenvectors held. Returns 0 on success, -1 if no
 * pattern of size n is set.
 */
int dftbp_extlibs_cudense_factor_sparse(int n, const double *over)
{
  if (!ctx.patternValid || ctx.n != n) return -1;
  dropPending();
  ctx.hasVectors = 0;
  ctx.sparseVectors = 0;
  ctx.hasEig = 0;
  ctx.hasFactor = 0;
  ctx.factorPending = 0;
  CHECK(scatterSparse(ctx.ss, over, n));
  CHECK(ensureWork(ctx.devPotrf, ctx.hostPotrf));
  CHECK(cusolverDnXpotrf(ctx.solver, ctx.params, CUBLAS_FILL_MODE_LOWER, n, CUDA_R_64F, ctx.ss, n,
      CUDA_R_64F, ctx.work, ctx.lwork, ctx.hostWork, ctx.lhostWork, ctx.info));
  ctx.hasFactor = 1;
  ctx.factorPending = 1;
  return 0;
}

/**
 * Queues C diag(weights) C^T, gathered into sparse storage in ctx.sparseVals (device), for the kk
 * leading columns (nNeg negative ones). See dftbp_extlibs_cudense_dm_sparse.
 */
static int dmQueue(int n, const double *weights, int kk, int nNeg)
{
  const double one = 1.0;
  cusparseSpVecDescr_t vx;
  cusparseDnVecDescr_t vy;

  if (kk > ctx.backCols) {
    /* C = L^-T Y for the columns not transformed yet */
    CHECK(cublasDtrsm(ctx.blas, CUBLAS_SIDE_LEFT, CUBLAS_FILL_MODE_LOWER, CUBLAS_OP_T,
        CUBLAS_DIAG_NON_UNIT, n, kk - ctx.backCols, &one, ctx.ss, n,
        ctx.hh + (size_t)ctx.backCols * (size_t)n, n));
    ctx.backCols = kk;
  }
  CHECK(weightedProduct(n, weights, kk, nNeg));
  CHECK(cusparseCreateDnVec(&vy, (int64_t)n * (int64_t)n, ctx.tmp, CUDA_R_64F));
  CHECK(cusparseCreateSpVec(&vx, (int64_t)n * (int64_t)n, ctx.nnz, ctx.pos, ctx.sparseVals,
      CUSPARSE_INDEX_64I, CUSPARSE_INDEX_BASE_ZERO, CUDA_R_64F));
  CHECK(cusparseGather(ctx.sparse, vy, vx));
  CHECK(cusparseDestroySpVec(vx));
  CHECK(cusparseDestroyDnVec(vy));
  return 0;
}

/**
 * Queues the energy-weighted density matrix (weights = dmWeights times the eigenvalues of the last
 * sparse solve) and its copy into pinned host memory; dftbp_extlibs_cudense_dm_sparse picks it up.
 * Nothing is queued if the weights do not qualify (the energy-weighted call then computes it as
 * usual).
 */
static int queueEdm(int n, const double *dmWeights)
{
  int ii, kk, nNeg;

  for (ii = 0; ii < n; ii++) ctx.edmWeights[ii] = dmWeights[ii] * ctx.eig[ii];
  if (dmColumns(ctx.edmWeights, n, &kk, &nNeg) != 0) return 0;
  if (ctx.edmDone == NULL) {
    CHECK(cudaEventCreateWithFlags(&ctx.edmDone, cudaEventDisableTiming));
  }
  if (ctx.nnz > ctx.edmCap) {
    long long cap = grownLength(ctx.nnz);
    cudaFreeHost(ctx.edmPrim);
    ctx.edmPrim = NULL;
    ctx.edmCap = 0;
    CHECK(cudaMallocHost((void **)&ctx.edmPrim, (size_t)cap * sizeof(double)));
    ctx.edmCap = cap;
  }
  CHECK(dmQueue(n, ctx.edmWeights, kk, nNeg));
  CHECK(cudaMemcpyAsync(ctx.edmPrim, ctx.sparseVals, (size_t)ctx.nnz * sizeof(double),
      cudaMemcpyDeviceToHost, 0));
  CHECK(cudaEventRecord(ctx.edmDone, 0));
  ctx.edmPending = 1;
  return 0;
}

/**
 * Whether the eigenvectors of a sparse (GPU-resident) solve are held, i.e.
 * dftbp_extlibs_cudense_dm_sparse can be used
 */
int dftbp_extlibs_cudense_has_sparse_result(void)
{
  return ctx.sparseVectors;
}

/**
 * Whether a sparsity pattern for matrices of size n is set, i.e. dftbp_extlibs_cudense_solve_sparse
 * can be used (without one it returns -1 and leaves the device state, a factor of S included,
 * untouched)
 */
int dftbp_extlibs_cudense_has_pattern(int n)
{
  return ctx.patternValid && ctx.n == n;
}

/**
 * Switches the queueing of the energy-weighted density matrix after the density matrix on or off
 */
void dftbp_extlibs_cudense_set_edm_ahead(int on)
{
  ctx.edmAhead = on;
}

/**
 * Sparse storage of C diag(weights) C^T for the eigenvectors of the last
 * dftbp_extlibs_cudense_solve_sparse, added to prim (length nnz of the pattern). The eigenvectors
 * C = L^-T Y are back-transformed here, for the weighted columns only. energyWeighted: the weights
 * are fillings times eigenvalues (energy-weighted density matrix). With the queueing on
 * (dftbp_extlibs_cudense_set_edm_ahead), a density-matrix call also queues the energy-weighted one;
 * the energy-weighted call then waits for that result if its weights are equal. Returns 0 on
 * success, -1 if no sparse solve result is held.
 */
int dftbp_extlibs_cudense_dm_sparse(int n, const double *weights, double *prim, int energyWeighted)
{
  double *gathered;
  int kk, nNeg, status;
  long long ik;

  if (!ctx.sparseVectors || ctx.n != n) return -1;
  if (ctx.edmPending) {
    if (energyWeighted && memcmp(weights, ctx.edmWeights, (size_t)n * sizeof(double)) == 0) {
      CHECK(cudaEventSynchronize(ctx.edmDone));
      ctx.edmPending = 0;
      for (ik = 0; ik < ctx.nnz; ik++) prim[ik] += ctx.edmPrim[ik];
      return 0;
    }
    dropPending();
  }
  if (dmColumns(weights, n, &kk, &nNeg) != 0) {
    return report("dftbp_extlibs_cudense_dm_sparse: weights change sign twice", -1);
  }
  CHECK(dmQueue(n, weights, kk, nNeg));
  gathered = (double *)malloc((size_t)ctx.nnz * sizeof(double));
  if (gathered == NULL) return report("malloc of the gathered density matrix", -1);
  status = (int)cudaMemcpy(gathered, ctx.sparseVals, (size_t)ctx.nnz * sizeof(double),
      cudaMemcpyDeviceToHost);
  if (status == 0) {
    for (ik = 0; ik < ctx.nnz; ik++) prim[ik] += gathered[ik];
  }
  free(gathered);
  if (status != 0) return report("cudaMemcpy of the gathered density matrix", status);
  if (!energyWeighted && ctx.edmAhead && ctx.hasEig) {
    CHECK(queueEdm(n, weights));
  }
  return 0;
}

/**
 * Releases the device buffers and handles and returns every setting to its initial state (the
 * queueing of the energy-weighted density matrix off, no pattern, no factor), so that a solver
 * instance created afterwards starts as in a new process
 */
void dftbp_extlibs_cudense_final(void)
{
  dropPending();
  if (ctx.edmDone != NULL) {
    cudaEventDestroy(ctx.edmDone);
    ctx.edmDone = NULL;
  }
  freeBuffers();
  freeStaging();
  if (ctx.sparse != NULL) {
    cusparseDestroy(ctx.sparse);
    ctx.sparse = NULL;
  }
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
