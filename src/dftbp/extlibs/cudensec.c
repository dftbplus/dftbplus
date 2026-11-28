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
 * Mixed-precision eigensolver (dftbp_extlibs_cudense_set_mixed, GPU-resident mode only):
 * A = L^-1 H L^-T is diagonalised in FP32, then the columns with occupation f > 1e-15 are refined
 * once in FP64 (Fermi filling from the given electron count and kT): first-order rotations between
 * pairs of different occupation, Loewdin orthonormalisation inside groups of equal occupation,
 * exact FP64 Rayleigh-Ritz inside the Fermi window. The density matrix is invariant to the
 * rotations left out; the energy-weighted one gets their residual coupling as an extra term
 * (V Delta V^T). Accuracy on water (W1000/W2000, also with the Fermi level moved into the valence
 * band): charges 1e-8 e, EDM 3e-9 against FP64. After the refinement a residual of the refined
 * columns is measured (see mixedResidual); above the given limit the call solves the eigenproblem
 * again in FP64 (dftbp_extlibs_cudense_mixed_status reports it). The eigenpairs are returned in
 * ascending order of the eigenvalues, as from the FP64 solver.
 *
 * Host/GPU overlap (GPU-resident mode): dftbp_extlibs_cudense_factor_sparse factorises S
 * asynchronously, so the host can do other work (the Ewald coordinate update) before the solve
 * picks up the factor; with dftbp_extlibs_cudense_set_edm_ahead on, the density-matrix call also
 * queues the energy-weighted density matrix (weights = fillings times the eigenvalues of the solve)
 * into pinned host memory, and the energy-weighted call that follows only waits for it if its
 * weights are the same.
 *
 * Host work during the solve (dftbp_extlibs_cudense_solve_start / _solve_sparse_start,
 * dftbp_extlibs_cudense_join): the solve runs unchanged on a helper thread while the caller does
 * host work that does not touch the GPU; with dftbp_extlibs_cudense_set_blocking_sync the waiting
 * threads sleep instead of spinning.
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
  int mixed;                /* mixed-precision eigensolver in GPU-resident solves */
  double mpNel;             /* its electron count, electronic temperature and spin degeneracy */
  double mpKT;
  double mpSpin;
  float *mpV32;             /* FP32 eigenvectors (n x n); float scratch afterwards */
  float *mpR32;             /* float scratch (n x n), inside work after the FP32 syevd */
  float *mpE32;             /* float scratch (n x n), inside work */
  float *mpW32;             /* FP32 eigenvalues */
  double *mpF;              /* device copy of the occupations */
  double *mpFill;           /* host occupations (0..1) of the last mixed solve */
  double *mpG;              /* V_O^T V_O - I, then Delta (mpK x mpK), inside work */
  int mpK;                  /* refined columns of the last mixed solve, 0 if none or Delta used */
  double mpMaxResidual;     /* residual above which a mixed solve is redone in FP64 */
  double mpResidual;        /* residual of the last mixed solve */
  int mpStatus;             /* last sparse solve: 0 not mixed, 1 mixed, 2 mixed redone in FP64 */
  double *mpProbe;          /* probe vectors and products of mixedResidual (6 n MP_PROBES) */
  int *mpPerm;              /* device permutation (n) */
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
  int edmMpK;               /* mpK before the queued computation (restored if it is discarded) */
  cudaEvent_t edmDone;
} TCuDense;

/* element-wise kernels (cudense_kernels.cu) */
int dftbp_extlibs_cudense_kernels_d2f(const double *a, float *b, size_t nn);
int dftbp_extlibs_cudense_kernels_f2d(const float *a, double *b, size_t nn);
int dftbp_extlibs_cudense_kernels_addf(double *a, const float *b, size_t nn);
int dftbp_extlibs_cudense_kernels_residual(double *r, const double *v, const double *w, size_t n,
    size_t k);
int dftbp_extlibs_cudense_kernels_sub_identity(double *g, size_t k);
int dftbp_extlibs_cudense_kernels_rotation(double *s, double *g, const double *w, const double *f,
    size_t n, size_t k, size_t wlo, double delta, double epsf);
int dftbp_extlibs_cudense_kernels_mean_filling(double *d, const double *f, size_t ld, size_t m);
int dftbp_extlibs_cudense_kernels_probes(double *x, size_t nn);
int dftbp_extlibs_cudense_kernels_gather_columns(double *dst, const double *src, const int *q,
    size_t n, size_t m);
int dftbp_extlibs_cudense_kernels_permute_square(double *d, const double *g, const int *q,
    size_t kOld, size_t kNew);

/* mixed precision: occupied columns (f > MP_TAU), pairs treated as equally occupied (MP_EPSF),
 * smallest gap of a first-order rotation (Hartree), probe vectors of the residual */
#define MP_TAU 1e-15
#define MP_EPSF 1e-12
#define MP_DELTA 1e-5
#define MP_PROBES 8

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
  cudaFree(ctx.mpV32); cudaFree(ctx.mpW32); cudaFree(ctx.mpF); free(ctx.mpFill);
  cudaFree(ctx.mpProbe); cudaFree(ctx.mpPerm);
  ctx.mpV32 = ctx.mpR32 = ctx.mpE32 = ctx.mpW32 = NULL;
  ctx.mpF = ctx.mpG = ctx.mpFill = ctx.mpProbe = NULL;
  ctx.mpPerm = NULL;
  ctx.mpK = 0;
  ctx.mpStatus = 0;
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
 * Grows the device and host workspaces to at least dev and host bytes. The FP64 syevd workspace
 * (about 4 n^2 doubles) is only allocated by the paths that run FP64 syevd, so a mixed-precision
 * run fits larger n.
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
 * Switches the mixed-precision eigensolver of the GPU-resident solves on (on != 0) or off; nel is
 * the electron count, kT the electronic temperature (Hartree, Fermi filling) and spinDeg the
 * electrons per state (2 without spin polarisation). A solve whose residual after the refinement
 * (mixedResidual) exceeds maxResidual is redone in FP64. Call before every solve if they can
 * change.
 */
void dftbp_extlibs_cudense_set_mixed(int on, double nel, double kT, double spinDeg,
    double maxResidual)
{
  ctx.mixed = on;
  ctx.mpNel = nel;
  ctx.mpKT = kT;
  ctx.mpSpin = spinDeg;
  ctx.mpMaxResidual = maxResidual;
}

/**
 * How the last GPU-resident solve went: 0 not in mixed precision, 1 mixed precision, 2 mixed
 * precision redone in FP64 because the residual was too large. residual: that of the mixed solve
 * (0 if none).
 */
int dftbp_extlibs_cudense_mixed_status(double *residual)
{
  *residual = (ctx.mpStatus != 0) ? ctx.mpResidual : 0.0;
  return ctx.mpStatus;
}

/**
 * Buffers of the mixed-precision solver for the current size. The float scratch R, E (n x n each)
 * and G/Delta (k x k, k <= n) live in the device workspace, which the FP32 syevd needs only before
 * them; nothing else touches the workspace until the next potrf/syevd. Pointers are refreshed on
 * every call since ensureWork may move the workspace.
 */
static int setupMixed(int n)
{
  size_t nn = (size_t)n * (size_t)n, dev, host, half, scratch;

  if (ctx.mpV32 == NULL) {
    CHECK(cudaMalloc((void **)&ctx.mpV32, nn * sizeof(float)));
    CHECK(cudaMalloc((void **)&ctx.mpW32, (size_t)n * sizeof(float)));
    CHECK(cudaMalloc((void **)&ctx.mpF, (size_t)n * sizeof(double)));
    CHECK(cudaMalloc((void **)&ctx.mpProbe, 6 * (size_t)n * MP_PROBES * sizeof(double)));
    CHECK(cudaMalloc((void **)&ctx.mpPerm, (size_t)n * sizeof(int)));
    ctx.mpFill = (double *)malloc((size_t)n * sizeof(double));
    if (ctx.mpFill == NULL) return report("malloc of the occupations", -1);
  }
  CHECK(cusolverDnXsyevd_bufferSize(ctx.solver, ctx.params, CUSOLVER_EIG_MODE_VECTOR,
      CUBLAS_FILL_MODE_LOWER, n, CUDA_R_32F, ctx.mpV32, n, CUDA_R_32F, ctx.mpW32, CUDA_R_32F, &dev,
      &host));
  half = (nn * sizeof(float) + 255) & ~(size_t)255;
  scratch = 2 * half + nn * sizeof(double);
  if (scratch > dev) dev = scratch;
  if (ctx.devPotrf > dev) dev = ctx.devPotrf;
  if (ctx.hostPotrf > host) host = ctx.hostPotrf;
  CHECK(ensureWork(dev, host));
  ctx.mpR32 = (float *)ctx.work;
  ctx.mpE32 = (float *)((char *)ctx.work + half);
  ctx.mpG = (double *)((char *)ctx.work + 2 * half);
  return 0;
}

/** Fermi occupations (0..1) of the ascending eigenvalues w with spin * sum(f) = nel */
static void fermiFilling(const double *w, int n, double nel, double kT, double spin, double *f)
{
  double lo = w[0] - 1.0, hi = w[n - 1] + 1.0, mu = 0.0, sum, x;
  int it, ii;

  if (kT < 1e-10) kT = 1e-10;
  for (it = 0; it < 100; it++) {
    mu = 0.5 * (lo + hi);
    sum = 0.0;
    for (ii = 0; ii < n; ii++) {
      x = (w[ii] - mu) / kT;
      sum += (x > 700.0) ? 0.0 : spin / (1.0 + exp(x));
    }
    if (sum > nel) hi = mu; else lo = mu;
  }
  for (ii = 0; ii < n; ii++) {
    x = (w[ii] - mu) / kT;
    f[ii] = (x > 700.0) ? 0.0 : 1.0 / (1.0 + exp(x));
  }
}

/**
 * Residual of the k refined columns V_O (in hh) of A (in dm), occupations f (in mpF): res[0] for
 * the commutator C = A P - P A of P = V_O diag(f) V_O^T, i.e. the coupling left between states of
 * different occupation (Hartree), res[1] for the orthonormality error G = V_O^T V_O - I. Both are
 * the Frobenius norm per square root of the number of rows (n, k), estimated from MP_PROBES fixed
 * +-1 probe vectors x as the root mean square of the elements of C x and G x. About
 * (4 n + 12 k) n MP_PROBES flops, against about n^3 of the FP32 eigensolver.
 */
static int mixedResidual(int n, int k, double res[2])
{
  const double one = 1.0, zero = 0.0, mone = -1.0;
  const int pp = MP_PROBES;
  size_t np = (size_t)n * pp;
  double *xx = ctx.mpProbe, *z1 = xx + np, *z2 = z1 + np, *z3 = z2 + np, *y1 = z3 + np;
  double *y2 = y1 + np, nrm;

  CHECK(dftbp_extlibs_cudense_kernels_probes(xx, np));
  /* z2 = A P x, z3 = A x, then z2 -= P z3 */
  CHECK(cublasDgemm(ctx.blas, CUBLAS_OP_T, CUBLAS_OP_N, k, pp, n, &one, ctx.hh, n, xx, n, &zero,
      y1, k));
  CHECK(cublasDdgmm(ctx.blas, CUBLAS_SIDE_LEFT, k, pp, y1, k, ctx.mpF, 1, y1, k));
  CHECK(cublasDgemm(ctx.blas, CUBLAS_OP_N, CUBLAS_OP_N, n, pp, k, &one, ctx.hh, n, y1, k, &zero,
      z1, n));
  CHECK(cublasDgemm(ctx.blas, CUBLAS_OP_N, CUBLAS_OP_N, n, pp, n, &one, ctx.dm, n, z1, n, &zero,
      z2, n));
  CHECK(cublasDgemm(ctx.blas, CUBLAS_OP_N, CUBLAS_OP_N, n, pp, n, &one, ctx.dm, n, xx, n, &zero,
      z3, n));
  CHECK(cublasDgemm(ctx.blas, CUBLAS_OP_T, CUBLAS_OP_N, k, pp, n, &one, ctx.hh, n, z3, n, &zero,
      y1, k));
  CHECK(cublasDdgmm(ctx.blas, CUBLAS_SIDE_LEFT, k, pp, y1, k, ctx.mpF, 1, y1, k));
  CHECK(cublasDgemm(ctx.blas, CUBLAS_OP_N, CUBLAS_OP_N, n, pp, k, &mone, ctx.hh, n, y1, k, &one,
      z2, n));
  CHECK(cublasDnrm2(ctx.blas, (int)np, z2, 1, &nrm));
  res[0] = nrm / sqrt((double)np);
  /* y2 = V_O^T V_O y - y, y the first k rows of x */
  CHECK(cublasDgemm(ctx.blas, CUBLAS_OP_N, CUBLAS_OP_N, n, pp, k, &one, ctx.hh, n, xx, n, &zero,
      z1, n));
  CHECK(cudaMemcpy2D(y2, (size_t)k * sizeof(double), xx, (size_t)n * sizeof(double),
      (size_t)k * sizeof(double), pp, cudaMemcpyDeviceToDevice));
  CHECK(cublasDgemm(ctx.blas, CUBLAS_OP_T, CUBLAS_OP_N, k, pp, n, &one, ctx.hh, n, z1, n, &mone,
      y2, k));
  CHECK(cublasDnrm2(ctx.blas, k * pp, y2, 1, &nrm));
  res[1] = nrm / sqrt((double)k * pp);
  return 0;
}

static const double *sortKeys;

/** Ascending order of sortKeys, ties in index order */
static int compareKeys(const void *a, const void *b)
{
  int ia = *(const int *)a, ib = *(const int *)b;

  if (sortKeys[ia] < sortKeys[ib]) return -1;
  if (sortKeys[ia] > sortKeys[ib]) return 1;
  return (ia > ib) - (ia < ib);
}

static int permuteMixed(int n, double *eigval, int *qq, double *buf);

/**
 * Eigenpairs of a mixed solve in ascending order of the eigenvalues (the refinement moves them by
 * up to the FP32 error, which can swap close neighbours, also across the last refined column):
 * permutes eigval, the columns of hh, the occupations and Delta (with zero rows and columns for
 * unrefined columns moved among the refined ones). Nothing changes if eigval is ascending.
 */
static int sortMixed(int n, double *eigval)
{
  int *qq, ii, status;
  double *buf;

  for (ii = 1; ii < n && eigval[ii - 1] <= eigval[ii]; ii++);
  if (ii >= n) return 0;
  qq = (int *)malloc((size_t)n * sizeof(int));
  buf = (double *)malloc((size_t)n * sizeof(double));
  status = (qq == NULL || buf == NULL) ? report("malloc of the eigenvalue order", -1)
      : permuteMixed(n, eigval, qq, buf);
  free(qq);
  free(buf);
  return status;
}

/** Work of sortMixed, qq and buf: host scratch of n elements */
static int permuteMixed(int n, double *eigval, int *qq, double *buf)
{
  int ii, lo, hi, kNew;

  for (ii = 0; ii < n; ii++) qq[ii] = ii;
  sortKeys = eigval;
  qsort(qq, (size_t)n, sizeof(int), compareKeys);
  for (lo = 0; qq[lo] == lo; lo++);
  for (hi = n; qq[hi - 1] == hi - 1; hi--);
  /* columns lo..hi-1: copy to tmp, gather back in the new order */
  for (ii = lo; ii < hi; ii++) qq[ii] -= lo;
  CHECK(cudaMemcpy(ctx.mpPerm, qq + lo, (size_t)(hi - lo) * sizeof(int), cudaMemcpyHostToDevice));
  CHECK(cudaMemcpy(ctx.tmp, ctx.hh + (size_t)lo * n, (size_t)(hi - lo) * n * sizeof(double),
      cudaMemcpyDeviceToDevice));
  CHECK(dftbp_extlibs_cudense_kernels_gather_columns(ctx.hh + (size_t)lo * n, ctx.tmp, ctx.mpPerm,
      (size_t)n, (size_t)(hi - lo)));
  for (ii = lo; ii < hi; ii++) qq[ii] += lo;
  for (ii = lo; ii < hi; ii++) buf[ii] = eigval[qq[ii]];
  memcpy(eigval + lo, buf + lo, (size_t)(hi - lo) * sizeof(double));
  for (ii = lo; ii < hi; ii++) buf[ii] = ctx.mpFill[qq[ii]];
  memcpy(ctx.mpFill + lo, buf + lo, (size_t)(hi - lo) * sizeof(double));
  CHECK(cudaMemcpy(ctx.mpF, ctx.mpFill, (size_t)n * sizeof(double), cudaMemcpyHostToDevice));
  /* Delta (mpK x mpK) to the new order, grown to the last position of a refined column */
  kNew = ctx.mpK;
  for (ii = lo; ii < hi; ii++) {
    if (qq[ii] < ctx.mpK && ii + 1 > kNew) kNew = ii + 1;
  }
  if (lo < kNew) {
    CHECK(cudaMemcpy(ctx.mpPerm, qq, (size_t)kNew * sizeof(int), cudaMemcpyHostToDevice));
    CHECK(dftbp_extlibs_cudense_kernels_permute_square(ctx.tmp, ctx.mpG, ctx.mpPerm,
        (size_t)ctx.mpK, (size_t)kNew));
    CHECK(cudaMemcpy(ctx.mpG, ctx.tmp, (size_t)kNew * (size_t)kNew * sizeof(double),
        cudaMemcpyDeviceToDevice));
    ctx.mpK = kNew;
  }
  return 0;
}

/**
 * After the refinement of k columns: with a residual (mixedResidual) up to ctx.mpMaxResidual the
 * eigenpairs are put in ascending order, above it (or if it is not a number) the eigenproblem, A
 * still in dm, is solved again in FP64.
 */
static int checkMixed(int n, int k, double *eigval)
{
  double res[2];

  CHECK(mixedResidual(n, k, res));
  /* the larger of the two, not a number if either is not (the check then fails) */
  ctx.mpResidual = (isnan(res[0]) || isnan(res[1])) ? NAN : fmax(res[0], res[1]);
  if (ctx.mpResidual <= ctx.mpMaxResidual) {
    return sortMixed(n, eigval);
  }
  ctx.mpStatus = 2;
  ctx.mpK = 0;
  CHECK(cudaMemcpy(ctx.hh, ctx.dm, (size_t)n * (size_t)n * sizeof(double),
      cudaMemcpyDeviceToDevice));
  CHECK(ensureWork(ctx.devSyevd, ctx.hostSyevd));
  CHECK(cusolverDnXsyevd(ctx.solver, ctx.params, CUSOLVER_EIG_MODE_VECTOR, CUBLAS_FILL_MODE_LOWER,
      n, CUDA_R_64F, ctx.hh, n, CUDA_R_64F, ctx.ww, CUDA_R_64F, ctx.work, ctx.lwork, ctx.hostWork,
      ctx.lhostWork, ctx.info));
  CHECK(checkInfo("eigensolver (syevd)"));
  CHECK(cudaMemcpy(eigval, ctx.ww, (size_t)n * sizeof(double), cudaMemcpyDeviceToHost));
  return 0;
}

/**
 * FP32 eigenpairs of A (in hh), refined in FP64 for the occupied columns; eigenvectors to hh,
 * eigenvalues to eigval (refined ones for the occupied columns, FP32 ones above), checked by
 * checkMixed. Uses dm (A) and tmp as scratch.
 */
static int solveMixed(int n, double *eigval)
{
  const double one = 1.0, zero = 0.0;
  const float onef = 1.0f, zerof = 0.0f;
  size_t nn = (size_t)n * (size_t)n, nk;
  int ii, k = 0, wlo, nw, lw, status = 0;
  float *w32 = NULL;
  double *diagS = NULL, *diagG, *vw, *mw = NULL, *gw = NULL, *ew = NULL, *wk = NULL, *dt = NULL;

  CHECK(setupMixed(n));
  ctx.mpK = 0;
  ctx.mpStatus = 1;
  ctx.mpResidual = 0.0;
  CHECK(cudaMemcpy(ctx.dm, ctx.hh, nn * sizeof(double), cudaMemcpyDeviceToDevice));
  CHECK(dftbp_extlibs_cudense_kernels_d2f(ctx.hh, ctx.mpV32, nn));
  CHECK(cusolverDnXsyevd(ctx.solver, ctx.params, CUSOLVER_EIG_MODE_VECTOR, CUBLAS_FILL_MODE_LOWER,
      n,
      CUDA_R_32F, ctx.mpV32, n, CUDA_R_32F, ctx.mpW32, CUDA_R_32F, ctx.work, ctx.lwork,
          ctx.hostWork,
      ctx.lhostWork, ctx.info));
  CHECK(checkInfo("eigensolver (FP32 syevd)"));
  CHECK(dftbp_extlibs_cudense_kernels_f2d(ctx.mpV32, ctx.hh, nn));
  w32 = (float *)malloc((size_t)n * sizeof(float));
  if (w32 == NULL) return report("malloc of the FP32 eigenvalues", -1);
  TRY(cudaMemcpy(w32, ctx.mpW32, (size_t)n * sizeof(float), cudaMemcpyDeviceToHost));
  for (ii = 0; ii < n; ii++) eigval[ii] = w32[ii];
  free(w32);
  w32 = NULL;
  fermiFilling(eigval, n, ctx.mpNel, ctx.mpKT, ctx.mpSpin, ctx.mpFill);
  for (k = n; k > 0 && ctx.mpFill[k - 1] <= MP_TAU; k--);
  for (wlo = 0; wlo < k && ctx.mpFill[wlo] >= 1.0 - MP_TAU; wlo++);
  if (k == 0) return 0;
  nk = (size_t)n * (size_t)k;
  CHECK(cudaMemcpy(ctx.ww, eigval, (size_t)n * sizeof(double), cudaMemcpyHostToDevice));
  CHECK(cudaMemcpy(ctx.mpF, ctx.mpFill, (size_t)n * sizeof(double), cudaMemcpyHostToDevice));
  /* R = A V_O - V_O diag(w) (FP64), G = V_O^T V_O - I (FP64), S = V^T R (TF32: R is small) */
  CHECK(cublasDgemm(ctx.blas, CUBLAS_OP_N, CUBLAS_OP_N, n, k, n, &one, ctx.dm, n, ctx.hh, n, &zero,
      ctx.tmp, n));
  CHECK(dftbp_extlibs_cudense_kernels_residual(ctx.tmp, ctx.hh, ctx.ww, n, k));
  CHECK(cublasDsyrk(ctx.blas, CUBLAS_FILL_MODE_LOWER, CUBLAS_OP_T, k, n, &one, ctx.hh, n, &zero,
      ctx.mpG, k));
  CHECK(dftbp_extlibs_cudense_kernels_sub_identity(ctx.mpG, k));
  CHECK(dftbp_extlibs_cudense_kernels_d2f(ctx.tmp, ctx.mpR32, nk));
  CHECK(cublasGemmEx(ctx.blas, CUBLAS_OP_T, CUBLAS_OP_N, n, k, n, &onef, ctx.mpV32, CUDA_R_32F, n,
      ctx.mpR32, CUDA_R_32F, n, &zerof, ctx.mpE32, CUDA_R_32F, n, CUBLAS_COMPUTE_32F_FAST_TF32,
      CUBLAS_GEMM_DEFAULT));
  CHECK(dftbp_extlibs_cudense_kernels_f2d(ctx.mpE32, ctx.tmp, nk));
  /* first-order eigenvalues of the fully occupied columns */
  diagS = (double *)malloc(2 * (size_t)k * sizeof(double));
  if (diagS == NULL) return report("malloc of the diagonals", -1);
  diagG = diagS + k;
  TRY(cublasDcopy(ctx.blas, k, ctx.tmp, n + 1, ctx.weights, 1));
  TRY(cudaMemcpy(diagS, ctx.weights, (size_t)k * sizeof(double), cudaMemcpyDeviceToHost));
  TRY(cublasDcopy(ctx.blas, k, ctx.mpG, k + 1, ctx.weights, 1));
  TRY(cudaMemcpy(diagG, ctx.weights, (size_t)k * sizeof(double), cudaMemcpyDeviceToHost));
  for (ii = 0; ii < wlo; ii++) eigval[ii] += diagS[ii] / (1.0 + diagG[ii]);
  free(diagS);
  diagS = NULL;
  /* rotation E (in tmp) and Delta (in mpG); V_O += V E (TF32: E is small) */
  CHECK(dftbp_extlibs_cudense_kernels_rotation(ctx.tmp, ctx.mpG, ctx.ww, ctx.mpF, n, k, wlo,
      MP_DELTA, MP_EPSF));
  CHECK(dftbp_extlibs_cudense_kernels_d2f(ctx.tmp, ctx.mpR32, nk));
  CHECK(cublasGemmEx(ctx.blas, CUBLAS_OP_N, CUBLAS_OP_N, n, k, n, &onef, ctx.mpV32, CUDA_R_32F, n,
      ctx.mpR32, CUDA_R_32F, n, &zerof, ctx.mpE32, CUDA_R_32F, n, CUBLAS_COMPUTE_32F_FAST_TF32,
      CUBLAS_GEMM_DEFAULT));
  CHECK(dftbp_extlibs_cudense_kernels_addf(ctx.hh, ctx.mpE32, nk));
  /* Fermi window: Rayleigh-Ritz in FP64, Delta carried into the rotated window basis */
  nw = k - wlo;
  if (nw > 0) {
    vw = ctx.hh + (size_t)wlo * (size_t)n;
    TRY(cudaMalloc((void **)&mw, (size_t)nw * (size_t)nw * sizeof(double)));
    TRY(cudaMalloc((void **)&gw, (size_t)nw * (size_t)nw * sizeof(double)));
    TRY(cudaMalloc((void **)&ew, (size_t)nw * sizeof(double)));
    TRY(cudaMalloc((void **)&dt, (size_t)k * (size_t)nw * sizeof(double)));
    TRY(cublasDgemm(ctx.blas, CUBLAS_OP_N, CUBLAS_OP_N, n, nw, n, &one, ctx.dm, n, vw, n, &zero,
        ctx.tmp, n));
    TRY(cublasDgemm(ctx.blas, CUBLAS_OP_T, CUBLAS_OP_N, nw, nw, n, &one, vw, n, ctx.tmp, n, &zero,
        mw, nw));
    TRY(cublasDgemm(ctx.blas, CUBLAS_OP_T, CUBLAS_OP_N, nw, nw, n, &one, vw, n, vw, n, &zero, gw,
        nw));
    TRY(cusolverDnDsygvd_bufferSize(ctx.solver, CUSOLVER_EIG_TYPE_1, CUSOLVER_EIG_MODE_VECTOR,
        CUBLAS_FILL_MODE_LOWER, nw, mw, nw, gw, nw, ew, &lw));
    TRY(cudaMalloc((void **)&wk, (size_t)(lw > 0 ? lw : 1) * sizeof(double)));
    TRY(cusolverDnDsygvd(ctx.solver, CUSOLVER_EIG_TYPE_1, CUSOLVER_EIG_MODE_VECTOR,
        CUBLAS_FILL_MODE_LOWER, nw, mw, nw, gw, nw, ew, wk, lw, ctx.info));
    TRY(checkInfo("Fermi-window Rayleigh-Ritz (sygvd)"));
    TRY(cublasDgemm(ctx.blas, CUBLAS_OP_N, CUBLAS_OP_N, n, nw, nw, &one, vw, n, mw, nw, &zero,
        ctx.tmp, n));
    TRY(cudaMemcpy(vw, ctx.tmp, (size_t)n * (size_t)nw * sizeof(double),
        cudaMemcpyDeviceToDevice));
    TRY(cudaMemcpy(eigval + wlo, ew, (size_t)nw * sizeof(double), cudaMemcpyDeviceToHost));
    TRY(cublasDgemm(ctx.blas, CUBLAS_OP_N, CUBLAS_OP_N, k, nw, nw, &one, ctx.mpG + (size_t)wlo
        * k,
        k, mw, nw, &zero, dt, k));
    TRY(cudaMemcpy(ctx.mpG + (size_t)wlo * k, dt, (size_t)k * (size_t)nw * sizeof(double),
        cudaMemcpyDeviceToDevice));
    TRY(cublasDgemm(ctx.blas, CUBLAS_OP_T, CUBLAS_OP_N, nw, k, nw, &one, mw, nw, ctx.mpG + wlo, k,
        &zero, dt, nw));
    TRY(cudaMemcpy2D(ctx.mpG + wlo, (size_t)k * sizeof(double), dt, (size_t)nw * sizeof(double),
        (size_t)nw * sizeof(double), k, cudaMemcpyDeviceToDevice));
  }

cleanup:
  free(w32);
  free(diagS);
  cudaFree(mw); cudaFree(gw); cudaFree(ew); cudaFree(dt); cudaFree(wk);
  if (status != 0) return status;
  ctx.mpK = k;
  return checkMixed(n, k, eigval);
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
  ctx.mpStatus = 0;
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
  if (ctx.mixed) {
    CHECK(solveMixed(n, eigval));
  } else {
    CHECK(ensureWork(ctx.devSyevd, ctx.hostSyevd));
    CHECK(cusolverDnXsyevd(ctx.solver, ctx.params, CUSOLVER_EIG_MODE_VECTOR, CUBLAS_FILL_MODE_LOWER,
        n, CUDA_R_64F, ctx.hh, n, CUDA_R_64F, ctx.ww, CUDA_R_64F, ctx.work, ctx.lwork, ctx.hostWork,
        ctx.lhostWork, ctx.info));
    CHECK(checkInfo("eigensolver (syevd)"));
    CHECK(cudaMemcpy(eigval, ctx.ww, (size_t)n * sizeof(double), cudaMemcpyDeviceToHost));
  }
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
static int dmQueue(int n, const double *weights, int energyWeighted, int kk, int nNeg)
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
  if (energyWeighted && ctx.mixed && ctx.mpK > 0) {
    int mm = (ctx.mpK < kk) ? ctx.mpK : kk;
    const float spin = (float)ctx.mpSpin, onef = 1.0f, zerof = 0.0f;
    if (mm > 0) {
      /* tmp += spin C_O (Delta o fbar) C_O^T (TF32: Delta is small); Delta o fbar in dm (free
       * again), so Delta itself is kept */
      CHECK(cudaMemcpyAsync(ctx.dm, ctx.mpG, (size_t)ctx.mpK * (size_t)mm * sizeof(double),
          cudaMemcpyDeviceToDevice, 0));
      CHECK(dftbp_extlibs_cudense_kernels_mean_filling(ctx.dm, ctx.mpF, ctx.mpK, mm));
      CHECK(dftbp_extlibs_cudense_kernels_d2f(ctx.hh, ctx.mpR32, (size_t)n * (size_t)mm));
      CHECK(dftbp_extlibs_cudense_kernels_d2f(ctx.dm, ctx.mpV32, (size_t)ctx.mpK * (size_t)mm));
      CHECK(cublasGemmEx(ctx.blas, CUBLAS_OP_N, CUBLAS_OP_N, n, mm, mm, &spin, ctx.mpR32,
          CUDA_R_32F, n,
          ctx.mpV32, CUDA_R_32F, ctx.mpK, &zerof, ctx.mpE32, CUDA_R_32F, n,
          CUBLAS_COMPUTE_32F_FAST_TF32, CUBLAS_GEMM_DEFAULT));
      CHECK(cublasGemmEx(ctx.blas, CUBLAS_OP_N, CUBLAS_OP_T, n, n, mm, &onef, ctx.mpE32, CUDA_R_32F,
          n,
          ctx.mpR32, CUDA_R_32F, n, &zerof, ctx.mpV32, CUDA_R_32F, n, CUBLAS_COMPUTE_32F_FAST_TF32,
          CUBLAS_GEMM_DEFAULT));
      CHECK(dftbp_extlibs_cudense_kernels_addf(ctx.tmp, ctx.mpV32, (size_t)n * (size_t)n));
    }
    ctx.mpK = 0;
  }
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
  ctx.edmMpK = ctx.mpK;
  CHECK(dmQueue(n, ctx.edmWeights, 1, kk, nNeg));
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
 * C = L^-T Y are back-transformed here, for the weighted columns only. energyWeighted (weights =
 * fillings times eigenvalues) adds, after a mixed-precision solve, the residual coupling
 * C Delta C^T of the unrotated pairs (once per solve). With the queueing on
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
    ctx.mpK = ctx.edmMpK;
  }
  if (dmColumns(weights, n, &kk, &nNeg) != 0) {
    return report("dftbp_extlibs_cudense_dm_sparse: weights change sign twice", -1);
  }
  CHECK(dmQueue(n, weights, energyWeighted, kk, nNeg));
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

/*
 * Solve on a helper thread (host work during the eigensolve). dftbp_extlibs_cudense_solve_start and
 * dftbp_extlibs_cudense_solve_sparse_start run dftbp_extlibs_cudense_solve /
 * dftbp_extlibs_cudense_solve_sparse unchanged on one helper pthread and return at once, so the
 * calling thread can do host work that does not touch the GPU or the arrays of the solve;
 * dftbp_extlibs_cudense_join waits for the helper (sleeping) and returns the status of the solve.
 * Between start and join the caller must not call any dftbp_extlibs_cudense function: the handles,
 * buffers and the state here are used by one thread at a time, ordered by pthread_create and
 * pthread_join. Set cudaDeviceScheduleBlockingSync (dftbp_extlibs_cudense_set_blocking_sync) so the
 * helper sleeps instead of spinning while the device works.
 */

typedef struct {
  int sparse;
  int n, ldh, lds, reuseFactor, ldv;
  const double *ham, *over;
  double *eigval, *eigvec;
  int device;
  int status;
} TAsyncSolve;

static TAsyncSolve async;
static pthread_t asyncThread;
static int asyncRunning = 0;

static void *asyncSolve(void *arg)
{
  TAsyncSolve *job = (TAsyncSolve *)arg;

  job->status = (int)cudaSetDevice(job->device);
  if (job->status == 0) {
    if (job->sparse) {
      job->status = dftbp_extlibs_cudense_solve_sparse(job->n, job->ham, job->over,
          job->reuseFactor, job->eigval);
    } else {
      job->status = dftbp_extlibs_cudense_solve(job->n, job->ham, job->ldh, job->over, job->lds,
          job->reuseFactor, job->eigval, job->eigvec, job->ldv);
    }
  } else {
    report("cudaSetDevice on the solver thread", job->status);
  }
  return NULL;
}

static int asyncLaunch(void)
{
  pthread_attr_t attr;
  int rc;

  if (asyncRunning) return report("solve start while a solve is running", -2);
  if (cudaGetDevice(&async.device) != cudaSuccess) return -2;
  if (pthread_attr_init(&attr) != 0) return -2;
  rc = pthread_attr_setstacksize(&attr, (size_t)16 << 20);
  if (rc == 0) rc = pthread_create(&asyncThread, &attr, asyncSolve, &async);
  pthread_attr_destroy(&attr);
  if (rc != 0) return -2;
  asyncRunning = 1;
  return 0;
}

/**
 * dftbp_extlibs_cudense_solve on the helper thread; 0 if started (status from
 * dftbp_extlibs_cudense_join), -2 if not
 */
int dftbp_extlibs_cudense_solve_start(int n, const double *ham, int ldh, const double *over,
    int lds, int reuseFactor, double *eigval, double *eigvec, int ldv)
{
  async.sparse = 0;
  async.n = n; async.ldh = ldh; async.lds = lds; async.reuseFactor = reuseFactor; async.ldv = ldv;
  async.ham = ham; async.over = over; async.eigval = eigval; async.eigvec = eigvec;
  return asyncLaunch();
}

/**
 * dftbp_extlibs_cudense_solve_sparse on the helper thread; 0 if started (status from
 * dftbp_extlibs_cudense_join),
 * -1 without starting it if no pattern of size n is set (as dftbp_extlibs_cudense_solve_sparse
 * would return), -2 if the thread could not be started
 */
int dftbp_extlibs_cudense_solve_sparse_start(int n, const double *ham, const double *over,
    int reuseFactor, double *eigval)
{
  if (!ctx.patternValid || ctx.n != n) return -1;
  async.sparse = 1;
  async.n = n; async.reuseFactor = reuseFactor;
  async.ham = ham; async.over = over; async.eigval = eigval; async.eigvec = NULL;
  return asyncLaunch();
}

/** Waits for the solve started by a _start call and returns its status */
int dftbp_extlibs_cudense_join(void)
{
  if (!asyncRunning) return report("join without a running solve", -1);
  if (pthread_join(asyncThread, NULL) != 0) return report("pthread_join of the solver thread", -1);
  asyncRunning = 0;
  return async.status;
}

/**
 * Host threads waiting for the device sleep instead of spinning (cudaDeviceScheduleBlockingSync).
 * Returns 1 if the flag is set, 0 otherwise.
 */
int dftbp_extlibs_cudense_set_blocking_sync(void)
{
  unsigned int flags = 0;

  cudaSetDeviceFlags(cudaDeviceScheduleBlockingSync);
  if (cudaGetDeviceFlags(&flags) != cudaSuccess) return 0;
  return (flags & cudaDeviceScheduleBlockingSync) ? 1 : 0;
}

/**
 * Releases the device buffers and handles and returns every setting to its initial state (mixed
 * precision and the queueing of the energy-weighted density matrix off, no pattern, no factor), so
 * that a solver instance created afterwards starts as in a new process
 */
void dftbp_extlibs_cudense_final(void)
{
  if (asyncRunning) {
    pthread_join(asyncThread, NULL);
    asyncRunning = 0;
  }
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
  memset(&async, 0, sizeof(async));
}
