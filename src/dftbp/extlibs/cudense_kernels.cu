/*------------------------------------------------------------------------------------------------*/
/*  DFTB+: general package for performing fast atomistic simulations                              */
/*  Copyright (C) 2006 - 2026  DFTB+ developers group                                             */
/*                                                                                                */
/*  See the LICENSE file for terms of usage and distribution.                                     */
/*------------------------------------------------------------------------------------------------*/

/**
 * Element-wise device kernels for the mixed-precision eigensolver of cudensec.c (FP32 eigenvectors
 * refined in FP64). All matrices column major; every launcher returns the CUDA error code (0 =
 * success) and runs on the default stream, like the cuBLAS/cuSOLVER calls around it.
 */

#include <cuda_runtime.h>
#include <math.h>
#include <stddef.h>

#define THREADS 256

static unsigned blocks(size_t nn) { return (unsigned)((nn + THREADS - 1) / THREADS); }

static int launched(void) { return (int)cudaGetLastError(); }

__global__ void kD2f(const double *a, float *b, size_t nn)
{
  size_t i = blockIdx.x * (size_t)blockDim.x + threadIdx.x;
  if (i < nn) b[i] = (float)a[i];
}

__global__ void kF2d(const float *a, double *b, size_t nn)
{
  size_t i = blockIdx.x * (size_t)blockDim.x + threadIdx.x;
  if (i < nn) b[i] = (double)a[i];
}

__global__ void kAddF(double *a, const float *b, size_t nn)
{
  size_t i = blockIdx.x * (size_t)blockDim.x + threadIdx.x;
  if (i < nn) a[i] += (double)b[i];
}

/* r(:,j) -= w_j v(:,j), j < k */
__global__ void kResidual(double *r, const double *v, const double *w, size_t n, size_t k)
{
  size_t i = blockIdx.x * (size_t)blockDim.x + threadIdx.x;
  if (i < n * k) r[i] -= w[i / n] * v[i];
}

/* g(j,j) -= 1 */
__global__ void kSubIdentity(double *g, size_t k)
{
  size_t j = blockIdx.x * (size_t)blockDim.x + threadIdx.x;
  if (j < k) g[j * k + j] -= 1.0;
}

/* Rotation coefficients E (n x k) in place over S = V^T (A V_O - V_O w); G = V_O^T V_O - I in the
 * lower triangle (k x k), the residual coupling Delta of the unrotated pairs written to its strict
 * upper triangle. Fully occupied columns 0..wlo-1, Fermi window wlo..k-1, occupations f (all n). */
__global__ void kRotation(double *s, double *g, const double *w, const double *f, size_t n,
    size_t k,
    size_t wlo, double delta, double epsf)
{
  size_t idx = blockIdx.x * (size_t)blockDim.x + threadIdx.x;
  if (idx >= n * k) return;
  size_t i = idx % n, j = idx / n;
  double e, gij = 0.0, gap = w[j] - w[i], dl = 0.0;
  if (i < k && i != j) gij = (i > j) ? g[j * k + i] : g[i * k + j];
  if (i == j) {
    e = -0.5 * g[j * k + j];
  } else if (i >= wlo && i < k && j >= wlo) {
    e = 0.0;
  } else {
    /* symmetric in i, j inside the occupied block */
    double d = (i < k) ? s[idx] + 0.5 * gap * gij : s[idx];
    if (fabs(f[i] - f[j]) > epsf && fabs(gap) > delta && fabs(d) < 1e-3 * fabs(gap)) {
      e = s[idx] / gap;
    } else if (i < k) {
      e = -0.5 * gij;
      dl = d;
    } else {
      e = 0.0;
    }
  }
  if (i < j) g[j * k + i] = dl;
  s[idx] = e;
}

/* Delta: strict upper triangle mirrored to the lower one, zero diagonal */
__global__ void kMirror(double *g, size_t k)
{
  size_t idx = blockIdx.x * (size_t)blockDim.x + threadIdx.x;
  if (idx >= k * k) return;
  size_t i = idx % k, j = idx / k;
  if (i == j) {
    g[idx] = 0.0;
  } else if (i > j) {
    g[idx] = g[i * k + j];
  }
}

/* x(i,l) = +-1, a fixed pseudo-random sign for every element (n x p) */
__global__ void kProbes(double *x, size_t nn)
{
  size_t i = blockIdx.x * (size_t)blockDim.x + threadIdx.x;
  unsigned long long h;
  if (i >= nn) return;
  h = (unsigned long long)(i + 1) * 0x9E3779B97F4A7C15ULL;
  h = (h ^ (h >> 30)) * 0xBF58476D1CE4E5B9ULL;
  h = (h ^ (h >> 27)) * 0x94D049BB133111EBULL;
  x[i] = ((h ^ (h >> 31)) & 1ULL) ? 1.0 : -1.0;
}

/* dst(:,j) = src(:,q_j), j < m (columns of length n) */
__global__ void kGatherColumns(double *dst, const double *src, const int *q, size_t n, size_t m)
{
  size_t idx = blockIdx.x * (size_t)blockDim.x + threadIdx.x;
  if (idx >= n * m) return;
  dst[idx] = src[(size_t)q[idx / n] * n + idx % n];
}

/* d(i,j) = g(q_i,q_j) (g: kOld x kOld) for i, j < kNew, zero where q_i or q_j >= kOld */
__global__ void kPermuteSquare(double *d, const double *g, const int *q, size_t kOld, size_t kNew)
{
  size_t idx = blockIdx.x * (size_t)blockDim.x + threadIdx.x;
  size_t qi, qj;
  if (idx >= kNew * kNew) return;
  qi = (size_t)q[idx % kNew];
  qj = (size_t)q[idx / kNew];
  d[idx] = (qi < kOld && qj < kOld) ? g[qj * kOld + qi] : 0.0;
}

/* d(i,j) *= (f_i + f_j) / 2 for i, j < m (leading dimension ld), rows m..ld-1 set to zero */
__global__ void kMeanFilling(double *d, const double *f, size_t ld, size_t m)
{
  size_t idx = blockIdx.x * (size_t)blockDim.x + threadIdx.x;
  if (idx >= ld * m) return;
  size_t i = idx % ld, j = idx / ld;
  d[idx] = (i < m) ? d[idx] * 0.5 * (f[i] + f[j]) : 0.0;
}

extern "C" {

int dftbp_extlibs_cudense_kernels_d2f(const double *a, float *b, size_t nn)
{
  if (nn == 0) return 0;
  kD2f<<<blocks(nn), THREADS>>>(a, b, nn);
  return launched();
}

int dftbp_extlibs_cudense_kernels_f2d(const float *a, double *b, size_t nn)
{
  if (nn == 0) return 0;
  kF2d<<<blocks(nn), THREADS>>>(a, b, nn);
  return launched();
}

int dftbp_extlibs_cudense_kernels_addf(double *a, const float *b, size_t nn)
{
  if (nn == 0) return 0;
  kAddF<<<blocks(nn), THREADS>>>(a, b, nn);
  return launched();
}

int dftbp_extlibs_cudense_kernels_residual(double *r, const double *v, const double *w, size_t n,
    size_t k)
{
  if (n * k == 0) return 0;
  kResidual<<<blocks(n * k), THREADS>>>(r, v, w, n, k);
  return launched();
}

int dftbp_extlibs_cudense_kernels_sub_identity(double *g, size_t k)
{
  if (k == 0) return 0;
  kSubIdentity<<<blocks(k), THREADS>>>(g, k);
  return launched();
}

int dftbp_extlibs_cudense_kernels_rotation(double *s, double *g, const double *w, const double *f,
    size_t n, size_t k, size_t wlo, double delta, double epsf)
{
  if (n * k == 0) return 0;
  kRotation<<<blocks(n * k), THREADS>>>(s, g, w, f, n, k, wlo, delta, epsf);
  if (launched() != 0) return -1;
  kMirror<<<blocks(k * k), THREADS>>>(g, k);
  return launched();
}

int dftbp_extlibs_cudense_kernels_probes(double *x, size_t nn)
{
  if (nn == 0) return 0;
  kProbes<<<blocks(nn), THREADS>>>(x, nn);
  return launched();
}

int dftbp_extlibs_cudense_kernels_gather_columns(double *dst, const double *src, const int *q,
    size_t n, size_t m)
{
  if (n * m == 0) return 0;
  kGatherColumns<<<blocks(n * m), THREADS>>>(dst, src, q, n, m);
  return launched();
}

int dftbp_extlibs_cudense_kernels_permute_square(double *d, const double *g, const int *q,
    size_t kOld, size_t kNew)
{
  if (kNew == 0) return 0;
  kPermuteSquare<<<blocks(kNew * kNew), THREADS>>>(d, g, q, kOld, kNew);
  return launched();
}

int dftbp_extlibs_cudense_kernels_mean_filling(double *d, const double *f, size_t ld, size_t m)
{
  if (ld * m == 0) return 0;
  kMeanFilling<<<blocks(ld * m), THREADS>>>(d, f, ld, m);
  return launched();
}

}
