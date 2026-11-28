/*------------------------------------------------------------------------------------------------*/
/*  DFTB+: general package for performing fast atomistic simulations                              */
/*  Copyright (C) 2006 - 2026  DFTB+ developers group                                             */
/*                                                                                                */
/*  See the LICENSE file for terms of usage and distribution.                                     */
/*------------------------------------------------------------------------------------------------*/

/*
 * Library for LD_PRELOAD: counts the calls of a process to the Cholesky factorisation
 * (cusolverDnXpotrf) and the dense eigensolver (cusolverDnXsyevd) of cuSOLVER, to the scatter of
 * cuSPARSE (cusparseScatter, which assembles the dense matrices of the GPU-resident path) and to
 * cudaSetDevice of the CUDA runtime (called by the solver only on the helper thread of a solve
 * overlapped with host work, once per such solve), and prints the number of every function called
 * at least once when the process exits:
 *   calls of <function>: <count>
 * The calls themselves go on to the CUDA libraries.
 */

#define _GNU_SOURCE
#include <dlfcn.h>
#include <stddef.h>
#include <stdint.h>
#include <stdio.h>

/* the functions counted, with their enumeration arguments as int */
typedef int (*TXpotrf)(void *handle, void *params, int uplo, int64_t n, int dataTypeA, void *a,
    int64_t lda, int computeType, void *bufferOnDevice, size_t workspaceInBytesOnDevice,
    void *bufferOnHost, size_t workspaceInBytesOnHost, int *info);
typedef int (*TXsyevd)(void *handle, void *params, int jobz, int uplo, int64_t n, int dataTypeA,
    void *a, int64_t lda, int dataTypeW, void *w, int computeType, void *bufferOnDevice,
    size_t workspaceInBytesOnDevice, void *bufferOnHost, size_t workspaceInBytesOnHost, int *info);
typedef int (*TScatter)(void *handle, const void *vecX, void *vecY);
typedef int (*TSetDevice)(int device);

enum { POTRF, SYEVD, SCATTER, SETDEVICE, NFUNC };

static const char *names[NFUNC] = {"cusolverDnXpotrf", "cusolverDnXsyevd", "cusparseScatter",
    "cudaSetDevice"};

static int counts[NFUNC] = {0};

/* the library function behind the wrapper, NULL (with a message) if it cannot be found */
static void *next(int func)
{
  void *ptr = dlsym(RTLD_NEXT, names[func]);
  if (ptr == NULL) fprintf(stderr, "callcount: %s not found\n", names[func]);
  return ptr;
}

int cusolverDnXpotrf(void *handle, void *params, int uplo, int64_t n, int dataTypeA, void *a,
    int64_t lda, int computeType, void *bufferOnDevice, size_t workspaceInBytesOnDevice,
    void *bufferOnHost, size_t workspaceInBytesOnHost, int *info)
{
  static TXpotrf call = NULL;

  if (call == NULL && (call = (TXpotrf)next(POTRF)) == NULL) return 1;
  counts[POTRF]++;
  return call(handle, params, uplo, n, dataTypeA, a, lda, computeType, bufferOnDevice,
      workspaceInBytesOnDevice, bufferOnHost, workspaceInBytesOnHost, info);
}

int cusolverDnXsyevd(void *handle, void *params, int jobz, int uplo, int64_t n, int dataTypeA,
    void *a, int64_t lda, int dataTypeW, void *w, int computeType, void *bufferOnDevice,
    size_t workspaceInBytesOnDevice, void *bufferOnHost, size_t workspaceInBytesOnHost, int *info)
{
  static TXsyevd call = NULL;

  if (call == NULL && (call = (TXsyevd)next(SYEVD)) == NULL) return 1;
  counts[SYEVD]++;
  return call(handle, params, jobz, uplo, n, dataTypeA, a, lda, dataTypeW, w, computeType,
      bufferOnDevice, workspaceInBytesOnDevice, bufferOnHost, workspaceInBytesOnHost, info);
}

int cusparseScatter(void *handle, const void *vecX, void *vecY)
{
  static TScatter call = NULL;

  if (call == NULL && (call = (TScatter)next(SCATTER)) == NULL) return 1;
  counts[SCATTER]++;
  return call(handle, vecX, vecY);
}

int cudaSetDevice(int device)
{
  static TSetDevice call = NULL;

  if (call == NULL && (call = (TSetDevice)next(SETDEVICE)) == NULL) return 1;
  counts[SETDEVICE]++;
  return call(device);
}

__attribute__((destructor)) static void reportCounts(void)
{
  int ii;

  for (ii = 0; ii < NFUNC; ii++) {
    if (counts[ii] > 0) fprintf(stderr, "calls of %s: %d\n", names[ii], counts[ii]);
  }
}
