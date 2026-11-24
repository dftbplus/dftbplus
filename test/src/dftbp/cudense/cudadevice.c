/*------------------------------------------------------------------------------------------------*/
/*  DFTB+: general package for performing fast atomistic simulations                              */
/*  Copyright (C) 2006 - 2026  DFTB+ developers group                                             */
/*                                                                                                */
/*  See the LICENSE file for terms of usage and distribution.                                     */
/*------------------------------------------------------------------------------------------------*/

/*
 * Runs a test command if a CUDA device is visible. Otherwise the test is reported as skipped: a
 * message and exit code 77, the SKIP_RETURN_CODE of the tests started through this program, so
 * that a build with the GPU solver runs its test suite on a machine without GPU.
 *   test_cudense_device <command> [argument ...]
 */

#include <stdio.h>
#include <unistd.h>
#include <cuda_runtime.h>

#define SKIPPED 77

int main(int argc, char **argv)
{
  int count = 0;
  cudaError_t status;

  if (argc < 2) {
    fprintf(stderr, "usage: %s <command> [argument ...]\n", argv[0]);
    return 2;
  }
  status = cudaGetDeviceCount(&count);
  if (status != cudaSuccess || count < 1) {
    printf("No CUDA device (%s): test skipped\n",
        (status != cudaSuccess) ? cudaGetErrorString(status) : "none found");
    return SKIPPED;
  }
  execvp(argv[1], argv + 1);
  perror(argv[1]);
  return 1;
}
