/*------------------------------------------------------------------------------------------------*/
/*  DFTB+: general package for performing fast atomistic simulations                              */
/*  Copyright (C) 2006 - 2026  DFTB+ developers group                                             */
/*                                                                                                */
/*  See the LICENSE file for terms of usage and distribution.                                     */
/*------------------------------------------------------------------------------------------------*/

/*
 * DFTB+ instances with the GPU solver created one after the other in one process (C API, one MPI
 * process). The state of the GPU solver is process global, so every instance must start from its
 * defaults, whatever the instance before it used:
 *   A  CuSolver, MixedPrecision = No
 *   B  CuSolver, MixedPrecision = Yes
 *   C  CuSolver, MixedPrecision = No (the input of A)
 * The Mermin energy of C must be bitwise that of A; the one of B must differ from it (otherwise the
 * test could not see a mixed-precision setting left over from B).
 *
 *   test_cudense_instances <directory holding mio-1-1/>
 */

#include <mpi.h>
#include <stdio.h>
#include <stdlib.h>
#include "dftbplus.h"

static int failures = 0;

static void expect(int ok, const char *what)
{
  printf("%s: %s\n", ok ? "pass" : "FAIL", what);
  if (!ok) failures++;
}

/* Two water molecules in a 20 A cell (wider than twice the SK cutoff: GPU-resident path) */
static const char *deckTemplate =
    "InputVersion = 26.1\n"
    "Geometry = GenFormat {\n"
    "6 S\n"
    "O H\n"
    "1 1 5.00 5.00 5.30\n"
    "2 2 5.76 5.10 5.89\n"
    "3 2 4.24 4.90 5.89\n"
    "4 1 2.00 7.00 6.40\n"
    "5 2 2.50 7.60 7.00\n"
    "6 2 1.30 7.30 5.90\n"
    "0.0 0.0 0.0\n"
    "20.0 0.0 0.0\n"
    "0.0 20.0 0.0\n"
    "0.0 0.0 20.0\n"
    "}\n"
    "Hamiltonian = DFTB {\n"
    "  SCC = Yes\n"
    "  SCCTolerance = 1.0E-10\n"
    "  MaxAngularMomentum = { O = \"p\"; H = \"s\" }\n"
    "  SlaterKosterFiles = Type2FileNames {\n"
    "    Prefix = \"%s/mio-1-1/\"\n"
    "    Separator = \"-\"\n"
    "    Suffix = \".skf\"\n"
    "  }\n"
    "  KPointsAndWeights = { 0.0 0.0 0.0 1.0 }\n"
    "  Solver = %s\n"
    "}\n"
    "Parallel { UseOmpThreads = Yes }\n";

/* Mermin energy of the deck with the given solver block, in a new instance that is finalised */
static double energyOf(const char *name, const char *slakos, const char *solver)
{
  char fileName[256];
  FILE *fp;
  DftbPlus calculator;
  DftbPlusInput input;
  double energy;

  snprintf(fileName, sizeof(fileName), "dftb_in_%s.hsd", name);
  fp = fopen(fileName, "w");
  if (fp == NULL) {
    printf("FAIL: cannot write %s\n", fileName);
    exit(1);
  }
  fprintf(fp, deckTemplate, slakos, solver);
  fclose(fp);
  dftbp_init_mpi(&calculator, NULL, MPI_Comm_c2f(MPI_COMM_WORLD));
  dftbp_get_input_from_file(&calculator, fileName, &input);
  dftbp_process_input(&calculator, &input);
  dftbp_input_final(&input);
  dftbp_get_energy(&calculator, &energy);
  dftbp_final(&calculator);
  printf("instance %s (%s): Mermin energy %.17g\n", name, solver, energy);
  return energy;
}

int main(int argc, char **argv)
{
  double eA, eB, eC;

  if (argc != 2) {
    fprintf(stderr, "usage: %s <directory holding mio-1-1/>\n", argv[0]);
    return 2;
  }
  MPI_Init(&argc, &argv);
  eA = energyOf("A", argv[1], "CuSolver { MixedPrecision = No }");
  eB = energyOf("B", argv[1], "CuSolver { MixedPrecision = Yes }");
  eC = energyOf("C", argv[1], "CuSolver { MixedPrecision = No }");
  expect(eB != eA, "mixed precision changes the energy (the test can see it)");
  expect(eC == eA, "an instance after a mixed-precision one solves in double precision");
  MPI_Finalize();
  printf("%d failure(s)\n", failures);
  return failures != 0;
}
