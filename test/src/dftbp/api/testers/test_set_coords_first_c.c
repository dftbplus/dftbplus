/*------------------------------------------------------------------------------------------------*/
/*  DFTB+: general package for performing fast atomistic simulations                              */
/*  Copyright (C) 2006 - 2026  DFTB+ developers group                                             */
/*                                                                                                */
/*  See the LICENSE file for terms of usage and distribution.                                     */
/*------------------------------------------------------------------------------------------------*/

/*
  Periodic polar input (GaAs, charge transfer between the atoms, Ewald summation) whose coordinates
  are set before its first evaluation: setting only the coordinates must give the same energy,
  gradients and gross charges as setting the coordinates together with the (unchanged) lattice
  vectors of the input.
*/

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include "dftbplus.h"
#include "testhelpers.h"

#define NR_OF_ATOMS 2

#define TOLERANCE 1.0e-10


/* Results of one evaluation */
typedef struct {
  double mermin_energy;
  double gradients[3 * NR_OF_ATOMS];
  double gross_charges[NR_OF_ATOMS];
} Results;


/* Evaluates a new instance after setting coords, with the lattice vectors only if
 * latvecs != NULL */
static void evaluate(const double *coords, const double *latvecs, Results *results)
{
  DftbPlus calculator;
  DftbPlusInput input;

  dftbp_init(&calculator, NULL);
  dftbp_get_input_from_file(&calculator, "dftb_in.hsd", &input);
  dftbp_process_input(&calculator, &input);
  dftbp_input_final(&input);

  if (latvecs == NULL) {
    dftbp_set_coords(&calculator, coords);
  } else {
    dftbp_set_coords_and_lattice_vecs(&calculator, coords, latvecs);
  }

  dftbp_get_energy(&calculator, &results->mermin_energy);
  dftbp_get_gradients(&calculator, results->gradients);
  dftbp_get_gross_charges(&calculator, results->gross_charges);

  dftbp_final(&calculator);
}


static void print_results(const char *label, const Results *results)
{
  int ii;

  printf("%s\n  Mermin energy: %20.12f\n  Gradients:", label, results->mermin_energy);
  for (ii = 0; ii < 3 * NR_OF_ATOMS; ++ii) {
    printf(" %16.10f", results->gradients[ii]);
  }
  printf("\n  Gross charges:");
  for (ii = 0; ii < NR_OF_ATOMS; ++ii) {
    printf(" %16.10f", results->gross_charges[ii]);
  }
  printf("\n");
}


/* Whether two results agree within the tolerance (false if any of them is NaN) */
static int agree(const Results *res1, const Results *res2)
{
  int ii;

  if (!(fabs(res1->mermin_energy - res2->mermin_energy) <= TOLERANCE)) {
    return 0;
  }
  for (ii = 0; ii < 3 * NR_OF_ATOMS; ++ii) {
    if (!(fabs(res1->gradients[ii] - res2->gradients[ii]) <= TOLERANCE)) {
      return 0;
    }
  }
  for (ii = 0; ii < NR_OF_ATOMS; ++ii) {
    if (!(fabs(res1->gross_charges[ii] - res2->gross_charges[ii]) <= TOLERANCE)) {
      return 0;
    }
  }
  return 1;
}


int main()
{
  /* Coordinates of the input in row major format, atomic units */
  double coords[3 * NR_OF_ATOMS] = {
    0.0000000000000000, 0.0000000000000000, 0.0000000000000000,
    2.5639291987021915, 2.5639291987021915, 2.5639291987021915
  };

  /* Coordinates with the second atom displaced, atomic units */
  double coords_displaced[3 * NR_OF_ATOMS] = {
    0.0000000000000000, 0.0000000000000000, 0.0000000000000000,
    2.4639291987021915, 2.5639291987021915, 2.6639291987021915
  };

  /* Lattice vectors of the input in row major format, atomic units */
  double latvecs[3 * 3] = {
    5.1278583974043830, 5.1278583974043830, 0.0000000000000000,
    0.0000000000000000, 5.1278583974043830, 5.1278583974043830,
    5.1278583974043830, 0.0000000000000000, 5.1278583974043830
  };

  Results coords_only, with_lattice, displaced_coords_only, displaced_with_lattice;
  int passed;

  /* Reference results first, with the lattice vectors handed over */
  evaluate(coords, latvecs, &with_lattice);
  print_results("Coordinates and lattice vectors:", &with_lattice);
  evaluate(coords_displaced, latvecs, &displaced_with_lattice);
  print_results("Displaced coordinates and lattice vectors:", &displaced_with_lattice);

  evaluate(coords, NULL, &coords_only);
  print_results("Coordinates only:", &coords_only);
  evaluate(coords_displaced, NULL, &displaced_coords_only);
  print_results("Displaced coordinates only:", &displaced_coords_only);

  /* Save some data in autotest.tag for the internal test system */
  dftbp_write_autotest_tag(NR_OF_ATOMS, 0, 0, coords_only.mermin_energy, coords_only.gradients,
                           NULL, coords_only.gross_charges, NULL, NULL, NULL, NULL, NULL);

  passed = agree(&coords_only, &with_lattice)
      && agree(&displaced_coords_only, &displaced_with_lattice);
  if (!passed) {
    fprintf(stderr,
        "Setting only the coordinates before the first evaluation changed the result\n");
    return 1;
  }

  return 0;
}
