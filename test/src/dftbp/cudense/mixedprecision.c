/*------------------------------------------------------------------------------------------------*/
/*  DFTB+: general package for performing fast atomistic simulations                              */
/*  Copyright (C) 2006 - 2026  DFTB+ developers group                                             */
/*                                                                                                */
/*  See the LICENSE file for terms of usage and distribution.                                     */
/*------------------------------------------------------------------------------------------------*/

/*
 * Mixed-precision eigensolver of the GPU-resident path (cudensec.c), through its C functions, on
 * one GPU. The sparse storage is the dense matrix itself (entry k at dense position k). The
 * generalised problems H C = S C diag(e) are built from a chosen spectrum: A = Q diag(e) Q^T with a
 * random orthogonal Q, S = L L^T, H = L A L^T. Checked against the FP64 solve of the same problem:
 * - a well-conditioned insulator with close pairs of occupied levels (the refinement reorders
 *   them) and the same system with the Fermi level inside the occupied band: the check passes, the
 *   eigenvalues are ascending, density matrix and energy-weighted density matrix agree;
 * - the residual limit 0 (forced failure): the solve is redone in FP64 and every result is
 *   bitwise that of the FP64 solver;
 * - occupations that are not numbers (electronic temperature NaN): the residual of the commutator
 *   is not a number while the eigenvectors stay orthonormal; the check fails and the results are
 *   those of the FP64 solver;
 * - a spectrum with one huge level (near linearly dependent basis), where single precision cannot
 *   resolve the occupied states: the check fails at the production limit and the results are
 *   those of the FP64 solver.
 */

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

int dftbp_extlibs_cudense_set_pattern(int n, long long nnz, const long long *pos, long long nMirror,
    const long long *kMirror, const long long *posMirror, int check);
int dftbp_extlibs_cudense_solve_sparse(int n, const double *ham, const double *over,
    int reuseFactor, double *eigval);
int dftbp_extlibs_cudense_dm_sparse(int n, const double *weights, double *prim,
    int energyWeighted);
void dftbp_extlibs_cudense_set_mixed(int on, double nel, double kT, double spinDeg,
    double maxResidual);
int dftbp_extlibs_cudense_mixed_status(double *residual);
void dftbp_extlibs_cudense_final(void);

/* the limit DFTB+ passes (cudenseMixedMaxResidual in cudense.F90) */
#define MAX_RESIDUAL 1e-7

#define NN 800
#define KT 1e-3

typedef struct {
  double eig[NN], dm[NN * NN], edm[NN * NN];
  int status;
  double residual;
} TResult;

static int failures = 0;

static void expect(int ok, const char *what)
{
  printf("%s: %s\n", ok ? "pass" : "FAIL", what);
  if (!ok) failures++;
}

static unsigned long long seed = 12345;

static double uniform(void)
{
  seed = seed * 6364136223846793005ULL + 1442695040888963407ULL;
  return (double)(seed >> 11) / 9007199254740992.0;
}

/* a = q diag(e) q^T, q = product of 24 random Householder reflectors */
static void spectralMatrix(const double *e, double *a)
{
  double v[NN], w[NN], norm, dot;
  int ii, jj, kk;

  memset(a, 0, sizeof(double) * NN * NN);
  for (ii = 0; ii < NN; ii++) a[ii * NN + ii] = e[ii];
  for (kk = 0; kk < 24; kk++) {
    for (ii = 0, norm = 0.0; ii < NN; ii++) {
      v[ii] = uniform() - 0.5;
      norm += v[ii] * v[ii];
    }
    norm = 1.0 / sqrt(norm);
    for (ii = 0; ii < NN; ii++) v[ii] *= norm;
    /* a = P a P, P = I - 2 v v^T: w = a v, a -= 2 v w^T + 2 w v^T - 4 (v.w) v v^T */
    for (ii = 0; ii < NN; ii++) {
      for (jj = 0, w[ii] = 0.0; jj < NN; jj++) w[ii] += a[jj * NN + ii] * v[jj];
    }
    for (ii = 0, dot = 0.0; ii < NN; ii++) dot += v[ii] * w[ii];
    for (jj = 0; jj < NN; jj++) {
      for (ii = 0; ii < NN; ii++) {
        a[jj * NN + ii] += -2.0 * v[ii] * w[jj] - 2.0 * w[ii] * v[jj] + 4.0 * dot * v[ii] * v[jj];
      }
    }
  }
}

/* s = L L^T and h = L a L^T for a lower triangular L with unit-sized diagonal */
static void generalised(const double *a, double *h, double *s)
{
  static double ll[NN * NN], tt[NN * NN];
  int ii, jj, kk;

  memset(ll, 0, sizeof(ll));
  for (jj = 0; jj < NN; jj++) {
    ll[jj * NN + jj] = 1.0 + 0.2 * uniform();
    for (ii = jj + 1; ii < NN && ii < jj + 12; ii++) ll[jj * NN + ii] = 0.1 * (uniform() - 0.5);
  }
  for (jj = 0; jj < NN; jj++) {
    for (ii = 0; ii < NN; ii++) {
      double sum = 0.0;
      for (kk = 0; kk <= ii && kk <= jj; kk++) sum += ll[kk * NN + ii] * ll[kk * NN + jj];
      s[jj * NN + ii] = sum;
    }
  }
  /* tt = L a, h = tt L^T */
  for (jj = 0; jj < NN; jj++) {
    for (ii = 0; ii < NN; ii++) {
      double sum = 0.0;
      for (kk = 0; kk <= ii; kk++) sum += ll[kk * NN + ii] * a[jj * NN + kk];
      tt[jj * NN + ii] = sum;
    }
  }
  for (jj = 0; jj < NN; jj++) {
    for (ii = 0; ii < NN; ii++) {
      double sum = 0.0;
      for (kk = 0; kk <= jj; kk++) sum += tt[kk * NN + ii] * ll[kk * NN + jj];
      h[jj * NN + ii] = sum;
    }
  }
}

/* fillings (0..2) of the eigenvalues at kT for nel electrons */
static void fillings(const double *e, double nel, double *f)
{
  double lo = e[0] - 1.0, hi = e[NN - 1] + 1.0, mu = 0.0, sum, x;
  int it, ii;

  for (it = 0; it < 200; it++) {
    mu = 0.5 * (lo + hi);
    for (ii = 0, sum = 0.0; ii < NN; ii++) {
      x = (e[ii] - mu) / KT;
      sum += (x > 700.0) ? 0.0 : 2.0 / (1.0 + exp(x));
    }
    if (sum > nel) hi = mu; else lo = mu;
  }
  for (ii = 0; ii < NN; ii++) {
    x = (e[ii] - mu) / KT;
    f[ii] = (x > 700.0) ? 0.0 : 2.0 / (1.0 + exp(x));
  }
}

/* one solve with the given mixed-precision setting (electronic temperature kT of the solver), then
 * the (energy weighted) density matrix of the fillings at KT */
static int solveAt(const double *h, const double *s, double nel, int mixed, double kT,
    double maxResidual, TResult *res)
{
  double f[NN], w[NN];
  int ii;

  dftbp_extlibs_cudense_set_mixed(mixed, nel, kT, 2.0, maxResidual);
  if (dftbp_extlibs_cudense_solve_sparse(NN, h, s, 0, res->eig) != 0) return 1;
  res->status = dftbp_extlibs_cudense_mixed_status(&res->residual);
  fillings(res->eig, nel, f);
  for (ii = 0; ii < NN; ii++) w[ii] = f[ii] * res->eig[ii];
  memset(res->dm, 0, sizeof(res->dm));
  memset(res->edm, 0, sizeof(res->edm));
  if (dftbp_extlibs_cudense_dm_sparse(NN, f, res->dm, 0) != 0) return 1;
  if (dftbp_extlibs_cudense_dm_sparse(NN, w, res->edm, 1) != 0) return 1;
  return 0;
}

static int solve(const double *h, const double *s, double nel, int mixed, double maxResidual,
    TResult *res)
{
  return solveAt(h, s, nel, mixed, KT, maxResidual, res);
}

static double maxDiff(const double *a, const double *b, int len)
{
  double diff = 0.0;
  int ii;

  for (ii = 0; ii < len; ii++) {
    if (fabs(a[ii] - b[ii]) > diff) diff = fabs(a[ii] - b[ii]);
  }
  return diff;
}

static int ascending(const double *e)
{
  int ii;

  for (ii = 1; ii < NN; ii++) {
    if (e[ii] < e[ii - 1]) return 0;
  }
  return 1;
}

static int sameBits(const TResult *a, const TResult *b)
{
  return memcmp(a->eig, b->eig, sizeof(a->eig)) == 0 && memcmp(a->dm, b->dm, sizeof(a->dm)) == 0
      && memcmp(a->edm, b->edm, sizeof(a->edm)) == 0;
}

int main(void)
{
  static double e[NN], a[NN * NN], h[NN * NN], s[NN * NN];
  static long long pos[NN * NN];
  static TResult ref, mix;
  double nel;
  char what[200];
  int ii, ic;

  for (ii = 0; ii < NN * NN; ii++) pos[ii] = ii;
  if (dftbp_extlibs_cudense_set_pattern(NN, (long long)NN * NN, pos, 0, NULL, NULL, 1) != 0) {
    printf("FAIL: pattern not accepted\n");
    return 1;
  }

  /* insulator: 400 occupied levels in [-1, -0.3] with 60 pairs 1e-9 Ha apart, 400 empty ones in
   * [0.1, 0.8] */
  for (ii = 0; ii < NN / 2; ii++) e[ii] = -1.0 + 0.7 * ii / (NN / 2.0);
  for (ii = 0; ii < 60; ii++) e[2 * ii + 41] = e[2 * ii + 40] + 1e-9;
  for (ii = NN / 2; ii < NN; ii++) e[ii] = 0.1 + 0.7 * (ii - NN / 2) / (NN / 2.0);
  spectralMatrix(e, a);
  generalised(a, h, s);
  for (ic = 0; ic < 2; ic++) {
    /* electrons: insulating, then the Fermi level 20 levels into the occupied band */
    nel = (ic == 0) ? NN : NN - 40;
    if (solve(h, s, nel, 0, MAX_RESIDUAL, &ref) != 0 || solve(h, s, nel, 1, MAX_RESIDUAL, &mix)
        != 0) {
      printf("FAIL: GPU solve\n");
      return 1;
    }
    printf("nel %g: residual %.3e, max |dDM| %.3e, max |dEDM| %.3e, max |de| (band) %.3e\n", nel,
        mix.residual, maxDiff(mix.dm, ref.dm, NN * NN), maxDiff(mix.edm, ref.edm, NN * NN),
        maxDiff(mix.eig, ref.eig, NN / 2));
    snprintf(what, sizeof(what), "nel %g: FP64 solve reports no mixed precision", nel);
    expect(ref.status == 0, what);
    snprintf(what, sizeof(what), "nel %g: mixed solve passes the check", nel);
    expect(mix.status == 1 && mix.residual > 0.0 && mix.residual <= MAX_RESIDUAL, what);
    snprintf(what, sizeof(what), "nel %g: eigenvalues ascending", nel);
    expect(ascending(mix.eig), what);
    /* the levels above the occupied band are not refined (FP32 eigenvalues) */
    snprintf(what, sizeof(what), "nel %g: occupied band, DM and EDM within 1e-7 of FP64", nel);
    expect(maxDiff(mix.eig, ref.eig, NN / 2) < 1e-7 && maxDiff(mix.dm, ref.dm, NN * NN) < 1e-7
        && maxDiff(mix.edm, ref.edm, NN * NN) < 1e-7, what);
    /* forced failure */
    if (solve(h, s, nel, 1, 0.0, &mix) != 0) {
      printf("FAIL: GPU solve\n");
      return 1;
    }
    snprintf(what, sizeof(what), "nel %g: limit 0 redoes the solve in FP64", nel);
    expect(mix.status == 2, what);
    snprintf(what, sizeof(what), "nel %g: redone solve bitwise equal to FP64", nel);
    expect(sameBits(&mix, &ref), what);
  }

  /* electronic temperature NaN: all occupations are NaN, every column is refined in the Fermi
   * window (orthonormal FP64 Rayleigh-Ritz vectors), the commutator residual is NaN */
  nel = NN;
  if (solve(h, s, nel, 0, MAX_RESIDUAL, &ref) != 0
      || solveAt(h, s, nel, 1, NAN, MAX_RESIDUAL, &mix) != 0) {
    printf("FAIL: GPU solve\n");
    return 1;
  }
  printf("kT NaN: status %d, residual %.3e\n", mix.status, mix.residual);
  expect(mix.status == 2 && isnan(mix.residual),
      "occupations not a number: check fails, solve redone in FP64");
  expect(sameBits(&mix, &ref), "occupations not a number: results bitwise equal to FP64");

  /* one level at 1e7 Ha: the FP32 eigensolver cannot resolve the occupied states */
  e[NN - 1] = 1e7;
  spectralMatrix(e, a);
  generalised(a, h, s);
  nel = NN;
  if (solve(h, s, nel, 0, MAX_RESIDUAL, &ref) != 0 || solve(h, s, nel, 1, MAX_RESIDUAL, &mix)
      != 0) {
    printf("FAIL: GPU solve\n");
    return 1;
  }
  printf("level at 1e7 Ha: residual %.3e, max |dDM| %.3e, max |dEDM| %.3e\n", mix.residual,
      maxDiff(mix.dm, ref.dm, NN * NN), maxDiff(mix.edm, ref.edm, NN * NN));
  expect(mix.status == 2 && mix.residual > MAX_RESIDUAL,
      "level at 1e7 Ha: check fails, solve redone in FP64");
  expect(sameBits(&mix, &ref), "level at 1e7 Ha: results bitwise equal to FP64");

  dftbp_extlibs_cudense_final();
  printf("%d failure(s)\n", failures);
  return failures != 0;
}
