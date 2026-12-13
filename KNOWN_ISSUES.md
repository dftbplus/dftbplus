# Known Issues

This file tracks open issues in DFTB+ and its external dependencies that are not
yet resolved. Entries should be removed once the underlying issue is fixed.

## Periodic xTB (`tblite`) energy discontinuity at cell boundaries

- **Affected:** Periodic `Hamiltonian = xTB` calculations. Confirmed with `tblite`
  v0.8.0 (commit `e14351bf`, pinned by DFTB+) and `tblite` `main` at `313e6f5`.
- **Upstream issue:** [tblite/tblite#452](https://github.com/tblite/tblite/issues/452)
- **Description:** The total energy changes by a small step when an atom is
  wrapped across a unit-cell boundary: 3.6e-8 Ha for CH2NH (6.23 Angstrom cell)
  and 7.0e-7 Ha for KCl (11 Angstrom cell). The periodic short-range
  Klopman-Ohno sum in `tblite` (`src/tblite/coulomb/charge/effective.f90`) uses
  interatomic vectors without minimum-image reduction, so wrapping an atom
  changes which lattice images the truncated sum includes. Analytic forces are
  only weakly affected (about 1e-8 Ha/bohr for CH2NH), but finite-difference
  forces and lattice derivatives are unreliable if a displacement moves an atom
  across a boundary (errors of 7e-5 to 8e-5 Ha/bohr for CH2NH with a
  1e-4 Angstrom displacement).
- **Workaround:** Keep atoms away from unit-cell boundaries during
  finite-difference force or stress checks (as done in
  `test/app/dftb+/xtb/gfn2_nonaufbau_pbc/dftb_in.hsd`).
- **Status:** Open upstream. Remove this entry and the test workaround once
  `tblite` fixes the issue and DFTB+ updates its `tblite` version.
