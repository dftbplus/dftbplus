**********
Change Log
**********

Notable project changes since release 1.3.1 (2017-02-22).


Unreleased
==========

Added
-----


Changed
-------

- On-site corrections for Casida TD-DFTB are now controlled independently by an
  ``OnSiteCorrection`` block in ``ExcitedState {Casida {}}``. The corresponding
  block in ``Hamiltonian = DFTB`` now applies only to the ground state, and both
  corrections are disabled by default. Inputs using parser versions before 16
  retain the previous behaviour: a Hamiltonian on-site correction is also
  applied to the Casida response.


Fixed
-----

- DipoleCorrection: For left-handed lattice vectors (negative
  determinant, e.g. a1 and a2 swapped, or the slab normal pointing
  along -z) the correction was applied with the opposite sign. The
  lattice was checked with the components of the third lattice vector
  instead of the z-components of all three, so a cell with an in-plane
  lattice vector having a z-component was accepted (giving a wrong
  correction) and a cell with the slab normal as first or second
  lattice vector was refused. Lattice vectors changed during a run
  (geometry driver, API) are checked the same way.

  The stress tensor also lacked the contribution of the correction,
  whose energy E depends on the cell: +E/V on the diagonal elements in
  the plane of the slab, -E/V on the one along the normal.

- API: setting only the coordinates (``dftbp_set_coords`` /
  ``setGeometry`` without lattice vectors) of a periodic input before
  its first evaluation was discarding the pending lattice set-up, so
  the Ewald summation ran with an unset cell volume (leading to a
  crash or NaN energy unless stopped by assertion in debug builds).

- API: setting only the coordinates (``dftbp_set_coords`` /
  ``setGeometry`` without lattice vectors) of a periodic input, before
  its first evaluation, discarded the pending lattice set-up, so steps
  like Ewald summation could run with an unset cell volume
  (segmentation fault or NaN energy; debug builds stop at the ``volume
  > 0`` assertion of the Ewald set-up).

- Fixed xTB forces and stress when several NonAufbau determinants are
  evaluated at the same geometry.

- Fixed periodic NonAufbau forces without spin purification and the pressure
  and lattice derivatives reported for spin-purified states.

- API setRefCharges with collinear spin: the input charges of the charge
  mixer were set in the charge/magnetisation instead of the up/down
  representation, so the next SCC cycle started inconsistently (more SCC
  iterations, a different result if the iterations are limited).

- The stress tensor of net-charged periodic SCC calculations lacked the
  strain derivative of the neutralising background of the Ewald sum
  (whose energy, -pi Q^2 / (2 V alpha^2), is included): the stress
  depended on the Ewald parameter and its diagonal was off by
  pi Q^2 / (2 V^2 alpha^2). Neutral systems are not affected.

- The gradient of the electrostatic potential of the atomic charges (API
  getElStatPotential with gradients) read past the charge array for
  periodic systems, as the positions passed include the periodic images:
  undefined results, or an abort in builds with bounds checking.

- Fixed orbital angular momentum evaluation for dual spin-orbit coupling

- Fixed sign check for adaptive gradient mixing factor ``alpha`` and
  reset of ``alpha``/``deltaR`` in the DIIS mixer (affecting gDIIS
  geometry optimization)


26.1 (2026-11-20)
=================

Added
-----

- Partial diagonalisation for the ELPA solver via ELSI, calculating
  the occupied states together with an adaptively chosen number of
  empty ones (EmptyStates)

- Option (FromParameters) to automatically set spin-constants for xTB
  models

- VelocityVerlet: new PrintTrajectoryForces option to append fx fy fz to
  OutputPrefix.xyz (units: eV/Angstrom).

- MPI parallelism for real-time propagation

- Evaluate bond currents for time propagation

- Excited state forces for multiple excited states

- Periodic geometry halogen corrections

- DFTB3 model coupled-perturbed atom derivatives

- Coupled-perturbed derivatives with respect to external (MM) charges

- API bindings for coupled-perturbed derivatives

- Pairwise bond populations, bond energies and Mayer bond orders

- Direct integration of ELPA (requires version 2022.05.001 or later)
  with optional MPI redistribution to a lower number of ranks for all
  ELPA calls

- Langevin thermostat added

- Ehrenfest dynamics for hybrid functionals (molecules and gamma-point only)

- Tamm-Dancoff approximation for TD-DFTB


Changed
-------

- **Backward incompatible** changes to xTB calculations due to changes
  in the TBLite library (version 0.8.0), with no fallback to the old
  implementations:

  * Periodic GFN1/GFN2-xTB: Klopman-Ohno electrostatics is evaluated
    with an exact generalized Ewald summation.

  * GFN1-xTB and IPEA1-xTB: the original (xtb 6.2) STO-6G expansion with
    shared s/p exponents is used for 4sp and 5sp shells, slightly
    changing results for systems containing elements of the 4th and 5th
    rows.

  Calculations using the DFTB Hamiltonian remain unaffected.

- Binary X+Y data export from time dependent calculations

- Improve control for single-shot transport calculations in cases
  where charges are read from a file

- Removed mm/ from API path in code, also renaming getDftbPlusApi to
  getDftbPlusApiVersion and dftbp_api to dftbp_api_version for the
  Fortran and C API bindings. The Fortran API module for imports is
  now called dftbp_api. Bumped the API version to 0.6.0 as this
  renaming is a breaking change.

- Better scaling algorithm for k-point inversion folding

- The cmake system replaces the functionality of the get_opt_externals
  script, which has been removed.


Fixed
-----

- Corrected variable order printed out during electronic constraint
  enforcement

- API include file now can also be used for C++ codes

- Removed incorrect scaling factor applied to spin-vectors (only) in
  XYZ files containing both atomic populations and noncolinear spin
  vectors.

- Kick calculations with Ehrenfest ion dynamics for pump-probe simulations
  now work correctly.

- Fix GeometryOptimization for FixAngles, FixLengths and Isotropic
  cases.

- Corrected f_xyz orbital label

- Orbital ordering for d-orbitals in xTB calculations follows now the usual
  (m=-l,...,l) convention (fix in the upstream tblite library).

- Forces from the three-body term of the DFT-D3 dispersion were slightly
  incorrect for periodic systems, as triples involving periodic images of the
  same atom were weighted wrongly (energies and stress were not affected). Fixed
  in the upstream simple-dftd3 library.


25.1 (2025-12-18)
=================

Added
-----

- MPI-parallelization of Waveplot

- Generalization of mixers to also handle complex density matrices

- General range-separated, long-range corrected CAM hybrid functionals for
  ground-state periodic systems (MPI-parallel Fock-type exchange and energy
  gradient construction by neighbour-list and matrix-multiplication based
  algorithms)

- Generalization of non-periodic, ground-state LC-DFTB Hamiltonian to general
  range-separated, long-range corrected CAM hybrid functionals
  (MPI-parallelization of matrix-multiplication based Fock-type exchange
  construction, MPI-parallel matrix-multiplication based energy gradient
  evaluation, restart of matrix-multiplication based hybrid-DFTB calculations)

- Hybrid functionals for (molecular) non-collinear spin groundstate

- Electronic constraints on arbitrary regions, targeting the electronic ground
  state by determining a self-consistent constraint potential (restricted to
  Mulliken populations at the moment)

- Density Matrix construction on GPU using MAGMA-BLAS routines

- More control over output of data and band structures during MD calculations.
  By default, requesting printing of atomic charges, energies or forces in the
  input leads them to also be included in the md.out file.

- Printing of atom-resolved dispersion energies in detailed.out

- MAGMA GPU accelerated solver for the modes code

- Explicit keyword for gaussian electron temperature smearing (MP order 0)

- Linear response derivatives for atom positions (DFTB1/DFTB2 only) for cluster
  boundary conditions in low symmetry (non-degenerate) systems (and currently
  not MPI parallel)

- Addition of developer documentation for code internals in doc/dftb+/code/

- Optional GPU acceleration for the modes code via the MAGMA library and support
  for the divide and conquer and relatively robust LAPACK solvers

- ASI interface for accessing H, S and density matrix


Changed
-------

- Components of xtb energies are now resolved

- Use least squares solution instead of inversion for XLBOMD force corrections

- Raise error if a non-SCC calculation is using hybrid functionals

- Raise a warning if neither the input of parser version is set in the input

- Degeneracy tolerance for perturbation theory switched to absolute tolerance of
  differences between eigenvalues.


Fixed
-----

- Incorrect superposition of atomic densities written by Waveplot

- SK-file parser extra-/spline-tag sequence dependent

- Incorrect excited gradients for spin-polarized long-range corrected
  linear-response TD-DFTB calculations.

- Temporarily remove free energy for Delta-DFTB calculations, as this is not
  formally derived in the general case.

- DeltaDFTB purified forces used correctly.

- COSMO solvent models had a bug leading to the energy showing a dependence on
  the ordering of the atoms in the system.

- The GBSA model had a bug, leading to differences for various GFN models from
  xTB results (also affects DFTB hamiltonians).

- Solvents where RadiiScaling was specified with a unit conversion were scaled
  by the square of the conversion. Affects calculations using constructs of the
  form: Radii = * [AA] = {} where * is Values, vanDerWaalsRadiiBondi
  vanDerWaalsRadiiCosmo or vanDerWaalsRadiiD3

- Corrected the order of Methfessel-Paxton filling. It was producing filling
  that was 1 order lower than the one requested in the input. This is probably
  safe in most applications, the lowest order beyond Gauss smearing (0th order)
  is default for several other codes and already has linear and quadratic
  independence of the free energy wrt temperature. Default for Methfessel-Paxton
  smearing is now set to 1 (matching the results from the old default value).

- Remove duplicate printing of internal energy in results.tag

- Correct testing for incompatible Poisson boundary overrides when only one side
  of the box is marked as periodic

- Geometry error for periodic structures with open boundary contacts

- Enable CI test cases and fix a parser bug

- Fix backward compatibility bug from release 22.2 which led to dftb_pin.hsd
  files containing obsolete keywords


24.1 (2024-02-12)
=================

Added
-----

- CI optimizer to locate conical intersections


Fixed
-----

- Memory leak for MPI enabled code with many geometric steps.

- API call to setExternalCharges was not marking calculation to be re-evaluated.

- Calls to setExternalCharges were failing if number of external charges changes.


23.1 (2023-07-05)
=================

Added
-----

- Non-adiabatic coupling vectors for linear response calculations

- Hellmann-Feynman testing for the xTB hamiltonian dipoles

- Born charges and derivatives can now be calculated for a subset of the desired
  atoms (similar to the Hessian).


Changed
-------

- Binary output is done using stream I/O to enable processing of those files in
  Python or C. The BinaryAccessTypes option can be used to restore the old
  (compiler dependent) sequential I/O.


Fixed
-----

- Tool dp_dos produced obviously incorrect results for Pauli-Hamiltonians (e.g.
  when using spin-orbit coupling). Other Hamiltonians were not affected.


22.2 (2022-12-20)
=================

Added
-----

- Born charges and polarizability derivatives from finite difference
  derivatives.

- Infrared and Raman intensities from the modes code.

- Spin-orbit coupling for xTB

- Dual American and British English spelling for various input keywords


Fixed
-----

- Onsite and +U potentials in real time-propagation, which was broken
  in October 2019 by commit 11abba39b

- Corrected units for electrostatic gate potentials in transport

- Stratmann solver available without ARPACK


22.1 (2022-05-25)
=================

Added
-----

- Real time electronic dynamics for xTB Hamiltonian

- Real time electronic dynamics for range separated DFTB

- Support for MPI-parallel GPU accelerated calculations via ELPA/ELSI library

- (Optionally) rescale externally applied fields and dipole moments
  when implicit solvents are used

- Enable lattice constraints in new geometry optimization driver

- Dynamic polarizability and response kernel at finite frequencies

- API call for CM5 charges

- Numerical Hessian calculation can be split over multiple runs


Changed
-------

- PLUMED simulations may deliver due to an incompatible change in version 2.8.0
  of the external PLUMED library slightly different results as before. See also
  the `change log of PLUMED 2.8
  <https://www.plumed.org/doc-v2.8/user-doc/html/_c_h_a_n_g_e_s-2-8.html>`_.

- Allow electric fields in periodic systems even when interactions
  cross the sawtooth in the field

- Allow printing of dipole moments, even in cases where the absolute
  value is ill-defined (charged systems or periodic cases), but its
  derivative may be meaningful.

- Use the DFTB+ xyz writer for the modes program, removing the
  XMakemol output option.

- Re-enable q=0 (sawtooth) electric fields for periodic/helical structures


Fixed
-----

- incorrect atomic mass unit for xTB calculations

- electronic temperature read for Green's function solver

- MPI code for spin polarised metallic perturbation at q=0 for spin
  polarized molecules with processor groups


21.2 (2021-12-13)
=================

Added
-----

- On-site potentials added

- Support for extended tight binding (xTB) Hamiltonian via tblite library

- DFTBPLUS_PARAM_DIR for searching Slater-Koster parameter files, solvation
  parameter files, and xTB parameter files

- Atomic potential responses (enables atom resolved response kernel evaluation
  and condensed Fukui functions)

- Internal changes for response evaluation for DFTB ground state hamiltonians
  (except self-consistent dispersion) with molecular, periodic and helical
  boundary conditions.

- Stratmann solver for excited state, including range separated calculations

- Rational function geometry optimization driver

- ChIMES force field corrections of the repulsive potentials implemented

- New geometry optimization drivers with coupled cartesian and lattice parameter
  optimization


Changed
-------

- Source tree reorganised to match the `Fortran package manager
  <https://fpm.fortran-lang.org/>`_ preferred structure.

- Updated parser version to 10.

- Replace backend to implement DFT-D3 dispersion correction.
  Use `s-dftd3 <https://github.com/awvwgk/simple-dftd3>`_ instead of
  `dftd3-lib <https://github.com/dftbplus/dftd3-lib>`_.
  Option ``WITH_DFTD3`` is removed and replaced with ``WITH_SDFTD3``.


Fixed
-----

- CM5 correction added with incorrect sign to charge populations

- External fields disabled for XLBOMD

- self-consistent DFT-D4 uses populations instead of partial charges
  in potential shift, energy expression and derivatives

- Number of electrons for Fixed / spin-common Fermi energies and transport in
  results.tag

- D3(BJ)-ATM calculator was not being passed the exponent for ATM zero damping
  calculations

- LBFGS implementation fixed in new geometry optimization driver


21.1 (2021-05-12)
=================

Added
-----

- Conductor like screening model (COSMO) implicit solvation model for SCC
  calculations

- Printout of cavity information as a cosmo file

- Extended syntax for selecting atoms in HSD input

- Static coupled perturbed response for homogeneous electric fields (evaluating
  molecular electric polarisability)


Changed
-------

- DFT-D4 can now be evaluated self-consistently within the SCC procedure

- Self-consistent DFT-D4 with REKS

- Upgraded to libMBD 0.12.1 (TS-forces are calculated analytically)


Fixed
-----

- Fix bug in binary eigenvector output in non-MPI builds (only eigenvectors
  belonging to the first k-point and spin channel were stored)

- Fix transpose of lattice vectors on return from iPI (thanks to Bingqing Cheng
  and Edgar Engel)


20.2.1 (2020-12-07)
===================

Fixed
-----

- Lattice derivatives are now correctly written into detailed.out

- Upgraded to libNEGF version 1.0.1 fixing usage of uninitialized variables

- Removed '-heap-arrays' option from ifort compiler options to work around Intel
  compiler bug causing steadily increasing memory consumption during long runs


20.2 (2020-11-17)
=================

Added
-----

- Many body and Tkatchenko-Scheffler dispersion

- Delta DFTB for lowest singlet excitated state

- Electron transport for system with colinear spin polarisation

- Phonon transport calculations with new code

- Linear response gradients for spin polarisation

- FIRE geometry optimizer

- Simple D3-dispersion implementation (can be used without needing the external
  D3-library)


Changed
-------

- MPI parallelisation for UFF, Slater-Kirkwood and DFT-D4 dispersion

- OMP parallelisation for UFF and Slater-Kirkwood dispersion

- Option to take quasi-Newton steps in lBFGS (set as default)

- CMake cache variable names in accordance with CMake devel documentation


Fixed
-----

- Stress tensor is now calculated with Slater-Kirkwood dispersion

- Cube format closer to the files expected by several external tools


20.1 (2020-07-22)
=================

Added
-----

- REKS (spin-Restricted Ensemble Kohn-Sham) calculations for ground and
  low-lying exited states

- Support for meta-dynamics in MD via the Plumed library

- Option to set mass of atoms in the modes code input file (syntax matches
  existing DFTB+ feature)

- Use of processor groups with transport calculations, enabling better
  parallelism for systems that need k-points

- Reading of input coordinates in XYZ format

- Reading of input coordinates in the VASP POSCAR format

- The DFT-D4 dispersion model

- Helical geometries supported for non-SCC calculations

- Generalised Born (GB) and Analytical Linearised Poisson-Boltzmann (ALPB)
  implicit solvation models for SCC calculations

- Non-polar solvent accessible surface area solvation model

- Particle-particle random-phase approximation available for suitable excitation
  calculations

- Range separated excited state calculations for spin free singlet systems

- New algorithm for the ground state range-separated hamiltonian

- Real time electronic and coupled electron-ion Ehrenfest dynamics


Changed
-------

- New build system using CMake (the old makefile system has been retired)

- Input in GEN format now strictly follows the description in the manual

- Versioned format for transport contact shift files (backward compatible), also
  enables the Fermi energy to be read directly from the contact file.

- Removed residual XML input (leaving detailed.xml export, depreciating the
  undocumented <<! tag in HSD)

- Output of energies clarified (total energy when electron entropy is not
  available, Mermin free energy when it is and force related energy when the
  energy associated with Helmann-Feynman forces is available)

- API extended for MPI parallel calculations and interfaces added to obtain API
  version and DFTB+ release.

- Poisson solver available without libNEGF enabled compilation

- Parser input can now be set according to the code release version (20.1)


Fixed
-----

- Correct update of block Mulliken population for onsite correction with
  range-separation hybrid DFTB.

- MD temperature profiles that do not start with an initial constant temperature

- Free energy for PEXSI calculations

- ELSI calculations for spin-orbit and onsite corrected corrections


19.1 (2019-07-01)
=================

Added
-----

- Non-equilibrium Green's function transport.

- Use of the ELSI library.

- Ability to perform ground state MD with excitation energies.

- Caching for transition charges in excited state.

- DFTB+ can be compiled as a library and accessed via high level API (version
  number is in the file api/API_VERSION below the main directory).

- Onsite corrected hamiltonian for ground state energies.

- Range-separated hybrid DFTB.

- GPU acceleration using the MAGMA library for eigensolution. WARNING: this is
  currently an experimental feature, so should be used with care.

- Labelling of atomic orbital choices in output.

- Halogen X correction.


Changed
-------

- Updated parser version to 7.


Fixed
-----

- Orbital-resolved projected eigenstates (shell-resolved were correct)

- Corrected Orbital to Shell naming conventions


18.2 (2018-08-19)
=================

Added
-----

- Option for removing translational and rotational degrees of freedom in modes.

- H5 correction for hydrogen bonds.


Changed
-------

- Updated parser version to 6.

- Syntax for H5 and DampedHX corrections for hydrogen bonds unified.


Fixed
-----

- Compilation when socket interface disabled.

- Stress tensor evaluation for 3rd order DFTB.

- Tollerance keyword typo.

- Corrected erroneous Lennard-Jones-dispersion for periodic cases (broken since
  release 1.3)

- Forces/stresses for dual spin orbit.


18.1 (2018-03-02)
=================

Added
-----

- MPI-parallelism.

- Various user settings for MPI-parallelism.

- Improved thread-parallelism.

- LBGFS geometry driver.

- Evaluation of electrostatic potentials at specified points in space.

- Blurred external charges for periodic systems.

- Option to read/write restart charges as ASCII text.

- Timer for collecting timings and printing them at program end.

- Tolerance of Ewald summation can be set in user input.

- Shutdown possibility when using socket driver.

- Header for code prints release / git commit version information.

- Warning when downloading license incompatible external components.

- Tool straingen for distorting gen-files.


Changed
-------

- Using allocatables instead of pointers where possible.

- Change to use the Fypp-preprocessor.

- Excited state (non-force) properties for multiple excitations.

- Broyden-mixer does not use file I/O.

- Source code documentation is Ford-compatible.

- Various refactorings to improve on modularity and code clarity.


Fixed
-----

- Keyword Atoms in modes_in.hsd consider only the first specified entry.

- Excited window selection in Cassida time-dependent calculation.

- Formatting of eigenvalues and fillings in detailed.out and band.out

- iPI socket interface with cluster geometries fixed (protocol contains
  redundant lattice information in these cases).


17.1 (2017-06-16)
=================

Added
-----

- Add dptools toolkit.


Changed
-------

- Convert to LGPL 3 license.

- Restructure source tree.

- Streamline autotest suite and build system.


Fixed
-----

- Skip irrelevant tests that give false positives for particular compilation
  modes.

- Make geometry writing in gen and xyz files consistent.
