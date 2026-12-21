Spin in DFTB+ structures
========================

DFTB+ stores the number of spin degree of freedom in``nSpin``, which
can be 1 (unpolarised), 2 (collinear), or 4 (non-collinear /
spin-orbit). The flag ``t2Component`` marks calculations where the
electronic structure must be treated with two-component spinors —
i.e., non-collinear spin or spin-orbit coupling — and when set,
``nSpin`` becomes 4 while ``nIndepSpin`` (the number of independently
diagonalised spin channels) stays as 1, since the two spin channels
must be solved together. In this representation, the “spin” index of
arrays no longer means up/down channels but the four Pauli components:
charge (identity), and the x, y, z magnetisation components. This is
visible in ``denseMullikenPauli``, which extracts Mulliken populations
from a complex two-component density matrix of size ``2*nOrb`` — the
charge comes from the trace of the diagonal spin blocks, while x/y
come from the real/imaginary parts of the off-diagonal block and z
from the difference of the diagonal blocks. Supporting infrastructure:

- ``TPotentials`` stores internal/external potentials per atom, shell,
  and orbital block with ``nSpin`` components, so for ``nSpin=4`` each
  atom carries charge plus three magnetisation-direction potentials.
- ``spin.F90`` provides ``ud2qm``/``qm2ud`` converters between up/down
  and charge/magnetisation representations; for ``nSpin=4`` they are
  identity operations since the Pauli basis is already charge +
  magnetisation vector.
- ``getSpinShift`` builds shell-resolved spin shifts ``shift_l = Σ_l'
  W_ll' p_l'`` and asserts ``nSpin == 1 .or. nSpin == 3`` for the spin
  part (the 3 magnetisation components in the non-collinear case).
- Hamiltonian shifts are added per Pauli component via
  ``addShift_atom``, which loops over ``nSpin`` and scales the overlap
  by the averaged atomic shift.
- Population scaling distinguishes the cases: factor 1 for
  ``nSpin=1``, 0.5 for ``nSpin=2`` and ``nSpin=4``.

Non-collinear calculations
--------------------------

Non-collinear mode sets ``tSpin = .true.`` and ``t2Component =
.true.``.

Practical consequences in the code:

- Dense matrices become complex ``2*nOrb × 2*nOrb`` spinor matrices
  structured as superblocks over the spinor componenents (spatial
  basis functions being the same for ``1..nOrb`` and
  ``nOrb+1..2*nOrb``; BLACS initialisation is told about the doubled
  problem size via ``t2Component``.
- Only one independent problem is diagonalised (``nIndepSpin = 1``),
  so k-point/spin parallelisation treats it as a single coupled
  channel.
- Hybrid functional calculations with non-collinear spin currently
  require the ``MatrixBased`` screening algorithm.
- ``tSpinSharedEf`` (common Fermi level across spin channels) is only
  valid for collinear spin (``nSpin == 2``).

``iRhoPrim`` is the **imaginary part of the sparse real-space density
matrix**, complementing ``rhoPrim`` which holds the real part. Both
are stored in the same sparse neighbour-list format as the Hamiltonian
and overlap, with the second dimension indexing the spin/Pauli
components (``nSpin``).

- ``iRhoPrim`` is only allocated when ``tImHam`` is true — i.e. when
  the Hamiltonian is complex. That covers non-collinear/spin-orbit
  calculations.
- Like ``rhoPrim``, it is reallocated whenever the sparse pattern
  changes (coordinate/neighbour updates) via
  ``reallocateSparseArrays``.
- It is passed as an optional argument into ``getMullikenPopulation``,
  so Mulliken charges and spin populations can be computed from the
  full complex density matrix — for ``nSpin=4`` this feeds the Pauli
  decomposition in ``denseMullikenPauli`` discussed earlier.

So in the two-component picture: ``rhoPrim(:, iSpin)`` and
``iRhoPrim(:, iSpin)`` together store the complex sparse density
matrix for each of the four Pauli components (charge, x, y, z). The
imaginary part is essential because the σ_y magnetisation component
lives entirely in ``iRhoPrim`` — without it, non-collinear spins
pointing along y (and spin-orbit coupling) could not be represented.

``iHam`` is the **imaginary part of the sparse real-space
Hamiltonian**, the analogue of ``iRhoPrim`` for the density matrix. It
lives in the integral container as ``ints%iHamiltonian``, allocated
alongside ``ints%hamiltonian`` only when ``tImHam`` is true.

When it exists:

- ``tImHam`` is set to ``tDualSpinOrbit .or. (tSpinOrbit
  .and. allocated(dftbU))`` — i.e. it is needed for dual spin-orbit
  coupling, or for spin-orbit combined with DFTB+U (where the +U
  potential itself becomes complex). Note this is a narrower condition
  than ``t2Component``: plain non-collinear spin without spin-orbit
  does **not** allocate ``iHam``, since the real-space Hamiltonian
  stays real there — imaginary structure only appears when unpacking
  to the dense spinor form.
- It is built each SCC iteration by ``getSccHamiltonian``, which
  returns ``ham`` and optionally ``iHam`` in the same sparse
  neighbour-list layout.

Its role in the two-component picture is visible in ``unpackHPauli``,
which builds the dense ``2*nOrb × 2*nOrb`` complex Hamiltonian from
the four Pauli components. Each component ``ham(:, i)`` contributes a
real matrix and, if ``iHam`` is present, ``iHam(:, i)`` contributes an
additional imaginary matrix — e.g. the charge part adds
``0.5*i*iHam(:,1)`` to both diagonal spin blocks, and the z part adds
``±0.5*i*iHam(:,4)``.

So the pattern mirrors the density matrix: ``ham``/``iHam`` are the
real/imaginary sparse Hamiltonian per Pauli component, just as
``rhoPrim``/``iRhoPrim`` are the real/imaginary sparse density matrix
— with ``iHam`` only needed when spin-orbit (or +U with spin-orbit)
makes the real-space Hamiltonian genuinely complex.

Transport calculations
~~~~~~~~~~~~~~~~~~~~~~

The CSR format stores the spinor blocks adjacent to each other in the
matrix (instead of organised in superblocks, as for dense matrices).
