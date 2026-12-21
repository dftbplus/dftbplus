Sparse data structures
======================

Internal sparse Hamiltonian format
----------------------------------

DFTB+ does not store H and S as dense matrices internally, only
converting to dense matrices for some of its solvers. Instead it uses
a **flat 1-D array of contiguous atomic blocks**, indexed by the
neighbour list:

- ``h0``, ``overlap``, ``ham``, ``rhoPrim`` and ``eRhoRim`` are 1-D
  real arrays (with a second index for spin channels in ``ham(:,:)``
  and ``rhoPrim(:,:)``), holding a set of ``nOrb2 × nOrb1`` block per
  atom–neighbour pair, stored column-major via ``reshape(..., [nOrb2,
  nOrb1])``.
- ``iSparseStart(0:, :)`` is the indexing array:
  ``iSparseStart(iNeigh, iAtom1) + 1`` gives the offset in the flat
  array where the block for neighbour ``iNeigh`` of atom ``iAtom1``
  begins. Neighbour index 0 is the atom itself (on-site block).
- Supporting arrays: ``iNeighbour(0:, :)`` (neighbour list, first
  index from 0), ``nNeighbourSK(:)`` (number of neighbours
  incl. itself), ``iAtomStart(:)`` (orbital offset of each atom in the
  dense matrix), and ``img2CentCell(:)`` (maps periodic image atoms
  back to central-cell atoms, so only one triangle of the folded
  matrix is stored).
- ``sparse2dense.F90`` contains the converters:
  ``unpackHS``/``packHS`` (real and k-point complex versions), plus
  Pauli (two-component spin) and helical variants. Only the lower
  triangle of non-on-site blocks is filled on unpacking.

Symmetric neighbour maps and hybrid functionals
-----------------------------------------------

The standard DFTB+ neighbour list is **asymmetric**: in
``updateNeighbourList``, the inner loop over central-cell atoms runs
only up to ``iAtom2End = iAtom1``, so only pairs where the neighbour
maps to an atom with index ≤ the central atom are stored — i.e., only
one triangle of the pair matrix.

For hybrid (CAM/range-separated) functionals, the Fock-like exchange
term needs **both directions** of every atom pair (e.g., ``S_{μα}``
and ``S_{αν}`` blocks independently), so a second, **symmetric**
neighbour list is built by passing ``symmetric=.true.``, which sets
``iAtom2End = nAtom`` and records all pairs regardless of ordering.

``TAuxNeighbourList``
~~~~~~~~~~~~~~~~~~~~~

The symmetric map is stored in ``TAuxNeighbourList``
(``src/dftbp/dftb/periodic.F90``), which wraps a regular
``TNeighbourList`` plus its own copies of the extended-system data:

- ``neighbourList`` — the symmetric
  ``iNeighbour``/``nNeighbour``/``neighDist2`` arrays.
- ``coord``, ``species``, ``img2CentCell``, ``iCellVec`` — covering all
  ``nAllAtom`` interacting atoms including periodic images (note:
  ``nAllAtom`` is larger than for the asymmetric list, since image atoms
  that were previously folded away now appear as distinct neighbours).
- ``iPair(0:,:)`` — the sparse-block offset array (analogous to
  ``iSparseStart``), and ``sparseSize`` — total flat-array length for
  symmetric sparse storage.

Construction and use
~~~~~~~~~~~~~~~~~~~~

In ``main.F90``, after the normal neighbour list and ``iSparseStart``
are built, the symmetric list is updated with ``symmetric=.true.``,
neighbour counts are taken with the CAM cutoff (``nNeighbourCamSym``,
which can differ from the SK cutoff), and ``getSparseDescriptor``
produces ``symNeighbourList%iPair`` and ``sparseSize``.

The hybrid module then builds a separate sparse overlap ``overSym`` on
this symmetric pattern via ``buildS``, and uses
``symNeighbourList``/``nNeighbourCamSym`` throughout the
neighbour-based CAM Hamiltonian and gradient routines
(``addCamHamiltonianNeighbour_*``, ``addCamGradientsNeighbour_*``).

So the sparse layout is the same flat atomic-block scheme, but indexed
by ``iPair`` over the symmetric neighbour list — meaning both
``(iAtom1, iAtom2)`` and ``(iAtom2, iAtom1)`` blocks exist explicitly,
rather than one triangle being reconstructed via ``img2CentCell``
folding. The symmetric list is also reused by some solvation models
(``areSolventNeighboursSym``).

Compressed sparse format
------------------------

**Key difference:** the transport CSR is a serial, full-matrix,
row-compressed format matching libNEGF’s ``z_CSR``; the ELSI format is
an MPI-distributed column-compressed (CSC) format where each rank
holds a contiguous slab of columns. Both are derived from the same
neighbour-list-driven internal sparse representation.


CSR for transport (NEGF)
~~~~~~~~~~~~~~~~~~~~~~~~

Transport uses the ``z_CSR``/``r_CSR`` types from the libNEGF library
(``dftbp_extlibs_negf``), with the standard CSR fields ``rowpnt``,
``colind``, ``nzval``, ``nnz``, ``nRow``, ``nCol``, ``sorted``.
``TNegfInt`` holds ``csrHam`` and ``csrOver``.

Conversion lives in ``src/dftbp/transport/matconv.F90``:

- ``createEquivCSR_real``/``_cplx`` builds a CSR sparsity pattern
  equivalent to the internal format, but storing **both triangles** of
  the square matrix (the internal format only stores one triangle). Row
  pointers are computed from per-atom nonzero column counts; column
  indices are filled block-wise for lower and upper triangles.
- ``foldToCSR_real``/``_cplx`` copies the internal sparse blocks into
  ``nzval`` (the complex version applies k-point phase factors and
  conjugation), then fills the lower triangle by mirroring the upper.
- ``unfoldFromCSR_real``/``_cplx`` does the reverse, accumulating CSR
  values back into the flat sparse array (with k-weight and conjugate
  phase for the complex case).
- Caveat noted in the module header: fold/unfold routines assume the CSR
  matrix was created by ``createEquivCSR``, since they exploit the
  specific column-index ordering.

CSC/CSR for ELSI
~~~~~~~~~~~~~~~~

The ELSI interface (``src/dftbp/elecsolvers/elsicsc.F90``, type
``TElsiCsc``) uses a **distributed CSC (compressed sparse column)**
layout — ELSI’s “CSR” is column-distributed across MPI ranks:

- Each rank owns ``numColLocal`` columns
  (``colStartLocal``–``colEndLocal``, block size ``csrBlockSize``),
  with ``colPtrLocal`` (local column pointers), ``rowIndLocal`` (row
  indices), ``nnzLocal``/``nnzGlobal`` counts, and ``nzValLocal``
  values.
- ``TElsiCsc_init`` builds the pattern via ``getColPtr`` and
  ``getBlockRow`` from the same neighbour-list data (``iNeighbour``,
  ``nNeighbourSK``, ``iSparseStart``, ``img2CentCell``), and
  ``nnzGlobal`` is obtained by MPI allreduce.
- ``convertPackedToElsiReal``/``Cmplx`` (and helical variants) scatter
  the internal sparse blocks into the local CSC arrays — note ELSI needs
  the **full matrix (both triangles)** — while ``convertElsiToPacked*``
  gathers the density matrix back.
- The pattern is registered once with ``elsi_set_csc``, then
  ``elsi_dm_real_sparse``/``elsi_dm_cplx_sparse`` consume
  ``HnzValLocal``/``SnzValLocal`` and return ``DMnzValLocal``.
- Sparse mode is enabled by the ``elsiCsr`` input option (``denseBlacs
  = 2``); it is unavailable for two-component (nSpin = 4)
  Hamiltonians.
