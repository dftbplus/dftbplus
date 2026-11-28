!--------------------------------------------------------------------------------------------------!
!  DFTB+: general package for performing fast atomistic simulations                                !
!  Copyright (C) 2006 - 2026  DFTB+ developers group                                               !
!                                                                                                  !
!  See the LICENSE file for terms of usage and distribution.                                       !
!--------------------------------------------------------------------------------------------------!

#:include 'common.fypp'

!> Dense real generalized eigensolver and density matrix products on one NVIDIA GPU, for a single
!! process holding the whole matrices (C functions in cudensec.c).
module dftbp_extlibs_cudense
  use, intrinsic :: iso_c_binding, only : c_double, c_int, c_long_long
  use dftbp_common_accuracy, only : dp
  implicit none (type, external)

  private
  public :: cudenseClaim, cudenseSolve, cudenseDm, cudenseFinal
  public :: cudenseSetPattern, cudenseSolveSparse, cudenseDmSparse, cudenseSetMixed
  public :: cudenseMixedRedone, cudenseMixedMaxResidual
  public :: cudenseFactorSparse, cudenseSetEdmAhead, cudenseHasSparseResult, cudenseDropPattern
  public :: cudenseHasPattern
  public :: TCudenseHostWork, cudenseSetHostWork, cudenseClearHostWork, cudenseSetBlockingSync


  !> Host work that may run while the GPU solves the eigenproblem: armed by cudenseSetHostWork, it
  !! is run once, on the calling thread, by the next cudenseSolve or cudenseSolveSparse that starts
  !! the solve on a helper thread. It must not call any cudense routine nor touch the arrays of the
  !! solve; the caller checks isDone afterwards and runs it itself if no solve took it.
  type, abstract :: TCudenseHostWork

    !> Whether run has been called
    logical :: isDone = .false.

  contains

    !> The work (must set isDone)
    procedure(hostWorkRunIface), deferred :: run

  end type TCudenseHostWork


  abstract interface

    !> Runs the host work
    subroutine hostWorkRunIface(this)
      import :: TCudenseHostWork
      implicit none

      !> Instance
      class(TCudenseHostWork), intent(inout) :: this

    end subroutine hostWorkRunIface

  end interface


  interface

    function dftbp_extlibs_cudense_solve(n, ham, ldh, over, lds, reuseFactor, eigval, eigvec, ldv)&
        & result(status) bind(C, name="dftbp_extlibs_cudense_solve")
      import :: c_double, c_int
      integer(c_int), value :: n, ldh, lds, reuseFactor, ldv
      real(c_double), intent(in) :: ham(ldh, *), over(lds, *)
      real(c_double), intent(out) :: eigval(*), eigvec(ldv, *)
      integer(c_int) :: status
    end function dftbp_extlibs_cudense_solve

    function dftbp_extlibs_cudense_dm(n, eigvec, weights, dm, ldd) result(status)&
        & bind(C, name="dftbp_extlibs_cudense_dm")
      import :: c_double, c_int
      integer(c_int), value :: n, ldd
      real(c_double), intent(in) :: eigvec(*), weights(*)
      real(c_double), intent(out) :: dm(ldd, *)
      integer(c_int) :: status
    end function dftbp_extlibs_cudense_dm

    function dftbp_extlibs_cudense_set_pattern(n, nnz, pos, nMirror, kMirror, posMirror, check)&
        & result(status) bind(C, name="dftbp_extlibs_cudense_set_pattern")
      import :: c_int, c_long_long
      integer(c_int), value :: n, check
      integer(c_long_long), value :: nnz, nMirror
      integer(c_long_long), intent(in) :: pos(*), kMirror(*), posMirror(*)
      integer(c_int) :: status
    end function dftbp_extlibs_cudense_set_pattern

    function dftbp_extlibs_cudense_solve_sparse(n, ham, over, reuseFactor, eigval) result(status)&
        & bind(C, name="dftbp_extlibs_cudense_solve_sparse")
      import :: c_double, c_int
      integer(c_int), value :: n, reuseFactor
      real(c_double), intent(in) :: ham(*), over(*)
      real(c_double), intent(out) :: eigval(*)
      integer(c_int) :: status
    end function dftbp_extlibs_cudense_solve_sparse

    function dftbp_extlibs_cudense_dm_sparse(n, weights, prim, energyWeighted) result(status)&
        & bind(C, name="dftbp_extlibs_cudense_dm_sparse")
      import :: c_double, c_int
      integer(c_int), value :: n, energyWeighted
      real(c_double), intent(in) :: weights(*)
      real(c_double), intent(inout) :: prim(*)
      integer(c_int) :: status
    end function dftbp_extlibs_cudense_dm_sparse

    function dftbp_extlibs_cudense_factor_sparse(n, over) result(status)&
        & bind(C, name="dftbp_extlibs_cudense_factor_sparse")
      import :: c_double, c_int
      integer(c_int), value :: n
      real(c_double), intent(in) :: over(*)
      integer(c_int) :: status
    end function dftbp_extlibs_cudense_factor_sparse

    function dftbp_extlibs_cudense_has_sparse_result() result(held)&
        & bind(C, name="dftbp_extlibs_cudense_has_sparse_result")
      import :: c_int
      integer(c_int) :: held
    end function dftbp_extlibs_cudense_has_sparse_result

    function dftbp_extlibs_cudense_has_pattern(n) result(held)&
        & bind(C, name="dftbp_extlibs_cudense_has_pattern")
      import :: c_int
      integer(c_int), value :: n
      integer(c_int) :: held
    end function dftbp_extlibs_cudense_has_pattern

    subroutine dftbp_extlibs_cudense_set_edm_ahead(on)&
        & bind(C, name="dftbp_extlibs_cudense_set_edm_ahead")
      import :: c_int
      integer(c_int), value :: on
    end subroutine dftbp_extlibs_cudense_set_edm_ahead

    subroutine dftbp_extlibs_cudense_set_mixed(on, nel, kT, spinDeg, maxResidual)&
        & bind(C, name="dftbp_extlibs_cudense_set_mixed")
      import :: c_double, c_int
      integer(c_int), value :: on
      real(c_double), value :: nel, kT, spinDeg, maxResidual
    end subroutine dftbp_extlibs_cudense_set_mixed

    function dftbp_extlibs_cudense_mixed_status(residual) result(status)&
        & bind(C, name="dftbp_extlibs_cudense_mixed_status")
      import :: c_double, c_int
      real(c_double), intent(out) :: residual
      integer(c_int) :: status
    end function dftbp_extlibs_cudense_mixed_status

    subroutine dftbp_extlibs_cudense_final() bind(C, name="dftbp_extlibs_cudense_final")
    end subroutine dftbp_extlibs_cudense_final

    subroutine dftbp_extlibs_cudense_drop_pattern()&
        & bind(C, name="dftbp_extlibs_cudense_drop_pattern")
    end subroutine dftbp_extlibs_cudense_drop_pattern

    function dftbp_extlibs_cudense_solve_start(n, ham, ldh, over, lds, reuseFactor, eigval, eigvec,&
        & ldv) result(status) bind(C, name="dftbp_extlibs_cudense_solve_start")
      import :: c_double, c_int
      integer(c_int), value :: n, ldh, lds, reuseFactor, ldv
      real(c_double), intent(in) :: ham(ldh, *), over(lds, *)
      real(c_double), intent(out) :: eigval(*), eigvec(ldv, *)
      integer(c_int) :: status
    end function dftbp_extlibs_cudense_solve_start

    function dftbp_extlibs_cudense_solve_sparse_start(n, ham, over, reuseFactor, eigval)&
        & result(status) bind(C, name="dftbp_extlibs_cudense_solve_sparse_start")
      import :: c_double, c_int
      integer(c_int), value :: n, reuseFactor
      real(c_double), intent(in) :: ham(*), over(*)
      real(c_double), intent(out) :: eigval(*)
      integer(c_int) :: status
    end function dftbp_extlibs_cudense_solve_sparse_start

    function dftbp_extlibs_cudense_join() result(status) bind(C, name="dftbp_extlibs_cudense_join")
      import :: c_int
      integer(c_int) :: status
    end function dftbp_extlibs_cudense_join

    function dftbp_extlibs_cudense_set_blocking_sync() result(isSet)&
        & bind(C, name="dftbp_extlibs_cudense_set_blocking_sync")
      import :: c_int
      integer(c_int) :: isSet
    end function dftbp_extlibs_cudense_set_blocking_sync

  end interface

  !> Index arrays of the last pattern (cudenseSetPattern), kept between calls and only grown, so the
  !! per-step pattern does not allocate (and first-touch) them again
  integer(c_long_long), allocatable, save :: posBuf(:), kMirrorBuf(:), posMirrorBuf(:)

  !> Relative spare room when the index arrays grow (the sparse length changes every MD step)
  real, parameter :: growSlack = 0.05

  !> Residual of the refined columns of a mixed-precision solve above which the solve is redone in
  !! double precision: the larger of the commutator of the matrix and the occupation-weighted
  !! projector of these columns (Hartree) and of their orthonormality error, Frobenius norms per
  !! square root of the rows. Refined solves give at most 4e-9, single precision without refinement
  !! at least 1e-6 (water and electrode systems, 2 848 to 12 000 orbitals); at 1e-7 the charges are
  !! off by about 3e-7 e or less.
  real(dp), parameter :: cudenseMixedMaxResidual = 1.0e-7_dp

  !> Host work armed for the next solve (cudenseSetHostWork)
  class(TCudenseHostWork), pointer, save :: armedWork => null()

  !> Whether a solver instance holds the GPU state of this module (cudenseClaim, cudenseFinal)
  logical, save :: isClaimed = .false.

  !> Whether a sparsity pattern not usable on the GPU has been reported
  logical, save :: isPatternRefusalReported = .false.

contains

  !> Claims the GPU solver state for a solver instance (CuSolver) until
  !! cudenseFinal. The state (device buffers, Cholesky factor of S, sparsity pattern, settings) is
  !! process global, so one instance at a time can use it. Returns whether it was free.
  function cudenseClaim() result(isFree)

    !> Whether the state was free (and is now held by the caller)
    logical :: isFree

    isFree = .not. isClaimed
    if (.not. isFree) return
    isClaimed = .true.

  end function cudenseClaim


  !> Solves H C = S C diag(eigVals) for the full n x n matrices; the eigenvectors stay on the GPU
  !! for cudenseDm. With reuseFactor the Cholesky factor of the previous call is used and over is
  !! not read. Returns the status (0 on success).
  function cudenseSolve(ham, over, reuseFactor, eigVals, eigVecs) result(status)

    !> Hamiltonian (contiguous: a solve on the helper thread reads it until the join below)
    real(dp), intent(in), contiguous :: ham(:,:)

    !> Overlap
    real(dp), intent(in), contiguous :: over(:,:)

    !> Whether S is unchanged since the last call
    logical, intent(in) :: reuseFactor

    !> Eigenvalues
    real(dp), intent(out), contiguous :: eigVals(:)

    !> Eigenvectors (must be contiguous, its address identifies them for cudenseDm)
    real(dp), intent(out), contiguous :: eigVecs(:,:)

    integer :: status

    integer(c_int) :: reuse

    reuse = merge(1_c_int, 0_c_int, reuseFactor)
    if (associated(armedWork)) then
      if (dftbp_extlibs_cudense_solve_start(int(size(ham, dim=2), c_int), ham,&
          & int(size(ham, dim=1), c_int), over, int(size(over, dim=1), c_int), reuse, eigVals,&
          & eigVecs, int(size(eigVecs, dim=1), c_int)) == 0) then
        call runArmedWork()
        status = dftbp_extlibs_cudense_join()
        return
      end if
    end if
    status = dftbp_extlibs_cudense_solve(int(size(ham, dim=2), c_int), ham,&
        & int(size(ham, dim=1), c_int), over, int(size(over, dim=1), c_int), reuse, eigVals,&
        & eigVecs, int(size(eigVecs, dim=1), c_int))

  end function cudenseSolve


  !> dm = C diag(weights) C^T with the eigenvectors C of the last cudenseSolve, if eigVecs is the
  !! array they were returned in. Returns the status (0 on success, -1 if the GPU does not hold
  !! them).
  function cudenseDm(eigVecs, weights, dm) result(status)

    !> Eigenvectors (host copy, identifies them; must be contiguous)
    real(dp), intent(in), contiguous :: eigVecs(:,:)

    !> Weights of the eigenvectors
    real(dp), intent(in) :: weights(:)

    !> Resulting matrix
    real(dp), intent(out) :: dm(:,:)

    integer :: status

    status = dftbp_extlibs_cudense_dm(int(size(dm, dim=2), c_int), eigVecs, weights, dm,&
        & int(size(dm, dim=1), c_int))

  end function cudenseDm


  !> Sets the sparsity pattern of the current geometry for the GPU-resident path: where every entry
  !! of DFTB+'s sparse storage goes in the dense n x n matrix (as unpackHSRealSingleProc places it).
  !! Returns the status (0 if usable; negative if an entry stays unplaced or two entries share a
  !! dense element, e.g. periodic images within the cutoff: then the dense path must be used, and
  !! the first such geometry is reported). With isUnique (the cell is wider than twice the SK
  !! cutoff: no two images of an atom within the cutoff of one atom) and a sparse storage whose atom
  !! blocks follow each other without gaps (as getSparseDescriptor lays it out), every entry is
  !! placed and no dense element is hit twice, so neither the unplaced marks nor the check in
  !! cudensec.c (on the host, before the upload) are needed.
  function cudenseSetPattern(output, iNeighbour, nNeighbourSK, iSparseStart, img2CentCell,&
      & iAtomStart, nSparse, isUnique) result(status)

    !> Output unit for human readable messages
    integer, intent(in) :: output

    !> Neighbour list for each atom (first index from 0)
    integer, intent(in) :: iNeighbour(0:, :)

    !> Nr. of neighbours for each atom (incl. itself)
    integer, intent(in) :: nNeighbourSK(:)

    !> Indexing array for the sparse storage
    integer, intent(in) :: iSparseStart(0:, :)

    !> Map from images of atoms to central cell atoms
    integer, intent(in) :: img2CentCell(:)

    !> Atom offsets in the dense matrix (size nAtom + 1)
    integer, intent(in) :: iAtomStart(:)

    !> Length of the sparse storage (at least the part in use)
    integer, intent(in) :: nSparse

    !> Whether the cell guarantees that no dense element is hit twice (see above)
    logical, intent(in), optional :: isUnique

    integer :: status

    integer(c_long_long) :: nn, kk, nMirror, nUsed, nNext
    integer :: nAtom, iAtom1, iNeigh, iAtom2f, ii, jj, nOrb1, nOrb2, iOrig, aa, bb
    logical :: isGapless, isCellUnique

    isCellUnique = .false.
    if (present(isUnique)) isCellUnique = isUnique

    ! The sparse storage may be longer than the entries in use (DFTB+ keeps spare room when the
    ! neighbour list grows): map the used leading part only
    nAtom = size(nNeighbourSK)
    nn = iAtomStart(nAtom + 1) - 1
    nMirror = 0
    nUsed = 0
    nNext = 0
    isGapless = .true.
    do iAtom1 = 1, nAtom
      nOrb1 = iAtomStart(iAtom1 + 1) - iAtomStart(iAtom1)
      do iNeigh = 0, nNeighbourSK(iAtom1)
        iAtom2f = img2CentCell(iNeighbour(iNeigh, iAtom1))
        nOrb2 = iAtomStart(iAtom2f + 1) - iAtomStart(iAtom2f)
        nUsed = max(nUsed, int(iSparseStart(iNeigh, iAtom1), c_long_long) + nOrb1 * nOrb2)
        ! each block starts where the one before ended: together they cover 0 .. nUsed-1 once
        isGapless = isGapless .and. iSparseStart(iNeigh, iAtom1) == nNext
        nNext = int(iSparseStart(iNeigh, iAtom1), c_long_long) + nOrb1 * nOrb2
        if (iAtom2f /= iAtom1) then
          nMirror = nMirror + nOrb1 * nOrb2
        end if
      end do
    end do
    if (nUsed > nSparse) then
      ! the pattern of the previous geometry must not be used for this one
      call dftbp_extlibs_cudense_drop_pattern()
      status = -4
      return
    end if
    call growIndexBuffer(posBuf, nUsed)
    call growIndexBuffer(kMirrorBuf, max(nMirror, 1_c_long_long))
    call growIndexBuffer(posMirrorBuf, max(nMirror, 1_c_long_long))
    associate (pos => posBuf, kMirror => kMirrorBuf, posMirror => posMirrorBuf)
      if (.not. isGapless) then
        ! entries not covered by a block stay marked unplaced (refused by the check in cudensec.c)
        pos(1:nUsed) = -1
      end if
      nMirror = 0
      do iAtom1 = 1, nAtom
        ii = iAtomStart(iAtom1) - 1
        nOrb1 = iAtomStart(iAtom1 + 1) - iAtomStart(iAtom1)
        do iNeigh = 0, nNeighbourSK(iAtom1)
          iOrig = iSparseStart(iNeigh, iAtom1)
          iAtom2f = img2CentCell(iNeighbour(iNeigh, iAtom1))
          jj = iAtomStart(iAtom2f) - 1
          nOrb2 = iAtomStart(iAtom2f + 1) - iAtomStart(iAtom2f)
          do bb = 0, nOrb1 - 1
            do aa = 0, nOrb2 - 1
              kk = iOrig + aa + bb * nOrb2
              pos(kk + 1) = (jj + aa) + (ii + bb) * nn
              if (iAtom2f /= iAtom1) then
                nMirror = nMirror + 1
                kMirror(nMirror) = kk
                posMirror(nMirror) = (ii + bb) + (jj + aa) * nn
              end if
            end do
          end do
        end do
      end do
      status = dftbp_extlibs_cudense_set_pattern(int(nn, c_int), nUsed, pos, nMirror, kMirror,&
          & posMirror, merge(0_c_int, 1_c_int, isCellUnique .and. isGapless))
    end associate
    if ((status == -2 .or. status == -3) .and. .not. isPatternRefusalReported) then
      write(output, "(1X,A,A,A)") "CuSolver: sparsity pattern not usable on the GPU (",&
          & trim(merge("two entries share a dense element", "an entry is unplaced             ",&
          & status == -2)), "), dense path for this geometry (reported once)"
      isPatternRefusalReported = .true.
    end if

  end function cudenseSetPattern


  !> Grows an index array to at least nNeeded elements (with spare room); never shrinks it
  subroutine growIndexBuffer(buf, nNeeded)

    !> Array, kept between calls
    integer(c_long_long), allocatable, intent(inout) :: buf(:)

    !> Elements needed
    integer(c_long_long), intent(in) :: nNeeded

    if (allocated(buf)) then
      if (size(buf, kind=c_long_long) >= nNeeded) return
      deallocate(buf)
    end if
    allocate(buf(nNeeded + int(growSlack * real(nNeeded), c_long_long)))

  end subroutine growIndexBuffer


  !> Forgets the sparsity pattern and the results of the GPU-resident path (the dense path is used
  !! for the current cell)
  subroutine cudenseDropPattern()

    call dftbp_extlibs_cudense_drop_pattern()

  end subroutine cudenseDropPattern


  !> Eigenvalues of H C = S C diag(eigVals) from H and S in sparse storage (pattern of
  !! cudenseSetPattern); the eigenvectors stay on the GPU for cudenseDmSparse. With reuseFactor the
  !! Cholesky factor of the previous call is used and over is not read. Returns the status (0 on
  !! success, -1 if no valid pattern of this size is set).
  function cudenseSolveSparse(ham, over, reuseFactor, eigVals) result(status)

    !> Hamiltonian, sparse storage (contiguous: a solve on the helper thread reads it until the
    !! join)
    real(dp), intent(in), contiguous :: ham(:)

    !> Overlap, sparse storage
    real(dp), intent(in), contiguous :: over(:)

    !> Whether S is unchanged since the last call
    logical, intent(in) :: reuseFactor

    !> Eigenvalues
    real(dp), intent(out), contiguous :: eigVals(:)

    integer :: status

    if (associated(armedWork)) then
      ! -1 without a thread if no pattern is set (the work stays armed for the dense solve)
      status = dftbp_extlibs_cudense_solve_sparse_start(int(size(eigVals), c_int), ham, over,&
          & merge(1_c_int, 0_c_int, reuseFactor), eigVals)
      if (status == 0) then
        call runArmedWork()
        status = dftbp_extlibs_cudense_join()
        return
      else if (status == -1) then
        return
      end if
    end if
    status = dftbp_extlibs_cudense_solve_sparse(int(size(eigVals), c_int), ham, over,&
        & merge(1_c_int, 0_c_int, reuseFactor), eigVals)

  end function cudenseSolveSparse


  !> Adds C diag(weights) C^T in sparse storage to prim, for the eigenvectors of the last
  !! cudenseSolveSparse. Returns the status (0 on success, -1 if the GPU holds no such eigenvectors:
  !! then the dense path must be used).
  function cudenseDmSparse(weights, prim, energyWeighted) result(status)

    !> Weights of the eigenvectors (fillings, or fillings times eigenvalues)
    real(dp), intent(in) :: weights(:)

    !> Sparse storage the result is added to
    real(dp), intent(inout) :: prim(:)

    !> Whether the weights are fillings times eigenvalues (energy-weighted density matrix; adds the
    !! residual coupling term of a mixed-precision solve)
    logical, intent(in) :: energyWeighted

    integer :: status

    status = dftbp_extlibs_cudense_dm_sparse(int(size(weights), c_int), weights, prim,&
        & merge(1_c_int, 0_c_int, energyWeighted))

  end function cudenseDmSparse


  !> Starts the Cholesky factorisation of S (sparse storage of the current pattern) on the GPU
  !! without waiting for it; the next cudenseSolveSparse with reuseFactor uses it. Returns the
  !! status (0 on success, -1 if no valid pattern of this size is set).
  function cudenseFactorSparse(over, nOrb) result(status)

    !> Overlap, sparse storage
    real(dp), intent(in) :: over(:)

    !> Matrix size (number of orbitals)
    integer, intent(in) :: nOrb

    integer :: status

    status = dftbp_extlibs_cudense_factor_sparse(int(nOrb, c_int), over)

  end function cudenseFactorSparse


  !> Whether the GPU holds the eigenvectors of a GPU-resident solve (cudenseDmSparse can be used)
  function cudenseHasSparseResult() result(held)

    !> Whether they are held
    logical :: held

    held = dftbp_extlibs_cudense_has_sparse_result() /= 0_c_int

  end function cudenseHasSparseResult


  !> Whether a sparsity pattern for nOrb orbitals is set (cudenseSetPattern accepted the one of the
  !! current geometry), i.e. cudenseSolveSparse can be used
  function cudenseHasPattern(nOrb) result(held)

    !> Number of orbitals
    integer, intent(in) :: nOrb

    !> Whether it is set
    logical :: held

    held = dftbp_extlibs_cudense_has_pattern(int(nOrb, c_int)) /= 0_c_int

  end function cudenseHasPattern


  !> Whether the next density-matrix calls (cudenseDmSparse, not energy weighted) also start the
  !! energy-weighted density matrix on the GPU (fillings times eigenvalues of the solve), which the
  !! energy-weighted call then only collects.
  subroutine cudenseSetEdmAhead(on)

    !> Whether to start it
    logical, intent(in) :: on

    call dftbp_extlibs_cudense_set_edm_ahead(merge(1_c_int, 0_c_int, on))

  end subroutine cudenseSetEdmAhead


  !> Switches the mixed-precision eigensolver (FP32 eigenvectors refined in FP64) of the following
  !! cudenseSolveSparse calls on or off. The refinement needs the Fermi filling: electron count,
  !! electronic temperature and electrons per state.
  subroutine cudenseSetMixed(on, nEl, kT, spinDegeneracy)

    !> Whether to use it
    logical, intent(in) :: on

    !> Number of electrons
    real(dp), intent(in) :: nEl

    !> Electronic temperature (Hartree)
    real(dp), intent(in) :: kT

    !> Electrons per state (2 without spin polarisation)
    real(dp), intent(in) :: spinDegeneracy

    call dftbp_extlibs_cudense_set_mixed(merge(1_c_int, 0_c_int, on), nEl, kT, spinDegeneracy,&
        & cudenseMixedMaxResidual)

  end subroutine cudenseSetMixed


  !> Whether the last cudenseSolveSparse was a mixed-precision solve redone in double precision
  !! because its residual after the refinement was above cudenseMixedMaxResidual
  function cudenseMixedRedone(residual) result(isRedone)

    !> Residual of the mixed-precision solve
    real(dp), intent(out) :: residual

    !> Whether it was redone
    logical :: isRedone

    real(c_double) :: res

    isRedone = dftbp_extlibs_cudense_mixed_status(res) == 2_c_int
    residual = real(res, dp)

  end function cudenseMixedRedone


  !> Arms host work for the next solve (see TCudenseHostWork)
  subroutine cudenseSetHostWork(work)

    !> Work to run while the GPU solves
    class(TCudenseHostWork), target, intent(inout) :: work

    armedWork => work

  end subroutine cudenseSetHostWork


  !> Disarms host work not taken by a solve
  subroutine cudenseClearHostWork()

    armedWork => null()

  end subroutine cudenseClearHostWork


  !> Host threads waiting for the GPU sleep instead of spinning (cudaDeviceScheduleBlockingSync);
  !! call before the first GPU use. Returns whether the setting is in effect.
  function cudenseSetBlockingSync() result(isSet)

    logical :: isSet

    isSet = dftbp_extlibs_cudense_set_blocking_sync() /= 0

  end function cudenseSetBlockingSync


  !> Disarms the armed host work and runs it (the solve is running on the helper thread)
  subroutine runArmedWork()

    class(TCudenseHostWork), pointer :: work

    work => armedWork
    armedWork => null()
    call work%run()

  end subroutine runArmedWork


  !> Releases the GPU buffers, returns the GPU solver state to its initial settings and releases
  !! the claim of cudenseClaim
  subroutine cudenseFinal()

    call dftbp_extlibs_cudense_final()
    if (allocated(posBuf)) deallocate(posBuf)
    if (allocated(kMirrorBuf)) deallocate(kMirrorBuf)
    if (allocated(posMirrorBuf)) deallocate(posMirrorBuf)
    armedWork => null()
    isPatternRefusalReported = .false.
    isClaimed = .false.

  end subroutine cudenseFinal

end module dftbp_extlibs_cudense
