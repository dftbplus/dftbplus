!--------------------------------------------------------------------------------------------------!
!  DFTB+: general package for performing fast atomistic simulations                                !
!  Copyright (C) 2006 - 2026  DFTB+ developers group                                               !
!                                                                                                  !
!  See the LICENSE file for terms of usage and distribution.                                       !
!--------------------------------------------------------------------------------------------------!

#:include 'common.fypp'

!> Dense generalised eigensolver on one NVIDIA GPU (cuSOLVER/cuBLAS, cudensec.c): real Gamma-point
!! problems, one process. In the GPU-resident mode H and S go to the GPU in
!! sparse storage and the eigenvectors stay there for the (energy-weighted) density matrix; the
!! mixed-precision mode diagonalises in FP32 and refines the occupied eigenvectors in FP64. The
!! coordinate updates of charge-independent dispersion and ChIMES may run on the host while the GPU
!! solves (overlapCoordinateUpdate, see initprogram and main).
module dftbp_elecsolvers_cusolver
  use dftbp_common_accuracy, only : dp
#:if WITH_CUSOLVER
  use dftbp_extlibs_cudense, only : cudenseClaim, cudenseDropPattern, cudenseFinal, cudenseSolve
#:endif
  use dftbp_io_message, only : error
  use dftbp_math_simplealgebra, only : cross3
  implicit none (type, external)

  private
  public :: TCuSolverInp, TCuSolver, TCuSolver_init, patternCells


  !> What the cell of the geometry allows for the GPU-resident path, whose sparsity pattern needs
  !! every dense matrix element to be written by at most one entry of the sparse storage
  type :: TPatternCellsEnum

    !> Not decided from the cell (not periodic, or a cell width within round-off of twice the SK
    !! cutoff): the pattern is tried and checked before it is used
    integer :: checked = 0

    !> Every perpendicular cell width exceeds twice the SK cutoff: no two periodic images of an
    !! atom lie within the cutoff of one atom, so no dense element gets two sparse entries
    integer :: unique = 1

    !> Some perpendicular cell width is below twice the SK cutoff: periodic images can share dense
    !! elements, the dense path is taken without trying the pattern
    integer :: shared = 2

  end type TPatternCellsEnum

  !> Enumerated cell classes of the GPU-resident sparsity pattern
  type(TPatternCellsEnum), parameter :: patternCells = TPatternCellsEnum()


  !> Input for the cuSOLVER eigensolver
  type :: TCuSolverInp

    !> Sparse H/S to the GPU, eigenvectors kept there (falls back to the dense path where it does
    !! not apply)
    logical :: gpuResident = .true.

    !> FP32 eigensolver with one FP64 refinement of the occupied eigenvectors (needs gpuResident)
    logical :: mixedPrecision = .false.

    !> Coordinate updates of charge-independent dispersion and ChIMES on the host while the GPU
    !! solves the first eigenproblem of a geometry (same results)
    logical :: overlapCoordinateUpdate = .true.

  end type TCuSolverInp


  !> cuSOLVER eigensolver
  type :: TCuSolver

    !> Sparse H/S to the GPU, eigenvectors kept there
    logical :: gpuResident

    !> FP32 eigensolver with FP64 refinement
    logical :: mixedPrecision

    !> Coordinate updates of charge-independent dispersion and ChIMES during the eigensolve
    logical :: overlapCoordinateUpdate

    !> What the current cell allows for the GPU-resident path (patternCells), decided once per cell
    integer :: patternCell = patternCells%checked

    !> Lattice vectors the decision was made for
    real(dp) :: patternLatVec(3, 3) = 0.0_dp

    !> Whether a cell was decided yet
    logical :: isPatternCellSet = .false.

    !> Whether a mixed-precision solve taken by the dense path (double precision) was reported
    logical :: isMixedDenseReported = .false.

  contains

    procedure :: solveReal => TCuSolver_solveReal
    procedure :: updatePatternCell => TCuSolver_updatePatternCell
    procedure :: final => TCuSolver_final

  end type TCuSolver


contains

  !> Initialises the solver from its input; it holds the process global GPU solver state until
  !! final
  subroutine TCuSolver_init(this, inp)

    !> Instance
    type(TCuSolver), intent(out) :: this

    !> Input
    type(TCuSolverInp), intent(in) :: inp

    this%gpuResident = inp%gpuResident
    this%mixedPrecision = inp%mixedPrecision
    this%overlapCoordinateUpdate = inp%overlapCoordinateUpdate
  #:if WITH_CUSOLVER
    if (.not. cudenseClaim()) then
      call error("Only one CuSolver solver can be active in a process&
          & (the GPU solver state is process global): finalise the other DFTB+ instance first")
    end if
  #:endif

  end subroutine TCuSolver_init


  !> Solves H C = S C diag(eigenVals) for the whole dense matrices (one process). The eigenvectors
  !! are copied to eigenVecs and stay on the GPU for the density matrix (cudenseDm); the Cholesky
  !! factor of S stays there too and is reused if reuseFactor is set (SSqr is then not read).
  subroutine TCuSolver_solveReal(this, HSqr, SSqr, reuseFactor, eigenVals, eigenVecs)

    !> Instance
    class(TCuSolver), intent(inout) :: this

    !> Hamiltonian
    real(dp), intent(inout) :: HSqr(:,:)

    !> Overlap
    real(dp), intent(inout) :: SSqr(:,:)

    !> Whether S is unchanged since the last call
    logical, intent(in) :: reuseFactor

    !> Eigenvalues
    real(dp), intent(out) :: eigenVals(:)

    !> Eigenvectors
    real(dp), intent(out) :: eigenVecs(:,:)

  #:if WITH_CUSOLVER
    if (cudenseSolve(HSqr, SSqr, reuseFactor, eigenVals, eigenVecs) /= 0) then
      call error("cuSOLVER eigensolver failed")
    end if
  #:else
    call error("Internal error: the CuSolver solver requires a build with WITH_CUSOLVER")
  #:endif

  end subroutine TCuSolver_solveReal


  !> Decides for the cell of the current geometry what the GPU-resident path can do (patternCells),
  !! once per cell: again only when the lattice vectors change (e.g. NPT). The dense-path decision
  !! is reported once, and again whenever the decision changes.
  subroutine TCuSolver_updatePatternCell(this, output, skCutoff, latVec)

    !> Instance
    class(TCuSolver), intent(inout) :: this

    !> Output unit for human readable messages
    integer, intent(in) :: output

    !> Cutoff of the Slater-Koster interactions (the sparse storage)
    real(dp), intent(in) :: skCutoff

    !> Lattice vectors (columns); absent if the geometry is not periodic
    real(dp), intent(in), optional :: latVec(:,:)

    integer :: patternCell
    real(dp) :: minWidth

    if (.not. present(latVec)) then
      this%patternCell = patternCells%checked
      return
    end if
    if (this%isPatternCellSet) then
      if (all(latVec == this%patternLatVec)) return
    end if
    minWidth = getMinCellWidth(latVec)
    patternCell = getPatternCell(minWidth, skCutoff)
    if (patternCell == patternCells%shared .and. (this%patternCell /= patternCells%shared&
        & .or. .not. this%isPatternCellSet)) then
      write(output, "(1X,A,F0.3,A,F0.3,A)") "CuSolver: GPU-resident path off for this cell&
          & (smallest cell width ", minWidth, " bohr < 2 x SK cutoff ", skCutoff,&
          & " bohr: periodic images share dense matrix elements), dense path"
    #:if WITH_CUSOLVER
      call cudenseDropPattern()
    #:endif
    else if (patternCell /= patternCells%shared .and. this%patternCell == patternCells%shared&
        & .and. this%isPatternCellSet) then
      write(output, "(1X,A,F0.3,A,F0.3,A)") "CuSolver: GPU-resident path on again for this cell&
          & (smallest cell width ", minWidth, " bohr, SK cutoff ", skCutoff, " bohr)"
    end if
    this%patternCell = patternCell
    this%patternLatVec(:,:) = latVec
    this%isPatternCellSet = .true.

  end subroutine TCuSolver_updatePatternCell


  !> Smallest perpendicular width of a cell (distance between opposite faces): every non-zero
  !! lattice vector is at least this long
  pure function getMinCellWidth(latVec) result(minWidth)

    !> Lattice vectors (columns)
    real(dp), intent(in) :: latVec(:,:)

    !> Smallest width
    real(dp) :: minWidth

    real(dp) :: volume
    integer :: ii

    volume = abs(dot_product(latVec(:,1), cross3(latVec(:,2), latVec(:,3))))
    minWidth = huge(1.0_dp)
    do ii = 1, 3
      minWidth = min(minWidth, volume&
          & / norm2(cross3(latVec(:, modulo(ii, 3) + 1), latVec(:, modulo(ii + 1, 3) + 1))))
    end do

  end function getMinCellWidth


  !> Class of a periodic cell for the GPU-resident sparsity pattern (patternCells). Two periodic
  !! images r + T, r + T' of an atom within the cutoff of one atom need |T - T'| <= 2 x cutoff, and
  !! every non-zero lattice vector is at least as long as the smallest cell width.
  pure function getPatternCell(minWidth, skCutoff) result(patternCell)

    !> Smallest perpendicular width of the cell
    real(dp), intent(in) :: minWidth

    !> Cutoff of the Slater-Koster interactions
    real(dp), intent(in) :: skCutoff

    integer :: patternCell

    !> Relative margin around twice the cutoff (round-off of the widths)
    real(dp), parameter :: margin = 1.0e-10_dp

    if (minWidth > 2.0_dp * skCutoff * (1.0_dp + margin)) then
      patternCell = patternCells%unique
    else if (minWidth < 2.0_dp * skCutoff * (1.0_dp - margin)) then
      patternCell = patternCells%shared
    else
      patternCell = patternCells%checked
    end if

  end function getPatternCell


  !> Releases the GPU buffers and the GPU solver state (claimed by TCuSolver_init)
  subroutine TCuSolver_final(this)

    !> Instance
    class(TCuSolver), intent(inout) :: this

  #:if WITH_CUSOLVER
    call cudenseFinal()
  #:endif

  end subroutine TCuSolver_final

end module dftbp_elecsolvers_cusolver
