!--------------------------------------------------------------------------------------------------!
!  DFTB+: general package for performing fast atomistic simulations                                !
!  Copyright (C) 2006 - 2026  DFTB+ developers group                                               !
!                                                                                                  !
!  See the LICENSE file for terms of usage and distribution.                                       !
!--------------------------------------------------------------------------------------------------!

#:include 'common.fypp'

!> Dense generalised eigensolver on one NVIDIA GPU (cuSOLVER/cuBLAS, cudensec.c): real Gamma-point
!! problems, one process. The eigenvectors stay on the GPU for the (energy-weighted) density
!! matrix.
module dftbp_elecsolvers_cusolver
  use dftbp_common_accuracy, only : dp
#:if WITH_CUSOLVER
  use dftbp_extlibs_cudense, only : cudenseClaim, cudenseFinal, cudenseSolve
#:endif
  use dftbp_io_message, only : error
  implicit none (type, external)

  private
  public :: TCuSolverInp, TCuSolver, TCuSolver_init


  !> Input for the cuSOLVER eigensolver
  type :: TCuSolverInp
  end type TCuSolverInp


  !> cuSOLVER eigensolver
  type :: TCuSolver
  contains

    procedure :: solveReal => TCuSolver_solveReal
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


  !> Releases the GPU buffers and the GPU solver state (claimed by TCuSolver_init)
  subroutine TCuSolver_final(this)

    !> Instance
    class(TCuSolver), intent(inout) :: this

  #:if WITH_CUSOLVER
    call cudenseFinal()
  #:endif

  end subroutine TCuSolver_final

end module dftbp_elecsolvers_cusolver
