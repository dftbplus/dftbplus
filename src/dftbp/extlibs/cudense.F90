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
  use, intrinsic :: iso_c_binding, only : c_double, c_int
  use dftbp_common_accuracy, only : dp
  implicit none (type, external)

  private
  public :: cudenseClaim, cudenseSolve, cudenseDm, cudenseFinal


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

    subroutine dftbp_extlibs_cudense_final() bind(C, name="dftbp_extlibs_cudense_final")
    end subroutine dftbp_extlibs_cudense_final

  end interface

  !> Whether a solver instance holds the GPU state of this module (cudenseClaim, cudenseFinal)
  logical, save :: isClaimed = .false.

contains

  !> Claims the GPU solver state for a solver instance (CuSolver) until
  !! cudenseFinal. The state (device buffers, Cholesky factor of S) is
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

    !> Hamiltonian
    real(dp), intent(in) :: ham(:,:)

    !> Overlap
    real(dp), intent(in) :: over(:,:)

    !> Whether S is unchanged since the last call
    logical, intent(in) :: reuseFactor

    !> Eigenvalues
    real(dp), intent(out) :: eigVals(:)

    !> Eigenvectors (must be contiguous, its address identifies them for cudenseDm)
    real(dp), intent(out), contiguous :: eigVecs(:,:)

    integer :: status

    integer(c_int) :: reuse

    reuse = merge(1_c_int, 0_c_int, reuseFactor)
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


  !> Releases the GPU buffers, returns the GPU solver state to its initial settings and releases
  !! the claim of cudenseClaim
  subroutine cudenseFinal()

    call dftbp_extlibs_cudense_final()
    isClaimed = .false.

  end subroutine cudenseFinal

end module dftbp_extlibs_cudense
