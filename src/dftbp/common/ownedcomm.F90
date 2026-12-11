!--------------------------------------------------------------------------------------------------!
!  DFTB+: general package for performing fast atomistic simulations                                !
!  Copyright (C) 2006 - 2026  DFTB+ developers group                                               !
!                                                                                                  !
!  See the LICENSE file for terms of usage and distribution.                                       !
!--------------------------------------------------------------------------------------------------!

#:include "common.fypp"
#:include "error.fypp"


!> Communicator with exclusive ownership
module dftbp_common_ownedcomm
  use dftbp_common_process, only : isMpiFinalized
  use dftbp_extlibs_mpifx, only : mpifx_comm
  use dftbp_io_message, only : error
  implicit none (type, external)

  private
  public :: TOwnedComm, TOwnedComm_init


  !> Communicator with exclusive ownership
  !!
  !! Owns a communicator and frees it in its finalizer. Used for the communicator of an environment
  !! and for any other communicator an object creates and owns.
  !!
  !! Note: collective finalizer. All ranks of the communicator must finalize the instance together
  !! (e.g. by leaving the scope of the owning object at the same point). Instances must not be
  !! copied (assignment stops with an error).
  !!
  type :: TOwnedComm

    !> Owned communicator (allocated once the instance owns one, freed on finalization)
    type(mpifx_comm), allocatable :: comm

  contains

    procedure, private :: TOwnedComm_assign
    generic :: assignment(=) => TOwnedComm_assign
    final :: TOwnedComm_final

  end type TOwnedComm


contains

  !> Initializes the instance by taking over ownership of a communicator.
  subroutine TOwnedComm_init(this, comm)

    !> Initialised instance on exit
    type(TOwnedComm), intent(out) :: this

    !> Communicator to own. The instance frees it on finalization, the caller must not free it.
    type(mpifx_comm), intent(in) :: comm

    this%comm = comm

  end subroutine TOwnedComm_init


  !> Frees the owned communicator (collective, skipped if MPI had already been finalized).
  subroutine TOwnedComm_final(this)

    !> Instance
    type(TOwnedComm), intent(inout) :: this

    if (.not. allocated(this%comm)) return
    if (.not. isMpiFinalized()) call this%comm%free()
    deallocate(this%comm)

  end subroutine TOwnedComm_final


  !> Stops with an error, as instances own their communicator and must not be copied.
  subroutine TOwnedComm_assign(lhs, rhs)

    !> Left hand side of the assignment
    class(TOwnedComm), intent(inout) :: lhs

    !> Right hand side of the assignment
    class(TOwnedComm), intent(in) :: rhs

    call error("Internal error: owned communicators (TOwnedComm) must not be copied")

  end subroutine TOwnedComm_assign

end module dftbp_common_ownedcomm
