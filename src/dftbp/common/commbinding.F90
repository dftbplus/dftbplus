!--------------------------------------------------------------------------------------------------!
!  DFTB+: general package for performing fast atomistic simulations                                !
!  Copyright (C) 2006 - 2026  DFTB+ developers group                                               !
!                                                                                                  !
!  See the LICENSE file for terms of usage and distribution.                                       !
!--------------------------------------------------------------------------------------------------!

#:include 'common.fypp'

!> Binding of objects to the communicator of a process group level.
!!
!! Objects storing a communicator or a resource derived from one (e.g. a node communicator with
!! shared memory windows) are bound to the process group level they were created at. Calling their
!! collective methods with the communicator of a different level would communicate outside of that
!! level. Such objects record the binding at creation and check it in their collective methods.
!!
!! Note: As environments are never copied and own their communicator, the communicator handle
!! identifies the level uniquely, as long as the level exists. MPI may reuse the handle of a freed
!! communicator for a new one, so a binding to a released level may pass the check for a later one
!! (e.g. after repartitioning). This is acceptable for a consistency check (assertions), but the
!! binding is no proof of identity.
!!
module dftbp_common_commbinding
  use mpi_f08, only : MPI_COMM_NULL
  use dftbp_extlibs_mpifx, only : mpifx_comm
  implicit none (type, external)

  private
  public :: TCommBinding


  !> Binding to the communicator of a process group level
  type :: TCommBinding
    private

    !> Handle of the communicator the object is bound to (handle of MPI_COMM_NULL if not bound)
    integer :: commId = MPI_COMM_NULL%mpi_val

  contains
    procedure :: bind => TCommBinding_bind
    procedure :: isBound => TCommBinding_isBound
    procedure :: isBoundTo => TCommBinding_isBoundTo
  end type TCommBinding

contains


  !> Binds to a communicator.
  subroutine TCommBinding_bind(this, comm)

    !> Instance
    class(TCommBinding), intent(inout) :: this

    !> Communicator of the level to bind to
    type(mpifx_comm), intent(in) :: comm

    @:ASSERT(comm%id /= MPI_COMM_NULL%mpi_val)

    this%commId = comm%id

  end subroutine TCommBinding_bind


  !> Whether a binding has been established.
  pure function TCommBinding_isBound(this) result(isBound)

    !> Instance
    class(TCommBinding), intent(in) :: this

    !> Whether the instance is bound
    logical :: isBound

    isBound = this%commId /= MPI_COMM_NULL%mpi_val

  end function TCommBinding_isBound


  !> Whether the binding is to the given communicator.
  pure function TCommBinding_isBoundTo(this, comm) result(isBoundTo)

    !> Instance
    class(TCommBinding), intent(in) :: this

    !> Communicator to check
    type(mpifx_comm), intent(in) :: comm

    !> Whether the instance is bound to the communicator
    logical :: isBoundTo

    isBoundTo = this%isBound() .and. this%commId == comm%id

  end function TCommBinding_isBoundTo

end module dftbp_common_commbinding
