!--------------------------------------------------------------------------------------------------!
!  DFTB+: general package for performing fast atomistic simulations                                !
!  Copyright (C) 2006 - 2026  DFTB+ developers group                                               !
!                                                                                                  !
!  See the LICENSE file for terms of usage and distribution.                                       !
!--------------------------------------------------------------------------------------------------!

#:include 'common.fypp'

!> Process level settings and routines.
!!
!! Contains the unredirected standard units, the queries on the MPI state of the process and the
!! routine aborting the process. They can be used before any environment exists and by routines
!! which are not MPI-aware but wish to write error messages or abort the code. Must not depend on
!! any other DFTB+ module.
!!
module dftbp_common_process
  use, intrinsic :: iso_fortran_env, only : error_unit, output_unit
#:if WITH_MPI
  use mpi_f08, only : MPI_Abort, MPI_Finalized, MPI_Initialized, worldCommF08 => MPI_COMM_WORLD
#:endif
  implicit none (type, external)

  private
  public :: abortProgram
  public :: stdOut0, stdErr0
  #:if WITH_MPI
    public :: isMpiActive, isMpiFinalized
  #:endif


  !> Unredirected standard out
  !!
  !! Note: Do NOT use this parameter in the production parts of the code, as the standard output
  !! unit number should always be taken from the actual environment instance (which is passed
  !! around). Using it in debug-only parts (e.g. in asserts) and in printing error messages
  !! immediately before an error stop is OK.
  !!
  integer, parameter :: stdOut0 = output_unit

  !> Unredirected standard error
  !!
  !! Note: Do NOT use this parameter in the production parts of the code, as the standard error unit
  !! number should always be taken from the actual environment instance (which is passed
  !! around). Using it in debug-only parts (e.g. in asserts) and in printing error messages
  !! immediately before an error stop is OK.
  !!
  integer, parameter :: stdErr0 = error_unit


contains

#:if WITH_MPI

  !> Whether MPI had already been finalized.
  !!
  !! If true, then finalizers for MPI resources should not free anything (as resources are gone
  !! anyway, and MPI calls are not allowed after MPI_Finalize).
  !!
  function isMpiFinalized() result(isFinalized)

    !> Whether MPI_Finalize had been called
    logical :: isFinalized

    call MPI_Finalized(isFinalized)

  end function isMpiFinalized


  !> Whether MPI has been initialized and not been finalized yet.
  function isMpiActive() result(isActive)

    !> Whether MPI calls are allowed
    logical :: isActive

    logical :: isInitialized

    call MPI_Initialized(isInitialized)
    isActive = isInitialized .and. .not. isMpiFinalized()

  end function isMpiActive

#:endif


  !> Aborts program execution immediately.
  !!
  !! Note: if this routine is called by any of the processes, execution immediately stops
  !! (with an MPI_Abort() in MPI-builds) without waiting for any other processes.
  !!
  subroutine abortProgram(errorCode)

    !> Error code to emit (default: 1)
    integer, intent(in), optional :: errorCode

    integer :: errorCode0
  #:if WITH_MPI
    integer :: error
  #:endif

    if (.not. present(errorCode)) then
      errorCode0 = 1
    else
      errorCode0 = errorCode
    end if

  #:if WITH_MPI
    ! MPI_Abort terminates (usually) all processes of the job, whatever communicator is passed
    if (isMpiActive()) then
      call MPI_Abort(worldCommF08, errorCode0, error)
      if (error /= 0) then
        write(stdErr0, "(A)") "Process could not be aborted."
      end if
    end if
  #:endif
    error stop

  end subroutine abortProgram


end module dftbp_common_process
