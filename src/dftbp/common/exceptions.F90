!--------------------------------------------------------------------------------------------------!
!  DFTB+: general package for performing fast atomistic simulations                                !
!  Copyright (C) 2006 - 2026  DFTB+ developers group                                               !
!                                                                                                  !
!  See the LICENSE file for terms of usage and distribution.                                       !
!--------------------------------------------------------------------------------------------------!

#:include 'common.fypp'
#:include 'error.fypp'

!> Contains exception handling routines and entitites.
module dftbp_common_exceptions
  use dftbp_extlibs_fexcept, only : TDownFrame, TError, TException, TExceptionFrame, TGeneralError,&
      & TOptMpiDownFrame, TOptMpiExceptionFrame, TPeerRequest, TStopRequest
#:if WITH_MPI
  use dftbp_common_globalenv, only : globalMpiComm
  use dftbp_extlibs_fexcept, only : TMpiDownFrame, TMpiExceptionFrame
  use dftbp_extlibs_mpifx, only : mpifx_allgather, mpifx_comm
#:endif
  implicit none (type, external)

  private
  public :: TDownFrame, TError, TException, TExceptionFrame, TGeneralError, TPeerRequest
  public :: TOptMpiDownFrame, TOptMpiExceptionFrame, TStopRequest
  public :: exceptionSeverities, exceptionSeverity
  public :: reportExc, syncReportExc
#:if WITH_MPI
  public :: TMpiDownFrame, TMpiExceptionFrame
#:endif


  ! Helper type defining severity values
  type :: TExceptionSeverityEnum_
    integer :: none = -1
    integer :: peerRequest = 0
    integer :: stopRequest = 1
    integer :: error = 2
  end type TExceptionSeverityEnum_

  !> Contains severity values in increasing order ('none' for the absence of an exception,
  !! 'peerRequest', 'stopRequest' or 'error' otherwise)
  type(TExceptionSeverityEnum_), parameter :: exceptionSeverities = TExceptionSeverityEnum_()

contains


  !> Reports an exception, which has been propagated up to the main program, and returns the exit
  !! code the program should terminate with.
  !!
  !! In MPI builds this is a collective operation over the global MPI communicator: the exception
  !! with the highest severity is reported by the lowest rank it occurred on. Programs running on
  !! a single process only should call reportExc() instead.
  !!
  subroutine syncReportExc(exc, unit, exitCode, severity)

    !> Exception (unallocated, if there was none)
    type(TException), allocatable, intent(in) :: exc

    !> Unit to which the report should be written
    integer, intent(in) :: unit

    !> Exit code (1 if the exception was an error, 0 otherwise)
    integer, intent(out) :: exitCode

    !> Highest severity over all ranks (one of the values in exceptionSeverities, identical on all
    !! ranks)
    integer, optional, intent(out) :: severity

    integer :: myRank, reportingRank, localSeverity, highestSeverity

    localSeverity = exceptionSeverity(exc)
  #:if WITH_MPI
    myRank = globalMpiComm%rank
    call getGlobalSeverity(globalMpiComm, localSeverity, highestSeverity, reportingRank)
  #:else
    myRank = 0
    reportingRank = 0
    highestSeverity = localSeverity
  #:endif

    if (myRank == reportingRank) call writeReport_(exc, highestSeverity, unit)
    exitCode = exitCode_(highestSeverity)
    if (present(severity)) severity = highestSeverity

  end subroutine syncReportExc


  !> Reports an exception, which has been propagated up to the main program, and returns the exit
  !! code the program should terminate with.
  !!
  !! This routine does not communicate. It is intended for programs running on a single process
  !! only. Programs, which may run on multiple MPI-processes, should call syncReportExc()
  !! instead.
  !!
  subroutine reportExc(exc, unit, exitCode, severity)

    !> Exception (unallocated, if there was none)
    type(TException), allocatable, intent(in) :: exc

    !> Unit to which the report should be written
    integer, intent(in) :: unit

    !> Exit code (1 if the exception was an error, 0 otherwise)
    integer, intent(out) :: exitCode

    !> Severity of the exception (one of the values in exceptionSeverities)
    integer, optional, intent(out) :: severity

    integer :: localSeverity

    localSeverity = exceptionSeverity(exc)
    call writeReport_(exc, localSeverity, unit)
    exitCode = exitCode_(localSeverity)
    if (present(severity)) severity = localSeverity

  end subroutine reportExc


  !> Writes the report about an exception
  subroutine writeReport_(exc, severity, unit)

    !> Exception (unallocated, if there was none)
    type(TException), allocatable, intent(in) :: exc

    !> Severity of the exception (as returned by exceptionSeverity())
    integer, intent(in) :: severity

    !> Unit to which the report should be written
    integer, intent(in) :: unit

    select case (severity)
    case (exceptionSeverities%stopRequest)
      write(unit, "(2a)") "Stopping: ", exc%error%as_string()
    case (exceptionSeverities%error)
      write(unit, "(2a)") "Error: ", exc%error%as_string()
    #:if DEBUG > 0
      write(unit, "(2a)") "Location: ", exc%location%as_string()
      if (exc%propagation_path%length() > 0) then
        write(unit, "(a)") exc%propagation_path%as_string()
      end if
    #:endif
    end select

  end subroutine writeReport_


  !> Returns the exit code corresponding to an exception severity
  pure function exitCode_(severity) result(exitCode)

    !> Severity of the exception (as returned by exceptionSeverity())
    integer, intent(in) :: severity

    !> Exit code (1 if the exception was an error, 0 otherwise)
    integer :: exitCode

    if (severity == exceptionSeverities%error) then
      exitCode = 1
    else
      exitCode = 0
    end if

  end function exitCode_


#:if WITH_MPI
  !> Determines the global value for the severity
  subroutine getGlobalSeverity(comm, localSeverity, highestSeverity, lowestRank)

    !> MPI communicator to use for the query
    type(mpifx_comm), intent(in) :: comm

    !> The error on the local rank
    integer, intent(in) :: localSeverity

    !> Highest global severity value
    integer, intent(out) :: highestSeverity

    !> Lowest rank with the highest severity value
    integer, intent(out) :: lowestRank

    integer :: globalSeverities(comm%size)

    call mpifx_allgather(comm, localSeverity, globalSeverities)
    lowestRank = maxloc(globalSeverities, dim=1) - 1
    highestSeverity = globalSeverities(lowestRank + 1)

  end subroutine getGlobalSeverity
#:endif


  !> Returns the severity index of an exception
  pure function exceptionSeverity(exc) result(severity)

    !> Exception to investigate (unallocated, if there is none)
    type(TException), allocatable, intent(in) :: exc

    !> Severity index (one of the values stored in exceptionSeverities)
    integer :: severity

    if (.not. allocated(exc)) then
      severity = exceptionSeverities%none
      return
    end if
    select type (error => exc%error)
    type is (TPeerRequest)
      severity = exceptionSeverities%peerRequest
    class is (TStopRequest)
      severity = exceptionSeverities%stopRequest
    class default
      severity = exceptionSeverities%error
    end select

  end function exceptionSeverity

end module dftbp_common_exceptions
