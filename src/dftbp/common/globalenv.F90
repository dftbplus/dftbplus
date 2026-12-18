!--------------------------------------------------------------------------------------------------!
!  DFTB+: general package for performing fast atomistic simulations                                !
!  Copyright (C) 2006 - 2026  DFTB+ developers group                                               !
!                                                                                                  !
!  See the LICENSE file for terms of usage and distribution.                                       !
!--------------------------------------------------------------------------------------------------!

#:include 'common.fypp'

!> Contains fundamental global computing environment settings.
!!
!! It contains global settings and routines, which can be used already before the parsing of the
!! input has taken place and the details of the user settings for the running-environment are
!! known. Also, it can be used by routines which are not MPI-aware but wish to make I/O or abort the
!! code.
!!
module dftbp_common_globalenv
  use, intrinsic :: iso_fortran_env, only : error_unit, output_unit
  use dftbp_common_optmpicomm, only : TOptMpiComm
#:if WITH_MPI
  use mpi, only : MPI_COMM_WORLD
  use dftbp_extlibs_mpifx, only : MPI_THREAD_FUNNELED, mpifx_abort, mpifx_barrier, mpifx_comm,&
      & mpifx_finalize, mpifx_init_thread
#:endif
  implicit none (type, external)

  private
  public :: initGlobalEnv, destructGlobalEnv
  public :: abortProgram, shutdown, synchronizeAll, ensureSerialRun
  public :: stdOut0, stdErr0
  public :: tIoProc
  public :: withScalapack, withMpi
  public :: instanceSafeBuild
  public :: globalOptMpiComm
  #:if WITH_MPI
    public :: globalMpiComm
  #:endif


  !> Unredirected standard out
  !!
  !! Note: Do NOT use this parameter in the production part of the code, as the standard output unit
  !! number should always be taken from the actual environment instance (which is passed
  !! around). Using it in debug-only parts (e.g. in asserts) and in printing error messages
  !! immediately before an error stop is OK.
  !!
  integer, parameter :: stdOut0 = output_unit

  !> Unredirected standard error
  !!
  !! Note: Do NOT use this parameter in the production part of the code, as the standard error unit
  !! number should always be taken from the actual environment instance (which is passed
  !! around). Using it in debug-only parts (e.g. in asserts) and in printing error messages
  !! immediately before an error stop is OK.
  !!
  integer, parameter :: stdErr0 = error_unit

  !> Whether current process is the global lead process
  logical, protected :: tIoProc = .true.

#:if WITH_MPI
  !> Global MPI communicator (used for aborts)
  type(mpifx_comm), protected :: globalMpiComm
#:endif

  !> Global communicator, existing both with and without MPI-support
  type(TOptMpiComm), protected :: globalOptMpiComm

  !> Whether code was compiled with MPI support
  logical, parameter :: withMpi = ${FORTRAN_LOGICAL(WITH_MPI)}$

  !> Whether code was compiled with Scalapack
  logical, parameter :: withScalapack = ${FORTRAN_LOGICAL(WITH_SCALAPACK)}$

#:if WITH_MPI
  !> Whether MPI finalization should be performed at the end
  logical, protected :: doMpiFinalization = .true.
#:endif

  !> Whether code was compiled with many-body dispersion support
  logical, parameter :: withMbd = ${FORTRAN_LOGICAL(WITH_MBD)}$

  !> Whether the code had been built with instance safe components only
  logical, parameter :: instanceSafeBuild = ${FORTRAN_LOGICAL(INSTANCE_SAFE_BUILD)}$



contains

  !> Initializes global environment (must be the first statement of a program)
  subroutine initGlobalEnv(outputUnit, mpiComm, errorUnit, devNull, stdOut)

    !> Customised global standard output
    integer, intent(in), optional :: outputUnit

    !> Customised global MPI communicator
    integer, intent(in), optional :: mpiComm

    !> Customised global standard error
    integer, intent(in), optional :: errorUnit

    !> Unit of the null device (needed for follow processes to suppress their output)
    integer, intent(in), optional :: devNull

    !> Effective standard output for the calling process (on an MPI run, this is redirected to
    !! the null device on every process but the lead one)
    integer, intent(out), optional :: stdOut

    integer :: outputUnit_

    if (present(outputUnit)) then
      outputUnit_ = outputUnit
    else
      outputUnit_ = stdOut0
    end if

  #:if WITH_MPI
    block
      integer :: mpiComm_, devNull_

      if (present(mpiComm)) then
        mpiComm_ = mpiComm
        doMpiFinalization = .false.
      else
        mpiComm_ = MPI_COMM_WORLD
        call mpifx_init_thread(requiredThreading=MPI_THREAD_FUNNELED)
      end if

      call globalMpiComm%init(commid=mpiComm_)
      globalOptMpiComm%mpiComm = globalMpiComm
      if (.not. globalMpiComm%lead) then
        if (present(devNull)) then
          devNull_ = devNull
        else
          open(newunit=devNull_, file="/dev/null", action="write")
        end if
        outputUnit_ = devNull_
      end if
      tIoProc = globalMpiComm%lead
    end block
  #:endif

    if (present(stdOut)) then
      stdOut = outputUnit_
    end if

  end subroutine initGlobalEnv


  !> Finalizes global environment (must be the last statement of a program)
  subroutine destructGlobalEnv()

  #:if WITH_MPI
    if (doMpiFinalization) then
      call mpifx_finalize()
    end if
  #:endif

  end subroutine destructGlobalEnv


  !> Gracefully shuts down environment and stops execution.
  !!
  !! Note: this routine must be called collectively by all processes.
  !!
  subroutine shutdown()

    call synchronizeAll()
    call destructGlobalEnv()
    stop

  end subroutine shutdown


  !> Aborts program execution immediately.
  !!
  !! Note: if this routine is called by any the processes, execution immediately stops
  !! without waiting for any other processes.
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
    call mpifx_abort(globalMpiComm, errorCode0, error)
    if (error /= 0) then
      write(stdErr0, "(A,I0,A)") "Process ", globalMpiComm%rank, " could not be aborted."
    end if
  #:endif
    error stop

  end subroutine abortProgram


  !> Waits until all processes reach this point
  subroutine synchronizeAll()

  #:if WITH_MPI
    call mpifx_barrier(globalMpiComm)
  #:endif

  end subroutine synchronizeAll


  !> Stops the program if it has been started on more than one MPI process.
  !!
  !! Should be called by purely serial programs right after initGlobalEnv(). It is a no-op in
  !! non-MPI builds.
  !!
  !! Note: this routine must be called collectively by all processes.
  !!
  subroutine ensureSerialRun()

  #:if WITH_MPI
    if (globalMpiComm%size == 1) return
    if (globalMpiComm%lead) then
      write(stdOut0, '(1a)') 'ERROR!'
      write(stdOut0, '(a,i0,a)') '-> This is serial code, but it was invoked on ',&
          & globalMpiComm%size, ' MPI processes'
      flush(stdOut0)
    end if
    call synchronizeAll()
    call abortProgram()
  #:endif

  end subroutine ensureSerialRun


end module dftbp_common_globalenv
