!--------------------------------------------------------------------------------------------------!
!  DFTB+: general package for performing fast atomistic simulations                                !
!  Copyright (C) 2006 - 2026  DFTB+ developers group                                               !
!                                                                                                  !
!  See the LICENSE file for terms of usage and distribution.                                       !
!--------------------------------------------------------------------------------------------------!

#:include 'common.fypp'
#:include 'error.fypp'

program dftbplus
  use dftbp_common_environment, only : TEnvironment, TEnvironment_init
  use dftbp_common_exceptions, only : syncReportExc, TDownFrame, TException,&
      & TOptMpiDownFrame, TOptMpiExceptionFrame
  use dftbp_common_globalenv, only : destructGlobalEnv, globalOptMpiComm, initGlobalEnv
  use dftbp_common_optmpicomm, only : TOptMpiComm
  use dftbp_common_release, only : releaseName, releaseYear
  use dftbp_dftbplus_hsdhelpers, only : parseHsdInput
  use dftbp_dftbplus_initprogram, only : TDftbPlusMain
  use dftbp_dftbplus_inputdata, only : TInputData
  use dftbp_dftbplus_main, only : runDftbPlus
  use dftbp_io_formatout, only : printDftbHeader
#:if WITH_MAGMA
  use dftbp_extlibs_magma, only : magmaf_finalize
#:endif
  implicit none (type, external)

  type(TException), allocatable :: exc
  integer :: stdOut, exitCode

  call initGlobalEnv(stdOut=stdOut)
  frameGuard: block
    type(TOptMpiDownFrame) :: downFrame
    call runProgram(downFrame, globalOptMpiComm, stdOut)
    @:FEXCEPT_OPTMPI_CATCH(downFrame, exc)
  end block frameGuard
  call syncReportExc(exc, stdOut, exitCode)
  call destructGlobalEnv()
  if (exitCode /= 0) stop exitCode, quiet=.true.

contains

  !> Driver routine, running within the guarding exception frame
  subroutine runProgram(upFrame, optComm, stdOut)

    !> Exception frame
    class(TOptMpiExceptionFrame), intent(inout) :: upFrame

    !> Wrapped communicator for collective MPI routines (empty without MPI-support)
    type(TOptMpiComm), intent(in) :: optComm

    !> Standard output unit
    integer, intent(in) :: stdOut

    type(TDownFrame) :: serialDownFrame
    type(TEnvironment) :: env
    type(TInputData), allocatable :: input
    type(TDftbPlusMain), allocatable, target :: main

    @:FEXCEPT_OPTMPI_INIT_UP_FRAME(upFrame, optComm%mpiComm%comm)

    call TEnvironment_init(env, stdOut=stdOut)
    call printDftbHeader(env%stdOut, releaseName, releaseYear)
    allocate(input)
    ! parseHSdInput is serial and does not communicate
    call parseHsdInput(serialDownFrame, env, input)
    @:FEXCEPT_OPTMPI_SYNC_PROPAGATE_FROM_SERIAL(serialDownFrame, upFrame)
    
    allocate(main)
    call main%initProgramVariables(input, env)
    deallocate(input)
    call runDftbPlus(main, env)
    call main%destructProgramVariables()
    deallocate(main)
  #:if WITH_MAGMA
    call magmaf_finalize()
  #:endif
    call env%destruct()
  end subroutine runProgram

end program dftbplus
