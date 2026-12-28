!--------------------------------------------------------------------------------------------------!
!  DFTB+: general package for performing fast atomistic simulations                                !
!  Copyright (C) 2006 - 2026  DFTB+ developers group                                               !
!                                                                                                  !
!  See the LICENSE file for terms of usage and distribution.                                       !
!--------------------------------------------------------------------------------------------------!

#:include 'common.fypp'
#:include 'error.fypp'

program setupgeom
  use dftbp_common_environment, only : TEnvironment, TEnvironment_init
  use dftbp_common_exceptions, only : reportExc, TDownFrame, TException,&
      & TExceptionFrame
  use transporttools_inputdata, only : TInputData
  use transporttools_parser, only : parseHsdInput
  use dftbp_common_globalenv, only : destructGlobalEnv, ensureSerialRun, initGlobalEnv
  use dftbp_common_release, only : releaseYear
  use dftbp_io_formatout, only : printDftbHeader
  implicit none (type, external)

  type(TException), allocatable :: exc
  integer :: stdOut, exitCode

  call initGlobalEnv(stdOut=stdOut)
  call ensureSerialRun()
  frameGuard: block
    type(TDownFrame) :: downFrame
    call runProgram(downFrame)
    @:FEXCEPT_CATCH(downFrame, exc)
  end block frameGuard
  call reportExc(exc, stdOut, exitCode)
  call destructGlobalEnv()
  if (exitCode /= 0) stop exitCode, quiet=.true.

contains


  !> Driver routine, running within the guarding exception frame
  subroutine runProgram(upFrame)

    !> Exception frame
    class(TExceptionFrame), intent(inout) :: upFrame

    type(TEnvironment) :: env
    type(TInputData), allocatable :: input
    type(TDownFrame) :: downFrame

    @:FEXCEPT_INIT_UP_FRAME(upFrame)

    call TEnvironment_init(env)
    call printDftbHeader(env%stdOut, '(setupgeom)', releaseYear)
    allocate(input)
    call parseHsdInput(downFrame, env, input)
    @:FEXCEPT_PROPAGATE(downFrame, upFrame)
    deallocate(input)

    call env%destruct()

  end subroutine runProgram

end program setupgeom
