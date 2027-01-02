!--------------------------------------------------------------------------------------------------!
!  DFTB+: general package for performing fast atomistic simulations                                !
!  Copyright (C) 2006 - 2026  DFTB+ developers group                                               !
!                                                                                                  !
!  See the LICENSE file for terms of usage and distribution.                                       !
!--------------------------------------------------------------------------------------------------!

#:include 'common.fypp'

program setupgeom
  use dftbp_common_environment, only : destructProgramEnv, ensureSerialRun, initProgramEnv,&
      & TGroupEnv, TLocalEnv
  use transporttools_inputdata, only : TInputData
  use transporttools_parser, only : parseHsdInput
  use dftbp_common_release, only : releaseYear
  use dftbp_io_formatout, only : printDftbHeader
  implicit none (type, external)

  type(TGroupEnv) :: env

  call initProgramEnv(env)
  call ensureSerialRun(env)
  call main_(env%TLocalEnv)
  call destructProgramEnv(env)

contains

  !> Main driving routine
  subroutine main_(env)

    !> Environment
    type(TLocalEnv), intent(in) :: env

    type(TInputData), allocatable :: input

    call printDftbHeader(env%stdOut, '(setupgeom)', releaseYear)
    allocate(input)
    call parseHsdInput(env, input)
    deallocate(input)

  end subroutine main_

end program setupgeom
