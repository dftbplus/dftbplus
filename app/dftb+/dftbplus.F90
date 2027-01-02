!--------------------------------------------------------------------------------------------------!
!  DFTB+: general package for performing fast atomistic simulations                                !
!  Copyright (C) 2006 - 2026  DFTB+ developers group                                               !
!                                                                                                  !
!  See the LICENSE file for terms of usage and distribution.                                       !
!--------------------------------------------------------------------------------------------------!

#:include 'common.fypp'

program dftbplus
  use dftbp_common_environment, only : destructProgramEnv, initProgramEnv, TGroupEnv
  use dftbp_common_release, only : releaseName, releaseYear
  use dftbp_dftbplus_hsdhelpers, only : parseHsdInput
  use dftbp_dftbplus_initprogram, only : TDftbPlusMain
  use dftbp_dftbplus_inputdata, only : TInputData
  use dftbp_dftbplus_main, only : runDftbPlus
#:if WITH_MAGMA
  use dftbp_extlibs_magma, only : magmaf_finalize
#:endif
  use dftbp_io_formatout, only : printDftbHeader
  implicit none (type, external)

  type(TGroupEnv) :: env
  type(TInputData), allocatable :: input
  type(TDftbPlusMain), allocatable, target :: main

  call initProgramEnv(env)
  call printDftbHeader(env%stdOut, releaseName, releaseYear)
  allocate(input)
  call parseHsdInput(env%TLocalEnv, input)
  allocate(main)
  call main%initProgramVariables(input, env)
  deallocate(input)
  call runDftbPlus(main, env)
  call main%destructProgramVariables()
  ! Releases various resources
  deallocate(main)
#:if WITH_MAGMA
  call magmaf_finalize()
#:endif
  call env%writeTimings()
  call destructProgramEnv(env)

end program dftbplus
