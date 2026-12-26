!--------------------------------------------------------------------------------------------------!
!  DFTB+: general package for performing fast atomistic simulations                                !
!  Copyright (C) 2006 - 2026  DFTB+ developers group                                               !
!                                                                                                  !
!  See the LICENSE file for terms of usage and distribution.                                       !
!--------------------------------------------------------------------------------------------------!

#:include "common.fypp"
#:include "fortuno_mpi.fypp"

module test_mpi_commbinding
  use mpi_f08, only : MPI_COMM_WORLD
  use fortuno_mpi, only : test_list
  use dftbp_common_commbinding, only : TCommBinding
  use dftbp_common_environment, only : destructLibraryEnv, initLibraryEnv, TEnvPartition,&
      & TGroupEnv
  $:FORTUNO_MPI_IMPORTS()
  implicit none (type, external)

  private
  public :: tests

contains


  $:TEST("unbound")
    type(TGroupEnv) :: env
    type(TCommBinding) :: binding

    call initLibraryEnv(env, mpiComm=MPI_COMM_WORLD%mpi_val)

    @:CHECK(.not. binding%isBound())
    @:CHECK(.not. binding%isBoundTo(env%mpi%comm))
    call destructLibraryEnv(env)
  $:END_TEST()


  $:TEST("boundToLevel")
    type(TGroupEnv) :: env
    type(TEnvPartition) :: envPart
    type(TCommBinding) :: binding

    call initLibraryEnv(env, mpiComm=MPI_COMM_WORLD%mpi_val)
    call env%partition(1, envPart)
    call binding%bind(env%mpi%comm)

    @:CHECK(binding%isBound())
    @:CHECK(binding%isBoundTo(env%mpi%comm))
    ! Other levels have their own communicators (even if they contain the same ranks)
    @:CHECK(.not. binding%isBoundTo(envPart%group%mpi%comm))
    @:CHECK(.not. binding%isBoundTo(envPart%cross%mpi%comm))
    call envPart%destruct()
    call destructLibraryEnv(env)
  $:END_TEST()


  $:TEST("rebind")
    type(TGroupEnv) :: env
    type(TEnvPartition) :: envPart
    type(TCommBinding) :: binding

    call initLibraryEnv(env, mpiComm=MPI_COMM_WORLD%mpi_val)
    call env%partition(1, envPart)
    call binding%bind(env%mpi%comm)
    call binding%bind(envPart%group%mpi%comm)

    @:CHECK(binding%isBoundTo(envPart%group%mpi%comm))
    @:CHECK(.not. binding%isBoundTo(env%mpi%comm))
    call envPart%destruct()
    call destructLibraryEnv(env)
  $:END_TEST()


  !> Returns the tests from this module
  function tests()
    type(test_list) :: tests

    tests = test_list([&
        $:TEST_ITEMS()
    ])
    $:STOP_ON_MISSING_TEST_ITEMS()

  end function tests

end module test_mpi_commbinding
