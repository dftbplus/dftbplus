!--------------------------------------------------------------------------------------------------!
!  DFTB+: general package for performing fast atomistic simulations                                !
!  Copyright (C) 2006 - 2026  DFTB+ developers group                                               !
!                                                                                                  !
!  See the LICENSE file for terms of usage and distribution.                                       !
!--------------------------------------------------------------------------------------------------!

!> Types for electronic solution of hamiltonian
module dftbp_elecsolvers_elecsolvertypes
  implicit none (type, external)

  private
  public :: electronicSolverTypes


  !> Namespace for possible electronic solver methods
  type :: TElecSolverTypesEnum

    ! Non-initialised solver
    integer :: none = 0

    ! lapack/scalapack solvers
    integer :: qr = 1
    integer :: divideandconquer = 2
    integer :: relativelyrobust = 3

    ! either provided by elsi or included standalone
    integer :: elpa = 4

    ! elsi provided solvers
    integer :: omm = 5
    integer :: pexsi = 6
    integer :: unused1 = 7
    integer :: unused2 = 8
    integer :: ntpoly = 9
    integer :: elpadm = 10

    ! transport related
    integer :: gf = 11
    integer :: onlyTransport = 12

    ! GPU accelerated solvers using MAGMA
    integer :: magmaGvd = 13

    !> Dense eigensolver on one NVIDIA GPU (cuSOLVER)
    integer :: cuSolver = 14

  end type TElecSolverTypesEnum


  !> Actual values for elecSolverTypes.
  type(TElecSolverTypesEnum), parameter :: electronicSolverTypes = TElecSolverTypesEnum()


end module dftbp_elecsolvers_elecsolvertypes
