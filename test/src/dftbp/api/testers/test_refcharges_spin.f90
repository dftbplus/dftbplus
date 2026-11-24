!--------------------------------------------------------------------------------------------------!
!  DFTB+: general package for performing fast atomistic simulations                                !
!  Copyright (C) 2006 - 2026  DFTB+ developers group                                               !
!                                                                                                  !
!  See the LICENSE file for terms of usage and distribution.                                       !
!--------------------------------------------------------------------------------------------------!

!> Reference charges set through the API for a collinear spin polarised system (hydrogen chain with
!! an unpaired electron): setting the reference charges the instance already holds must not change
!! the result. The number of SCC iterations is limited (without requiring convergence), so the
!! result also depends on the state of the charge mixer.
program test_refcharges_spin
  use dftbplus, only : getDftbPlusApiVersion, getDftbPlusBuild, TDftbPlus, TDftbPlus_init,&
      & TDftbPlusInput
  ! Only needed for the internal test system
  use testhelpers, only : writeAutotestTag
  implicit none (type, external)

  integer, parameter :: dp = kind(1.0d0)

  !> Tolerance of the comparison between the results with and without setting the reference charges
  real(dp), parameter :: tolerance = 1.0e-10_dp

  call main_()

contains

  !! Main test routine
  !!
  !! All non-constant variables must be defined here to ensure that they are all explicitely
  !! deallocated before the program finishes (avoiding residual memory that tools like valgrind
  !! notice).
  !!
  subroutine main_()

    real(dp) :: merminEnergy, merminEnergySet
    real(dp), allocatable :: grossCharges(:), grossChargesSet(:)

    character(:), allocatable :: DftbVersion
    integer :: major, minor, patch

    call getDftbPlusBuild(DftbVersion)
    write(*,*)'DFTB+ build: ' // "'" // trim(DftbVersion) // "'"
    call getDftbPlusApiVersion(major, minor, patch)
    write(*,"(1X,A,1X,I0,'.',I0,'.',I0)")'API version:', major, minor, patch

    call evaluate_(.false., merminEnergy, grossCharges)
    call evaluate_(.true., merminEnergySet, grossChargesSet)

    print "(A,F18.12)", 'Mermin energy:', merminEnergy
    print "(A,F18.12)", 'Mermin energy, reference charges set:', merminEnergySet
    print "(A,5F15.10)", 'Gross charges:', grossCharges
    print "(A,5F15.10)", 'Gross charges, reference charges set:', grossChargesSet

    if (abs(merminEnergySet - merminEnergy) > tolerance&
        & .or. any(abs(grossChargesSet - grossCharges) > tolerance)) then
      error stop "Setting the unchanged reference charges changed the result"
    end if

    ! Write file for internal test system
    call writeAutotestTag(merminEnergy=merminEnergySet, grossCharges=grossChargesSet)

  end subroutine main_


  !! Energy and gross charges of a new instance, optionally after setting its own reference charges
  subroutine evaluate_(isRefChargesSet, merminEnergy, grossCharges)

    !> Whether the reference charges of the instance are set again before the evaluation
    logical, intent(in) :: isRefChargesSet

    !> Mermin free energy
    real(dp), intent(out) :: merminEnergy

    !> Gross atomic charges
    real(dp), allocatable, intent(out) :: grossCharges(:)

    type(TDftbPlus), allocatable :: dftbp
    type(TDftbPlusInput), allocatable :: input
    real(dp), allocatable :: refCharges(:)

    allocate(dftbp)
    allocate(input)
    call TDftbPlus_init(dftbp)
    call dftbp%getInputFromFile("dftb_in.hsd", input)
    call dftbp%setupCalculator(input)

    if (isRefChargesSet) then
      allocate(refCharges(dftbp%nrOfAtoms()))
      call dftbp%getRefCharges(refCharges)
      call dftbp%setRefCharges(refCharges)
    end if

    call dftbp%getEnergy(merminEnergy)
    allocate(grossCharges(dftbp%nrOfAtoms()))
    call dftbp%getGrossCharges(grossCharges)

    ! Deallocating the instance to trigger its finalizer, so that the next one can be initialised
    deallocate(dftbp)
    deallocate(input)

  end subroutine evaluate_

end program test_refcharges_spin
