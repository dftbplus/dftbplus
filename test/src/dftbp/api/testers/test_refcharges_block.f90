!--------------------------------------------------------------------------------------------------!
!  DFTB+: general package for performing fast atomistic simulations                                !
!  Copyright (C) 2006 - 2026  DFTB+ developers group                                               !
!                                                                                                  !
!  See the LICENSE file for terms of usage and distribution.                                       !
!--------------------------------------------------------------------------------------------------!

!> Reference charges set through the API for a DFTB+U system (hydrogen chain, orbital potential on
!! the s shell): setting shifted reference charges must give the same result as an input that
!! contains these reference charges (CustomisedOccupations). The number of SCC iterations is limited
!! (without requiring convergence), so the result also depends on the input charges of the first SCC
!! iteration, including the block (orbital-resolved) charges of DFTB+U.
program test_refcharges_block
  use dftbplus, only : getDftbPlusApiVersion, getDftbPlusBuild, TDftbPlus, TDftbPlus_init,&
      & TDftbPlusInput
  ! Only needed for the internal test system
  use testhelpers, only : writeAutotestTag
  implicit none (type, external)

  integer, parameter :: dp = kind(1.0d0)

  !> Tolerance of the comparison between the results with the reference charges set through the API
  !> and given in the input
  real(dp), parameter :: tolerance = 1.0e-10_dp

  !> Atoms whose reference charges are shifted and the shifts (zero in sum, as in
  !! dftb_in_refocc.hsd)
  integer, parameter :: shiftedAtoms(2) = [1, 3]
  real(dp), parameter :: shifts(2) = [0.1_dp, -0.1_dp]

  call main_()

contains

  !! Main test routine
  !!
  !! All non-constant variables must be defined here to ensure that they are all explicitely
  !! deallocated before the program finishes (avoiding residual memory that tools like valgrind
  !! notice).
  !!
  subroutine main_()

    real(dp) :: merminEnergyInput, merminEnergySet
    real(dp), allocatable :: refChargesInput(:), refChargesSet(:)
    real(dp), allocatable :: grossChargesInput(:), grossChargesSet(:)
    character(:), allocatable :: DftbVersion
    integer :: major, minor, patch

    call getDftbPlusBuild(DftbVersion)
    write(*,*)'DFTB+ build: ' // "'" // trim(DftbVersion) // "'"
    call getDftbPlusApiVersion(major, minor, patch)
    write(*,"(1X,A,1X,I0,'.',I0,'.',I0)")'API version:', major, minor, patch

    call evaluate_("dftb_in_refocc.hsd", .false., refChargesInput, merminEnergyInput,&
        & grossChargesInput)
    call evaluate_("dftb_in.hsd", .true., refChargesSet, merminEnergySet, grossChargesSet)

    print "(A,4F15.10)", 'Reference charges, input:', refChargesInput
    print "(A,4F15.10)", 'Reference charges, set:', refChargesSet
    print "(A,F18.12)", 'Mermin energy, input:', merminEnergyInput
    print "(A,F18.12)", 'Mermin energy, set:', merminEnergySet
    print "(A,4F15.10)", 'Gross charges, input:', grossChargesInput
    print "(A,4F15.10)", 'Gross charges, set:', grossChargesSet
    print "(A,2ES12.4)", 'Differences (energy, max. charge):', merminEnergySet - merminEnergyInput,&
        & maxval(abs(grossChargesSet - grossChargesInput))

    if (any(abs(refChargesSet - refChargesInput) > tolerance)) then
      error stop "Reference charges set through the API differ from those of the input"
    end if
    if (abs(merminEnergySet - merminEnergyInput) > tolerance&
        & .or. any(abs(grossChargesSet - grossChargesInput) > tolerance)) then
      error stop "Setting the reference charges gives a result different from the input"
    end if

    ! Write file for internal test system
    call writeAutotestTag(merminEnergy=merminEnergySet, grossCharges=grossChargesSet)

  end subroutine main_


  !! Reference charges, energy and gross charges of a new instance, optionally after shifting its
  !! reference charges through the API
  subroutine evaluate_(inputFile, isRefChargesShifted, refCharges, merminEnergy, grossCharges)

    !> Input file of the instance
    character(*), intent(in) :: inputFile

    !> Whether the reference charges of the instance are shifted before the evaluation
    logical, intent(in) :: isRefChargesShifted

    !> Reference charges of the evaluated instance
    real(dp), allocatable, intent(out) :: refCharges(:)

    !> Mermin free energy
    real(dp), intent(out) :: merminEnergy

    !> Gross atomic charges
    real(dp), allocatable, intent(out) :: grossCharges(:)

    type(TDftbPlus), allocatable :: dftbp
    type(TDftbPlusInput), allocatable :: input

    allocate(dftbp)
    allocate(input)
    call TDftbPlus_init(dftbp)
    call dftbp%getInputFromFile(inputFile, input)
    call dftbp%setupCalculator(input)

    allocate(refCharges(dftbp%nrOfAtoms()))
    call dftbp%getRefCharges(refCharges)
    if (isRefChargesShifted) then
      refCharges(shiftedAtoms) = refCharges(shiftedAtoms) + shifts
      call dftbp%setRefCharges(refCharges)
      call dftbp%getRefCharges(refCharges)
    end if
    call dftbp%getEnergy(merminEnergy)
    allocate(grossCharges(dftbp%nrOfAtoms()))
    call dftbp%getGrossCharges(grossCharges)

    ! Deallocating the instance to trigger its finalizer, so that the next one can be initialised
    deallocate(dftbp)
    deallocate(input)

  end subroutine evaluate_

end program test_refcharges_block
