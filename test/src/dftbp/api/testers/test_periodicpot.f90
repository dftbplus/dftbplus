!--------------------------------------------------------------------------------------------------!
!  DFTB+: general package for performing fast atomistic simulations                                !
!  Copyright (C) 2006 - 2026  DFTB+ developers group                                               !
!                                                                                                  !
!  See the LICENSE file for terms of usage and distribution.                                       !
!--------------------------------------------------------------------------------------------------!

!> Electrostatic potential of the atomic charges and its gradient in a periodic cell (two water
!! molecules), the gradient checked against the finite differences of the potential
program test_periodicpot
  use dftbplus, only : getDftbPlusApiVersion, getDftbPlusBuild, TDftbPlus, TDftbPlus_init,&
      & TDftbPlusInput
  ! Only needed for the internal test system
  use testhelpers, only : writeAutotestTag
  implicit none (type, external)

  integer, parameter :: dp = kind(1.0d0)

  !> Points where the potential is evaluated (atomic units), away from the atoms
  real(dp), parameter :: locations(3, 3) = reshape([&
      & 3.0_dp, 4.0_dp, 5.0_dp,&
      & 12.0_dp, 9.0_dp, 17.0_dp,&
      & 6.0_dp, 15.0_dp, 20.0_dp], [3, 3])

  !> Step of the central finite differences (atomic units)
  real(dp), parameter :: delta = 1.0e-4_dp

  !> Tolerance of the comparison between the gradient and its finite differences
  real(dp), parameter :: tolerance = 1.0e-9_dp

  call main_()

contains

  !! Main test routine
  !!
  !! All non-constant variables must be defined here to ensure that they are all explicitely
  !! deallocated before the program finishes (avoiding residual memory that tools like valgrind
  !! notice).
  !!
  subroutine main_()

    type(TDftbPlus) :: dftbp
    type(TDftbPlusInput) :: input

    real(dp) :: merminEnergy
    real(dp), allocatable :: grossCharges(:)
    real(dp) :: potential(size(locations, dim=2)), potGrads(3, size(locations, dim=2))
    real(dp) :: potGradsFd(3, size(locations, dim=2))

    character(:), allocatable :: DftbVersion
    integer :: major, minor, patch

    call getDftbPlusBuild(DftbVersion)
    write(*,*)'DFTB+ build: ' // "'" // trim(DftbVersion) // "'"
    call getDftbPlusApiVersion(major, minor, patch)
    write(*,"(1X,A,1X,I0,'.',I0,'.',I0)")'API version:', major, minor, patch

    call TDftbPlus_init(dftbp)
    call dftbp%getInputFromFile("dftb_in.hsd", input)
    call dftbp%setupCalculator(input)

    call dftbp%getEnergy(merminEnergy)
    allocate(grossCharges(dftbp%nrOfAtoms()))
    call dftbp%getGrossCharges(grossCharges)
    call dftbp%getElStatPotential(potential, locations, potGrads)
    call getPotentialFiniteDiffs_(dftbp, potGradsFd)

    print "(A,F15.10)", 'Obtained Mermin Energy:', merminEnergy
    print "(A,3F15.10)", 'Obtained electrostatic potentials:', potential
    print "(A)", 'Obtained potential gradients:'
    print "(3ES20.12)", potGrads
    print "(A)", 'Finite differences of the potential:'
    print "(3ES20.12)", potGradsFd

    if (any(abs(potGrads - potGradsFd) > tolerance)) then
      error stop "Gradient of the electrostatic potential differs from its finite differences"
    end if

    ! Write file for internal test system
    call writeAutotestTag(merminEnergy=merminEnergy, grossCharges=grossCharges,&
        & potential=potential, potentialGradients=potGrads)

  end subroutine main_


  !! Central finite differences of the electrostatic potential at the locations
  subroutine getPotentialFiniteDiffs_(dftbp, potGradsFd)

    !> Calculator
    type(TDftbPlus), intent(inout) :: dftbp

    !> Finite difference gradients at each location
    real(dp), intent(out) :: potGradsFd(:,:)

    real(dp) :: shifted(3, size(locations, dim=2))
    real(dp) :: potPlus(size(locations, dim=2)), potMinus(size(locations, dim=2))
    integer :: iCart

    do iCart = 1, 3
      shifted(:,:) = locations
      shifted(iCart, :) = locations(iCart, :) + delta
      call dftbp%getElStatPotential(potPlus, shifted)
      shifted(iCart, :) = locations(iCart, :) - delta
      call dftbp%getElStatPotential(potMinus, shifted)
      potGradsFd(iCart, :) = (potPlus - potMinus) / (2.0_dp * delta)
    end do

  end subroutine getPotentialFiniteDiffs_

end program test_periodicpot
