!--------------------------------------------------------------------------------------------------!
!  DFTB+: general package for performing fast atomistic simulations                                !
!  Copyright (C) 2006 - 2026  DFTB+ developers group                                               !
!                                                                                                  !
!  See the LICENSE file for terms of usage and distribution.                                       !
!--------------------------------------------------------------------------------------------------!

!> Stress tensor of a slab with dipole correction (two water molecules in a periodic cell), checked
!! against the central finite differences of the total energy under strain
program test_dipolecorr_stress
  use dftbplus, only : getDftbPlusApiVersion, getDftbPlusBuild, TDftbPlus, TDftbPlus_init,&
      & TDftbPlusInput
  use dftbp_math_simplealgebra, only : determinant33
  ! Only needed for the internal test system
  use testhelpers, only : writeAutotestTag
  implicit none (type, external)

  integer, parameter :: dp = kind(1.0d0)

  !> Strain components (row, column) checked: those which keep the slab normal along z and the
  !! other lattice vectors in the xy-plane, as the dipole correction requires
  integer, parameter :: strainComps(2, 4) = reshape([1, 1, 2, 2, 3, 3, 1, 2], [2, 4])

  !> Strain of the central finite differences
  real(dp), parameter :: delta = 1.0e-4_dp

  !> Tolerance of the comparison between the stress and its finite differences (atomic units)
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

    real(dp) :: merminEnergy, stressTensor(3, 3), stressFd(3, 3)
    real(dp), allocatable :: coords(:,:), latVecs(:,:), gradients(:,:)
    real(dp) :: maxDiff
    integer :: iComp, ii, jj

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
    allocate(gradients(3, dftbp%nrOfAtoms()))
    call dftbp%getGradients(gradients)
    call dftbp%getStressTensor(stressTensor)
    call dftbp%getGeometry(coords, latVecs)
    call getStressFiniteDiffs_(dftbp, coords, latVecs, stressFd)

    print "(A,F15.10)", 'Obtained Mermin Energy:', merminEnergy
    print "(A)", 'Obtained stress tensor:'
    print "(3ES20.12)", stressTensor
    print "(A)", 'Finite differences of the energy (checked components, others zero):'
    print "(3ES20.12)", stressFd
    maxDiff = 0.0_dp
    do iComp = 1, size(strainComps, dim=2)
      ii = strainComps(1, iComp)
      jj = strainComps(2, iComp)
      maxDiff = max(maxDiff, abs(stressTensor(ii, jj) - stressFd(ii, jj)))
    end do
    print "(A,ES10.3)", 'Max. difference to the finite differences:', maxDiff

    if (maxDiff > tolerance) then
      error stop "Stress tensor differs from the finite differences of the energy"
    end if

    ! Write file for internal test system
    call writeAutotestTag(merminEnergy=merminEnergy, gradients=gradients,&
        & stressTensor=stressTensor)

  end subroutine main_


  !! Stress components as minus the central finite differences of the energy with respect to the
  !! strain, divided by the cell volume
  subroutine getStressFiniteDiffs_(dftbp, coords, latVecs, stressFd)

    !> Calculator
    type(TDftbPlus), intent(inout) :: dftbp

    !> Coordinates of the unstrained geometry
    real(dp), intent(in) :: coords(:,:)

    !> Lattice vectors of the unstrained geometry
    real(dp), intent(in) :: latVecs(:,:)

    !> Finite difference stress (only the checked components are set)
    real(dp), intent(out) :: stressFd(:,:)

    real(dp) :: deform(3, 3), energyPlus, energyMinus, cellVol
    integer :: iComp, ii, jj

    cellVol = abs(determinant33(latVecs))
    stressFd(:,:) = 0.0_dp
    do iComp = 1, size(strainComps, dim=2)
      ii = strainComps(1, iComp)
      jj = strainComps(2, iComp)
      deform(:,:) = 0.0_dp
      deform(ii, jj) = delta
      call dftbp%setGeometry(coords + matmul(deform, coords), latVecs + matmul(deform, latVecs))
      call dftbp%getEnergy(energyPlus)
      call dftbp%setGeometry(coords - matmul(deform, coords), latVecs - matmul(deform, latVecs))
      call dftbp%getEnergy(energyMinus)
      stressFd(ii, jj) = -(energyPlus - energyMinus) / (2.0_dp * delta * cellVol)
      stressFd(jj, ii) = stressFd(ii, jj)
    end do
    call dftbp%setGeometry(coords, latVecs)

  end subroutine getStressFiniteDiffs_

end program test_dipolecorr_stress
