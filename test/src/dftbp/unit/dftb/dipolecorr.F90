!--------------------------------------------------------------------------------------------------!
!  DFTB+: general package for performing fast atomistic simulations                                !
!  Copyright (C) 2006 - 2026  DFTB+ developers group                                               !
!                                                                                                  !
!  See the LICENSE file for terms of usage and distribution.                                       !
!--------------------------------------------------------------------------------------------------!

#:include "fortuno_serial.fypp"

!> Tests of the dipole correction for slabs: the cells it accepts and refuses
module test_dftb_dipolecorr
  use fortuno_serial, only : suite => serial_suite_item, test_list
  use dftbp_common_accuracy, only : dp
  use dftbp_common_status, only : TStatus
  use dftbp_dftb_dipolecorr, only : ensureCorrRequirements, TDipoleCorr, TDipoleCorr_init,&
      & TDipoleCorrInput
  $:FORTUNO_SERIAL_IMPORTS()
  implicit none (type, external)

  private
  public :: tests

  !> Slab cell: the third lattice vector is the slab normal (along z), the others lie in the plane
  real(dp), parameter :: slabCell(3, 3) = reshape([&
      & 10.0_dp, 0.0_dp, 0.0_dp,&
      & 0.0_dp, 11.0_dp, 0.0_dp,&
      & 0.0_dp, 0.0_dp, 12.0_dp], [3, 3])

contains


  $:TEST("acceptsSlabCell")
    type(TDipoleCorrInput) :: input
    type(TStatus) :: errStatus

    call ensureCorrRequirements(input, errStatus, latVecs=slabCell)
    @:ASSERT(.not. errStatus%hasError())
  $:END_TEST()


  !> The slab normal may be any of the lattice vectors, here the first one
  $:TEST("acceptsNormalAsFirstVector")
    type(TDipoleCorrInput) :: input
    type(TStatus) :: errStatus

    input%iNormalVec = 1
    call ensureCorrRequirements(input, errStatus, latVecs=slabCell(:, [3, 1, 2]))
    @:ASSERT(.not. errStatus%hasError())
  $:END_TEST()


  $:TEST("refusesInPlaneVectorWithZComponent")
    type(TDipoleCorrInput) :: input
    type(TStatus) :: errStatus
    real(dp) :: latVecs(3, 3)

    latVecs(:,:) = slabCell
    latVecs(3, 1) = 0.5_dp
    call ensureCorrRequirements(input, errStatus, latVecs=latVecs)
    @:ASSERT(errStatus%hasError())
  $:END_TEST()


  $:TEST("refusesTiltedNormalVector")
    type(TDipoleCorrInput) :: input
    type(TStatus) :: errStatus
    real(dp) :: latVecs(3, 3)

    latVecs(:,:) = slabCell
    latVecs(1, 3) = 0.3_dp
    call ensureCorrRequirements(input, errStatus, latVecs=latVecs)
    @:ASSERT(errStatus%hasError())
  $:END_TEST()


  !> Changes of the lattice vectors during a run (geometry driver, API) are checked as well
  $:TEST("refusesLatticeUpdateWithInPlaneZComponent")
    type(TDipoleCorrInput) :: input
    type(TDipoleCorr) :: dipoleCorr
    type(TStatus) :: errStatus
    real(dp) :: latVecs(3, 3)

    call TDipoleCorr_init(dipoleCorr, input)
    call dipoleCorr%updateLatVecs(slabCell, errStatus)
    @:ASSERT(.not. errStatus%hasError())
    latVecs(:,:) = slabCell
    latVecs(3, 2) = 0.5_dp
    call dipoleCorr%updateLatVecs(latVecs, errStatus)
    @:ASSERT(errStatus%hasError())
  $:END_TEST()


  !> Returns the tests of this module
  function tests()
    type(test_list) :: tests

    tests = test_list([&
        suite("dipolecorr", test_list([&
            $:TEST_ITEMS()
        ]))&
    ])
    $:STOP_ON_MISSING_TEST_ITEMS()

  end function tests

end module test_dftb_dipolecorr
