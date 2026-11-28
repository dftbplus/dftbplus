!--------------------------------------------------------------------------------------------------!
!  DFTB+: general package for performing fast atomistic simulations                                !
!  Copyright (C) 2006 - 2026  DFTB+ developers group                                               !
!                                                                                                  !
!  See the LICENSE file for terms of usage and distribution.                                       !
!--------------------------------------------------------------------------------------------------!

#:include "fortuno_serial.fypp"

!> Tests of the DFT-D4 dispersion model
module test_dftb_dispdftd4
  use fortuno_serial, only : suite => serial_suite_item, test_list
  use dftbp_common_accuracy, only : dp
  use dftbp_dftb_coordnumber, only : cnType, getD3Radius, getElectronegativity
  use dftbp_dftb_dftd4param, only : getEeqChi, getEeqGam, getEeqKcn, getEeqRad, TDispDftD4Inp
  use dftbp_dftb_dispdftd4, only : TDispDftD4, TDispDftD4_init
  $:FORTUNO_SERIAL_IMPORTS()
  implicit none (type, external)

  private
  public :: tests

  !> Atomic numbers and names of the species of the tests
  integer, parameter :: izpTest(2) = [8, 1]
  character(len=1), parameter :: namesTest(2) = ["O", "H"]

contains


  !> With EEQ charges D4 does not depend on the SCC charges (its coordinate update may run at any
  !! time before its energy is used, e.g. while the eigenproblem is solved); with self-consistent
  !! charges it adds a potential to the hamiltonian and does
  $:TEST("chargeIndependence")
    type(TDispDftD4Inp) :: inp
    type(TDispDftD4) :: d4

    call getD4Input_(inp)
    call TDispDftD4_init(d4, inp, 3, namesTest)
    @:ASSERT(d4%isChargeIndependent())

    deallocate(inp%eeqInput)
    inp%selfConsistent = .true.
    call TDispDftD4_init(d4, inp, 3, namesTest)
    @:ASSERT(.not. d4%isChargeIndependent())
  $:END_TEST()


  function tests()
    type(test_list) :: tests

    tests = test_list([&
        suite("dispdftd4", test_list([&
            $:TEST_ITEMS()
        ]))&
    ])
    $:STOP_ON_MISSING_TEST_ITEMS()

  end function tests


  !> D4 input with EEQ charges for the species of the tests (damping parameters of a DFTB
  !! parametrisation, default cutoffs)
  subroutine getD4Input_(inp)

    !> Input
    type(TDispDftD4Inp), intent(out) :: inp

    inp%s6 = 1.0_dp
    inp%s8 = 0.95948085_dp
    inp%s9 = 1.0_dp
    inp%a1 = 0.38574991_dp
    inp%a2 = 4.80688534_dp
    inp%izp = izpTest
    inp%cnInput%cnType = cnType%cov
    inp%cnInput%rCutoff = 34.0_dp
    inp%cnInput%maxCN = 0.0_dp
    inp%cnInput%covRad = getD3Radius(namesTest)
    inp%cnInput%en = getElectronegativity(namesTest)
    allocate(inp%eeqInput)
    inp%eeqInput%nrChrg = 0.0_dp
    inp%eeqInput%chi = getEeqChi(izpTest)
    inp%eeqInput%gam = getEeqGam(izpTest)
    inp%eeqInput%kcn = getEeqKcn(izpTest)
    inp%eeqInput%rad = getEeqRad(izpTest)
    inp%eeqInput%cutoff = 40.0_dp
    inp%eeqInput%parEwald = 0.0_dp
    inp%eeqInput%tolEwald = 1.0e-9_dp
    inp%eeqInput%cnInput%cnType = cnType%erf
    inp%eeqInput%cnInput%rCutoff = 25.0_dp
    inp%eeqInput%cnInput%maxCN = 8.0_dp
    inp%eeqInput%cnInput%covRad = inp%cnInput%covRad
    inp%eeqInput%cnInput%en = [0.0_dp, 0.0_dp]

  end subroutine getD4Input_

end module test_dftb_dispdftd4
