!--------------------------------------------------------------------------------------------------!
!  DFTB+: general package for performing fast atomistic simulations                                !
!  Copyright (C) 2006 - 2026  DFTB+ developers group                                               !
!                                                                                                  !
!  See the LICENSE file for terms of usage and distribution.                                       !
!--------------------------------------------------------------------------------------------------!

#:include "fortuno_serial.fypp"

module test_common_timer
  use fortuno_serial, only : suite => serial_suite_item, test_list
  use dftbp_common_accuracy, only : dp
  use dftbp_common_timer, only : TTimer
  $:FORTUNO_SERIAL_IMPORTS()
  implicit none (type, external)

  private
  public :: tests

contains


  !> CPU and wall clock times are returned in double precision, so that the times of long runs keep
  !! their resolution
  $:TEST("doublePrecisionTimes")
    type(TTimer) :: timer

    call timer%start()
    call timer%stop()
    @:ASSERT(precision(timer%getCpuTime()) >= precision(1.0_dp))
    @:ASSERT(precision(timer%getWallClockTime()) >= precision(1.0_dp))
  $:END_TEST()


  !> The wall clock time resolves intervals well below a millisecond, as the system clock with 64
  !! bit counts does (a default integer count runs at 1 kHz with gfortran)
  $:TEST("subMillisecondWallClock")
    integer, parameter :: maxTries = 1000000, nNonZero = 10
    type(TTimer) :: timer
    real(dp) :: wallTime, minWallTime
    integer :: iTry, iNonZero

    ! Smallest non-zero time measured between back to back start and stop calls
    minWallTime = huge(1.0_dp)
    iNonZero = 0
    do iTry = 1, maxTries
      call timer%start()
      call timer%stop()
      wallTime = timer%getWallClockTime()
      if (wallTime > 0.0_dp) then
        minWallTime = min(minWallTime, wallTime)
        iNonZero = iNonZero + 1
        if (iNonZero == nNonZero) exit
      end if
    end do
    @:ASSERT(minWallTime < 0.5e-3_dp)
  $:END_TEST()


  function tests()
    type(test_list) :: tests

    tests = test_list([&
        suite("timer", test_list([&
            $:TEST_ITEMS()
        ]))&
    ])
    $:STOP_ON_MISSING_TEST_ITEMS()

  end function tests

end module test_common_timer
