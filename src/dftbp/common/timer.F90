!--------------------------------------------------------------------------------------------------!
!  DFTB+: general package for performing fast atomistic simulations                                !
!  Copyright (C) 2006 - 2026  DFTB+ developers group                                               !
!                                                                                                  !
!  See the LICENSE file for terms of usage and distribution.                                       !
!--------------------------------------------------------------------------------------------------!

!> Time stages in the code
module dftbp_common_timer
  use, intrinsic :: iso_fortran_env, only : int64
  use dftbp_common_accuracy, only : dp
  implicit none (type, external)

  private
  public :: TTimer

  !> Simple timer object
  !!
  !! The clock counts are 64 bit integers and the times double precision, so that the count does not
  !! wrap and the times keep their resolution during long runs.
  type :: TTimer
    private
    real(dp) :: startTime = 0.0_dp
    real(dp) :: endTime = -1.0_dp
    integer(int64) :: startCount = 0_int64
    integer(int64) :: endCount = -1_int64
    integer(int64) :: countRate = 1_int64
  contains
    procedure :: start
    procedure :: stop => stopTimer
    procedure :: getCpuTime
    procedure :: getWallClockTime
    procedure :: writeTimes
  end type TTimer

contains

  !> Starts the timer.
  subroutine start(this)

    !> Instance.
    class(TTimer), intent(inout)   :: this

    call cpu_time(this%startTime)
    call system_clock(count=this%startCount, count_rate=this%countRate)

  end subroutine start


  !> Stops the timer.
  subroutine stopTimer(this)

    !> Instance.
    class(TTimer), intent(inout) :: this

    call cpu_time(this%endTime)
    call system_clock(count=this%endCount)

  end subroutine stopTimer


  !> Returns the measured CPU time
  function getCpuTime(this) result(cpuTime)

    !> Instance.
    class(TTimer), intent(in) :: this

    !> Cpu time evolved between the last start() and stop() calls.
    real(dp) :: cpuTime

    real(dp) :: endTime

    if (this%endTime < 0.0_dp) then
      call cpu_time(endTime)
    else
      endTime = this%endTime
    end if
    cpuTime = endTime - this%startTime

  end function getCpuTime


  !> Returns the measured wall clock time.
  function getWallClockTime(this) result(wallClockTime)

    !> Instance.
    class(TTimer), intent(in) :: this

    !> Wall clock time evolved between the last start() and stop() calls.
    real(dp) :: wallClockTime

    integer(int64) :: endCount

    if (this%endCount < 0_int64) then
      call system_clock(count=endCount)
    else
      endCount = this%endCount
    end if
    if (this%countRate == 0_int64) then
      wallClockTime = 0.0_dp
    else
      wallClockTime = real(endCount - this%startCount, dp) / real(this%countRate, dp)
    end if

  end function getWallClockTime


  !> Writes the current measured times.
  subroutine writeTimes(this, msg, output, node)

    !> Instance.
    class(TTimer), intent(in) :: this

    !> Message to print along the timings
    character(*), intent(in) :: msg

    !> Output unit to write the times into
    integer, intent(in) :: output

    !> Node information (default: no node information is printed)
    integer, intent(in), optional :: node

    if (present(node)) then
      write(output, "(A,1X,I5.5,A,1X,A,T48,A,1X,F8.2,5X,A,1X,F8.2)") 'NODE', node, '|TIME',&
          & trim(msg), 'CPU:', this%getCpuTime(), 'WALL:', this%getWallClockTime()
    else
      write(output, "(A,1X,A,T48,A,1X,F8.2,5X,A,1X,F8.2)") 'TIME', trim(msg), 'CPU:',&
          & this%getCpuTime(), 'WALL:', this%getWallClockTime()
    end if

  end subroutine writeTimes


end module dftbp_common_timer
