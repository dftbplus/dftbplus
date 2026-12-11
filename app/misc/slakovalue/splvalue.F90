!--------------------------------------------------------------------------------------------------!
!  DFTB+: general package for performing fast atomistic simulations                                !
!  Copyright (C) 2006 - 2026  DFTB+ developers group                                               !
!                                                                                                  !
!  See the LICENSE file for terms of usage and distribution.                                       !
!--------------------------------------------------------------------------------------------------!

#:include 'common.fypp'

!> Reads a spline repulsive from an SK-table and returns its value and its first
!! and second derivatives.
program splvalue
  use dftbp_common_environment, only : destructProgramEnv, ensureSerialRun, initProgramEnv,&
      & TGroupEnv, TLocalEnv
  use dftbp_common_accuracy, only : dp, lc
  use dftbp_common_file, only : closeFile, openFile, TFileDescr
  use dftbp_dftb_repulsive_splinerep, only : TSplineRep, TSplineRep_init, TSplineRepInp
  use dftbp_io_message, only : error
  use dftbp_type_oldskdata, only : readsplinerep
  implicit none (type, external)

  type(TGroupEnv) :: env

  call initProgramEnv(env)
  call ensureSerialRun(env)
  call main_(env%TLocalEnv)
  call destructProgramEnv(env)

contains

  !> Main driving routine
  subroutine main_(env)

    !> Environment
    type(TLocalEnv), intent(in) :: env

    character(*), parameter :: fname = "test.skf"
    character(lc) :: arg
    type(TSplineRepInp) :: splineRepInp
    type(TSplineRep) :: splineRep
    type(TFileDescr) :: fp
    integer :: iostat, ii, npoint
    real(dp), parameter :: rstart = 0.01_dp, dr = 0.01_dp
    real(dp) :: rr, energy, dEnergy, d2Energy

    if (command_argument_count() /= 1) then
      call error("Wrong number of arguments. Use 'splvalue -h' to obtain help.")
    end if
    call get_command_argument(1, arg)
    if (arg == "-h" .or. arg == "--help") then
      write(env%stdOut, "(A)") &
          & "Usage: splvalue [ options ] skfile",&
          & "",&
          & "Reads an SK-file, extracts the spline repulsive from it and prints &
          &its value", &
          & "and the first and second derivatives up to the repulsive cutoff. &
          &Output values",&
          & "are given in atomic units with Hartree as energy unit."
      return
    end if

    call openFile(fp, arg, mode="r", ioStat=iostat)
    if (iostat /= 0) then
      call error("Unable to open file '" // trim(fname) // "'")
    end if
    call readsplinerep(fp%unit, fname, splineRepInp)
    call closeFile(fp)

    call TSplineRep_init(splineRep, splineRepInp)
    npoint = floor((splineRepInp%cutoff - rstart) / dr) + 1
    do ii = 0, npoint
      rr = rstart + real(ii, dp) * dr
      call splineRep%getValue(rr, energy=energy, dEnergy=dEnergy, d2Energy=d2Energy)
      write(env%stdOut, "(4E23.15)") rr, energy, dEnergy, d2Energy
    end do

  end subroutine main_

end program splvalue
