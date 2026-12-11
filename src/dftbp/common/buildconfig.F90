!--------------------------------------------------------------------------------------------------!
!  DFTB+: general package for performing fast atomistic simulations                                !
!  Copyright (C) 2006 - 2026  DFTB+ developers group                                               !
!                                                                                                  !
!  See the LICENSE file for terms of usage and distribution.                                       !
!--------------------------------------------------------------------------------------------------!

#:include 'common.fypp'

!> Build configuration (features enabled at configuration time).
module dftbp_common_buildconfig
  implicit none (type, external)

  private
  public :: withMpi, withScalapack, withMbd
  public :: instanceSafeBuild


  !> Whether code was compiled with MPI support
  logical, parameter :: withMpi = ${FORTRAN_LOGICAL(WITH_MPI)}$

  !> Whether code was compiled with Scalapack
  logical, parameter :: withScalapack = ${FORTRAN_LOGICAL(WITH_SCALAPACK)}$

  !> Whether code was compiled with many-body dispersion support
  logical, parameter :: withMbd = ${FORTRAN_LOGICAL(WITH_MBD)}$

  !> Whether the code had been built with instance safe components only
  logical, parameter :: instanceSafeBuild = ${FORTRAN_LOGICAL(INSTANCE_SAFE_BUILD)}$

end module dftbp_common_buildconfig
