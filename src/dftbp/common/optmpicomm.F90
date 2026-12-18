!--------------------------------------------------------------------------------------------------!
!  DFTB+: general package for performing fast atomistic simulations                                !
!  Copyright (C) 2006 - 2026  DFTB+ developers group                                               !
!                                                                                                  !
!  See the LICENSE file for terms of usage and distribution.                                       !
!--------------------------------------------------------------------------------------------------!

#:include 'common.fypp'

!> Contains a communicator wrapper, which exists both with and without MPI-support.
module dftbp_common_optmpicomm
#:if WITH_MPI
  use dftbp_extlibs_mpifx, only : mpifx_comm
#:endif
  implicit none (type, external)

  private
  public :: TOptMpiComm


  !> Wrapper around an MPI-communicator, which exists both with and without MPI-support.
  !!
  !! It allows collective routines (e.g. those receiving optional MPI exception frames) to have the
  !! same interface with and without MPI-support. Without MPI-support it does not contain any data.
  !!
  type :: TOptMpiComm
  #:if WITH_MPI
    !> The wrapped MPI-communicator
    type(mpifx_comm) :: mpiComm
  #:endif
  end type TOptMpiComm

end module dftbp_common_optmpicomm
