!--------------------------------------------------------------------------------------------------!
!  DFTB+: general package for performing fast atomistic simulations                                !
!  Copyright (C) 2006 - 2026  DFTB+ developers group                                               !
!                                                                                                  !
!  See the LICENSE file for terms of usage and distribution.                                       !
!--------------------------------------------------------------------------------------------------!

#:include "common.fypp"
#:include "fexcept_optmpi.fypp"

!> Exports the entities used from the FExcept library
!!
!! Types are renamed to match the DFTB+ type naming convention. Note, that this might result in
!! compiler error messages with mismatching type names, if the original name is mentioned.As the
!! renaming is systematic, it is straightforward to translate those names into the customized ones.
!!
!! TOptMpiExceptionFrame and TOptMpiDownFrame are the frames for code with optional MPI parallelism
!! (compiled both with and without MPI). They should be used together with the FEXCEPT_OPTMPI_*
!! macros. TExceptionFrame and TDownFrame are the frames for serial (rank-local) code.
!! TMpiExceptionFrame and TMpiDownFrame (MPI builds only) are the frames for code which is only
!! compiled with MPI. They should be used together with the FEXCEPT_MPI_* macros.
!!
!! Note: This module should only be imported by dftbp_common_exceptions, which re-exports these
!! entities. All other DFTB+ code should use dftbp_common_exceptions instead of this module.
!!
module dftbp_extlibs_fexcept
  use ${FEXCEPT_OPTMPI_MODULE}$, only :&
      & TDownFrame => ${FEXCEPT_DOWN_FRAME_TYPE}$,&
      & TError => error_t,&
      & TException => exception_t,&
      & TExceptionFrame => exception_frame_t,&
      & TGeneralError => general_error_t,&
      & TOptMpiDownFrame => ${FEXCEPT_OPTMPI_DOWN_FRAME_TYPE}$,&
      & TOptMpiExceptionFrame => optmpi_exception_frame_t,&
      & TPeerRequest => peer_request_t,&
      & TStopRequest => stop_request_t
#:if WITH_MPI
  use fexcept_mpi, only :&
      & TMpiExceptionFrame => mpi_exception_frame_t,&
      & TMpiDownFrame => ${FEXCEPT_MPI_DOWN_FRAME_TYPE}$
#:endif
  implicit none (type, external)

end module dftbp_extlibs_fexcept
