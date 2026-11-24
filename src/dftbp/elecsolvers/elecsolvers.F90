!--------------------------------------------------------------------------------------------------!
!  DFTB+: general package for performing fast atomistic simulations                                !
!  Copyright (C) 2006 - 2026  DFTB+ developers group                                               !
!                                                                                                  !
!  See the LICENSE file for terms of usage and distribution.                                       !
!--------------------------------------------------------------------------------------------------!

#:include 'common.fypp'

!> Contains computer environment settings
module dftbp_elecsolvers_elecsolvers
  use dftbp_common_accuracy, only : dp, lc
  use dftbp_elecsolvers_cusolver, only : TCuSolver, TCuSolverInp
  use dftbp_elecsolvers_elecsolvertypes, only : electronicSolverTypes
  use dftbp_elecsolvers_elpa, only : TElpa, TElpaInp
  use dftbp_elecsolvers_elsisolver, only : TElsiSolver, TElsiSolverInp
  use dftbp_elecsolvers_partialdiag, only : TPartialDiag
  use dftbp_extlibs_elpa, only : withElpa
  use dftbp_extlibs_elsiiface, only: withElsi
  implicit none (type, external)

  private
  public :: TElectronicSolverInp, TElectronicSolver, TElectronicSolver_init, TElsiSolverInp
  public :: electronicSolverTypes, providesEigenvalues


  !> Input for electronic/eigen solver block
  type :: TElectronicSolverInp

    !> Solver type
    integer :: iSolver

    !> Input for the ELSI solver
    type(TElsiSolverInp), allocatable :: elsi

    !> Input for the ELPA solver
    type(TElpaInp), allocatable :: elpa

    !> Input for the cuSOLVER eigensolver
    type(TCuSolverInp), allocatable :: cuSolver

  end type TElectronicSolverInp


  !> Eigensolver state and settings
  type :: TElectronicSolver
    private

    !> Electronic solver number
    integer, public :: iSolver = electronicSolverTypes%none

    !> Whether it is an ELSI solver
    logical, public :: isElsiSolver = .false.

    !> Whether we use ELPA without ELSI
    logical, public :: isElpaStandalone

    !> Whether the solver provides eigenvalues
    logical, public :: providesEigenvals = .false.

    !> Whether the solver provides a band energy (sum of the eigenvalues)
    logical, public :: providesBandEnergy = .false.

    !> Whether the solver provides the TS term for electrons
    logical, public :: providesElectronEntropy = .false.

    !> Whether the solver provides electronic free energy (or is consistent with its evaluation)
    logical, public :: providesFreeEnergy = .false.

    !> Whether the solver provides the electron chemical potential (or is consistent with its
    !> evaluation or it being suplied externally)
    logical, public :: elecChemPotAvailable = .false.

    !> Data for ELSI solvers
    type(TElsiSolver), public, allocatable :: elsi

    !> Data for ELPA solver
    type(TElpa), public, allocatable :: elpa

    !> State counting, if only a part of the spectrum is being calculated
    type(TPartialDiag), public :: partialDiag

    !> cuSOLVER eigensolver
    type(TCuSolver), public, allocatable :: cuSolver

    !> Are Choleskii factors already available for the overlap matrix
    logical, public, allocatable :: hasCholesky(:)

    !> Buffer for storing real overlap matrices between calls
    real(dp), allocatable :: choleskyBufferReal(:,:,:)

    !> Buffer for storing complex overlap matrices between calls
    complex(dp), allocatable :: choleskyBufferCmplx(:,:,:)

    !> Number of buffered overlap matrices
    integer :: nCholesky = 0

  contains
    procedure :: getSolverName => TElectronicSolver_getSolverName
    procedure :: reset => TElectronicSolver_reset
    procedure :: setNState => TElectronicSolver_setNState
    procedure, private :: getCholeskyReal => TElectronicSolver_getCholeskyReal
    procedure, private :: getCholeskyCmplx => TElectronicSolver_getCholeskyCmplx
    procedure, private :: storeCholeskyReal => TElectronicSolver_storeCholeskyReal
    procedure, private :: storeCholeskyCmplx => TElectronicSolver_storeCholeskyCmplx
    generic :: storeCholesky => storeCholeskyReal, storeCholeskyCmplx
    generic :: getCholesky => getCholeskyReal, getCholeskyCmplx
    procedure :: updateElectronicTemp => TElectronicSolver_updateElectronicTemp
    procedure :: isGpuResident => TElectronicSolver_isGpuResident
    procedure :: isMixedPrecision => TElectronicSolver_isMixedPrecision

  end type TElectronicSolver


contains

  !> Initializes an electronic solver
  subroutine TElectronicSolver_init(this, solverInp, nCholesky)

    !> Instance.
    type(TElectronicSolver), intent(out) :: this

    !> Input data for the solver.
    type(TElectronicSolverInp), intent(in) :: solverInp

    !> Number of Cholesky-decompositions which will be buffered.
    integer, intent(in) :: nCholesky

    this%iSolver = solverInp%iSolver

    this%isElsiSolver = any(this%iSolver ==&
        & [electronicSolverTypes%elpa, electronicSolverTypes%omm, electronicSolverTypes%pexsi,&
        & electronicSolverTypes%ntpoly, electronicSolverTypes%elpadm])

    if (this%iSolver == electronicSolverTypes%elpa .and. withElpa) then
      ! If ELPA should be used and we have the ELPA library included directly (with or without
      ! ELSI also present), and do not call ELPA via ELSI.
      this%isElsiSolver = .false.
      this%isElpaStandalone = .true.
    else
      this%isElpaStandalone = .false.
    end if

    !> Eigenvalues for hamiltonian available
    this%providesEigenvals = providesEigenvalues(this%iSolver)

    !> Band energy for electrons available
    this%providesBandEnergy = any(this%iSolver ==&
        & [electronicSolverTypes%qr, electronicSolverTypes%divideandconquer,&
        & electronicSolverTypes%relativelyrobust, electronicSolverTypes%elpa,&
        & electronicSolverTypes%elpadm, electronicSolverTypes%ntpoly,&
        & electronicSolverTypes%magmaGvd, electronicSolverTypes%pexsi,&
        & electronicSolverTypes%cuSolver])

    !> TS term for electrons is available
    this%providesElectronEntropy = any(this%iSolver ==&
        & [electronicSolverTypes%qr, electronicSolverTypes%divideandconquer,&
        & electronicSolverTypes%relativelyrobust, electronicSolverTypes%elpa,&
        & electronicSolverTypes%elpadm, electronicSolverTypes%magmaGvd,&
        & electronicSolverTypes%pexsi, electronicSolverTypes%cuSolver])

    !> Electron chemical potential is either available or provided externally. Note this can get
    !> over-riden in initprogram (e.g. if the boundary conditions are contacts with different
    !> chemical potentials which prevents evaluation of mu * N_elec terms)
    this%elecChemPotAvailable = any(this%iSolver ==&
        & [electronicSolverTypes%qr, electronicSolverTypes%divideandconquer,&
        & electronicSolverTypes%relativelyrobust, electronicSolverTypes%elpa,&
        & electronicSolverTypes%elpadm, electronicSolverTypes%ntpoly,&
        & electronicSolverTypes%magmaGvd, electronicSolverTypes%pexsi, electronicSolverTypes%gf,&
        & electronicSolverTypes%cuSolver])

    !> The electronic Helmholtz free energy of the system is available (U - TS + mu N_elec). Note
    !> that chemical potential logical can be re-defined elsewhere.
    this%providesFreeEnergy =  this%providesElectronEntropy .and. this%elecChemPotAvailable

    this%nCholesky = nCholesky
    allocate(this%hasCholesky(this%nCholesky))
    this%hasCholesky(:) = .false.

    if (this%isElsiSolver) then
      allocate(this%elsi)
    end if

    if (this%isElpaStandalone) then
      allocate(this%elpa)
    end if

    if (this%iSolver == electronicSolverTypes%cuSolver) then
      allocate(this%cuSolver)
    end if

  end subroutine TElectronicSolver_init


  !> Does the electronic solver provide eigenvalues of the hamiltonian
  pure function providesEigenvalues(iSolver)

    !> Electronic solver in use
    integer, intent(in) :: iSolver

    !> Are eigenvalues available?
    logical :: providesEigenvalues

    providesEigenvalues = any(iSolver ==&
        & [electronicSolverTypes%qr, electronicSolverTypes%divideandconquer,&
        & electronicSolverTypes%relativelyrobust, electronicSolverTypes%elpa,&
        & electronicSolverTypes%magmaGvd, electronicSolverTypes%cuSolver])

  end function providesEigenvalues


  !> Changes the number of states the solver should return.
  subroutine TElectronicSolver_setNState(this, nState)

    !> Instance.
    class(TElectronicSolver), intent(inout) :: this

    !> Number of states to calculate from now on
    integer, intent(in) :: nState

    if (this%isElsiSolver) then
      call this%elsi%setNState(nState)
    end if

    ! The solver instance is built again for the new number of states, so it will factorise the
    ! overlap once more. That needs the original matrix, not the stored factorisation.
    this%hasCholesky(:) = .false.

  end subroutine TElectronicSolver_setNState


  !> Resets the electronic solver for the next geometry step.
  subroutine TElectronicSolver_reset(this)

    !> Instance.
    class(TElectronicSolver), intent(inout) :: this

    this%hasCholesky(:) = .false.
    if (this%isElsiSolver) then
      call this%elsi%reset()
    end if

    ! The electronic Helmholtz free energy of the system is available (U - TS + mu N_elec). Note
    ! that chemical potential logical can be re-defined.
    this%providesFreeEnergy =  this%providesElectronEntropy .and. this%elecChemPotAvailable

  end subroutine TElectronicSolver_reset


  !> Whether solves go through the GPU-resident cuSOLVER path (sparse H/S to the GPU, eigenvectors
  !! kept there)
  pure function TElectronicSolver_isGpuResident(this) result(isGpuResident)

    !> Instance
    class(TElectronicSolver), intent(in) :: this

    !> Whether it is used
    logical :: isGpuResident

    isGpuResident = .false.
    if (allocated(this%cuSolver)) then
      isGpuResident = this%cuSolver%gpuResident
    end if

  end function TElectronicSolver_isGpuResident


  !> Whether the GPU-resident solves use the mixed-precision eigensolver
  pure function TElectronicSolver_isMixedPrecision(this) result(isMixedPrecision)

    !> Instance
    class(TElectronicSolver), intent(in) :: this

    !> Whether it is used
    logical :: isMixedPrecision

    isMixedPrecision = .false.
    if (allocated(this%cuSolver)) then
      isMixedPrecision = this%cuSolver%mixedPrecision
    end if

  end function TElectronicSolver_isMixedPrecision


  !> Returns the name of the solver used.
  function TElectronicSolver_getSolverName(this) result(solverName)

    !> Instance.
    class(TElectronicSolver), intent(in) :: this

    !> Name of the solver.
    character(:), allocatable :: solverName

    character(lc) :: buffer

    if (this%isElsiSolver) then
      solverName = this%elsi%getSolverName()
      return
    end if

    select case (this%iSolver)

    case(electronicSolverTypes%qr)
      write(buffer, "(A)") "Standard"

    case(electronicSolverTypes%divideandconquer)
      write(buffer, "(A)") "Divide and Conquer"

    case(electronicSolverTypes%relativelyrobust)
      write(buffer, "(A)") "Relatively robust"

    case(electronicSolverTypes%gf)
      write(buffer, "(A)") "Green's functions"

    case(electronicSolverTypes%onlyTransport)
      write(buffer, "(A)") "Transport Only (no energies)"

    case(electronicSolverTypes%magmaGvd)
      write(buffer, "(A)") "Divide and Conquer (MAGMA GPU version)"

    case(electronicSolverTypes%elpa)
      write(buffer, "(A)") "ELPA"

    case(electronicSolverTypes%cuSolver)
      write(buffer, "(A)") "cuSOLVER (GPU)"

    case default
      write(buffer, "(A,I0,A)") "Invalid electronic solver! (iSolver = ", this%iSolver, ")"

    end select

    solverName = trim(buffer)

  end function TElectronicSolver_getSolverName


#:for SUFFIX, TYPE in [('Real', 'real'), ('Cmplx', 'complex')]

  !> Stores a Cholesky-decomposition.
  subroutine TElectronicSolver_storeCholesky${SUFFIX}$(this, iCholesky, cholesky)

    !> Instance.
    class(TElectronicSolver), intent(inout) :: this

    !> Serial number of the cholesky decomposition to store.
    integer, intent(in) :: iCholesky

    !> Cholesky decomposition of the overlap
    ${TYPE}$(dp), intent(in) :: cholesky(:,:)

    @:ASSERT(iCholesky >= 1 .and. iCholesky <= this%nCholesky)

    if (.not. allocated(this%choleskyBuffer${SUFFIX}$)) then
      allocate(this%choleskyBuffer${SUFFIX}$&
          &(size(cholesky, dim=1), size(cholesky, dim=2), this%nCholesky))
    end if
    this%choleskyBuffer${SUFFIX}$(:,:,iCholesky) = cholesky
    this%hasCholesky(iCholesky) = .true.

  end subroutine TElectronicSolver_storeCholesky${SUFFIX}$


  !> Returns a stored Cholesky decomposition
  subroutine TElectronicSolver_getCholesky${SUFFIX}$(this, iCholesky, cholesky)

    !> Instance.
    class(TElectronicSolver), intent(inout) :: this

    !> Serial number of the cholesky decomposition to store.
    integer, intent(in) :: iCholesky

    !> Cholesky decomposition of the overlap
    ${TYPE}$(dp), intent(out) :: cholesky(:,:)

    @:ASSERT(iCholesky >= 1 .and. iCholesky <= this%nCholesky)
    @:ASSERT(allocated(this%choleskyBuffer${SUFFIX}$))

    cholesky(:,:) = this%choleskyBuffer${SUFFIX}$(:,:,iCholesky)

  end subroutine TElectronicSolver_getCholesky${SUFFIX}$

#:endfor

  !> Updates the electronic temperatures for the solvers
  subroutine TElectronicSolver_updateElectronicTemp(this, tempElec)

    !> Instance.
    class(TElectronicSolver), intent(inout) :: this

    !> Electronic temperature
    real(dp), intent(in) :: tempElec

    if (this%isElsiSolver) then
      call this%elsi%updateElectronicTemp(tempElec)
    end if

  end subroutine TElectronicSolver_updateElectronicTemp


end module dftbp_elecsolvers_elecsolvers
