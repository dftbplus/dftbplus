!--------------------------------------------------------------------------------------------------!
!  DFTB+: general package for performing fast atomistic simulations                                !
!  Copyright (C) 2006 - 2026  DFTB+ developers group                                               !
!                                                                                                  !
!  See the LICENSE file for terms of usage and distribution.                                       !
!--------------------------------------------------------------------------------------------------!

#:include 'common.fypp'

!> Linear response formulation of TD-DFTB as developed by Niehaus et al.
!!
!! The functionality of the module has some limitation:
!! * Third order does not work.
!! * Periodic system do not work yet apart from Gamma point.
!! * Orbital potentials or spin-orbit does not work yet.
!! * Only for closed shell or colinear spin polarization (excitation energies only in that
!!   case).
module dftbp_timedep_linresp
  use dftbp_common_environment, only : TLocalEnv, TGroupEnv
  use dftbp_common_accuracy, only : dp
  use dftbp_common_file, only : TFileDescr
  use dftbp_dftb_hybridxc, only : THybridXcFunc
  use dftbp_dftb_nonscc, only : TNonSccDiff
  use dftbp_dftb_scc, only : TScc
  use dftbp_dftb_slakocont, only : TSlakoCont
  use dftbp_extlibs_arpack, only : withArpack
  use dftbp_io_message, only : error, warning
  use dftbp_io_taggedoutput, only : TTaggedWriter
  use dftbp_timedep_linrespgrad, only : LinRespGrad_old
  use dftbp_timedep_linresptypes, only : linrespSolverTypes, TLinResp
  use dftbp_type_commontypes, only : TOrbitals
  use dftbp_type_densedescr, only : TDenseDescr
  implicit none (type, external)

  private
  public :: TLinresp, TLinrespini
  public :: LinResp_init, linResp_calcExcitations, LinResp_addGradients

  !> Data type for initial values for linear response calculations.
  type :: TLinrespini

    !> Number of excitations to be found
    integer :: nExc

    !> Is Tamm-Dancoff Approximation being used?
    logical :: isTDA

    !> Is an energy window being used?
    logical :: tEnergyWindow

    !> Is an oscillator window being used?
    logical :: tOscillatorWindow

    !> Transitions to include that have energies above the single particle transition nExc
    real(dp) :: energyWindow

    !> Single particle transitions to be included above the energy window if they are brighter than
    !! this state of interest
    real(dp) :: oscillatorWindow

    !> Should transition charges be cached
    logical :: tCacheCharges

    !> Number of excited states to find
    integer :: nStat

    !> Was nstat set by the user?
    logical :: tnStat
    
    !> Symmetry of states being calculated
    character :: sym

    !> Atom resolved Hubbard U
    real(dp), allocatable :: HubbardU(:)

    !> Atom resolved spinconstants
    real(dp), allocatable :: spinW(:)

    !> On-site matrix elements used in the response kernel
    real(dp), allocatable :: onSiteMatrixElements(:,:,:,:)

    !> Print excited state mulliken populations
    logical :: tMulliken

    !> Write expansion coefficients of excited states
    logical :: tCoeffs

    !> Include ground state in the excited state natural orbitals
    logical :: tGrndState

    !> Write natural orbitals for excited state
    logical :: tPrintEigVecs

    !> Should the density matrix be stored to disc?
    logical :: tWriteDensityMatrix

    !> Write X+Y vector sqrt(wij) / sqrt(omega) * F^ia_I
    logical :: tXplusY

    !> Write X+Y vector as text
    logical :: tXplusYAscii

    !> Should CI be optimized
    logical :: isCIopt

    !> Energy shift used in CI optimizer
    real(dp) :: energyShiftCI

    !> Should non-adiabatic couplings be computed
    logical :: tNaCoupling

    !> Initial and final state for non-adiabatic coupling evaluation
    integer :: indNACouplings(2)

    !> Write single particle transitions
    logical :: tSPTrans

    !> Write more detail on excited state transitions
    logical :: tTrans

    !> Write excited state transition charges
    logical :: tTransQ

    !> Dipole strengths to excited states
    logical :: tTradip

    !> RPA solver choice
    integer :: iLinRespSolver

    !> Subspace dimension factor Stratmann diagonaliser
    integer :: subSpaceFactorStratmann

    !> Print state of Arnoldi solver
    logical :: tArnoldi

    !> Diagnose output of Arnoldi solver
    logical :: tDiagnoseArnoldi

    !> Shift eigenspectrum and fold if requiring interior states for higher energy transitions
    real(dp), allocatable :: shiftSpace

    !> Use A+B as the positive definite metric for full hybrid response
    logical :: useSymmetricMetric = .false.

  end type TLinrespini


contains

  !> Initialize an internal data type for linear response excitations.
  subroutine LinResp_init(this, env, ini, nAtom, nEl, nSpin, onSiteMatrixElements, isIoProc)

    !> Data structure for linear response
    type(TLinResp), intent(out) :: this

    !> Environment settings
    type(TLocalEnv), intent(inout) :: env

    !> Initial values for setting parameters
    type(TLinrespini), intent(inout) :: ini

    !> Number of atoms in central cell
    integer, intent(in) :: nAtom

    !> Number of electrons in total
    real(dp), intent(in) :: nEl

    !> Number of spin channels
    integer, intent(in) :: nSpin

    !> Onsite corrections if in use
    real(dp), allocatable :: onSiteMatrixElements(:,:,:,:)

    !> Whether current process is responsible for file I/O
    logical, intent(in) :: isIoProc

    integer :: dLev

    this%tinit = .false.

    this%iLinRespSolver = ini%iLinRespSolver

    if (any([linrespSolverTypes%Arpack, linrespSolverTypes%Stratmann] == this%iLinRespSolver)) then

      if (this%iLinRespSolver == linrespSolverTypes%Arpack) then
        if (allocated(ini%shiftSpace)) then
          this%isSpectrumFolded = .true.
          if (ini%isTDA) then
            ! TDA operator A has eigenvalues omega
            this%shiftSpace = ini%shiftSpace
          else
            ! Full-Casida operator Omega has eigenvalues omega**2
            this%shiftSpace = ini%shiftSpace**2
          end if
        else
          this%isSpectrumFolded = .false.
          this%shiftSpace = 0.0_dp
        end if
      else
        if (allocated(ini%shiftSpace)) then
          call error("Folded spectrum not implemented for this method")
        end if
      end if

      this%tinit = .true.
    else
      call error('Internal error: Illegal routine call to LinResp_init.')
    end if

    if (this%iLinRespSolver == linrespSolverTypes%Arpack .and. .not. withArpack) then
      call error('This binary is built without ARPACK support, but it is requested.')
    end if

  #:if WITH_MPI
    if (this%iLinRespSolver == linrespSolverTypes%Arpack) then
      if (.not. ini%tCacheCharges) then
        call error("Uncached charges currently not supported for MPI enabled builds")
      end if
    end if
  #:endif

    this%nExc = ini%nExc
    this%isTDA = ini%isTDA
    this%tEnergyWindow = ini%tEnergyWindow
    this%energyWindow = ini%energyWindow
    this%tOscillatorWindow = ini%tOscillatorWindow
    this%oscillatorWindow = ini%oscillatorWindow
    ! Final decision on value of tCacheChargesSame is made in linRespGrad
    this%tCacheChargesOccVir = ini%tCacheCharges
    this%tCacheChargesSame = .false.
    this%nStat = ini%nStat
    this%symmetry = ini%sym

    this%writeExcitations = isIoProc
    this%tWriteDensityMatrix = ini%tWriteDensityMatrix .and. isIoProc

    if (nSpin == 1) then
      this%tSpin = .false.
    else if (nSpin == 2) then
      this%tSpin = .true.
    else
      call error("Unknown number of spin channels for excited state")
    end if

    if (this%tOscillatorWindow .and. this%OscillatorWindow <= 0.0_dp) then
      call error("Excited Oscillator window should be non-zero if used")
    end if
    if (this%tEnergyWindow .and. this%energyWindow <= 0.0_dp) then
      call error("Excited energy window should be non-zero if used")
    end if

    if (ini%tNaCoupling) then
      if (any(ini%indNACouplings < 0)) then
        call error("StateCouplings: Indices must be positive.")
      end if
      if (ini%indNACouplings(1) >=  ini%indNACouplings(2)) then
        call error("StateCouplings: Second index must be larger than first one.")
      end if
      if (ini%nExc < ini%indNACouplings(2)) then
        call error('StateCouplings: Index must not exceed number of states to calculate.')
      end if
      if (this%tSpin) then
        call error('StateCouplings: Spin-polarized systems currently not available.')
      end if
      if (ini%isCIopt .and. ini%indNACouplings(2)-ini%indNACouplings(1) > 1) then
        call error("CI optimization: States must be neighbouring.")
      end if
      if (ini%isCIopt .and. ini%nstat /= 0) then
        call warning(env%stdOut, "CI optimization: Setting of StateOfInterest will be ignored.")
      end if
      this%tNaCoupling = .true.
      this%indNACouplings = ini%indNACouplings
      dLev = ini%indNACouplings(2) - ini%indNACouplings(1)
    else
      this%tNaCoupling = .false.
    end if
    this%isCIopt = ini%isCIopt
    this%energyShiftCI = ini%energyShiftCI
    this%writeMulliken = ini%tMulliken .and. isIoProc
    this%writeCoeffs = ini%tCoeffs .and. isIoProc
    this%tGrndState = ini%tGrndState
    this%writeTrans = ini%tTrans .and. isIoProc
    this%writeTransQ = ini%tTransQ .and. isIoProc
    this%writeSPTrans = ini%tSPTrans .and. isIoProc
    this%writeXplusY = ini%tXplusY .and. isIoProc
    this%writeXplusYAscii = ini%tXplusYAscii .and. isIoProc
    this%writeTransDip = ini%tTradip .and. isIoProc
    this%writeNacv = this%tNaCoupling .and. isIoProc

    this%nAtom = nAtom
    this%nEl = nEl

    call move_alloc(ini%spinW, this%spinW)
    call move_alloc(ini%hubbardU, this%HubbardU)
    if (allocated(onSiteMatrixElements)) then
      allocate(this%onSiteMatrixElements(size(onSiteMatrixElements,dim=1),&
          & size(onSiteMatrixElements,dim=2), size(onSiteMatrixElements,dim=3),&
          & size(onSiteMatrixElements,dim=4)))
      this%onSiteMatrixElements(:,:,:,:) = onSiteMatrixElements
    end if

    select case(this%iLinRespSolver)
    case(linrespSolverTypes%Arpack)
      this%useSymmetricMetric = ini%useSymmetricMetric
      this%testArnoldi = ini%tDiagnoseArnoldi
      this%tArnoldi = ini%tArnoldi
    case(linrespSolverTypes%Stratmann)
      this%subSpaceFactorStratmann = ini%subSpaceFactorStratmann
    end select


  end subroutine LinResp_init


  !> Wrapper to call the actual linear response routine for excitation energies
  subroutine linResp_calcExcitations(env, groupEnv, this, denseDesc, eigVec, eigVal,&
      & SSqrReal, filling, coords0, sccCalc, dqAt, species0, iNeighbour, img2CentCell, orb,&
      & fdAutotest, fdResults, taggedWriter, hybridXc, excEnergy, allExcEnergies)

    !> Environment the routine was entered on (parent of groupEnv)
    type(TGroupEnv), intent(inout) :: env

    !> Environment of the current process group
    type(TGroupEnv), intent(in) :: groupEnv

    !> data structure with additional linear response values
    type(TLinresp), intent(inout) :: this

    !> Indexing array for dense H and S
    type(TDenseDescr), intent(in) :: denseDesc

    !> Ground state eigenvectors
    real(dp), intent(in) :: eigVec(:,:,:)

    !> Ground state eigenvalues
    real(dp), intent(in) :: eigVal(:,:)

    !> Square overlap matrix
    real(dp), intent(in) :: SSqrReal(:,:)

    !> Ground state occupations
    real(dp), intent(in) :: filling(:,:)

    !> Central cell atomic coordinates
    real(dp), intent(in) :: coords0(:,:)

    !> Self-consistent charge module settings
    type(TScc), intent(in) :: sccCalc

    !> Gross Mulliken atomic charges for ground state
    real(dp), intent(in) :: dqAt(:,:)

    !> Chemical type of atoms in central cell
    integer, intent(in) :: species0(:)

    !> Index array for atomic neighbours
    integer, intent(in) :: img2CentCell(:)

    !> Folding back to the central cell
    integer, intent(in) :: iNeighbour(0:,:)

    !> Data type with atomic orbital information
    type(TOrbitals), intent(in) :: orb

    !> File id for tagging information for regression system
    type(TFileDescr), intent(in) :: fdAutotest

    !> File id for tagged results output
    type(TFileDescr), intent(in) :: fdResults

    !> Tagged writer
    type(TTaggedWriter), intent(inout) :: taggedWriter

    !> Data for range separated calcualtion
    class(THybridXcFunc), allocatable, intent(inout) :: hybridXc

    !> Excitation energy (only when nStat /=0, othewise set numerically 0)
    real(dp), intent(out) :: excEnergy

    !> Energies of all solved states
    real(dp), intent(inout), allocatable :: allExcEnergies(:)

    @:ASSERT(groupEnv%isChildOf(env))

    if (this%tInit) then
      @:ASSERT(size(orb%nOrbAtom) == this%nAtom)
      call LinRespGrad_old(env, groupEnv, this, denseDesc, eigVec, eigVal, sccCalc, dqAt,&
          & coords0, SSqrReal, filling, species0, iNeighbour, img2CentCell, orb, fdAutotest,&
          & fdResults, taggedWriter, hybridXc, excEnergy, allExcEnergies)
    else
      call error('Internal error: Illegal routine call to LinResp_calcExcitations.')
    end if

  end subroutine linResp_calcExcitations


  !> Wrapper to call linear response calculations of excitations and forces in excited states
  subroutine LinResp_addGradients(env, groupEnv, this, denseDesc, eigVec, eigVal, SSqrReal,&
      & filling, coords0, sccCalc, dqAt, species0, iNeighbour, img2CentCell, orb, skHamCont,&
      & skOverCont, fdAutotest, fdResults, taggedWriter, hybridXc, excEnergy, allExcEnergies,&
      & excgradient, nacv, derivator, rhoSqr, deltaRho, occNatural, naturalOrbs)

    !> Environment the routine was entered on (parent of groupEnv)
    type(TGroupEnv), intent(inout) :: env

    !> Environment of the current process group
    type(TGroupEnv), intent(in) :: groupEnv

    !> Data for the actual calculation
    type(TLinResp), intent(inout) :: this

    !> Indexing array for dense H and S
    type(TDenseDescr), intent(in) :: denseDesc

    !> Ground state eigenvectors
    real(dp), intent(in) :: eigVec(:,:,:)

    !> Ground state eigenvalues
    real(dp), intent(in) :: eigVal(:,:)

    !> Square overlap matrix (must be symmetrised)
    real(dp), intent(in) :: SSqrReal(:,:)

    !> Ground state occupations
    real(dp), intent(in) :: filling(:,:)

    !> Central cell atomic coordinates
    real(dp), intent(in) :: coords0(:,:)

    !> Self-consistent charge module settings
    type(TScc), intent(in) :: sccCalc

    !> Gross atomic charges in ground state
    real(dp), intent(in) :: dqAt(:,:)

    !> Chemical species of atoms in central cell
    integer, intent(in) :: species0(:)

    !> Index array for atoms within cutoff distances
    integer, intent(in) :: iNeighbour(0:,:)

    !> Folding to central cell (not really needed for non-periodic systems)
    integer, intent(in) :: img2CentCell(:)

    !> Orbital data structure
    type(TOrbitals), intent(in) :: orb

    !> Non-SCC H0 data
    type(TSlakoCont), intent(in) :: skHamCont

    !> Overlap data
    type(TSlakoCont), intent(in) :: skOverCont

    !> Method for calculating derivatives of S and H0 matrices
    class(TNonSccDiff), intent(in) :: derivator

    !> Ground state density matrix (square matrix plus spin index)
    real(dp), intent(in) :: rhoSqr(:,:,:)

    !> Difference density matrix (vs. uncharged atoms)
    real(dp), intent(inout), allocatable :: deltaRho(:,:,:)

    !> File descriptor for tagged data
    type(TFileDescr), intent(in) :: fdAutotest

    !> File id for tagged results information
    type(TFileDescr), intent(in) :: fdResults

    !> Tagged writer
    type(TTaggedWriter), intent(inout) :: taggedWriter

    !> Data for range-separated calculation
    class(THybridXcFunc), allocatable, intent(inout) :: hybridXc

    !> Energy of particular excited state
    real(dp), intent(out) :: excenergy

    !> Energies of all solved states
    real(dp), intent(inout), allocatable :: allExcEnergies(:)

    !> Contribution to forces from derivatives of excited state energy
    real(dp), intent(inout), allocatable :: excgradient(:,:,:)

    !> Non-adiabatic coupling vectors
    real(dp), intent(inout), allocatable :: nacv(:,:,:)

    !> Occupations of the natural orbitals from the density matrix
    real(dp), intent(inout), allocatable :: occNatural(:)

    !> The natural orbitals of the excited state transition density matrix or the total density
    !! matrix in the excited state
    real(dp), intent(inout), allocatable :: naturalOrbs(:,:,:)

    real(dp), allocatable :: shiftPerAtom(:), shiftPerL(:,:)

    @:ASSERT(groupEnv%isChildOf(env))

    if (this%tInit) then
      @:ASSERT(this%nAtom == size(orb%nOrbAtom))
      @:ASSERT(allocated(occNatural) .eqv. allocated(naturalOrbs))

      allocate(shiftPerAtom(this%nAtom))
      allocate(shiftPerL(orb%mShell, this%nAtom))
      call sccCalc%getShiftPerAtom(shiftPerAtom)
      call sccCalc%getShiftPerL(shiftPerL)
      shiftPerAtom = shiftPerAtom + shiftPerL(1,:)

      if (allocated(occNatural)) then
        call LinRespGrad_old(env, groupEnv, this, denseDesc, eigVec, eigVal, sccCalc, dqAt,&
            & coords0, SSqrReal, filling, species0, iNeighbour, img2CentCell, orb, fdAutotest,&
            & fdResults, taggedWriter, hybridXc, excEnergy, allExcEnergies, deltaRho=deltaRho,&
            & shift=shiftPerAtom, skHamCont=skHamCont, skOverCont=skOverCont, excgrad=excgradient,&
            & nacv=nacv, derivator=derivator, rhoSqr=rhoSqr, occNatural=occNatural,&
            & naturalOrbs=naturalOrbs)
      else
        call LinRespGrad_old(env, groupEnv, this, denseDesc, eigVec, eigVal, sccCalc, dqAt,&
            & coords0, SSqrReal, filling, species0, iNeighbour, img2CentCell, orb, fdAutotest,&
            & fdResults, taggedWriter, hybridXc, excEnergy, allExcEnergies, deltaRho=deltaRho,&
            & shift=shiftPerAtom, skHamCont=skHamCont, skOverCont=skOverCont, excgrad=excgradient,&
            & nacv=nacv, derivator=derivator, rhoSqr=rhoSqr)
      end if

    else
      call error('Internal error: Illegal routine call to LinResp_addGradients.')
    end if

  end subroutine LinResp_addGradients

end module dftbp_timedep_linresp
