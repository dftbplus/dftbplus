!--------------------------------------------------------------------------------------------------!
!  DFTB+: general package for performing fast atomistic simulations                                !
!  Copyright (C) 2006 - 2026  DFTB+ developers group                                               !
!                                                                                                  !
!  See the LICENSE file for terms of usage and distribution.                                       !
!--------------------------------------------------------------------------------------------------!

#:include 'common.fypp'
#:include 'error.fypp'

!> Implementation of the electronegativity equilibration charge model used
!> for the charge scaling in DFT-D4.
!>
!> This implementation is general enough to be used outside of DFT-D4.
module dftbp_dftb_encharges
  use dftbp_common_environment, only : TEnvironment
  use dftbp_common_accuracy, only : dp
  use dftbp_common_constants, only : pi
  use dftbp_common_status, only : TStatus
  use dftbp_dftb_coordnumber, only : init, TCNCont, TCNInput
  use dftbp_dftb_coulomb, only : derivStressEwaldRec, ewaldReciprocal, getMaxGEwald,&
      & getMaxREwald, getOptimalAlphaEwald
  use dftbp_dftb_periodic, only : getLatticePoints, TNeighbourList
  use dftbp_math_blasroutines, only : gemm, gemv, hemv
  use dftbp_math_errorfunction, only : erfwrap
  use dftbp_math_matrixops, only : symmatinv
  use dftbp_math_simplealgebra, only : determinant33, invert33
  use dftbp_type_dynneighlist, only : TDynNeighList, TDynNeighList_init, TNeighIterator,&
      & TNeighIterator_init
  implicit none (type, external)

  private
  public :: TEeqCont, TEeqInput, init
  public :: getEEQcharges

#:if WITH_UNIT_TESTS
  ! NOTE: these entries are public only for unit testing purposes. Do not call them from outside.
  public :: getCoulombMatrixPeriodic, getCoulombDerivsPeriodic
#:endif

  real(dp), parameter :: sqrtpi = sqrt(pi)
  real(dp), parameter :: sqrt2pi = sqrt(2.0_dp/pi)

  !> Neighbours requested from the dynamic neighbour list at once
  integer, parameter :: iterChunk_ = 1000


  !> EEQ parametrisation data
  type :: TEeqParam

    !> Electronegativities for EEQ model
    real(dp), allocatable :: chi(:)

    !> Chemical hardnesses for EEQ model
    real(dp), allocatable :: gam(:)

    !> Charge widths for EEQ model
    real(dp), allocatable :: rad(:)

    !> CN scaling for EEQ model
    real(dp), allocatable :: kcn(:)

  end type TEeqParam


  !> Input for the EEQ model
  type, extends(TEeqParam) :: TEeqInput

    !> Net charge of the system.
    real(dp) :: nrChrg

    !> Parameter for Ewald summation.
    real(dp) :: parEwald

    !> Ewald tolerance
    real(dp) :: tolEwald

    !> Cutoff for real-space summation under PBCs
    real(dp) :: cutoff

    !> Input for coordination number
    type(TCNInput) :: cnInput

  end type TEeqInput


  !> Container containing all calculation data for the EEQ model
  type :: TEeqCont

    !> Number of atoms
    integer :: nAtom

    !> EEQ parametrisation
    type(TEeqParam) :: param

    !> Net charge of the system.
    real(dp) :: nrChrg

    !> Cutoff for real-space summation under PBCs: the larger of the input cutoff and the Ewald
    !! real-space cutoff for the Ewald parameter and tolerance (periodic)
    real(dp) :: cutoff

    !> Real-space cutoff of the input (also the EEQ's contribution to the neighbour-list cutoff)
    real(dp) :: cutoffInput

    !> Neighbours of the real-space Ewald sum (periodic), up to cutoff, independent of the neighbour
    !! list of the calculation (which only needs cutoffInput)
    type(TDynNeighList), allocatable :: realNeigh

    !> Lattice vectors if periodic
    real(dp) :: latVecs(3, 3)

    !> Volume of the unit cell
    real(dp) :: vol

    !> Evaluate Ewald parameter
    logical :: tAutoEwald

    !> Ewald tolerance
    real(dp) :: tolEwald

    !> Parameter for Ewald summation.
    real(dp) :: parEwald

    !> Is this periodic
    logical :: tPeriodic

    !> Contains the points included in the reciprocal sum.
    !> The set should not include the origin or inversion related points.
    real(dp), allocatable :: recPoint(:, :)

    !> Coordination number container
    type(TCNCont) :: cnCont

    !> Are the coordinates current?
    logical :: tCoordsUpdated

    !> Electrostatic energy
    real(dp), allocatable :: energies(:)

    !> Force contributions
    real(dp), allocatable :: gradients(:, :)

    !> Stress tensor
    real(dp), allocatable :: stress(:, :)

    !> Partial charges
    real(dp), allocatable :: charges(:)

    !> Derivative of partial charges w.r.t. coordinates
    real(dp), allocatable :: dqdr(:, :, :)

    !> Negative derivative of partial charges w.r.t. strain deformations (stress sign convention)
    real(dp), allocatable :: dqdL(:, :, :)

  contains

    !> Update internal store of coordinates
    procedure :: updateCoords

    !> Update internal store of lattice vectors
    procedure :: updateLatVecs

    !> Return energy contribution
    procedure :: getEnergies

    !> Return energy contribution
    procedure :: getCharges

    !> Return force contribution
    generic :: addGradients => addGradientsEnergy, addGradientsCharges

    !> Return force contribution for electrostatic energy
    procedure, private :: addGradientsEnergy

    !> Return force contribution for charge derivatives
    procedure, private :: addGradientsCharges

    !> Return stress tensor contribution
    generic :: addStress => addStressEnergy, addStressCharges

    !> Return stress tensor contribution for electrostatic energy
    procedure, private :: addStressEnergy

    !> Return stress tensor contribution for charge derivatives
    procedure, private :: addStressCharges

    !> Cutoff distance in real space for EEQ
    procedure :: getRCutoff

  end type TEeqCont


  !> Initialize container from input
  interface init
    module procedure :: initialize
  end interface init


contains


  subroutine initialize(this, input, withEnergies, withCharges, nAtom, latVecs)

    !> Instance of EEQ container
    type(TEeqCont), intent(out) :: this

    !> Input for the EEQ model
    type(TEeqInput), intent(in) :: input

    !> Enable electrostatic energy calculation + derivatives
    logical, intent(in) :: withEnergies

    !> Enable partial charge calculation + derivatives
    logical, intent(in) :: withCharges

    !> Nr. of atoms in the system.
    integer, intent(in) :: nAtom

    !> Lattice vectors, if the system is periodic.
    real(dp), intent(in), optional :: latVecs(:, :)

    this%tPeriodic = present(latVecs)

    if (this%tPeriodic) then
      call init(this%cnCont, input%cnInput, nAtom, latVecs)
    else
      call init(this%cnCont, input%cnInput, nAtom)
    end if

    this%param = input%TEeqParam
    this%cutoffInput = input%cutoff
    this%cutoff = input%cutoff
    this%nrChrg = input%nrChrg

    if (this%tPeriodic) then
      this%tAutoEwald = input%parEwald <= 0.0_dp
      this%tolEwald = input%tolEwald
      this%parEwald = input%parEwald

      allocate(this%realNeigh)
      call TDynNeighList_init(this%realNeigh, input%cutoff, nAtom, .true.)
      call this%updateLatVecs(latVecs)
    end if

    this%nAtom = nAtom

    if (withEnergies) then
      allocate(this%energies(nAtom))
      allocate(this%gradients(3, nAtom))
      allocate(this%stress(3, 3))
    end if

    if (withCharges) then
      allocate(this%charges(nAtom))
      allocate(this%dqdr(3, nAtom, nAtom))
      allocate(this%dqdL(3, 3, nAtom))
    end if

    this%tCoordsUpdated = .false.

  end subroutine initialize


  !> Notifies the objects about changed coordinates.
  subroutine updateCoords(this, env, neigh, img2CentCell, coords, species, stat)

    !> Instance of EEQ container
    class(TEeqCont), intent(inout) :: this

    !> Environment
    type(TEnvironment), intent(in) :: env

    !> Updated neighbour list.
    type(TNeighbourList), intent(in) :: neigh

    !> Updated mapping to central cell.
    integer, intent(in) :: img2CentCell(:)

    !> Updated coordinates.
    real(dp), intent(in) :: coords(:,:)

    !> Species of the atoms in the unit cell.
    integer, intent(in) :: species(:)

    !> Status of operation
    type(TStatus), intent(out) :: stat

    call this%cnCont%updateCoords(env, neigh, img2CentCell, coords, species)

    ! getEEQCharges adds to the energy related quantities
    if (allocated(this%energies)) then
      this%energies(:) = 0.0_dp
      this%gradients(:,:) = 0.0_dp
      this%stress(:,:) = 0.0_dp
    end if

    if (this%tPeriodic) then
      call this%realNeigh%updateCoords(coords(:, 1:this%nAtom))
      call getEEQCharges(this%nAtom, coords, species, this%nrChrg, this%recPoint, this%parEwald,&
          & this%vol, this%param%chi, this%param%kcn, this%param%gam, this%param%rad,&
          & this%cnCont%cn, this%cnCont%dcndr, this%cnCont%dcndL, stat, this%energies,&
          & this%gradients, this%stress, this%charges, this%dqdr, this%dqdL,&
          & realNeigh=this%realNeigh)
    else
      call getEEQCharges(this%nAtom, coords, species, this%nrChrg, this%recPoint, this%parEwald,&
          & this%vol, this%param%chi, this%param%kcn, this%param%gam, this%param%rad,&
          & this%cnCont%cn, this%cnCont%dcndr, this%cnCont%dcndL, stat, this%energies,&
          & this%gradients, this%stress, this%charges, this%dqdr, this%dqdL)
    end if
    @:PROPAGATE_ERROR(stat)

    this%tCoordsUpdated = .true.

  end subroutine updateCoords


  !> Notifies the object about updated lattice vectors.
  subroutine updateLatVecs(this, latVecs)

    !> Instance of EEQ container
    class(TEeqCont), intent(inout) :: this

    !> New lattice vectors
    real(dp), intent(in) :: latVecs(:, :)

    real(dp) :: recVecs(3, 3), maxGEwald

    @:ASSERT(this%tPeriodic)
    @:ASSERT(all(shape(latVecs) == shape(this%latVecs)))

    this%latVecs(:, :) = latVecs
    this%vol = determinant33(latVecs)
    call invert33(recVecs, latVecs, this%vol)
    this%vol = abs(this%vol)
    recVecs(:, :) = 2.0_dp * pi * transpose(recVecs)

    if (this%tAutoEwald) then
      this%parEwald = getOptimalAlphaEwald(latVecs, recVecs, this%vol, this%tolEwald)
    end if
    ! The real-space sum must reach the distance where its terms fall below the tolerance, which
    ! depends on alpha. The pairs come from the EEQ's own dynamic neighbour list, so the neighbour
    ! list of the calculation keeps the input cutoff and the real-space cutoff can follow alpha at
    ! every lattice change.
    this%cutoff = max(this%cutoffInput, getMaxREwald(this%parEwald, this%tolEwald))
    call this%realNeigh%updateLatVecs(latVecs, recVecs / (2.0_dp * pi))
    call this%realNeigh%updateCutoff(this%cutoff)
    maxGEwald = getMaxGEwald(this%parEwald, this%vol, this%tolEwald)
    call getLatticePoints(this%recPoint, recVecs, latVecs/(2.0_dp*pi), maxGEwald,&
        & onlyInside=.true., reduceByInversion=.true., withoutOrigin=.true.)
    this%recPoint(:, :) = matmul(recVecs, this%recPoint)

    call this%cnCont%updateLatVecs(LatVecs)

    this%tCoordsUpdated = .false.

  end subroutine updateLatVecs


  !> Returns the atomic resolved energies due to the EEQ.
  subroutine getEnergies(this, energies)

    !> Instance of EEQ container
    class(TEeqCont), intent(inout) :: this

    !> Contains the atomic energy contributions on exit.
    real(dp), intent(out) :: energies(:)

    @:ASSERT(allocated(this%energies))
    @:ASSERT(this%tCoordsUpdated)
    @:ASSERT(size(energies) == this%nAtom)

    energies(:) = this%energies

  end subroutine getEnergies


  !> Returns the atomic resolved energies due to the EEQ.
  subroutine getCharges(this, charges)

    !> Instance of EEQ container
    class(TEeqCont), intent(inout) :: this

    !> Contains the atomic partial charges on exit.
    real(dp), intent(out) :: charges(:)

    @:ASSERT(allocated(this%charges))
    @:ASSERT(this%tCoordsUpdated)
    @:ASSERT(size(charges) == this%nAtom)

    charges(:) = this%charges

  end subroutine getCharges


  !> Adds the atomic gradients to the provided vector.
  subroutine addGradientsEnergy(this, gradients)

    !> Instance of EEQ container
    class(TEeqCont), intent(inout) :: this

    !> The vector to increase by the gradients.
    real(dp), intent(inout) :: gradients(:,:)

    @:ASSERT(allocated(this%gradients))
    @:ASSERT(this%tCoordsUpdated)
    @:ASSERT(all(shape(gradients) == [3, this%nAtom]))

    gradients(:,:) = gradients + this%gradients

  end subroutine addGradientsEnergy


  !> Adds the atomic gradients to the provided vector.
  subroutine addGradientsCharges(this, gradients, dEdq, beta)

    !> Instance of EEQ container
    class(TEeqCont), intent(inout) :: this

    !> The vector to increase by the gradients.
    real(dp), intent(inout) :: gradients(:,:)

    !> Derivative of the energy expression w.r.t. the partial charges
    real(dp), intent(in) :: dEdq(:)

    !> Optional scaling factor
    real(dp), intent(in), optional :: beta
    real(dp) :: beta0

    if (present(beta)) then
      beta0 = beta
    else
      beta0 = 1.0_dp
    end if

    @:ASSERT(allocated(this%dqdr))
    @:ASSERT(this%tCoordsUpdated)
    @:ASSERT(all(shape(gradients) == [3, this%nAtom]))
    @:ASSERT(size(dEdq) == this%nAtom)

    call gemv(gradients, this%dqdr, dEdq, beta=beta0)

  end subroutine addGradientsCharges


  !> Returns the stress tensor.
  subroutine addStressEnergy(this, stress)

    !> Instance of EEQ container
    class(TEeqCont), intent(inout) :: this

    !> Stress tensor from the EEQ
    real(dp), intent(inout) :: stress(:,:)

    @:ASSERT(allocated(this%stress))
    @:ASSERT(this%tCoordsUpdated)
    @:ASSERT(all(shape(stress) == [3, 3]))

    stress(:,:) = stress(:,:) + this%stress

  end subroutine addStressEnergy


  !> Returns the stress tensor.
  subroutine addStressCharges(this, stress, dEdq, beta)

    !> Instance of EEQ container
    class(TEeqCont), intent(inout) :: this

    !> Stress tensor from the EEQ
    real(dp), intent(inout) :: stress(:,:)

    !> Derivative of the energy expression w.r.t. the partial charges
    real(dp), intent(in) :: dEdq(:)

    !> Optional scaling factor
    real(dp), intent(in), optional :: beta
    real(dp) :: beta0

    if (present(beta)) then
      beta0 = beta
    else
      beta0 = 1.0_dp
    end if

    @:ASSERT(allocated(this%dqdL))
    @:ASSERT(this%tCoordsUpdated)
    @:ASSERT(all(shape(stress) == [3, 3]))
    @:ASSERT(size(dEdq) == this%nAtom)

    call gemv(stress, this%dqdL, dEdq, beta=beta0)

  end subroutine addStressCharges


  !> Estimates the real space cutoff of the EEQ interaction.
  function getRCutoff(this) result(cutoff)

    !> Instance of EEQ container
    class(TEeqCont), intent(inout) :: this

    !> Resulting cutoff
    real(dp) :: cutoff

    cutoff = max(this%cutoffInput, this%cnCont%getRCutoff())

  end function getRCutoff

  !> Generates full interaction matrix for Gaussian charge distributions.
  subroutine getCoulombMatrixCluster(nAtom, coords, species, gam, rad, aMat)

    !> Number of atoms
    integer, intent(in) :: nAtom

    !> List of atomic coordinates.
    real(dp), intent(in) :: coords(:, :)

    !> Species of every atom.
    integer, intent(in) :: species(:)

    !> Element-specific chemical hardnesses
    real(dp), intent(in) :: gam(:)

    !> Element-specific charge widths / atomic radii
    real(dp), intent(in) :: rad(:)

    !> Interaction Matrix for each atom pair.
    real(dp), intent(out) :: aMat(:, :)

    integer :: iAt1, iSp1, iAt2f, iSp2
    real(dp) :: dist, vec(3), eta12

    aMat(:, :) = 0.0_dp

    !$OMP PARALLEL DEFAULT(NONE) &
    !$OMP SHARED(nAtom, species, gam, rad, coords, aMat) &
    !$OMP PRIVATE(iSp1, iAt2f, iSp2, vec, dist, eta12)
    !$OMP DO SCHEDULE(RUNTIME)
    do iAt1 = 1, nAtom
      iSp1 = species(iAt1)
      aMat(iAt1, iAt1) = gam(iSp1) + sqrt2pi / rad(iSp1)
      do iAt2f = iAt1 + 1, nAtom
        iSp2 = species(iAt2f)
        vec(:) = coords(:, iAt1) - coords(:, iAt2f)
        dist = sqrt(sum(vec**2))
        eta12 = 1.0_dp / sqrt(rad(iSp1)**2 + rad(iSp2)**2)
        aMat(iAt2f, iAt1) = erfwrap(eta12 * dist) / dist
        aMat(iAt1, iAt2f) = aMat(iAt2f, iAt1)
      end do
    end do
    !$OMP END DO
    !$OMP END PARALLEL

  end subroutine getCoulombMatrixCluster


  !> Derivatives of interaction matrix for Gaussian charge distributions.
  subroutine getCoulombDerivsCluster(nAtom, coords, species, rad, qVec, aMatdr, aTrace)

    !> Number of atoms.
    integer, intent(in) :: nAtom

    real(dp), intent(in) :: coords(:, :)

    !> Species of every atom.
    integer, intent(in) :: species(:)

    !> Element-specific charge widths / atomic radii
    real(dp), intent(in) :: rad(:)

    !> List of charges on each atom.
    real(dp), intent(in) :: qVec(:)

    !> Contains the derivative on exit.
    real(dp), intent(out) :: aMatdr(:, :, :)

    !> Contains the `trace' derivative on exit.
    real(dp), intent(out) :: aTrace(:, :)

    integer :: iAt1, iAt2f, iSp1, iSp2, ic
    real(dp) :: dist, vec(3), aTmp(3), arg, eta12, aij, aji

    aMatdr(:,:,:) = 0.0_dp
    aTrace(:,:) = 0.0_dp

    !$omp parallel default(none) shared(aTrace, aMatdr) &
    !$omp shared(nAtom, species, rad, coords, qVec) &
    !$omp private(iAt2f, iSp1, iSp2, vec, dist, aTmp, arg, eta12, aij, aji, ic)
    !$omp do schedule(runtime)
    do iAt1 = 1, nAtom
      iSp1 = species(iAt1)
      do iAt2f = 1, iAt1 - 1
        iSp2 = species(iAt2f)
        vec(:) = coords(:, iAt1) - coords(:, iAt2f)
        dist = sqrt(sum(vec**2))
        eta12 = 1.0_dp / sqrt(rad(iSp1)**2 + rad(iSp2)**2)
        arg = dist * eta12
        aTmp = vec * (2.0_dp * eta12 / sqrtpi * exp(-arg*arg) - erfwrap(arg)/dist) / dist**2
        do ic = 1, 3
          aij = aTmp(ic) * qVec(iAt2f)
          aji = aTmp(ic) * qVec(iAt1)
          !$omp atomic
          aTrace(ic, iAt1) = aTrace(ic, iAt1) + aij
          !$omp atomic
          aTrace(ic, iAt2f) = aTrace(ic, iAt2f) - aji
          !$omp atomic
          aMatdr(ic, iAt1, iAt2f) = aMatdr(ic, iAt1, iAt2f) + aji
          !$omp atomic
          aMatdr(ic, iAt2f, iAt1) = aMatdr(ic, iAt2f, iAt1) - aij
        end do
      end do
    end do
    !$omp end do
    !$omp end parallel

  end subroutine getCoulombDerivsCluster


  !> Generates full interaction matrix for Gaussian charge distributions.
  subroutine getCoulombMatrixPeriodic(nAtom, coords, species, realNeigh, recPoint, gam, rad, alpha,&
      & volume, aMat)

    !> Nr. of atoms (without periodic images)
    integer, intent(in) :: nAtom

    !> Species of every atom.
    integer, intent(in) :: species(:)

    !> List of atomic coordinates (all atoms).
    real(dp), intent(in) :: coords(:, :)

    !> Neighbours (images) of the central-cell atoms within the real-space cutoff
    type(TDynNeighList), target, intent(in) :: realNeigh

    !> Contains the points included in the reciprocal sum.
    !  The set should not include the origin or inversion related points.
    real(dp), intent(in) :: recPoint(:, :)

    !> Element-specific chemical hardnesses
    real(dp), intent(in) :: gam(:)

    !> Element-specific charge widths / atomic radii
    real(dp), intent(in) :: rad(:)

    !> Parameter for Ewald summation.
    real(dp), intent(in) :: alpha

    !> Volume of the real space unit cell.
    real(dp), intent(in) :: volume

    !> Matrix of 1/R values for each atom pair.
    real(dp), intent(out) :: aMat(:, :)

    aMat(:, :) = 0.0_dp

    ! Real space part of the Ewald sum.
    call addRealSpaceContribs(nAtom, coords, species, realNeigh, gam, rad, alpha, aMat)

    ! Reciprocal space part of the Ewald sum.
    call addEwaldContribs(nAtom, coords, recPoint, alpha, volume, aMat)

  end subroutine getCoulombMatrixPeriodic


  !> Derivatives of interaction matrix for Gaussian charge distributions.
  subroutine getCoulombDerivsPeriodic(nAtom, coords, species, realNeigh, recPoint, alpha, volume,&
      & rad, qVec, aMatdr, aMatdL, aTrace)

    !> Number of atoms
    integer, intent(in) :: nAtom

    !> List of atomic coordinates (all atoms).
    real(dp), intent(in) :: coords(:, :)

    !> Species of every atom.
    integer, intent(in) :: species(:)

    !> Neighbours (images) of the central-cell atoms within the real-space cutoff
    type(TDynNeighList), target, intent(in) :: realNeigh

    !> Contains the points included in the reciprocal sum.
    !  The set should not include the origin or inversion related points.
    real(dp), intent(in) :: recPoint(:, :)

    !> Parameter for Ewald summation.
    real(dp), intent(in) :: alpha

    !> Volume of the real space unit cell.
    real(dp), intent(in) :: volume

    !> Element-specific charge widths / atomic radii
    real(dp), intent(in) :: rad(:)

    !> List of charges on each atom
    real(dp), intent(in) :: qVec(:)

    !> Contains the derivative on exit.
    real(dp), intent(out) :: aMatdr(:, :, :)

    !> Contains the strain derivative of A q, +d(A q)/de, on exit.
    real(dp), intent(out) :: aMatdL(:, :, :)

    !> Contains the `trace' derivative on exit.
    real(dp), intent(out) :: aTrace(:, :)

    @:ASSERT(volume > 0.0_dp)

    aMatdr(:, :, :) = 0.0_dp
    aMatdL(:, :, :) = 0.0_dp
    aTrace(:, :) = 0.0_dp

    ! d(1/R)/dr real space
    call addRealSpaceDerivs(nAtom, coords, species, realNeigh, alpha, rad, qVec, aMatdr, aMatdL,&
        & aTrace)

    ! d(1/R)/dr reciprocal space
    call addEwaldDerivs(nAtom, coords, recPoint, alpha, volume, qVec, aMatdr, aMatdL, aTrace)

  end subroutine getCoulombDerivsPeriodic


  !> Reciprocal space contributions to interaction matrix.
  subroutine addEwaldContribs(nAtom, coords, recPoint, alpha, volume, aMat)

    !> Nr. of atoms (without periodic images)
    integer, intent(in) :: nAtom

    !> List of atomic coordinates (all atoms).
    real(dp), intent(in) :: coords(:, :)

    !> Contains the points included in the reciprocal sum.
    !  The set should not include the origin or inversion related points.
    real(dp), intent(in) :: recPoint(:, :)

    !> Parameter for Ewald summation.
    real(dp), intent(in) :: alpha

    !> Volume of the real space unit cell.
    real(dp), intent(in) :: volume

    !> Interaction Matrix for each atom pair.
    real(dp), intent(inout) :: aMat(:, :)

    integer :: iAt1, iAt2f
    real(dp) :: vec(3), rTerm, selfTerm

    @:ASSERT(volume > 0.0_dp)

    ! Diagonal (E = 1/2 q^T A q): reciprocal sum at r = 0 and background, each entering once,
    ! minus the atom's own L = 0 term contained in the reciprocal sum,
    ! lim_{r->0} erf(alpha r) / r = 2 alpha / sqrt(pi)
    selfTerm = ewaldReciprocal([0.0_dp, 0.0_dp, 0.0_dp], recPoint, alpha, volume)&
        & - pi / (volume * alpha**2) - 2.0_dp * alpha / sqrtpi

    ! Reciprocal space part of the Ewald sum.
    ! Workaround:nagfor 7.0 with combined DO and PARALLEL
    !$omp parallel do default(none) shared(aMat)&
    !$omp& shared(nAtom, alpha, volume, coords, recPoint, selfTerm)&
    !$omp& private(iAt2f, vec, rTerm)&
    !$omp& schedule(runtime)
    do iAt1 = 1, nAtom
      aMat(iAt1, iAt1) = aMat(iAt1, iAt1) + selfTerm
      do iAt2f = iAt1 + 1, nAtom
        vec(:) = coords(:, iAt1)-coords(:, iAt2f)
        rTerm = ewaldReciprocal(vec, recPoint, alpha, volume) - pi / (volume * alpha**2)
        !$omp atomic
        aMat(iAt2f, iAt1) = aMat(iAt2f, iAt1) + rTerm
        !$omp atomic
        aMat(iAt1, iAt2f) = aMat(iAt1, iAt2f) + rTerm
      end do
    end do

  end subroutine addEwaldContribs


  !> Reciprocal space contributions to derivative of interaction matrix.
  subroutine addEwaldDerivs(nAtom, coords, recPoint, alpha, volume, qVec, aMatdr, aMatdL, aTrace)

    !> Number of atoms
    integer, intent(in) :: nAtom

    !> List of atomic coordinates (all atoms).
    real(dp), intent(in) :: coords(:, :)

    !> Contains the points included in the reciprocal sum.
    !  The set should not include the origin or inversion related points.
    real(dp), intent(in) :: recPoint(:, :)

    !> Parameter for Ewald summation.
    real(dp), intent(in) :: alpha

    !> Volume of the real space unit cell.
    real(dp), intent(in) :: volume

    !> List of charges on each atom
    real(dp), intent(in) :: qVec(:)

    !> Contains the derivative on exit.
    real(dp), intent(inout) :: aMatdr(:, :, :)

    !> Contains the strain derivative on exit.
    real(dp), intent(inout) :: aMatdL(:, :, :)

    !> Contains the `trace' derivative on exit.
    real(dp), intent(inout) :: aTrace(:, :)

    integer :: iAt1, iAt2f, ic, jc
    real(dp) :: vec(3), aTmp(3), sigma(3, 3), aij, aji, sij, sji

    !$OMP PARALLEL DEFAULT(NONE) shared(aTrace, aMatdr, aMatdL) &
    !$OMP SHARED(nAtom, coords, recPoint, alpha, volume, qVec) &
    !$OMP PRIVATE(iAt2f, vec, aTmp, sigma, aij, aji, sij, sji, ic, jc)
    !$OMP DO SCHEDULE(RUNTIME)
    do iAt1 = 1, nAtom
      do iAt2f = iAt1, nAtom
        vec(:) = coords(:, iAt1) - coords(:, iAt2f)
        call derivStressEwaldRec(vec, recPoint, alpha, volume, aTmp, sigma)
        do ic = 1, 3
          aij = aTmp(ic) * qVec(iAt2f)
          aji = aTmp(ic) * qVec(iAt1)
          !$omp atomic
          aTrace(ic, iAt1) = aTrace(ic, iAt1) + aij
          !$omp atomic
          aTrace(ic, iAt2f) = aTrace(ic, iAt2f) - aji
          !$omp atomic
          aMatdr(ic, iAt1, iAt2f) = aMatdr(ic, iAt1, iAt2f) + aji
          !$omp atomic
          aMatdr(ic, iAt2f, iAt1) = aMatdr(ic, iAt2f, iAt1) - aij
          do jc = 1, 3
            sij = sigma(jc, ic) * qVec(iAt2f)
            sji = sigma(jc, ic) * qVec(iAt1)
            !$omp atomic
            aMatdL(jc, ic, iAt1) = aMatdL(jc, ic, iAt1) + sij
            if (iAt1 /= iAt2f) then
              !$omp atomic
              aMatdL(jc, ic, iAt2f) = aMatdL(jc, ic, iAt2f) + sji
            end if
          end do
        end do
      end do
    end do
    !$OMP END DO
    !$OMP END PARALLEL

  end subroutine addEwaldDerivs


  !> Real space contributions to interaction matrix.
  subroutine addRealSpaceContribs(nAtom, coords, species, realNeigh, gam, rad, alpha, aMat)

    !> Nr. of atoms (without periodic images)
    integer, intent(in) :: nAtom

    !> Atomic coordinates (central cell first)
    real(dp), intent(in) :: coords(:, :)

    !> Species of every atom.
    integer, intent(in) :: species(:)

    !> Neighbours (images) of the central-cell atoms within the real-space cutoff
    type(TDynNeighList), target, intent(in) :: realNeigh

    !> Element-specific chemical hardnesses
    real(dp), intent(in) :: gam(:)

    !> Element-specific charge widths / atomic radii
    real(dp), intent(in) :: rad(:)

    !> Parameter for Ewald summation.
    real(dp), intent(in) :: alpha

    !> Interaction Matrix for each atom pair.
    real(dp), intent(inout) :: aMat(:, :)

    type(TDynNeighList), pointer :: pNeigh
    integer :: iAt1

    pNeigh => realNeigh

    ! Workaround:nagfor 7.0 with combined DO and PARALLEL
    !$OMP PARALLEL DO DEFAULT(NONE) shared(aMat)&
    !$OMP& SHARED(nAtom, pNeigh, coords, species, gam, rad, alpha)&
    !$OMP& SCHEDULE(RUNTIME)
    do iAt1 = 1, nAtom
      call addRealSpaceAtomContribs_(iAt1, pNeigh, coords, species, gam, rad, alpha, aMat)
    end do
    !$OMP END PARALLEL DO

  end subroutine addRealSpaceContribs


  !> Real space contributions of the pairs of one central atom to the interaction matrix (the
  !! neighbour iterator is local to the call, so each thread has its own)
  subroutine addRealSpaceAtomContribs_(iAt1, pNeigh, coords, species, gam, rad, alpha, aMat)

    !> Central atom
    integer, intent(in) :: iAt1

    !> Neighbours (images) of the central-cell atoms within the real-space cutoff
    type(TDynNeighList), pointer, intent(in) :: pNeigh

    !> Atomic coordinates (central cell first)
    real(dp), intent(in) :: coords(:, :)

    !> Species of every atom.
    integer, intent(in) :: species(:)

    !> Element-specific chemical hardnesses
    real(dp), intent(in) :: gam(:)

    !> Element-specific charge widths / atomic radii
    real(dp), intent(in) :: rad(:)

    !> Parameter for Ewald summation.
    real(dp), intent(in) :: alpha

    !> Interaction Matrix for each atom pair.
    real(dp), intent(inout) :: aMat(:, :)

    type(TNeighIterator) :: iter
    real(dp) :: nbCoords(3, iterChunk_)
    integer :: nbImg(iterChunk_)
    real(dp) :: dist, eta12, rTerm
    integer :: iAt2f, iSp1, iSp2, iNeigh, nNeigh

    iSp1 = species(iAt1)
    aMat(iAt1, iAt1) = aMat(iAt1, iAt1) + gam(iSp1) + sqrt2pi/rad(iSp1)
    call TNeighIterator_init(iter, pNeigh, iAt1)
    nNeigh = iterChunk_
    do while (nNeigh == iterChunk_)
      call iter%getNextNeighbours(nNeigh, coords=nbCoords, img2CentCell=nbImg)
      do iNeigh = 1, nNeigh
        iAt2f = nbImg(iNeigh)
        iSp2 = species(iAt2f)
        dist = norm2(coords(:, iAt1) - nbCoords(:, iNeigh))
        eta12 = 1.0_dp/sqrt(rad(iSp1)**2 + rad(iSp2)**2)
        rTerm = (erfwrap(eta12 * dist) - erfwrap(alpha * dist)) / dist
        ! The dynamic list returns every pair (with all its images) only to the lower atom,
        ! iAt2f >= iAt1, so aMat(iAt2f, iAt1) and aMat(iAt1, iAt2f) are written by this call alone:
        ! no atomic update needed
        aMat(iAt2f, iAt1) = aMat(iAt2f, iAt1) + rTerm
        ! The list contains both images +L and -L of the atom itself, so its diagonal element
        ! receives each image once already
        if (iAt2f /= iAt1) then
          aMat(iAt1, iAt2f) = aMat(iAt1, iAt2f) + rTerm
        end if
      end do
    end do

  end subroutine addRealSpaceAtomContribs_


  !> Real space contributions to derivative of interaction matrix.
  subroutine addRealSpaceDerivs(nAtom, coords, species, realNeigh, alpha, rad, qVec, aMatdr,&
      & aMatdL, aTrace)

    !> Nr. of atoms (without periodic images)
    integer, intent(in) :: nAtom

    !> Atomic coordinates (central cell first)
    real(dp), intent(in) :: coords(:, :)

    !> Species of every atom.
    integer, intent(in) :: species(:)

    !> Neighbours (images) of the central-cell atoms within the real-space cutoff
    type(TDynNeighList), target, intent(in) :: realNeigh

    !> Parameter for Ewald summation.
    real(dp), intent(in) :: alpha

    !> Element-specific charge widths / atomic radii
    real(dp), intent(in) :: rad(:)

    !> List of charges on each atom.
    real(dp), intent(in) :: qVec(:)

    !> Contains the derivative on exit.
    real(dp), intent(inout) :: aMatdr(:, :, :)

    !> Contains the strain derivative on exit.
    real(dp), intent(inout) :: aMatdL(:, :, :)

    !> Contains the `trace' derivative on exit.
    real(dp), intent(inout) :: aTrace(:, :)

    type(TDynNeighList), pointer :: pNeigh
    integer :: iAt1

    pNeigh => realNeigh

    !$OMP PARALLEL DO DEFAULT(NONE) shared(aTrace, aMatdr, aMatdL) &
    !$OMP SHARED(nAtom, pNeigh, species, coords, rad, qVec, alpha) &
    !$OMP SCHEDULE(RUNTIME)
    do iAt1 = 1, nAtom
      call addRealSpaceAtomDerivs_(iAt1, pNeigh, coords, species, alpha, rad, qVec, aMatdr,&
          & aMatdL, aTrace)
    end do
    !$OMP END PARALLEL DO

  end subroutine addRealSpaceDerivs


  !> Real space contributions of the pairs of one central atom to the derivative of the interaction
  !! matrix (the neighbour iterator is local to the call, so each thread has its own)
  subroutine addRealSpaceAtomDerivs_(iAt1, pNeigh, coords, species, alpha, rad, qVec, aMatdr,&
      & aMatdL, aTrace)

    !> Central atom
    integer, intent(in) :: iAt1

    !> Neighbours (images) of the central-cell atoms within the real-space cutoff
    type(TDynNeighList), pointer, intent(in) :: pNeigh

    !> Atomic coordinates (central cell first)
    real(dp), intent(in) :: coords(:, :)

    !> Species of every atom.
    integer, intent(in) :: species(:)

    !> Parameter for Ewald summation.
    real(dp), intent(in) :: alpha

    !> Element-specific charge widths / atomic radii
    real(dp), intent(in) :: rad(:)

    !> List of charges on each atom.
    real(dp), intent(in) :: qVec(:)

    !> Derivative, the elements (:, iAt1, iAt2f) and (:, iAt2f, iAt1) of the pairs are added to
    real(dp), intent(inout) :: aMatdr(:, :, :)

    !> Strain derivative to add to
    real(dp), intent(inout) :: aMatdL(:, :, :)

    !> `Trace' derivative to add to
    real(dp), intent(inout) :: aTrace(:, :)

    type(TNeighIterator) :: iter
    real(dp) :: nbCoords(3, iterChunk_)
    integer :: nbImg(iterChunk_)
    real(dp) :: dist, vec(3), aTmp(3), arg, eta12, ewl, aij, aji, sij, sji
    integer :: iAt2f, iSp1, iSp2, iNeigh, ic, jc, nNeigh

    iSp1 = species(iAt1)
    call TNeighIterator_init(iter, pNeigh, iAt1)
    nNeigh = iterChunk_
    do while (nNeigh == iterChunk_)
      call iter%getNextNeighbours(nNeigh, coords=nbCoords, img2CentCell=nbImg)
      do iNeigh = 1, nNeigh
        vec(:) = coords(:, iAt1) - nbCoords(:, iNeigh)
        iAt2f = nbImg(iNeigh)
        iSp2 = species(iAt2f)
        dist = norm2(vec)
        eta12 = 1.0_dp/sqrt(rad(iSp1)**2 + rad(iSp2)**2)
        arg = dist * eta12
        ewl = dist * alpha
        aTmp = ((2*eta12 / sqrtpi * exp(-arg *arg) - erfwrap(arg) / dist) &
            & - (2*alpha / sqrtpi * exp(-ewl *ewl) - erfwrap(ewl) / dist)) * vec / dist**2
        do ic = 1, 3
          aij = aTmp(ic) * qVec(iAt2f)
          aji = aTmp(ic) * qVec(iAt1)
          !$omp atomic
          aTrace(ic, iAt1) = aTrace(ic, iAt1) + aij
          !$omp atomic
          aTrace(ic, iAt2f) = aTrace(ic, iAt2f) - aji
          ! aMatdr(:, iAt1, iAt2f) and aMatdr(:, iAt2f, iAt1) are written by this call alone, as
          ! the dynamic list returns every pair (with all its images) to the lower atom only
          aMatdr(ic, iAt1, iAt2f) = aMatdr(ic, iAt1, iAt2f) + aji
          aMatdr(ic, iAt2f, iAt1) = aMatdr(ic, iAt2f, iAt1) - aij
          do jc = 1, 3
            sij = aTmp(ic) * vec(jc) * qVec(iAt2f)
            sji = aTmp(ic) * vec(jc) * qVec(iAt1)
            !$omp atomic
            aMatdL(jc, ic, iAt1) = aMatdL(jc, ic, iAt1) + sij
            if (iAt1 /= iAt2f) then
              !$omp atomic
              aMatdL(jc, ic, iAt2f) = aMatdL(jc, ic, iAt2f) + sji
            end if
          end do
        end do
      end do
    end do

  end subroutine addRealSpaceAtomDerivs_


  !> Electronegativity equilibration charge model
  subroutine getEEQCharges(nAtom, coords, species, charge, recPoint, alpha, volume, chi, kcn,&
      & gam, rad, cn, dcndr, dcndL, status, energies, gradients, stress, qAtom, dqdr, dqdL,&
      & realNeigh)

    !> Number of atoms
    integer, intent(in) :: nAtom

    !> List of atomic coordinates.
    real(dp), intent(in) :: coords(:, :)

    !> Species of every atom.
    integer, intent(in) :: species(:)

    !> Total molecular charge.
    real(dp), intent(in) :: charge

    !> Contains the points included in the reciprocal sum.
    !  The set should not include the origin or inversion related points.
    real(dp), allocatable, intent(in) :: recPoint(:, :)

    !> Parameter for Ewald summation.
    real(dp), intent(in) :: alpha

    !> Volume of the real space unit cell.
    real(dp), intent(in) :: volume

    !> Element-specific electronegativity
    real(dp), intent(in) :: chi(:)

    !> Element-specific chemical hardnesses
    real(dp), intent(in) :: gam(:)

    !> Element-specific CN scaling constant
    real(dp), intent(in) :: kcn(:)

    !> Element-specific charge widths / atomic radii
    real(dp), intent(in) :: rad(:)

    !> Error function coordination number.
    real(dp), intent(in) :: cn(:)

    !> Derivative of the CN with respect to the Cartesian coordinates.
    real(dp), intent(in) :: dcndr(:, :, :)

    !> Negative derivative of the CN with respect to strain deformations, -dCN/de (stress sign
    !! convention, as returned by TCNCont).
    real(dp), intent(in) :: dcndL(:, :, :)

    !> Status of operation
    type(TStatus), intent(out) :: status

    !> Updated energy vector at return
    real(dp), intent(inout), optional :: energies(:)

    !> Updated gradient vector at return
    real(dp), intent(inout), optional :: gradients(:, :)

    !> Updated stress tensor at return
    real(dp), intent(inout), optional :: stress(:, :)

    !> Atomic partial charges.
    real(dp), intent(out), optional :: qAtom(:)

    !> Derivative of partial charges w.r.t. cartesian coordinates.
    real(dp), intent(out), optional :: dqdr(:, :, :)

    !> Negative derivative of partial charges w.r.t. strain deformations, -dq/de (stress sign
    !! convention).
    real(dp), intent(out), optional :: dqdL(:, :, :)

    !> Neighbours (images) of the central-cell atoms within the real-space cutoff (periodic)
    type(TDynNeighList), intent(in), optional :: realNeigh

    real(dp), parameter :: small = 1.0e-14_dp

    !> Matrix of 1/R values for each atom pair.
    real(dp), allocatable :: aMat(:, :)
    real(dp), allocatable :: xVec(:)
    real(dp), allocatable :: xFac(:)
    real(dp), allocatable :: qVec(:)

    real(dp), allocatable :: aInv(:, :)

    real(dp), allocatable :: aMatdr(:, :, :)
    real(dp), allocatable :: aMatdL(:, :, :)
    real(dp), allocatable :: aTrace(:, :)

    logical :: tPeriodic
    integer :: nDim
    integer :: iAt1, iSp1, ii
    real(dp) :: tmp

    tPeriodic = allocated(recPoint)

    nDim = nAtom + 1
    allocate(xVec(nDim), xFac(nAtom), aMatdr(3, nAtom, nDim), aMat(nDim, nDim), &
        & aInv(nDim, nDim), qVec(nDim), aMatdL(3, 3, nDim), aTrace(3, nAtom))

    ! Step 1: construct RHS for linear system
    do iAt1 = 1, nAtom
      iSp1 = species(iAt1)
      tmp = kcn(iSp1) / (sqrt(cn(iAt1)) + small)
      xVec(iAt1) = -chi(iSp1) + tmp*cn(iAt1)
      xFac(iAt1) = -0.5_dp*tmp
    end do
    xVec(nDim) = charge

    ! Step 2: construct interaction matrix
    if (tPeriodic) then
      @:ASSERT(present(realNeigh))
      call getCoulombMatrixPeriodic(nAtom, coords, species, realNeigh, recPoint, gam, rad, alpha,&
          & volume, aMat)
    else
      call getCoulombMatrixCluster(nAtom, coords, species, gam, rad, aMat)
    end if

    aMat(nDim, 1:nAtom) = 1.0_dp
    aMat(1:nAtom, nDim) = 1.0_dp
    aMat(nDim, nDim) = 0.0_dp

    ! Step 3: invert linear system
    aInv(:, :) = aMat
    call symmatinv(aInv, status)
    @:PROPAGATE_ERROR(status)
    qVec(:) = 0.0_dp
    call hemv(qVec, aInv, xVec)

    ! Step 4: return atom resolved energies if requested, xVec is scratch
    if (present(energies)) then
      call hemv(xVec, aMat, qVec, alpha=0.5_dp, beta=-1.0_dp)
      energies(:) = energies(:) + xVec(:nAtom) * qVec(:nAtom)
    end if
    deallocate(xVec) ! free xVec to avoid using it later

    ! Step 5: get derivative of interaction matrix
    if (tPeriodic) then
      call getCoulombDerivsPeriodic(nAtom, coords, species, realNeigh, recPoint, alpha, volume,&
          & rad, qVec, aMatdr, aMatdL, aTrace)
      ! aMatdL holds +d(A q)/de, while dcndL, dqdL and the stress follow the stress sign convention
      ! (-d/de)
      aMatdL(:,:,:) = -aMatdL
    else
      call getCoulombDerivsCluster(nAtom, coords, species, rad, qVec, aMatdr, aTrace)
      aMatdL(:,:,:) = 0.0_dp
    end if

    if (present(stress)) then
      ! Coulomb part of -dE/de = -1/2 q^T dA/de q + q^T dx/de
      call gemv(stress, aMatdL, qVec, alpha=0.5_dp, beta=1.0_dp)
    end if

    do iAt1 = 1, nAtom
      aMatdr(:, :, iAt1) = aMatdr(:, :, iAt1) + dcndr(:, :, iAt1) * xFac(iAt1)
      aMatdL(:, :, iAt1) = aMatdL(:, :, iAt1) + dcndL(:, :, iAt1) * xFac(iAt1)
    end do

    if (present(gradients)) then
      call gemv(gradients, aMatdr, qVec, beta=1.0_dp)
    end if

    if (present(stress)) then
      ! CN part of -dE/de, dcndL * xFac = +dx/de
      call gemv(stress, dcndL, xFac * qVec(:nAtom), beta=1.0_dp)
    end if

    do iAt1 = 1, nAtom
      aMatdr(:, iAt1, iAt1) = aMatdr(:, iAt1, iAt1) + aTrace(:, iAt1)
    end do

    if (present(dqdr) .or. present(dqdL)) then
      ! Symmetrise inverted matrix
      do ii = 1, nDim
        aInv(ii, ii+1:nDim) = aInv(ii+1:nDim, ii)
      end do
    end if

    if (present(dqdr)) then
      dqdr(:, :, :) = 0.0_dp
      call gemm(dqdr, aMatdr, aInv, alpha=-1.0_dp)
    end if

    if (present(dqdL)) then
      dqdL(:, :, :) = 0.0_dp
      call gemm(dqdL, aMatdL, aInv, alpha=-1.0_dp)
    end if

    if (present(qAtom)) then
      qAtom(:) = qVec(:nAtom)
    end if

  end subroutine getEEQCharges


end module dftbp_dftb_encharges
