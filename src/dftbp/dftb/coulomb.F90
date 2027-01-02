!--------------------------------------------------------------------------------------------------!
!  DFTB+: general package for performing fast atomistic simulations                                !
!  Copyright (C) 2006 - 2026  DFTB+ developers group                                               !
!                                                                                                  !
!  See the LICENSE file for terms of usage and distribution.                                       !
!--------------------------------------------------------------------------------------------------!

#:include 'common.fypp'

!> Contains routines to calculate the coulombic interaction in non periodic and periodic systems.
module dftbp_dftb_coulomb
  use dftbp_common_accuracy, only : dp, nSearchIter, tolSameDist, tolSameDist2
  use dftbp_common_constants, only : pi
  use dftbp_common_environment, only : TLocalEnv, TGroupEnv
  use dftbp_common_schedule, only : assembleChunks, distributeRangeInChunks,&
      & distributeRangeInChunks2
  use dftbp_geometry_boundarycond, only : boundaryCondsEnum
  use dftbp_dftb_periodic, only : getCellTranslations, getLatticePoints, TNeighbourList
  use dftbp_io_message, only : error
  use dftbp_math_blasroutines, only : hemv
  use dftbp_math_errorfunction, only : erfcwrap, erfwrap
  use dftbp_type_commontypes, only : TOrbitals
  use dftbp_type_dynneighlist, only : TDynNeighList, TDynNeighList_init, TNeighIterator,&
      & TNeighIterator_init
#:if WITH_MPI
  use dftbp_extlibs_mpifx, only : MPI_SUM, mpifx_allreduceip
#:endif
#:if WITH_SCALAPACK
  use dftbp_extlibs_scalapackfx, only : blacsgrid, CSRC_, DLEN_, MB_, NB_, pblasfx_psymv, RSRC_,&
      & scalafx_cpg2l, scalafx_cpl2g, scalafx_getdescriptor, scalafx_getlocalshape,&
      & scalafx_indxl2g, scalafx_infog2l, scalafx_islocal
#:endif
  implicit none (type, external)

  private
  public :: TCoulombInput, TCoulomb, TCoulomb_init
  public :: invRCluster, invRPeriodic, sumInvR, addInvRPrime, getOptimalAlphaEwald, getMaxGEwald
  public :: getMaxREwald, invRStress, calcInvRPrimeAsymm
  public :: addInvRPrimeXlbomd
  public :: ewaldReal, ewaldReciprocal, derivEwaldReal, derivEwaldReciprocal, derivStressEwaldRec


  !> Input data for coulombic interaction container
  type :: TCoulombInput

    !> If > 0 -> manual setting for alpha
    real(dp) :: ewaldAlpha = 0.0_dp

    !> Ewald tolerance
    real(dp) :: tolEwald = 0.0_dp

    !> Boundary condition
    integer :: boundaryCond = boundaryCondsEnum%unknown

  end type TCoulombInput


  !> Calculates the coulombic interaction in non-periodic and periodic systems.
  type :: TCoulomb
    private

    !> Parameter for Ewald
    real(dp), public :: alpha

    !> Stores 1/r between atom pairs
    real(dp), allocatable, public :: invRMat(:,:)

    !> number of atoms
    integer :: nAtom_

    !> Boundary condition for coulombic interaction evaluation
    integer :: boundaryCond_

    !> lattice vectors if periodic
    real(dp) :: latVecs_(3, 3)

    !> reciprocal lattice vectors
    real(dp) :: recVecs_(3, 3)

    !> Cell volume
    real(dp), public :: volume_

    !> Coordinates of the atoms in the central cell
    real(dp), allocatable :: coords_(:,:)

    !> Lattice points for reciprocal Ewald
    real(dp), allocatable, public :: gLatPoints_(:,:)

    !> Real lattice points for asymmetric Ewald sum
    real(dp), allocatable, public :: rLatPoints_(:,:)

    !> Dynamic neighbour list for the real space Ewald summation
    type(TDynNeighList), allocatable :: neighList_

    !> evaluate Ewald parameter
    logical :: autoEwald_

    !> Ewald tolerance
    real(dp) :: tolEwald_

    !> are the coordinates current?
    logical :: coordsUpdated_

    !> are the charges current?
    logical :: chargesUpdated_

    !> Shift vector per atom
    real(dp), allocatable :: shiftPerAtom_(:)

    !> Negative gross charge per atom
    real(dp), allocatable :: deltaQAtom_(:)

  #:if WITH_SCALAPACK
    !> Descriptor for 1/R matrix
    integer, public :: descInvRMat_(DLEN_)

    !> Descriptor for charge vector
    integer :: descQVec_(DLEN_)

    !> Distributed potential
    real(dp), allocatable :: shiftPerAtomGlobal_(:,:)

    !> Distributed charge vector
    real(dp), allocatable :: qGlobal_(:,:)
  #:endif

  contains

    !> Update internal copy of coordinates
    procedure :: updateCoords

    !> Update internal copy of lattice vectors
    procedure :: updateLatVecs

    !> Get energy contributions
    procedure :: addEnergy

    !> Get force contributions
    procedure :: addGradients

    !> Get stress tensor contributions
    procedure :: addStress

    !> Updates with changed charges for the instance
    procedure :: updateCharges

    !> Update potential shifts for the instance
    procedure :: updateShifts

    !> Returns shifts per atom
    procedure :: addShiftPerAtom

    !> Returns shifts per shell
    procedure :: addShiftPerShell

    !> Get the variables relate to periodic information
    procedure :: getPeriodicInfo

    !> Calculates the -1/R**2 deriv contribution for all atoms for the non-periodic case
    procedure :: addInvRPrimeClusterMat

    !> Calculates the -1/R**2 deriv contribution for the periodic case
    procedure :: addInvRPrimePeriodicMat

    !> Sums up the potential at specified coordinates due to charges at other positions
    procedure :: getPotential

    !> Sums up the potential gradients at specified coordinates due to charges at other positions
    procedure :: getPotentialGradient

    !> Adds the forces created by the external charges on charged atoms
    procedure :: addExternalPotGrad

    !> Calculate -1/R**2 due to
    procedure :: invRPrimeCluster
    procedure :: invRPrimePeriodic
    generic :: invRPrime => invRPrimeCluster, invRPrimePeriodic

  end type TCoulomb


  !> 1/r interaction for all atoms with another group
  interface sumInvR
    module procedure sumInvRClusterAsymm
    module procedure sumInvRPeriodicAsymm
  end interface sumInvR


  !> 1/r^2
  interface addInvRPrime
    module procedure addInvRPrimeCluster
    module procedure addInvRPrimeClusterAsymm
    module procedure addInvRPrimePeriodic
    module procedure addInvRPrimePeriodicAsymm
  end interface addInvRPrime


  !> 1/r^2 term for extended lagrangian
  interface addInvRPrimeXlbomd
    module procedure addInvRPrimeXlbomdCluster
    module procedure addInvRPrimeXlbomdPeriodic
  end interface addInvRPrimeXlbomd


  !> 1/r^2 potential, derivatives for interaction between atoms and ext. charges
  interface calcInvRPrimeAsymm
    module procedure calcInvRPrimeAsymmCluster
    module procedure calcInvRPrimeAsymmPeriodic
  end interface calcInvRPrimeAsymm


  !> Maximal argument value of erf, after which it is constant
  real(dp), parameter :: erfArgLimit_ = 10.0_dp

  !> Chunk size to use when obtaining neighbours dynamically via an iterator
  integer, parameter :: iterChunkSize_ = 1000

  !> Boundary conditions the module can handle
  integer, parameter :: implementedBoundaryConds_(*) = [&
      & boundaryCondsEnum%cluster, boundaryCondsEnum%pbc3d]


contains


  !> Initializes a coulomb calculator
  subroutine TCoulomb_init(this, input, env, nAtom)

    !> Data structure
    class(TCoulomb), intent(out) :: this

    !> Input data for coulombic interaction container
    class(TCoulombInput), intent(in) :: input

    !> Environment settings
    type(TGroupEnv), intent(in) :: env

    !> Nr. of atoms in the system
    integer, intent(in) :: nAtom

  #:if WITH_SCALAPACK
    integer :: nRowLoc, nColLoc
  #:endif

    @:ASSERT(any(input%boundaryCond == implementedBoundaryConds_))

    this%nAtom_ = nAtom
    allocate(this%coords_(3, nAtom))

    this%boundaryCond_ = input%boundaryCond

    if (this%boundaryCond_ == boundaryCondsEnum%pbc3d) then
      this%alpha = input%ewaldAlpha
      this%autoEwald_ = this%alpha <= 0.0_dp
      this%tolEwald_ = input%tolEwald
      allocate(this%neighList_)
      ! Using placeholder cutoff for real space neighbour list. It will be updated with correct
      ! value once lattice vectors and actual cutoff are known.
      call TDynNeighList_init(this%neighList_, 0.0_dp, this%nAtom_, .true.)
    end if

  #:if WITH_SCALAPACK
    if (env%blacs%atomGrid%iproc /= -1) then
      call scalafx_getdescriptor(env%blacs%atomGrid, nAtom, nAtom, env%blacs%rowBlockSize,&
          & env%blacs%columnBlockSize, this%descInvRMat_)
      call scalafx_getlocalshape(env%blacs%atomGrid, this%descInvRMat_, nRowLoc, nColLoc)
      allocate(this%invRMat(nRowLoc, nColLoc))
      call scalafx_getdescriptor(env%blacs%atomGrid, 1, nAtom, env%blacs%rowBlockSize,&
          & env%blacs%columnBlockSize, this%descQVec_)
      call scalafx_getlocalshape(env%blacs%atomGrid, this%descQVec_, nRowLoc, nColLoc)
      allocate(this%shiftPerAtomGlobal_(nRowLoc, nColLoc))
      allocate(this%qGlobal_(nRowLoc, nColLoc))
    end if
  #:else
    allocate(this%invRMat(nAtom, nAtom))
  #:endif

    ! Initialise arrays for charge differences
    allocate(this%deltaQAtom_(nAtom))

    ! Initialise arrays for potential shifts
    allocate(this%shiftPerAtom_(nAtom))

    this%coordsUpdated_ = .false.
    this%chargesUpdated_ = .false.

  end subroutine TCoulomb_init


  !> Update internal stored coordinates
  subroutine updateCoords(this, env, neighList, coords, species)

    !> Data structure
    class(TCoulomb), intent(inout) :: this

    !> Computational environment settings
    type(TGroupEnv), intent(in) :: env

    !> List of neighbours to atoms
    type(TNeighbourList), intent(in) :: neighList

    !> Atomic coordinates
    real(dp), intent(in) :: coords(:,:)

    !> Central cell chemical species
    integer, intent(in) :: species(:)

    this%coords_(:,:) = coords(:, 1:this%nAtom_)
    if (this%boundaryCond_ == boundaryCondsEnum%pbc3d) then
      call this%neighList_%updateCoords(coords(:, 1:this%nAtom_))
    end if

    ! If process is outside of atom grid, skip invRMat calculation
    if (allocated(this%invRMat)) then
      if (this%boundaryCond_ == boundaryCondsEnum%pbc3d) then
        call invRPeriodic(env, this%nAtom_, coords, this%neighList_, this%gLatPoints_, this%alpha,&
            & this%volume_, this%invRMat)
      else
        call invRCluster(env, this%nAtom_, coords, this%invRMat)
      end if
    end if

    this%coordsUpdated_ = .true.
    this%chargesUpdated_ = .false.

  end subroutine updateCoords


  !> Update internal copy of lattice vectors
  subroutine updateLatVecs(this, latVecs, recVecs, volume)

    !> Data structure
    class(TCoulomb), intent(inout) :: this

    !> New lattice vectors
    real(dp), intent(in) :: latVecs(:,:)

    !> New reciprocal lattice vectors
    real(dp), intent(in) :: recVecs(:,:)

    !> New volume
    real(dp), intent(in) :: volume

    real(dp) :: maxREwald, maxGEwald

    real(dp), allocatable :: tempCellVecs(:,:)

    @:ASSERT(all(shape(latVecs) == shape(this%latVecs_)))

    if (this%autoEwald_) then
      this%alpha = getOptimalAlphaEwald(latVecs, recVecs, volume, this%tolEwald_)
    end if
    maxREwald = getMaxREwald(this%alpha, this%tolEwald_)
    call this%neighList_%updateCutoff(maxREwald)

    maxGEwald = getMaxGEwald(this%alpha, volume, this%tolEwald_)
    call getLatticePoints(this%gLatPoints_, recVecs, latVecs/(2.0_dp*pi), maxGEwald,&
        & onlyInside=.true., reduceByInversion=.true., withoutOrigin=.true.)
    this%gLatPoints_ = matmul(recVecs, this%gLatPoints_)

    this%volume_ = volume

    ! Fold charges back to central cell
    call getCellTranslations(tempCellVecs, this%rLatPoints_, latVecs, recVecs / (2.0_dp * pi),&
        & maxREwald)

    call this%neighList_%updateLatVecs(latVecs, recVecs / (2.0_dp * pi))

    this%coordsUpdated_ = .false.
    this%chargesUpdated_ = .false.

  end subroutine updateLatVecs


  !> Get energy contributions from coulombic interactions
  subroutine addEnergy(this, energies, dQOut, dQOutAtom, dQOutShell)

    !> Data structure
    class(TCoulomb), intent(in) :: this

    !> Energy contributions for each atom
    real(dp), intent(inout) :: energies(:)

    !> Negative gross charge (present for XLBOMD)
    real(dp), intent(in), optional :: dQOut(:,:)

    !> Negative gross charge per atom (present for XLBOMD)
    real(dp), intent(in), optional :: dQOutAtom(:)

    !> Negative gross charge per shell (present for XLBOMD)
    real(dp), intent(in), optional :: dQOutShell(:,:)

    @:ASSERT(this%coordsUpdated_)
    @:ASSERT(this%chargesUpdated_)
    @:ASSERT(present(dQOut) .eqv. present(dQOutAtom))
    @:ASSERT(present(dQOut) .eqv. present(dQOutShell))
    @:ASSERT(size(energies) == this%nAtom_)

    if (present(dQOutAtom)) then
      ! XLBOMD: 1/2 sum_A (2 q_A - n_A) * shift(n_A)
      energies(:) = energies + 0.5_dp * this%shiftPerAtom_ * (2.0_dp * dQOutAtom - this%deltaQAtom_)
    else
      energies(:) = energies + 0.5_dp * this%shiftPerAtom_ * this%deltaQAtom_
    end if

  end subroutine addEnergy


  !> Get force contributions
  subroutine addGradients(this, env, coords, species, iNeighbour, img2CentCell, gradients, dQOut,&
      & dQOutAtom, dQOutShell)

    !> Data structure
    class(TCoulomb), intent(in) :: this

    !> Environment settings
    type(TGroupEnv), intent(in) :: env

    !> Atomic coordinates
    real(dp), intent(in) :: coords(:,:)

    !> Species for each atom
    integer, intent(in) :: species(:)

    !> List of neighbours for each atom
    integer, intent(in) :: iNeighbour(0:,:)

    !> Indexing of images of the atoms in the central cell
    integer, intent(in) :: img2CentCell(:)

    !> Gradient contributions
    real(dp), intent(inout) :: gradients(:,:)

    !> Negative gross charge (present for XLBOMD)
    real(dp), intent(in), optional :: dQOut(:,:)

    !> Negative gross charge per atom (present for XLBOMD)
    real(dp), intent(in), optional :: dQOutAtom(:)

    !> Negative gross charge per shell (present for XLBOMD)
    real(dp), intent(in), optional :: dQOutShell(:,:)

    @:ASSERT(this%coordsUpdated_)
    @:ASSERT(this%chargesUpdated_)
    @:ASSERT(present(dQOut) .eqv. present(dQOutAtom))
    @:ASSERT(present(dQOut) .eqv. present(dQOutShell))
    @:ASSERT(all(shape(gradients) == [3, this%nAtom_]))

    ! 1/R contribution
    if (present(dQOutAtom)) then
      if (this%boundaryCond_ == boundaryCondsEnum%pbc3d) then
        call addInvRPrimeXlbomd(env, this%nAtom_, coords, this%neighList_, this%gLatPoints_,&
            & this%alpha, this%volume_, this%deltaQAtom_, dQOutAtom, gradients)
      else
        call addInvRPrimeXlbomd(env, this%nAtom_, coords, this%deltaQAtom_, dQOutAtom, gradients)
      end if
    else
      if (this%boundaryCond_ == boundaryCondsEnum%pbc3d) then
        call addInvRPrime(env, this%nAtom_, coords, this%neighList_, this%gLatPoints_, this%alpha,&
            & this%volume_, this%deltaQAtom_, gradients)
      else
        call addInvRPrime(env, this%nAtom_, coords, this%deltaQAtom_, gradients)
      end if
    end if

  end subroutine addGradients


  !> Get stress tensor contributions
  subroutine addStress(this, env, coords, species, iNeighbour, img2CentCell, stress)

    !> Data structure
    class(TCoulomb), intent(in) :: this

    !> Computational environment settings
    type(TGroupEnv), intent(in) :: env

    !> Atomic coordinates
    real(dp), intent(in) :: coords(:,:)

    !> Species for each atom.
    integer, intent(in) :: species(:)

    !> List of neighbours for each atom.
    integer, intent(in) :: iNeighbour(0:,:)

    !> Indexing of images of the atoms in the central cell.
    integer, intent(in) :: img2CentCell(:)

    !> Stress tensor contributions
    real(dp), intent(inout) :: stress(:,:)

    real(dp) :: stTmp(3,3)

    @:ASSERT(this%coordsUpdated_)
    @:ASSERT(this%chargesUpdated_)
    @:ASSERT(all(shape(stress) == [3, 3]))

    ! 1/R contribution
    stTmp = 0.0_dp
    call invRStress(env, this%nAtom_, coords, this%neighList_, this%gLatPoints_, this%alpha,&
        & this%volume_, this%deltaQAtom_, stTmp)

    stress(:,:) = stress - 0.5_dp * stTmp

  end subroutine addStress


  !> Updates with changed charges for the instance.
  subroutine updateCharges(this, env, orb, species, deltaQAtom)

    !> Data structure
    class(TCoulomb), intent(inout) :: this

    !> Environment settings
    type(TLocalEnv), intent(in) :: env

    !> Contains information about the atomic orbitals in the system
    type(TOrbitals), intent(in) :: orb

    !> Species, shape: [nAtom]
    integer, intent(in) :: species(:)

    !> Negative gross charge for each atom
    real(dp), intent(in) :: deltaQAtom(:)

    @:ASSERT(this%coordsUpdated_)

    this%deltaQAtom_(:) = deltaQAtom

    this%chargesUpdated_ = .true.

  end subroutine updateCharges


  !> Update potential shifts. Call after updateCharges
  subroutine updateShifts(this, groupEnv, orb, species, iNeighbour, img2CentCell)

    !> Data structure
    class(TCoulomb), intent(inout), target :: this

    !> Environment of the current process group (the atom grid and the charge distribution belong
    !> to it)
    type(TGroupEnv), intent(in) :: groupEnv

    !> Contains information about the atomic orbitals in the system
    type(TOrbitals), intent(in) :: orb

    !> Species of the atoms (should not change during run)
    integer, intent(in) :: species(:)

    !> Neighbor indexes
    integer, intent(in) :: iNeighbour(0:,:)

    !> Mapping on atoms in the central cell
    integer, intent(in) :: img2CentCell(:)

  #:if WITH_SCALAPACK
    real(dp), pointer :: deltaQAtom2D(:,:), shiftPerAtom2D(:,:)
    integer :: ll
  #:endif

    @:ASSERT(this%coordsUpdated_)
    @:ASSERT(this%chargesUpdated_)

    this%shiftPerAtom_(:) = 0.0_dp

  #:if WITH_SCALAPACK
    if (groupEnv%blacs%atomGrid%iproc /= -1) then
      ll = size(this%deltaQAtom_)
      deltaQAtom2D(1:1, 1:ll) => this%deltaQAtom_
      ll = size(this%shiftPerAtom_)
      shiftPerAtom2D(1:1, 1:ll) => this%shiftPerAtom_
      call scalafx_cpl2g(groupEnv%blacs%atomGrid, deltaQAtom2D, this%descQVec_, 1, 1, this%qGlobal_)
      call pblasfx_psymv(this%invRMat, this%descInvRMat_, this%qGlobal_, this%descQVec_,&
          & this%shiftPerAtomGlobal_, this%descQVec_)
      call scalafx_cpg2l(groupEnv%blacs%atomGrid, this%descQVec_, 1, 1, this%shiftPerAtomGlobal_,&
          & shiftPerAtom2D)
    end if
    call mpifx_allreduceip(groupEnv%mpi%comm, this%shiftPerAtom_, MPI_SUM)
  #:else
    call hemv(this%shiftPerAtom_, this%invRMat, this%deltaQAtom_, 'L')
  #:endif

  end subroutine updateShifts


  !> Returns shifts per atom
  subroutine addShiftPerAtom(this, shiftPerAtom)

    !> Data structure
    class(TCoulomb), intent(in) :: this

    !> Shift per atom
    real(dp), intent(inout) :: shiftPerAtom(:)

    @:ASSERT(this%coordsUpdated_)
    @:ASSERT(this%chargesUpdated_)
    @:ASSERT(size(shiftPerAtom) == this%nAtom_)

    shiftPerAtom(:) = shiftPerAtom + this%shiftPerAtom_

  end subroutine addShiftPerAtom


  !> Returns shifts per atom
  subroutine addShiftPerShell(this, shiftPerShell)

    !> Data structure
    class(TCoulomb), intent(in) :: this

    !> Shift per shell
    real(dp), intent(inout) :: shiftPerShell(:,:)

    @:ASSERT(this%coordsUpdated_)
    @:ASSERT(this%chargesUpdated_)
    @:ASSERT(size(shiftPerShell, dim=2) == this%nAtom_)

  end subroutine addShiftPerShell


  !> Calculates the 1/R Matrix for all atoms for the non-periodic case.  Only the lower triangle is
  !! constructed.
  subroutine invRCluster(env, nAtom, coord, invRMat)

    !> Computational environment settings
    type(TGroupEnv), intent(in) :: env

    !> Number of atoms
    integer, intent(in) :: nAtom

    !> List of atomic coordinates
    real(dp), intent(in) :: coord(:,:)

    !> Matrix of 1/R values for each atom pair
    real(dp), intent(out) :: invRMat(:,:)

  #:if WITH_SCALAPACK
    integer :: descInvRMat(DLEN_)
  #:endif

   #:if WITH_SCALAPACK
    if (env%blacs%atomGrid%iproc == -1) then
      return
    end if
    call scalafx_getdescriptor(env%blacs%atomGrid, nAtom, nAtom, env%blacs%rowBlockSize,&
        & env%blacs%columnBlockSize, descInvRMat)
    call invRClusterBlacs(env%blacs%atomGrid, coord, descInvRMat, invRMat)
  #:else
    call invRClusterSerial(coord, invRMat)
  #:endif

  end subroutine invRCluster


#:if WITH_SCALAPACK

  !> Calculates the 1/R Matrix for all atoms for the non-periodic case (BLACS version)
  !!
  !! Note: Only the lower triangle is constructed.
  subroutine invRClusterBlacs(grid, coord, descInvRMat, invRMat)

    !> Grid to use for the computation
    type(blacsgrid), intent(in) :: grid

    !> List of atomic coordinates
    real(dp), intent(in) :: coord(:,:)

    !> Descriptor of the distributed matrix
    integer, intent(in) :: descInvRMat(DLEN_)

    !> Matrix of 1/R values for each atom pair
    real(dp), intent(out) :: invRMat(:,:)

    integer :: ii, jj, iAt1, iAt2
    real(dp) :: dist, vect(3)

    invRMat(:,:) = 0.0_dp

    !$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(ii, iAt1, iAt2, vect, dist) SCHEDULE(RUNTIME)
    do jj = 1, size(invRMat, dim=2)
      iAt1 = scalafx_indxl2g(jj, descInvRMat(NB_), grid%mycol, descInvRMat(CSRC_), grid%ncol)
      do ii = 1, size(invRMat, dim=1)
        iAt2 = scalafx_indxl2g(ii, descInvRMat(MB_), grid%myrow, descInvRMat(RSRC_), grid%nrow)
        if (iAt2 <= iAt1) then
          ! wrong triangle
          cycle
        end if
        vect(:) = coord(:,iAt1) - coord(:,iAt2)
        dist = norm2(vect)
        invRMat(ii, jj) = 1.0_dp / dist
      end do
    end do
    !$OMP END PARALLEL DO

  end subroutine invRClusterBlacs


#:else


  !> Calculates the 1/R Matrix for all atoms for the non-periodic case (serial version)
  !!
  !! Note: Only the lower triangle is constructed.
  subroutine invRClusterSerial(coord, invRMat)

    !> List of atomic coordinates
    real(dp), intent(in) :: coord(:,:)

    !> Matrix of 1/R values for each atom pair
    real(dp), intent(out) :: invRMat(:,:)

    integer :: ii, jj, iAt1, iAt2
    real(dp) :: dist, vect(3)

    invRMat(:,:) = 0.0_dp

    !$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(iAt1, ii, iAt2, vect, dist) SCHEDULE(RUNTIME)
    do jj = 1, size(invRMat, dim=2)
      iAt1 = jj
      do ii = jj + 1, size(invRMat, dim=1)
        iAt2 = ii
        vect(:) = coord(:,iAt1) - coord(:,iAt2)
        dist = norm2(vect)
        invRMat(ii, jj) = 1.0_dp / dist
      end do
    end do
    !$OMP END PARALLEL DO

  end subroutine invRClusterSerial

#:endif


  !> Calculates the summed 1/R vector for all atoms for the non-periodic case asymmmetric case (like
  !! interaction of atoms with point charges).
  subroutine sumInvRClusterAsymm(env, nAtom0, nAtom1, coord0, coord1, charges1, invRVec,&
      & blurWidths1, epsSoften)

    !> Computational environment settings
    type(TGroupEnv), intent(in) :: env

    !> Number of atoms in the first group
    integer, intent(in) :: nAtom0

    !> Number of atoms in the second group
    integer, intent(in) :: nAtom1

    !> Coordinates of the first group of objects (atoms)
    real(dp), intent(in) :: coord0(:,:)

    !> Coordinates of the 2nd group of objects (point charges)
    real(dp), intent(in) :: coord1(:,:)

    !> Charges of the 2nd group of objects
    real(dp), intent(in) :: charges1(:)

    !> Vector of sum_i q_i/|R_atom - R_i] values for each atom
    real(dp), intent(out) :: invRVec(:)

    !> Gaussian blur width of the charges in the 2nd group
    real(dp), intent(in), optional :: blurWidths1(:)

    !> Short distance softening
    real(dp), intent(in), optional :: epsSoften

    integer :: iAt0, iAt1
    real(dp) :: dist, vect(3), fTmp, epsSoften2
    integer :: iAtFirst0, iAtLast0, iAtFirst1, iAtLast1

    if (present(epsSoften)) then
      epsSoften2 = epsSoften**2
    else
      epsSoften2 = 0.0_dp
    end if

    call distributeRangeInChunks2(env, 1, nAtom0, 1, nAtom1, iAtFirst0, iAtLast0, iAtFirst1,&
        & iAtLast1)

    invRVec(:) = 0.0_dp

    ! Doing blurring and non blurring case separately in order to avoid the if branch in the loop
    if (present(blurWidths1)) then
      !$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(iAt1, vect, dist, fTmp) SCHEDULE(RUNTIME)
      do iAt0 = iAtFirst0, iAtLast0
        do iAt1 = iAtFirst1, iAtLast1
          vect(:) = coord0(:,iAt0) - coord1(:,iAt1)
          dist = sum(vect**2)
          fTmp = charges1(iAt1) / sqrt(dist + epsSoften2)
          if (dist < (erfArgLimit_ * blurWidths1(iAt1))**2) then
            fTmp = fTmp * erfwrap(sqrt(dist) / blurWidths1(iAt1))
          end if
          invRVec(iAt0) = invRVec(iAt0) + fTmp
        end do
      end do
      !$OMP END PARALLEL DO
    else
      !$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(iAt1, vect, dist) SCHEDULE(RUNTIME)
      do iAt0 = iAtFirst0, iAtLast0
        do iAt1 = iAtFirst1, iAtLast1
          vect(:) = coord0(:,iAt0) - coord1(:,iAt1)
          dist = sqrt(sum(vect**2) + epsSoften2)
          invRVec(iAt0) = invRVec(iAt0) + charges1(iAt1) / dist
        end do
      end do
      !$OMP END PARALLEL DO
    end if

    call assembleChunks(env, invRVec)

  end subroutine sumInvRClusterAsymm


  !> Calculates the 1/R Matrix for all atoms for the periodic case.  Only the lower triangle is
  !! constructed.
  subroutine invRPeriodic(env, nAtom, coord, neighList, recPoint, alpha, volume, invRMat)

    !> Computational environment settings
    type(TGroupEnv), intent(in) :: env

    !> Number of atoms
    integer, intent(in) :: nAtom

    !> List of atomic coordinates (all atoms)
    real(dp), intent(in) :: coord(:,:)

    !> Neighbour list for the real space summation of the Ewald
    type(TDynNeighList), intent(in) :: neighList

    !> Contains the points included in the reciprocal sum.
    !! The set should not include the origin or inversion related points.
    real(dp), intent(in) :: recPoint(:,:)

    !> Parameter for Ewald summation
    real(dp), intent(in) :: alpha

    !> Volume of the real space unit cell
    real(dp), intent(in) :: volume

    !> Matrix of 1/R values for each atom pair
    real(dp), intent(out) :: invRMat(:,:)

  #:if WITH_SCALAPACK
    integer :: descInvRMat(DLEN_)
  #:endif

    @:ASSERT(volume > 0.0_dp)

    ! Somewhat redundant test, but stops compiler complaints as for serial case nAtom not referenced
    @:ASSERT(size(coord, dim=2) >= nAtom)

  #:if WITH_SCALAPACK
    if (env%blacs%atomGrid%iproc == -1) then
      return
    end if
    call scalafx_getdescriptor(env%blacs%atomGrid, nAtom, nAtom, env%blacs%rowBlockSize,&
        & env%blacs%columnBlockSize, descInvRMat)
    call invRPeriodicBlacs(env%blacs%atomGrid, coord, neighList, recPoint, alpha, volume,&
        & descInvRMat, invRMat)
  #:else
    call invRPeriodicSerial(coord, neighList, recPoint, alpha, volume, invRMat)
  #:endif

  end subroutine invRPeriodic


#:if WITH_SCALAPACK

  !> Calculates the 1/R Matrix for all atoms for the periodic case (BLACS version)
  !!
  !! Note: Only the lower triangle is constructed.
  subroutine invRPeriodicBlacs(grid, coord, neighList, recPoint, alpha, volume, descInvRMat,&
      & invRMat)

    !> Grid to use for the computation
    type(blacsgrid), intent(in) :: grid

    !> List of atomic coordinates (all atoms)
    real(dp), intent(in) :: coord(:,:)

    !> Neighbour list for the real space summation of the Ewald
    type(TDynNeighList), target, intent(in) :: neighList

    !> Contains the points included in the reciprocal sum.
    !! The set should not include the origin or inversion related points.
    real(dp), intent(in) :: recPoint(:,:)

    !> Parameter for Ewald summation
    real(dp), intent(in) :: alpha

    !> Volume of the real space unit cell
    real(dp), intent(in) :: volume

    !> Descriptor of the distributed matrix
    integer, intent(in) :: descInvRMat(DLEN_)

    !> Matrix of 1/R values for each atom pair
    real(dp), intent(out) :: invRMat(:,:)

    type(TNeighIterator) :: neighIter
    type(TDynNeighList), pointer :: pNeighList
    real(dp) :: neighCoords(3, iterChunkSize_)
    integer :: neighImages(iterChunkSize_)
    integer :: iAt1, iAt2, iAt2f, iNeigh, nNeigh, jj, ii, iLoc, jLoc
    integer :: iLocs(iterChunkSize_), jLocs(iterChunkSize_)
    integer :: prow(iterChunkSize_), pcol(iterChunkSize_)
    logical :: tLocal

    @:ASSERT(volume > 0.0_dp)

    invRMat(:,:) = 0.0_dp
    pNeighList => neighList

    ! Real space part of the Ewald sum
    do jj = 1, size(invRMat, dim=2)
      iAt1 = scalafx_indxl2g(jj, descInvRMat(NB_), grid%mycol, descInvRMat(CSRC_), grid%ncol)
      call TNeighIterator_init(neighIter, pNeighList, iAt1)
      nNeigh = iterChunkSize_
      do while (nNeigh == iterChunkSize_)
        call neighIter%getNextNeighbours(nNeigh, coords=neighCoords, img2CentCell=neighImages)
        call scalafx_infog2l(grid, descInvRMat, neighImages, spread(iAt1, 1, iterChunkSize_),&
            & iLocs, jLocs, prow, pcol)
        do iNeigh = 1, nNeigh
          if (prow(iNeigh) == grid%myrow .and. pcol(iNeigh) == grid%mycol) then
            iLoc = iLocs(iNeigh)
            jLoc = jLocs(iNeigh)
            iAt2f = neighImages(iNeigh)
            invRMat(iLoc, jLoc) = invRMat(iLoc, jLoc)&
                & + rTerm(norm2(coord(:,iAt1) - neighCoords(:,iNeigh)), alpha)
          end if
        end do
      end do
    end do

    ! Reciprocal space part of the Ewald sum
    !$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(iAt1, ii, iAt2) SCHEDULE(RUNTIME)
    do jj = 1, size(invRMat, dim=2)
      iAt1 = scalafx_indxl2g(jj, descInvRMat(NB_), grid%mycol, descInvRMat(CSRC_), grid%ncol)
      do ii = 1, size(invRMat, dim=1)
        iAt2 = scalafx_indxl2g(ii, descInvRMat(MB_), grid%myrow, descInvRMat(RSRC_), grid%nrow)
        if (iAt2 < iAt1) cycle
        invRMat(ii, jj) = invRMat(ii, jj)&
            & + ewaldReciprocal(coord(:,iAt1) - coord(:,iAt2), recPoint, alpha, volume)&
            & - pi / (volume * alpha**2)
      end do
    end do
    !$OMP END PARALLEL DO

    ! Extra contribution for self interaction
    !$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(iAt1, tLocal, iLoc, jLoc) SCHEDULE(RUNTIME)
    do jj = 1, size(invRMat, dim=2)
      iAt1 = scalafx_indxl2g(jj, descInvRMat(NB_), grid%mycol, descInvRMat(CSRC_), grid%ncol)
      call scalafx_islocal(grid, descInvRMat, iAt1, iAt1, tLocal, iLoc, jLoc)
      if (tLocal) then
        invRMat(iLoc, jLoc) = invRMat(iLoc, jLoc) - 2.0_dp * alpha / sqrt(pi)
      end if
    end do
    !$OMP END PARALLEL DO

  end subroutine invRPeriodicBlacs


#:else


  !> Calculates the 1/R Matrix for all atoms for the periodic case (serial version)
  !!
  !! Note: Only the lower triangle is constructed.
  subroutine invRPeriodicSerial(coord, neighList, recPoint, alpha, volume, invRMat)

    !> List of atomic coordinates (all atoms)
    real(dp), intent(in) :: coord(:,:)

    !> Neighbour list for the real space summation of the Ewald
    type(TDynNeighList), target, intent(in) :: neighList

    !> Contains the points included in the reciprocal sum.
    !! The set should not include the origin or inversion related points.
    real(dp), intent(in) :: recPoint(:,:)

    !> Parameter for Ewald summation
    real(dp), intent(in) :: alpha

    !> Volume of the real space unit cell
    real(dp), intent(in) :: volume

    !> Matrix of 1/R values for each atom pair
    real(dp), intent(out) :: invRMat(:,:)

    type(TDynNeighList), pointer :: pNeighList
    integer :: nAtom
    integer :: iAt1, iAt2

    nAtom = size(invRMat, dim=1)

    invRMat(:,:) = 0.0_dp
    pNeighList => neighList

    ! Real space part of the Ewald sum
    !$OMP PARALLEL DO DEFAULT(SHARED) SCHEDULE(RUNTIME)
    do iAt1 = 1, nAtom
      call addNeighbourContribsIS(iAt1, pNeighList, coord, alpha, invRMat)
    end do
    !$OMP END PARALLEL DO

    ! Reciprocal space part of the Ewald sum
    !$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(iAt2) SCHEDULE(RUNTIME)
    do iAt1 = 1, nAtom
      do iAt2 = iAt1, nAtom
        invRMat(iAt2, iAt1) = invRMat(iAt2, iAt1)&
            & + ewaldReciprocal(coord(:,iAt1)-coord(:,iAt2), recPoint, alpha, volume)&
            & - pi / (volume * alpha**2)
      end do
    end do
    !$OMP END PARALLEL DO

    ! Extra contribution for self interaction
    !$OMP PARALLEL DO DEFAULT(SHARED) SCHEDULE(RUNTIME)
    do iAt1 = 1, nAtom
      invRMat(iAt1, iAt1) = invRMat(iAt1, iAt1) - 2.0_dp * alpha / sqrt(pi)
    end do
    !$OMP END PARALLEL DO

  end subroutine invRPeriodicSerial


  !> Neighbour summation with local scope for predictable OMP <= 4.0 behaviour
  subroutine addNeighbourContribsIS(iAt1, pNeighList, coords, alpha, invRMat)

    integer, intent(in) :: iAt1
    type(TDynNeighList), pointer, intent(in) :: pNeighList
    real(dp), intent(in) :: coords(:,:)
    real(dp), intent(in) :: alpha
    real(dp), intent(inout) :: invRMat(:,:)

    type(TNeighIterator) :: neighIter
    real(dp) :: neighCoords(3, iterChunkSize_)
    integer :: neighImages(iterChunkSize_)
    integer :: iAt2f, iNeigh, nNeigh

    call TNeighIterator_init(neighIter, pNeighList, iAt1)
    nNeigh = iterChunkSize_
    do while (nNeigh == iterChunkSize_)
      call neighIter%getNextNeighbours(nNeigh, coords=neighCoords, img2CentCell=neighImages)
      do iNeigh = 1, nNeigh
        iAt2f = neighImages(iNeigh)
        invRMat(iAt2f, iAt1) = invRMat(iAt2f, iAt1)&
            & + rTerm(norm2(coords(:,iAt1) - neighCoords(:,iNeigh)), alpha)
      end do
    end do

  end subroutine addNeighbourContribsIS

#:endif


  !> Calculates summed 1/R vector for two groups of objects for the periodic case.
  subroutine sumInvRPeriodicAsymm(env, nAtom0, nAtom1, coord0, coord1, charges1, rLat, gLat, alpha,&
      & volume, invRVec, blurwidths1, epsSoften)

    !> Computational environment settings
    type(TGroupEnv), intent(in) :: env

    !> Number of atoms in the first group
    integer, intent(in) :: nAtom0

    !> Number of atoms in the second group
    integer, intent(in) :: nAtom1

    !> Coordinates of the first group of objects (atoms)
    real(dp), intent(in) :: coord0(:,:)

    !> Coordinates of the 2nd group of objects (point charges)
    real(dp), intent(in) :: coord1(:,:)

    !> Charges of the 2nd group of objects
    real(dp), intent(in) :: charges1(:)

    !> Lattice vectors to be used for the real Ewald summation
    real(dp), intent(in) :: rLat(:,:)

    !> Lattice vectors to be used for the reciprocal Ewald summation
    real(dp), intent(in) :: gLat(:,:)

    !> Parameter of the Ewald summation
    real(dp), intent(in) :: alpha

    !> Volume of the supercell
    real(dp), intent(in) :: volume

    !> Vector of sum_i q_i/|R_atom - R_i] values for each atom
    real(dp), intent(out) :: invRVec(:)

    !> Gaussian blur width of the charges in the 2nd group
    real(dp), intent(in), optional :: blurWidths1(:)

    !> Short distance softening
    real(dp), intent(in), optional :: epsSoften

    integer :: iAt0, iAt1
    real(dp) :: rTmp, rr(3)
    integer :: iAtFirst0, iAtLast0, iAtFirst1, iAtLast1

    @:ASSERT(volume > 0.0_dp)

    call distributeRangeInChunks2(env, 1, nAtom0, 1, nAtom1, iAtFirst0, iAtLast0, iAtFirst1,&
        & iAtLast1)

    invRVec(:) = 0.0_dp

    if (present(blurWidths1)) then
      !$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(iAt1, rr, rTmp) SCHEDULE(RUNTIME)
      do iAt0 = iAtFirst0, iAtLast0
        do iAt1 = iAtFirst1, iAtLast1
          rr = coord0(:,iAt0) - coord1(:,iAt1)
          rTmp = ewald(rr, rLat, gLat, alpha, volume, blurWidth=blurWidths1(iAt1),&
              & epsSoften=epsSoften)
          invRVec(iAt0) = invRVec(iAt0) + rTmp * charges1(iAt1)
        end do
      end do
      !$OMP END PARALLEL DO
    else
      !$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(iAt1, rr, rTmp) SCHEDULE(RUNTIME)
      do iAt0 = iAtFirst0, iAtLast0
        do iAt1 = iAtFirst1, iAtLast1
          rr = coord0(:,iAt0) - coord1(:,iAt1)
          rTmp = ewald(rr, rLat, gLat, alpha, volume, epsSoften=epsSoften)
          invRVec(iAt0) = invRVec(iAt0) + rTmp * charges1(iAt1)
        end do
      end do
      !$OMP END PARALLEL DO
    end if

    call assembleChunks(env, invRVec)

  end subroutine sumInvRPeriodicAsymm


  !> Calculates the -1/R**2 deriv contribution for all atoms for the non-periodic case, without
  !! storing anything.
  subroutine addInvRPrimeCluster(env, nAtom, coord, deltaQAtom, deriv)

    !> Computational environment settings
    type(TGroupEnv), intent(in) :: env

    !> Number of atoms
    integer, intent(in) :: nAtom

    !> List of atomic coordinates
    real(dp), intent(in) :: coord(:,:)

    !> List of charges on each atom
    real(dp), intent(in) :: deltaQAtom(:)

    !> Contains the derivative on exit
    real(dp), intent(inout) :: deriv(:,:)

    integer :: ii, jj
    real(dp) :: dist, vect(3), fTmp
    real(dp), allocatable :: localDeriv(:,:)
    integer :: iAtFirst, iAtLast

    call distributeRangeInChunks(env, 1, nAtom, iAtFirst, iAtLast)

    allocate(localDeriv(3, nAtom), source=0.0_dp)

    !$OMP PARALLEL DO&
    !$OMP& DEFAULT(SHARED) PRIVATE(jj, vect, dist, ftmp) REDUCTION(+:localDeriv) SCHEDULE(RUNTIME)
    do ii = iAtFirst, iAtLast
      do jj = ii + 1, nAtom
        vect(:) = coord(:,ii) - coord(:,jj)
        dist = norm2(vect)
        fTmp = -deltaQAtom(ii) * deltaQAtom(jj) / (dist**3)
        localDeriv(:,ii) = localderiv(:,ii) + vect * fTmp
        ! Skew-symmetric 1/r2 interaction, so the other triangle is calculated:
        localDeriv(:,jj) = localderiv(:,jj) - vect * fTmp
      end do
    end do
    !$OMP END PARALLEL DO

    call assembleChunks(env, localDeriv)

    deriv(:,:) = deriv + localDeriv

  end subroutine addInvRPrimeCluster


  !> Calculates the -1/R**2 deriv contribution for extended lagrangian dynamics forces in a periodic
  !! geometry
  subroutine addInvRPrimeXlbomdCluster(env, nAtom, coord, dQInAtom, dQOutAtom, deriv)

    !> Computational environment settings
    type(TGroupEnv), intent(in) :: env

    !> Number of atoms
    integer, intent(in) :: nAtom

    !> Coordinates of atoms
    real(dp), intent(in) :: coord(:,:)

    !> Input charge fluctuations
    real(dp), intent(in) :: dQInAtom(:)

    !> Output charge fluctuations
    real(dp), intent(in) :: dQOutAtom(:)

    !> Energy derivative to add contribution to
    real(dp), intent(inout) :: deriv(:,:)

    integer :: iAt1, iAt2
    real(dp) :: dist, vect(3), fTmp, prefac
    real(dp), allocatable :: localDeriv(:,:)
    integer :: iAtFirst, iAtLast

    allocate(localDeriv(3, nAtom), source=0.0_dp)

    call distributeRangeInChunks(env, 1, nAtom, iAtFirst, iAtLast)

    !$OMP PARALLEL DO&
    !$OMP& DEFAULT(SHARED) PRIVATE(iAt2, vect, dist, prefac, ftmp) REDUCTION(+:localDeriv)&
    !$OMP& SCHEDULE(RUNTIME)
    do iAt1 = iAtFirst, iAtLast
      do iAt2 = iAt1 + 1, nAtom
        vect(:) = coord(:,iAt1) - coord(:,iAt2)
        dist = norm2(vect)
        prefac = dQOutAtom(iAt1) * dQInAtom(iAt2) + dQInAtom(iAt1) * dQOutAtom(iAt2)&
            & - dQInAtom(iAt1) * dQInAtom(iAt2)
        fTmp = -prefac / (dist**3)
        localDeriv(:,iAt1) = localDeriv(:,iAt1) + vect * fTmp
        ! Skew-symmetric 1/r2 interaction, so the other triangle is calculated
        localDeriv(:,iAt2) = localDeriv(:,iAt2) - vect *fTmp
      end do
    end do
    !$OMP END PARALLEL DO

    call assembleChunks(env, localDeriv)

    deriv(:,:) = deriv + localDeriv

  end subroutine addInvRPrimeXlbomdCluster


  !> Calculates the -1/R**2 deriv contribution for charged atoms interacting with a group of charged
  !! objects (like point charges) for the non-periodic case, without storing anything.
  subroutine addInvRPrimeClusterAsymm(env, nAtom0, nAtom1, coord0, coord1, charge0, charge1,&
      & deriv0, deriv1, tHamDeriv, blurWidths1)

    !> Computational environment settings
    type(TGroupEnv), intent(in) :: env

    !> Number of atoms in the first group
    integer, intent(in) :: nAtom0

    !> Number of atoms in the second group
    integer, intent(in) :: nAtom1

    !> List of atomic coordinates
    real(dp), intent(in) :: coord0(:,:)

    !> List of the point charge coordinates
    real(dp), intent(in) :: coord1(:,:)

    !> Charge of the atoms
    real(dp), intent(in) :: charge0(:)

    !> Charge of the point charges
    real(dp), intent(in) :: charge1(:)

    !> Contains the derivative for the first group
    real(dp), intent(inout) :: deriv0(:,:)

    !> Contains the derivative for the second group
    real(dp), intent(inout) :: deriv1(:,:)

    !> Compute the derivative of Hamiltonian (i.e. potential derivative)? Otherwise, compute the
    !! force
    logical, intent(in) :: tHamDeriv

    !> If gaussian distribution for the charge
    real(dp), intent(in), optional :: blurWidths1(:)

    integer :: iAt0, iAt1
    real(dp) :: dist, vect(3), fTmp(3), sigma, rs
    integer :: iAtFirst0, iAtLast0, iAtFirst1, iAtLast1
    real(dp), allocatable :: localDeriv0(:,:), localDeriv1(:,:)

    allocate(localDeriv0(3, nAtom0), source=0.0_dp)

    if (.not. tHamDeriv) then
      allocate(localDeriv1(3, nAtom1), source=0.0_dp)
    end if

    call distributeRangeInChunks2(env, 1, nAtom0, 1, nAtom1, iAtFirst0, iAtLast0, iAtFirst1,&
        & iAtLast1)

    ! Doing blured and unblured cases separately to avoid ifs in the loop
    if (present(blurWidths1)) then
      if (tHamDeriv) then
        !$OMP PARALLEL DO&
        !$OMP& DEFAULT(SHARED) PRIVATE(iAt1, vect, dist, ftmp, sigma, rs)&
        !$OMP& REDUCTION(+:localDeriv0) SCHEDULE(RUNTIME)
        do iAt0 = iAtFirst0, iAtLast0
          do iAt1 = iAtFirst1, iAtLast1
            vect(:) = coord1(:,iAt1) - coord0(:,iAt0)
            dist = norm2(vect)
            fTmp(:) = vect / (dist**3)
            if (dist < erfArgLimit_ * blurWidths1(iAt1)) then
              sigma = blurWidths1(iAt1)
              rs = dist / sigma
              fTmp(:) = fTmp * (erfwrap(rs) - 2.0_dp / (sqrt(pi) * sigma) * dist * exp(-rs**2))
            end if
            fTmp(:) = charge1(iAt1) * fTmp
            localDeriv0(:,iAt0) = localDeriv0(:,iAt0) + fTmp
          end do
        end do
        !$OMP END PARALLEL DO
      else
        !$OMP PARALLEL DO&
        !$OMP& DEFAULT(SHARED) PRIVATE(iAt1, vect, dist, ftmp, sigma, rs)&
        !$OMP& REDUCTION(+:localDeriv0, localDeriv1) SCHEDULE(RUNTIME)
        do iAt0 = iAtFirst0, iAtLast0
          do iAt1 = iAtFirst1, iAtLast1
            vect(:) = coord1(:,iAt1) - coord0(:,iAt0)
            dist = norm2(vect)
            fTmp(:) = vect / (dist**3)
            if (dist < erfArgLimit_ * blurWidths1(iAt1)) then
              sigma = blurWidths1(iAt1)
              rs = dist / sigma
              fTmp(:) = fTmp * (erfwrap(rs) - 2.0_dp / (sqrt(pi) * sigma) * dist * exp(-rs**2))
            end if
            fTmp(:) = charge0(iAt0) * charge1(iAt1) * fTmp
            localDeriv0(:,iAt0) = localDeriv0(:,iAt0) + fTmp
            localDeriv1(:,iAt1) = localDeriv1(:,iAt1) - fTmp
          end do
        end do
        !$OMP END PARALLEL DO
      end if
    else
      if (tHamDeriv) then
        !$OMP PARALLEL DO&
        !$OMP& DEFAULT(SHARED) PRIVATE(iAt1, vect, dist, ftmp)&
        !$OMP& REDUCTION(+:localDeriv0) SCHEDULE(RUNTIME)
        do iAt0 = iAtFirst0, iAtLast0
          do iAt1 = iAtFirst1, iAtLast1
            vect(:) = coord1(:,iAt1) - coord0(:,iAt0)
            dist = norm2(vect)
            fTmp(:) = charge1(iAt1) * vect / dist**3
            localDeriv0(:,iAt0) = localDeriv0(:,iAt0) + fTmp
          end do
        end do
        !$OMP END PARALLEL DO
      else
        !$OMP PARALLEL DO&
        !$OMP& DEFAULT(SHARED) PRIVATE(iAt1, vect, dist, ftmp)&
        !$OMP& REDUCTION(+:localDeriv0, localDeriv1) SCHEDULE(RUNTIME)
        do iAt0 = iAtFirst0, iAtLast0
          do iAt1 = iAtFirst1, iAtLast1
            vect(:) = coord1(:,iAt1) - coord0(:,iAt0)
            dist = norm2(vect)
            fTmp(:) = charge0(iAt0) * charge1(iAt1) * vect / dist**3
            localDeriv0(:,iAt0) = localDeriv0(:,iAt0) + fTmp
            localDeriv1(:,iAt1) = localDeriv1(:,iAt1) - fTmp
          end do
        end do
        !$OMP END PARALLEL DO
      end if
    end if

    call assembleChunks(env, localDeriv0)
    deriv0(:,:) = deriv0 + localDeriv0

    if (.not. tHamDeriv) then
      call assembleChunks(env, localDeriv1)
      deriv1(:,:) = deriv1 + localDeriv1
    end if

  end subroutine addInvRPrimeClusterAsymm


  !> Calculates the -1/R**2 deriv contribution for the periodic case, without storing anything.
  subroutine addInvRPrimePeriodic(env, nAtom, coord, neighList, recPoint, alpha, volume,&
      & deltaQAtom, deriv)

    !> Computational environment settings
    type(TGroupEnv), intent(in) :: env

    !> Number of atoms
    integer, intent(in) :: nAtom

    !> List of atomic coordinates (all atoms)
    real(dp), intent(in) :: coord(:,:)

    !> Dynamic neighbour list to be used in the real part of Ewald
    type(TDynNeighList), target, intent(in) :: neighList

    !> Contains the points included in the reciprocal sum.
    !! The set should not include the origin or inversion related points.
    real(dp), intent(in) :: recPoint(:,:)

    !> Parameter for Ewald summation
    real(dp), intent(in) :: alpha

    !> Volume of the real space unit cell
    real(dp), intent(in) :: volume

    !> List of charges on each atom
    real(dp), intent(in) :: deltaQAtom(:)

    !> Derivative on exit
    real(dp), intent(inout) :: deriv(:,:)

    type(TDynNeighList), pointer :: pNeighList
    integer :: iAtom1, iAtom2
    real(dp) :: r(3), tmp(3)
    real(dp), allocatable :: localDeriv(:,:)
    integer :: iAtFirst, iAtLast

    pNeighList => neighList
    allocate(localDeriv(3, nAtom))
    localDeriv(:,:) = 0.0_dp

    call distributeRangeInChunks(env, 1, nAtom, iAtFirst, iAtLast)

    ! d(1/R)/dr real space
    !$OMP PARALLEL DO&
    !$OMP& DEFAULT(SHARED) REDUCTION(+:localDeriv) SCHEDULE(RUNTIME)
    do iAtom1 = iAtFirst, iAtLast
      call addNeighbourContribsInvRP(iAtom1, pNeighList, coord, deltaQAtom, alpha, localDeriv)
    end do
    !$OMP END PARALLEL DO

    ! d(1/R)/dr reciprocal space
    !$OMP PARALLEL DO&
    !$OMP& DEFAULT(SHARED) PRIVATE(iAtom2, r, tmp) REDUCTION(+:localDeriv) SCHEDULE(RUNTIME)
    do iAtom1 = iAtFirst, iAtLast
      do iAtom2 = iAtom1+1, nAtom
        r(:) = coord(:,iAtom1) - coord(:,iAtom2)
        tmp(:) = derivEwaldReciprocal(r, recPoint, alpha, volume) * deltaQAtom(iAtom1)&
            & * deltaQAtom(iAtom2)
        localDeriv(:,iAtom1) = localDeriv(:,iAtom1) + tmp
        localDeriv(:,iAtom2) = localDeriv(:,iAtom2) - tmp
      end do
    end do
    !$OMP END PARALLEL DO

    call assembleChunks(env, localDeriv)

    deriv(:,:) = deriv + localDeriv

  end subroutine addInvRPrimePeriodic


  !> Real space neighbour summation with local scope for predictable OMP <= 4.0 behaviour
  subroutine addNeighbourContribsInvRP(iAtom1, pNeighList, coords, deltaQAtom, alpha, deriv)

    !> Atom to differentiate with respect to
    integer, intent(in) :: iAtom1

    !> Neighbour list for the system
    type(TDynNeighList), pointer, intent(in) :: pNeighList

    !> Atomic coordinates
    real(dp), intent(in) :: coords(:,:)

    !> Atom charges
    real(dp), intent(in) :: deltaQAtom(:)

    !> Ewald alpha parameter
    real(dp), intent(in) :: alpha

    !> Resulting derivatives (3, nAtom)
    real(dp), intent(inout) :: deriv(:,:)

    type(TNeighIterator) :: neighIter
    real(dp) :: neighCoords(3, iterChunkSize_)
    integer :: neighImages(iterChunkSize_)
    integer :: iAtom2f, iNeigh, nNeigh
    real(dp) :: rr(3), tmp(3)

    call TNeighIterator_init(neighIter, pNeighList, iAtom1)
    nNeigh = iterChunkSize_
    do while (nNeigh == iterChunkSize_)
      call neighIter%getNextNeighbours(nNeigh, coords=neighCoords, img2CentCell=neighImages)
      do iNeigh = 1, nNeigh
        iAtom2f = neighImages(iNeigh)
        if (iAtom2f /= iAtom1) then
          rr(:) = coords(:,iAtom1) - neighCoords(:,iNeigh)
          tmp(:) = derivRTerm(rr, alpha) * deltaQAtom(iAtom1) * deltaQAtom(iAtom2f)
          deriv(:,iAtom1) = deriv(:,iAtom1) + tmp
          deriv(:,iAtom2f) = deriv(:,iAtom2f) - tmp
        end if
      end do
    end do

  end subroutine addNeighbourContribsInvRP


  !> Component of Real space neighbour summation of potential with local scope for predictable OMP
  !! <= 4.0 behaviour
  subroutine addNeighbourVInvRPComp(iAtom1, pNeighList, coords, deltaQAtom, alpha, iCart, deriv)

    !> Atom to differentiate with respect to
    integer, intent(in) :: iAtom1

    !> Neighbour list for the system
    type(TDynNeighList), pointer, intent(in) :: pNeighList

    !> Atomic coordinates
    real(dp), intent(in) :: coords(:,:)

    !> Atom charges
    real(dp), intent(in) :: deltaQAtom(:)

    !> Ewald alpha parameter
    real(dp), intent(in) :: alpha

    !> Cartesian component of derivative
    integer, intent(in) :: iCart

    !> Resulting derivatives (nAtom)
    real(dp), intent(inout) :: deriv(:)

    type(TNeighIterator) :: neighIter
    real(dp) :: neighCoords(3, iterChunkSize_)
    integer :: neighImages(iterChunkSize_)
    integer :: iAtom2f, iNeigh, nNeigh
    real(dp) :: rr(3), tmp(3)

    call TNeighIterator_init(neighIter, pNeighList, iAtom1)
    nNeigh = iterChunkSize_
    do while (nNeigh == iterChunkSize_)
      call neighIter%getNextNeighbours(nNeigh, coords=neighCoords, img2CentCell=neighImages)
      do iNeigh = 1, nNeigh
        iAtom2f = neighImages(iNeigh)
        if (iAtom2f /= iAtom1) then
          rr(:) = coords(:,iAtom1) - neighCoords(:,iNeigh)
          tmp(:) = derivRTerm(rr, alpha)
          deriv(iAtom1) = deriv(iAtom1) + tmp(iCart) * deltaQAtom(iAtom2f)
          deriv(iAtom2f) = deriv(iAtom2f) - tmp(iCart) * deltaQAtom(iAtom1)
        end if
      end do
    end do

  end subroutine addNeighbourVInvRPComp


  !> Calculates the -1/R**2 deriv contribution for extended lagrangian dynamics forces
  subroutine addInvRPrimeXlbomdPeriodic(env, nAtom, coord, neighList, recPoint, alpha, volume,&
      & dQInAtom, dQOutAtom, deriv)

    !> Computational environment settings
    type(TGroupEnv), intent(in) :: env

    !> Number of atoms
    integer, intent(in) :: nAtom

    !> Coordinates of atoms
    real(dp), intent(in) :: coord(:,:)

    !> Dynamic neighbour list to be used in the real part of Ewald
    type(TDynNeighList), target, intent(in) :: neighList

    !> Contains the points included in the reciprocal sum.
    !! The set should not include the origin or inversion related points.
    real(dp), intent(in) :: recPoint(:,:)

    !> Ewald parameter
    real(dp), intent(in) :: alpha

    !> Cell volume
    real(dp), intent(in) :: volume

    !> Input charge fluctuations
    real(dp), intent(in) :: dQInAtom(:)

    !> Output charge fluctuations
    real(dp), intent(in) :: dQOutAtom(:)

    !> Energy derivative to add contribution to
    real(dp), intent(inout) :: deriv(:,:)

    type(TDynNeighList), pointer :: pNeighList
    integer :: iAt1, iAt2
    real(dp) :: rr(3), contrib(3), prefac
    real(dp), allocatable :: localDeriv(:,:)
    integer :: iAtFirst, iAtLast

    pNeighList => neighList
    allocate(localDeriv(3, nAtom), source=0.0_dp)

    call distributeRangeInChunks(env, 1, nAtom, iAtFirst, iAtLast)

    ! real space
    !$OMP PARALLEL DO&
    !$OMP& DEFAULT(SHARED) REDUCTION(+:localDeriv) SCHEDULE(RUNTIME)
    do iAt1 = iAtFirst, iAtLast
      call addNeighbourContribsXl(iAt1, pNeighList, coord, dQInAtom, dQOutAtom, alpha, localDeriv)
    end do
    !$OMP END PARALLEL DO

    ! reciprocal space
    !$OMP PARALLEL DO&
    !$OMP& DEFAULT(SHARED) PRIVATE(iAt2, rr, prefac, contrib)  REDUCTION(+:localDeriv)
    do iAt1 = iAtFirst, iAtLast
      do iAt2 = iAt1 + 1, nAtom
        rr(:) = coord(:,iAt1) - coord(:,iAt2)
        prefac = dQOutAtom(iAt1) * dQInAtom(iAt2) + dQInAtom(iAt1) * dQOutAtom(iAt2)&
            & - dQInAtom(iAt1) * dQInAtom(iAt2)
        contrib(:) = prefac * derivEwaldReciprocal(rr, recPoint, alpha, volume)
        localDeriv(:,iAt1) = localDeriv(:,iAt1) + contrib
        localDeriv(:,iAt2) = localDeriv(:,iAt2) - contrib
      end do
    end do
    !$OMP END PARALLEL DO

    call assembleChunks(env, localDeriv)
    deriv(:,:) = deriv + localDeriv

  end subroutine addInvRPrimeXlbomdPeriodic


  !> Neighbour summation with local scope for predictable OMP <= 4.0 behaviour
  subroutine addNeighbourContribsXl(iAt1, pNeighList, coords, dQInAtom, dQOutAtom, alpha, deriv)

    integer, intent(in) :: iAt1
    type(TDynNeighList), pointer, intent(in) :: pNeighList
    real(dp), intent(in) :: coords(:,:)
    real(dp), intent(in) :: dQInAtom(:)
    real(dp), intent(in) :: dQOutAtom(:)
    real(dp), intent(in) :: alpha
    real(dp), intent(inout) :: deriv(:,:)

    type(TNeighIterator) :: neighIter
    real(dp) :: neighCoords(3, iterChunkSize_)
    real(dp) :: rr(3), contrib(3)
    real(dp) :: prefac
    integer :: neighImages(iterChunkSize_)
    integer :: iAt2f, iNeigh, nNeigh

    call TNeighIterator_init(neighIter, pNeighList, iAt1)
    nNeigh = iterChunkSize_
    do while (nNeigh == iterChunkSize_)
      call neighIter%getNextNeighbours(nNeigh, coords=neighCoords, img2CentCell=neighImages)
      do iNeigh = 1, nNeigh
        iAt2f = neighImages(iNeigh)
        if (iAt2f == iAt1) cycle
        rr(:) = coords(:,iAt1) - neighCoords(:,iNeigh)
        prefac = dQOutAtom(iAt1) * dQInAtom(iAt2f) + dQInAtom(iAt1) * dQOutAtom(iAt2f)&
            & - dQInAtom(iAt1) * dQInAtom(iAt2f)
        contrib(:) = prefac * derivRTerm(rr, alpha)
        deriv(:,iAt1) = deriv(:,iAt1) + contrib
        deriv(:,iAt2f) = deriv(:,iAt2f) - contrib
      end do
    end do

  end subroutine addNeighbourContribsXl


  !> Calculates the -1/R**2 deriv contribution for charged atoms interacting with a group of charged
  !! objects (like point charges) for the periodic case, without storing anything.
  subroutine addInvRPrimePeriodicAsymm(env, nAtom0, nAtom1, coord0, coord1, charge0, charge1, rVec,&
      & gVec, alpha, vol, deriv0, deriv1, tHamDeriv, blurWidths1)

    !> Computational environment settings
    type(TGroupEnv), intent(in) :: env

    !> Number of atoms in the first group
    integer, intent(in) :: nAtom0

    !> Number of atoms in the second group
    integer, intent(in) :: nAtom1

    !> List of atomic coordinates (first group)
    real(dp), intent(in) :: coord0(:,:)

    !> List of the point charge coordinates (second group)
    real(dp), intent(in) :: coord1(:,:)

    !> Charge of the atoms in group 1
    real(dp), intent(in) :: charge0(:)

    !> Charge of the point charges
    real(dp), intent(in) :: charge1(:)

    !> Lattice vectors to be used for the real Ewald summation
    real(dp), intent(in) :: rVec(:,:)

    !> Lattice vectors to be used for the reciprocal Ewald summation
    real(dp), intent(in) :: gVec(:,:)

    !> Parameter of the Ewald summation
    real(dp), intent(in) :: alpha

    !> Volume of the supercell
    real(dp), intent(in) :: vol

    !> Contains the derivative for the first group of charges on exit
    real(dp), intent(inout) :: deriv0(:,:)

    !> Contains the derivative for the second group of charges on exit
    real(dp), intent(inout) :: deriv1(:,:)

    !> Compute the derivative of Hamiltonians? Otherwise, compute the force
    logical, intent(in) :: tHamDeriv

    !> Gaussian blur width of the charges in the 2nd group
    real(dp), intent(in), optional :: blurWidths1(:)

    integer :: iAt0, iAt1
    real(dp) :: vect(3), fTmp(3)
    integer :: iAtFirst0, iAtLast0, iAtFirst1, iAtLast1
    real(dp), allocatable :: localDeriv0(:,:), localDeriv1(:,:)

    @:ASSERT(vol > 0.0_dp)

    allocate(localDeriv0(3, nAtom0), source=0.0_dp)

    if (.not. tHamDeriv) then
      allocate(localDeriv1(3, nAtom1), source=0.0_dp)
    end if

    call distributeRangeInChunks2(env, 1, nAtom0, 1, nAtom1, iAtFirst0, iAtLast0, iAtFirst1,&
        & iAtLast1)

    ! real space part
    if (tHamDeriv) then
      if (present(blurWidths1)) then
        !$OMP PARALLEL DO&
        !$OMP& DEFAULT(SHARED) PRIVATE(iAt1, vect, fTmp) REDUCTION(+:localDeriv0)&
        !$OMP& SCHEDULE(RUNTIME)
        do iAt0 = iAtFirst0, iAtLast0
          do iAt1 = iAtFirst1, iAtLast1
            vect(:) = coord0(:,iAt0) - coord1(:,iAt1)
            fTmp(:) = derivEwaldReal(vect, rVec, alpha, blurWidth=blurWidths1(iAt1)) * charge1(iAt1)
            localDeriv0(:,iAt0) = localDeriv0(:,iAt0) + fTmp
          end do
        end do
        !$OMP END PARALLEL DO
      else
        !$OMP PARALLEL DO&
        !$OMP& DEFAULT(SHARED) PRIVATE(iAt1, vect, fTmp) REDUCTION(+:localDeriv0)&
        !$OMP& SCHEDULE(RUNTIME)
        do iAt0 = iAtFirst0, iAtLast0
          do iAt1 = iAtFirst1, iAtLast1
            vect(:) = coord0(:,iAt0) - coord1(:,iAt1)
            fTmp(:) = derivEwaldReal(vect, rVec, alpha) * charge1(iAt1)
            localDeriv0(:,iAt0) = localDeriv0(:,iAt0) + fTmp
          end do
        end do
        !$OMP END PARALLEL DO
      end if
    else
      if (present(blurWidths1)) then
        !$OMP PARALLEL DO&
        !$OMP& DEFAULT(SHARED) PRIVATE(iAt1, vect, fTmp) REDUCTION(+:localDeriv0, localDeriv1)&
        !$OMP& SCHEDULE(RUNTIME)
        do iAt0 = iAtFirst0, iAtLast0
          do iAt1 = iAtFirst1, iAtLast1
            vect(:) = coord0(:,iAt0) - coord1(:,iAt1)
            fTmp(:) = derivEwaldReal(vect, rVec, alpha, blurWidth=blurWidths1(iAt1))&
                & * charge0(iAt0) * charge1(iAt1)
            localDeriv0(:,iAt0) = localDeriv0(:,iAt0) + fTmp
            localDeriv1(:,iAt1) = localDeriv1(:,iAt1) - fTmp
          end do
        end do
        !$OMP END PARALLEL DO
      else
        !$OMP PARALLEL DO&
        !$OMP& DEFAULT(SHARED) PRIVATE(iAt1, vect, fTmp) REDUCTION(+:localDeriv0, localDeriv1)&
        !$OMP& SCHEDULE(RUNTIME)
        do iAt0 = iAtFirst0, iAtLast0
          do iAt1 = iAtFirst1, iAtLast1
            vect(:) = coord0(:,iAt0) - coord1(:,iAt1)
            fTmp(:) = derivEwaldReal(vect, rVec, alpha) * charge0(iAt0) * charge1(iAt1)
            localDeriv0(:,iAt0) = localDeriv0(:,iAt0) + fTmp
            localDeriv1(:,iAt1) = localDeriv1(:,iAt1) - fTmp
          end do
        end do
        !$OMP END PARALLEL DO
      end if
    end if

    ! reciprocal space part
    if (tHamDeriv) then
      !$OMP PARALLEL DO&
      !$OMP& DEFAULT(SHARED) PRIVATE(iAt1, vect, fTmp) REDUCTION(+:localDeriv0)&
      !$OMP& SCHEDULE(RUNTIME)
      do iAt0 = iAtFirst0, iAtLast0
        do iAt1 = iAtFirst1, iAtLast1
          vect(:) = coord0(:,iAt0) - coord1(:,iAt1)
          fTmp(:) = derivEwaldReciprocal(vect, gVec, alpha, vol) * charge1(iAt1)
          localDeriv0(:,iAt0) = localDeriv0(:,iAt0) + fTmp
        end do
      end do
      !$OMP END PARALLEL DO
    else
      !$OMP PARALLEL DO&
      !$OMP& DEFAULT(SHARED) PRIVATE(iAt1, vect, fTmp) REDUCTION(+:localDeriv0, localDeriv1)&
      !$OMP& SCHEDULE(RUNTIME)
      do iAt0 = iAtFirst0, iAtLast0
        do iAt1 = iAtFirst1, iAtLast1
          vect(:) = coord0(:,iAt0) - coord1(:,iAt1)
          fTmp(:) = derivEwaldReciprocal(vect, gVec, alpha, vol) * charge0(iAt0) * charge1(iAt1)
          localDeriv0(:,iAt0) = localDeriv0(:,iAt0) + fTmp
          localDeriv1(:,iAt1) = localDeriv1(:,iAt1) - fTmp
        end do
      end do
      !$OMP END PARALLEL DO
    end if

    call assembleChunks(env, localDeriv0)
    deriv0(:,:) = deriv0 + localDeriv0

    if (.not. tHamDeriv) then
      call assembleChunks(env, localDeriv1)
      deriv1(:,:) = deriv1 + localDeriv1
    end if

  end subroutine addInvRPrimePeriodicAsymm


  !> Get optimal alpha-parameter for the Ewald summation by finding alpha, where decline of real and
  !! reciprocal part of Ewald are equal.
  !! The function stops, if the optimal alpha cannot be found.
  function getOptimalAlphaEwald(latVec, recVec, volume, tolerance) result(alpha)

    !> Lattice vectors
    real(dp), intent(in) :: latVec(:,:)

    !> Reciprocal vectors
    real(dp), intent(in) :: recVec(:,:)

    !> Volume of the unit cell
    real(dp), intent(in) :: volume

    !> Tolerance for difference in real and rec. part
    real(dp), intent(in) :: tolerance

    !> Optimal alpha
    real(dp) :: alpha

    real(dp) :: alphaLeft, alphaRight
    real(dp), parameter :: alphaInit = 1.0e-8_dp

    real(dp) :: minG, minR, diff
    integer :: iIter
    integer :: iError
    character(len=100) :: errorString

    @:ASSERT(volume > 0.0_dp)
    @:ASSERT(tolerance > 0.0_dp)

    minG = sqrt(minval(sum(recVec**2, dim=1)))
    minR = sqrt(minval(sum(latVec**2, dim=1)))

    iError = 0
    alpha = alphaInit
    diff = diffRecReal(alpha, minG, minR, volume)
    do while (diff < -tolerance .and. alpha <= huge(1.0_dp))
      alpha = 2.0_dp * alpha
      diff = diffRecReal(alpha, minG, minR, volume)
    end do
    if (alpha > huge(1.0_dp)) then
      iError = 1
    elseif (alpha == alphaInit) then
      iError = 2
    end if

    if (iError == 0) then
      alphaLeft = 0.5_dp * alpha
      do while (diff < tolerance .and. alpha <= huge(1.0_dp))
        alpha = 2.0_dp * alpha
        diff = diffRecReal(alpha, minG, minR, volume)
      end do
      if (alpha > huge(1.0_dp)) then
        iError = 3
      end if
    end if

    if (iError == 0) then
      alphaRight = alpha
      alpha = (alphaLeft + alphaRight) / 2.0
      iIter = 0
      diff = diffRecReal(alpha, minG, minR, volume)
      do while (abs(diff) > tolerance .and. iIter <= nSearchIter)
        if (diff < 0) then
          alphaLeft = alpha
        else
          alphaRight = alpha
        end if
        alpha = (alphaLeft + alphaRight) / 2.0
        diff = diffRecReal(alpha, minG, minR, volume)
        iIter = iIter + 1
      end do
      if (iIter > nSearchIter) then
        iError = 4
      end if
    end if

    if (iError /= 0) then
      ! alpha = exp(-0.310104 * log(volume) + 0.786382) / 2.0
99000 format ('Failure in determining optimal alpha for Ewaldsum.', ' Error code: ',I3)
      write(errorString, 99000) iError
      call error(errorString)
    end if

  end function getOptimalAlphaEwald


  !> Returns the longest reciprocal vector which gives a bigger contribution to the Ewald sum than a
  !! certain tolerance.
  function getMaxGEwald(alpha, volume, minValue) result(xx)

    !> Parameter of the ewald summation
    real(dp), intent(in) :: alpha

    !> Volume of the unit cell
    real(dp), intent(in) :: volume

    !> Tolerance value
    real(dp), intent(in) :: minValue

    !> Magnitude of reciprocal vector
    real(dp) :: xx

    real(dp), parameter :: gInit = 1.0e-8_dp
    real(dp) :: xLeft, xRight, yLeft, yRight, yy
    integer :: iError, iIter
    character(len=100) :: errorString

    iError = 0
    xx = gInit
    yy = gTerm(xx, alpha, volume)
    do while (yy > minValue .and. xx <= huge(1.0_dp))
      xx = 2.0_dp * xx
      yy = gTerm(xx, alpha, volume)
    end do
    if (xx > huge(1.0_dp)) then
      iError = 1
    elseif (xx == gInit) then
      iError = 2
    end if

    if (iError == 0) then
      xLeft = 0.5_dp * xx
      yLeft = gTerm(xLeft, alpha, volume)
      xRight = xx
      yRight = yy

      iIter = 1
      do while (yLeft - yRight > minValue .and. iIter <= nSearchIter)
        xx = 0.5_dp * (xLeft + xRight)
        yy = gTerm(xx, alpha, volume)
        if (yy >= minValue) then
          xLeft = xx
          yLeft = yy
        else
          xRight = xx
          yRight = yy
        end if
        iIter = iIter + 1
      end do
      if (iIter > nSearchIter) then
        iError = 3
      end if
    end if

    if (iError /= 0) then
99010 format ('Failure in getMaxGEwald.', ' Error nr: ',I3)
      write(errorString, 99010) iError
      call error(errorString)
    end if

  end function getMaxGEwald


  !> Returns the longest real space vector which gives a bigger contribution to the Ewald sum than a
  !! certain tolerance.
  function getMaxREwald(alpha, minValue) result(xx)

    !> Parameter of the ewald summation
    real(dp), intent(in) :: alpha

    !> Tolerance value
    real(dp), intent(in) :: minValue

    !> Magnitude of real space vector
    real(dp) :: xx

    real(dp), parameter :: rInit = 1.0e-8_dp
    real(dp) :: xLeft, xRight, yLeft, yRight, yy
    integer :: iError, iIter
    character(len=100) :: errorString

    iError = 0
    xx = rInit
    yy = rTerm(xx, alpha)
    do while (yy > minValue .and. xx <= huge(1.0_dp))
      xx = 2.0_dp * xx
      yy = rTerm(xx, alpha)
    end do
    if (xx > huge(1.0_dp)) then
      iError = 1
    elseif (xx == rInit) then
      iError = 2
    end if

    if (iError == 0) then
      xLeft = 0.5_dp * xx
      yLeft = rTerm(xLeft, alpha)
      xRight = xx
      yRight = yy

      iIter = 1
      do while (yLeft - yRight > minValue .and. iIter <= nSearchIter)
        xx = 0.5_dp * (xLeft + xRight)
        yy = rTerm(xx, alpha)
        if (yy >= minValue) then
          xLeft = xx
          yLeft = yy
        else
          xRight = xx
          yRight = yy
        end if
        iIter = iIter + 1
      end do
      if (iIter > nSearchIter) then
        iError = 3
      end if
    end if

    if (iError /= 0) then
99020 format ('Failure in getMaxREwald.', ' Error nr: ',I3)
      write(errorString, 99020) iError
      call error(errorString)
    end if

  end function getMaxREwald


  !> Returns the Ewald sum for a given lattice in a given point.
  function ewald(rr, rVec, gVec, alpha, vol, blurWidth, epsSoften)

    !> Vector where to calculate the Ewald sum
    real(dp), intent(in) :: rr(:)

    !> Real space vectors to sum over (Should contain origin)
    real(dp), intent(in) :: rVec(:,:)

    !> Reciprocal space vectors to sum over
    !! (Should not contain either origin nor inversion related points)
    real(dp), intent(in) :: gVec(:,:)

    !> Parameter for the Ewald summation
    real(dp), intent(in) :: alpha

    !> Volume of the real space unit cell
    real(dp), intent(in) :: vol

    !> Gaussian blur width of the charges in the 2nd group
    real(dp), intent(in), optional :: blurWidth

    !> Short distance softening
    real(dp), intent(in), optional :: epsSoften

    !> Result
    real(dp) :: ewald

    ewald = ewaldReciprocal(rr, gVec, alpha, vol)&
        & + ewaldReal(rr, rVec, alpha, blurWidth=blurWidth, epsSoften=epsSoften)&
        & - pi / (vol*alpha**2)
    if (sum(rr**2) < tolSameDist2) then
      ewald = ewald - 2.0_dp * alpha / sqrt(pi)
    end if

  end function ewald


  !> Returns the reciprocal part of the Ewald sum.
  function ewaldReciprocal(rr, gVec, alpha, vol) result(recSum)

    !> Vector where to calculate the Ewald sum
    real(dp), intent(in) :: rr(:)

    !> Reciprocal space vectors to sum over
    !! (Should not contain either origin nor inversion related points)
    real(dp), intent(in) :: gVec(:,:)

    !> Parameter for the Ewald summation
    real(dp), intent(in) :: alpha

    !> Volume of the real space unit cell
    real(dp), intent(in) :: vol

    !> Contribution to the sum
    real(dp) :: recSum

    real(dp), allocatable :: recSumArray(:)

    real(dp) :: g2Factor, g2, gr
    integer :: iG

    @:ASSERT(vol > 0.0_dp)

    g2Factor = -1.0_dp / (4.0_dp * alpha**2)

    allocate(recSumArray(size(gVec, dim=2)), source=0.0_dp)

    ! note the explicit unrolling of loops to enforce vectorization of the outer loop
    do iG = 1, size(gVec, dim=2)
      g2 = gVec(1,iG)**2 + gVec(2,iG)**2 + gVec(3,iG)**2
      gr = gVec(1,iG) * rr(1) + gVec(2,iG) * rr(2) + gVec(3,iG) * rr(3)
      recSumArray(iG) = exp(g2Factor * g2) / g2 * cos(gr)
    end do
    ! note factor of 2 as only summing half of reciprocal space
    recSum = 2.0_dp * sum(recSumArray) * 4.0_dp * pi / vol

  end function ewaldReciprocal


  !> Returns the derivative of the reciprocal part of the Ewald sum.
  function derivEwaldReciprocal(rr, gVec, alpha, vol) result(recSum)

    !> Vector where to calculate the Ewald sum
    real(dp), intent(in) :: rr(:)

    !> Reciprocal space vectors to sum over
    !! (Should not contain either origin nor inversion related points)
    real(dp), intent(in) :: gVec(:,:)

    !> Parameter for the Ewald summation
    real(dp), intent(in) :: alpha

    !> Volume of the real space unit cell
    real(dp), intent(in) :: vol

    !> Contribution to the derivative value
    real(dp) :: recSum(3)

    real(dp), allocatable :: recSumArray(:,:)

    real(dp) :: g2Factor, g2, gr, prefactor
    integer :: iG

    @:ASSERT(vol > 0.0_dp)

    g2Factor = -1.0_dp / (4.0_dp * alpha**2)

    allocate(recSumArray(size(gVec, dim=2), 3), source=0.0_dp)

    ! note the explicit unrolling of loops to enforce vectorization of the outer loop
    do iG = 1, size(gVec, dim=2)
      g2 = gVec(1,iG)**2 + gVec(2,iG)**2 + gVec(3,iG)**2
      gr = gVec(1,iG) * rr(1) + gVec(2,iG) * rr(2) + gVec(3,iG) * rr(3)
      prefactor = -sin(gr) * exp(g2Factor * g2) / g2
      recSumArray(iG,1) = prefactor * gVec(1,iG)
      recSumArray(iG,2) = prefactor * gVec(2,iG)
      recSumArray(iG,3) = prefactor * gVec(3,iG)
    end do
    ! note factor of 2 as only summing over half of reciprocal space
    recSum(:) = 2.0_dp * sum(recSumArray, dim=1) * 4.0_dp * pi / vol

  end function derivEwaldReciprocal


  !> Returns the derivative of the reciprocal part of the Ewald sum for only one direction
  function derivEwaldReciprocalComp(rr, gVec, alpha, vol, iCart) result(recSum)

    !> Vector where to calculate the Ewald sum
    real(dp), intent(in) :: rr(:)

    !> Reciprocal space vectors to sum over
    !! (Should not contain either origin nor inversion related points)
    real(dp), intent(in) :: gVec(:,:)

    !> Parameter for the Ewald summation
    real(dp), intent(in) :: alpha

    !> Volume of the real space unit cell
    real(dp), intent(in) :: vol

    !> Component of derivative
    integer, intent(in) :: iCart

    !> Contribution to the derivative value
    real(dp) :: recSum

    real(dp), allocatable :: recSumArray(:)

    real(dp) :: g2Factor, g2, gr, prefactor
    integer :: iG

    @:ASSERT(vol > 0.0_dp)

    g2Factor = -1.0_dp / (4.0_dp * alpha**2)

    allocate(recSumArray(size(gVec, dim=2)), source=0.0_dp)

    ! note the explicit unrolling of loops to enforce vectorization of the outer loop
    do iG = 1, size(gVec, dim=2)
      g2 = gVec(1,iG)**2 + gVec(2,iG)**2 + gVec(3,iG)**2
      gr = gVec(iCart,iG) * rr(iCart)
      prefactor = -sin(gr) * exp(g2Factor * g2) / g2
      recSumArray(iG) = prefactor * gVec(iCart,iG)
    end do
    ! note factor of 2 as only summing over half of reciprocal space
    recSum = 2.0_dp * sum(recSumArray) * 4.0_dp * pi / vol

  end function derivEwaldReciprocalComp


  !> Returns the derivative and stress of the reciprocal part of the Ewald sum
  subroutine derivStressEwaldRec(rr, gVec, alpha, vol, recSum, sigma)

    !> Vector where to calculate the Ewald sum
    real(dp), intent(in) :: rr(:)

    !> Reciprocal space vectors to sum over
    !! (Should not contain either origin nor inversion related points)
    real(dp), intent(in) :: gVec(:,:)

    !> Parameter for the Ewald summation
    real(dp), intent(in) :: alpha

    !> Volume of the real space unit cell
    real(dp), intent(in) :: vol

    !> Contribution to the derivative value
    real(dp), intent(out) :: recSum(3)

    !> Contribution to the derivative value
    real(dp), intent(out) :: sigma(3, 3)

    real(dp), parameter :: unity(3, 3) = reshape(&
        & [1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp], [3, 3])

    integer :: iG
    real(dp) :: gg(3), g2, rg, eTerm, sTmp

    recSum(:) = 0.0_dp
    sigma(:,:) = 0.0_dp
    do iG = 1, size(gVec, dim=2)
      gg = gVec(:, iG)
      g2 = sum(gg**2)
      rg = dot_product(gg, rr)
      eTerm = exp(-g2 / (4.0_dp * alpha**2)) / g2
      recSum(:) = recSum - gg * sin(rg) * eTerm
      sTmp = 2.0_dp * (1.0_dp / (4.0_dp * alpha * alpha) + 1.0_dp / g2)
      sigma(:,:) = sigma + (-unity + sTmp * spread(gg, 1, 3) * spread(gg, 2, 3)) * cos(rg) * eTerm
    end do
    ! note factor of 2 as only summing over half of reciprocal space
    recSum(:) = 2.0_dp * recSum * 4.0_dp * pi / vol
    sigma(:,:) = 2.0_dp * sigma * 4.0_dp * pi / vol

  end subroutine derivStressEwaldRec


  !> Returns the real space part of the Ewald sum.
  function ewaldReal(rr, rVec, alpha, blurWidth, epsSoften) result(realSum)

    !> Real space vectors to sum over (Should contain origin)
    real(dp), intent(in) :: rVec(:,:)

    !> Parameter for the Ewald summation
    real(dp), intent(in) :: alpha

    !> Vector where to calculate the Ewald sum
    real(dp), intent(in) :: rr(:)

    !> Gaussian blur width of the 2nd charge
    real(dp), intent(in), optional :: blurWidth

    !> Short distance softening
    real(dp), intent(in), optional :: epsSoften

    !> Contribution to sum
    real(dp) :: realSum

    real(dp) :: absRR, epsSoften2
    integer :: iR

    realSum = 0.0_dp

     if (present(epsSoften)) then
      epsSoften2 = epsSoften**2
    else
      epsSoften2 = 0.0_dp
    end if

    if (present(blurWidth)) then
      do iR = 1, size(rVec, dim=2)
        absRR = sum((rr + rVec(:,iR))**2)
        if (absRR < tolSameDist**2) then
          cycle
        end if
        if (absRR < (erfArgLimit_ * blurWidth)**2) then
          realSum = realSum + erfwrap(sqrt(absRR) / blurWidth) / sqrt(absRR+epsSoften2)
        else
          realSum = realSum + 1.0_dp / sqrt(absRR + epsSoften2)
        end if
        realSum = realSum - erfwrap(alpha * sqrt(absRR)) / sqrt(absRR + epsSoften2)
      end do
    else
      do iR = 1, size(rVec, dim=2)
        absRR = sum((rr + rVec(:,iR))**2)
        if (absRR < tolSameDist**2) cycle
        realSum = realSum + erfcwrap(alpha * sqrt(absRR)) / sqrt(absRR + epsSoften2)
      end do
    end if

  end function ewaldReal


  !> Returns the derivative of the real space part of the Ewald sum.
  function derivEwaldReal(rdiff, rVec, alpha, blurWidth) result(dewr)

    !> Vector where to calculate the Ewald sum
    real(dp), intent(in) :: rdiff(:)

    !> Real space vectors to sum over (Should contain origin)
    real(dp), intent(in) :: rVec(:,:)

    !> Parameter for the Ewald summation
    real(dp), intent(in) :: alpha

    !> Gaussian blur width of the second charge
    real(dp), intent(in), optional :: blurWidth

    !> Contribution to derivative
    real(dp) :: dewr(3)

    real(dp) :: rNew(3), rr, factor
    integer :: iR

    dewr(:) = 0.0_dp

    if (present(blurWidth)) then
      do iR = 1, size(rVec, dim=2)
        rNew(:) = rdiff + rVec(:,iR)
        rr = norm2(rNew)
        if (rr < tolSameDist2) cycle
        ! derivative of -erf(alpha * r) / r
        factor = alpha * rr
        dewr(:) = dewr + rNew * (-2.0_dp / sqrt(pi) * exp(-factor * factor) * factor&
            & - erfcwrap(factor)) / (rr * rr * rr)
        ! deriv of erf(r / blur) / r
        if (rr < erfArgLimit_ * blurWidth) then
          factor = rr/blurWidth
          dewr(:) = dewr + rNew * (2.0_dp / sqrt(pi) * exp(-factor * factor) * factor&
              & + erfcwrap(factor)) / (rr * rr * rr)
        end if
      end do
    else
      do iR = 1, size(rVec, dim=2)
        rNew(:) = rdiff + rVec(:,iR)
        rr = norm2(rNew)
        if (rr < tolSameDist2) cycle
        factor = alpha * rr
        dewr(:) = dewr + rNew * (-2.0_dp / sqrt(pi) * exp(-factor * factor) * factor&
            & - erfcwrap(factor)) / (rr * rr * rr)
      end do
    end if

  end function derivEwaldReal


  !> Returns a component the derivative of the real space part of the Ewald sum.
  function derivEwaldRealComp(rdiff, rVec, alpha, iCart, blurWidth) result(dewr)

    !> Vector where to calculate the Ewald sum
    real(dp), intent(in) :: rdiff(:)

    !> Real space vectors to sum over (Should contain origin)
    real(dp), intent(in) :: rVec(:,:)

    !> Parameter for the Ewald summation
    real(dp), intent(in) :: alpha

    !> Component of derivative
    integer, intent(in) :: iCart

    !> Gaussian blur width of the second charge
    real(dp), intent(in), optional :: blurWidth

    !> Contribution to derivative
    real(dp) :: dewr

    real(dp) :: rNew(3), rr, factor
    integer :: iR

    dewr = 0.0_dp
    if (present(blurWidth)) then
      do iR = 1, size(rVec, dim=2)
        rNew(:) = rdiff + rVec(:,iR)
        rr = norm2(rNew)
        if (rr < tolSameDist2) cycle
        ! derivative of -erf(alpha * r) / r
        factor = alpha * rr
        dewr = dewr + rNew(iCart) * (-2.0_dp / sqrt(pi) * exp(-factor * factor) * factor&
            & - erfcwrap(factor)) / (rr * rr * rr)
        ! deriv of erf(r / blur) / r
        if (rr < erfArgLimit_ * blurWidth) then
          factor = rr / blurWidth
          dewr = dewr + rNew(iCart) * (2.0_dp / sqrt(pi) * exp(-factor * factor) * factor&
              & + erfcwrap(factor)) / (rr * rr * rr)
        end if
      end do
    else
      do iR = 1, size(rVec, dim=2)
        rNew(:) = rdiff + rVec(:,iR)
        rr = norm2(rNew)
        if (rr < tolSameDist2) cycle
        factor = alpha * rr
        dewr = dewr + rNew(iCart) * (-2.0_dp / sqrt(pi) * exp(-factor * factor) * factor&
            & - erfcwrap(factor)) / (rr * rr * rr)
      end do
    end if

  end function derivEwaldRealComp


  !> Returns the difference in the decrease of the real and reciprocal parts of the Ewald sum.  In
  !! order to make the real space part shorter than the reciprocal space part, the values are taken
  !! at different distances for the real and the reciprocal space parts.
  function diffRecReal(alpha, minG, minR, volume) result(diff)

    !> Parameter for the Ewald summation
    real(dp), intent(in) :: alpha

    !> Length of the shortest reciprocal space vector in the sum
    real(dp), intent(in) :: minG

    !> Length of the shortest real space vector in the sum
    real(dp), intent(in) :: minR

    !> Volume of the real space unit cell
    real(dp), intent(in) :: volume

    !> Difference between changes in the two terms
    real(dp) :: diff

    @:ASSERT(volume > 0.0_dp)

    diff = ((gTerm(4.0_dp * minG, alpha, volume)&
        & - gTerm(5.0_dp * minG, alpha, volume)))&
        & - (rTerm(2.0_dp * minR, alpha) - rTerm(3.0_dp * minR, alpha))

  end function diffRecReal


  !> Returns the max. value of a term in the reciprocal space part of the Ewald summation for a
  !! given vector length.
  function gTerm(gg, alpha, vol)

    !> Length of the reciprocal space vector
    real(dp), intent(in) :: gg

    !> Parameter of the Ewald summation
    real(dp), intent(in) :: alpha

    !> Volume of the real space unit cell
    real(dp), intent(in) :: vol

    !> Reciprocal term
    real(dp) :: gTerm

    gTerm = 4.0_dp * pi * (exp(-0.25_dp * gg**2 / (alpha**2)) / (vol * gg**2))

  end function gTerm


  !> Returns the max. value of a term in the real space part of the Ewald summation for a given
  !! vector length.
  function rTerm(rr, alpha)

    !> Length of the real space vector
    real(dp), intent(in) :: rr

    !> Parameter of the Ewald summation
    real(dp), intent(in) :: alpha

    !> Real space term
    real(dp) :: rTerm

    @:ASSERT(rr >= epsilon(1.0_dp))

    rTerm = erfcwrap(alpha * rr) / rr

  end function rTerm


  !> Returns the derivative of a term in the real space part of the Ewald summation for a given
  !! vector length.
  function derivRTerm(r, alpha)

    !> Length of the real space vector
    real(dp), intent(in) :: r(3)

    !> Parameter of the Ewald summation
    real(dp), intent(in) :: alpha

    !> Real space derivative term
    real(dp) :: derivRTerm(3)

    real(dp) :: rr, factor

    rr = norm2(r)

    @:ASSERT(rr >= epsilon(1.0_dp))

    factor = alpha * rr
    derivRTerm(:) = r * (-2.0_dp / sqrt(pi) * exp(-factor * factor)&
        & * factor - erfcwrap(factor)) / (rr * rr * rr)

  end function derivRTerm


  !> Calculates the stress tensor derivatives of the Ewald electrostatics
  !! Aguardo and Madden J Chem Phys 119 7471 (2003) doi: 10.1063/1.1605941
  subroutine invRStress(env, nAtom, coord, neighList, recPoint, alpha, volume, q, stress)

    !> Computational environment settings
    type(TGroupEnv), intent(in) :: env

    !> Number of atoms
    integer, intent(in) :: nAtom

    !> List of atomic coordinates (all atoms)
    real(dp), intent(in) :: coord(:,:)

    !> Dynamic neighbour list to be used in the real part of Ewald
    type(TDynNeighList), target, intent(in) :: neighList

    !> Contains the points included in the reciprocal sum.
    !! The set should not include the origin or inversion related points.
    real(dp), intent(in) :: recPoint(:,:)

    !> Parameter for Ewald summation
    real(dp), intent(in) :: alpha

    !> Volume of the real space unit cell
    real(dp), intent(in) :: volume

    !> Charges in the cell
    real(dp), intent(in) :: q(:)

    !> Stress tensor
    real(dp), intent(out) :: stress(:,:)

    type(TDynNeighList), pointer :: pNeighList
    integer :: iAtom1, iInv, ii, jj, kk
    real(dp) :: g(3), g2, intermed, intermed2, qSum
    real(dp) :: stressTmp(3,3), localStress(3,3)
    integer :: iFirst, iLast

    @:ASSERT(volume > 0.0_dp)

    ! Reciprocal space part of the Ewald sum
    call distributeRangeInChunks(env, 1, size(recpoint, dim=2), iFirst, iLast)
    localStress(:,:) = 0.0_dp
    do ii = iFirst, iLast
      do iInv = -1, 1, 2
        g(:) = real(iInv, dp) * recpoint(:,ii)
        intermed = 0.0_dp
        intermed2 = 0.0_dp
        !$OMP PARALLEL DO DEFAULT(SHARED) REDUCTION(+:intermed, intermed2) SCHEDULE(RUNTIME)
        do iAtom1 = 1, nAtom
          intermed = intermed + q(iAtom1) * cos(dot_product(g, coord(:,iAtom1)))
          intermed2 = intermed2 + q(iAtom1) * sin(dot_product(g, coord(:,iAtom1)))
        end do
        !$OMP END PARALLEL DO
        intermed = intermed**2 + intermed2**2
        g2 = sum(g**2)
        intermed = intermed * exp(-g2 / (4.0_dp * alpha * alpha)) / g2
        stressTmp(:,:) = 0.0_dp
        do jj = 1, 3
          stressTmp(jj,jj) = 1.0_dp
          do kk = 1, 3
            stressTmp(kk,jj) = stressTmp(kk,jj) &
                & -2.0_dp * (1.0_dp / (4.0_dp * alpha * alpha) + 1.0_dp / g2) * g(kk) * g(jj)
          end do
        end do
        localStress(:,:) = localStress + stressTmp * intermed
      end do
    end do
    localStress(:,:) = -localStress * 4.0_dp * pi / volume

    call assembleChunks(env, localStress)
    stress(:,:) = localStress

    ! Real space part of the Ewald sum
    pNeighList => neighList
    call distributeRangeInChunks(env, 1, nAtom, iFirst, iLast)
    localStress(:,:) = 0.0_dp
    !$OMP PARALLEL DO DEFAULT(SHARED) REDUCTION(+:localStress) SCHEDULE(RUNTIME)
    do iAtom1 = iFirst, iLast
      call addNeighbourContribsStress(iAtom1, pNeighList, coord, alpha, Q, localStress)
    end do
    !$OMP END PARALLEL DO

    call assembleChunks(env, localStress)
    stress(:,:) = stress + localStress

    ! Neutralising background of a net-charged cell: strain derivative of its term in the sum over
    ! all pairs, -pi (sum_i q_i)^2 / (V alpha^2)
    qSum = sum(q)
    do ii = 1, 3
      stress(ii, ii) = stress(ii, ii) + pi * qSum**2 / (volume * alpha**2)
    end do

    stress(:,:) = stress / volume

  end subroutine invRStress


  !> Neighbour summation with local scope for predictable OMP <= 4.0 behaviour
  subroutine addNeighbourContribsStress(iAtom1, pNeighList, coords, alpha, dQAtom, stress)

    integer, intent(in) :: iAtom1
    type(TDynNeighList), pointer, intent(in) :: pNeighList
    real(dp), intent(in) :: coords(:,:)
    real(dp), intent(in) :: dQAtom(:)
    real(dp), intent(in) :: alpha
    real(dp), intent(inout) :: stress(:,:)

    type(TNeighIterator) :: neighIter
    real(dp) :: neighCoords(3, iterChunkSize_)
    integer :: neighImages(iterChunkSize_)
    integer :: iAtom2f, iNeigh, nNeigh, ii, jj
    real(dp) :: r(3), f(3)

    call TNeighIterator_init(neighIter, pNeighList, iAtom1)
    nNeigh = iterChunkSize_
    do while (nNeigh == iterChunkSize_)
      call neighIter%getNextNeighbours(nNeigh, coords=neighCoords, img2CentCell=neighImages)
      do iNeigh = 1, nNeigh
        iAtom2f = neighImages(iNeigh)
        r(:) = coords(:,iAtom1) - neighCoords(:,iNeigh)
        f(:) = derivRTerm(r, alpha) * dQAtom(iAtom1) * dQAtom(iAtom2f)
        if (iAtom2f /= iAtom1) then
          do ii = 1, 3
            do jj = 1, 3
              stress(jj,ii) = stress(jj,ii) + (r(jj) * f(ii) + f(jj) * r(ii))
            end do
          end do
        else
          do ii = 1, 3
            do jj = 1, 3
              stress(jj,ii) = stress(jj,ii) + 0.5_dp * (r(jj) * f(ii) + f(jj) * r(ii))
            end do
          end do
        end if
      end do
    end do

  end subroutine addNeighbourContribsStress


  !> Calculates the -1/R**2 deriv contribution for all atoms for the non-periodic case
  subroutine addInvRPrimeClusterMat(this, env, coord, invRDeriv)

    !> Data structure
    class(TCoulomb), intent(in) :: this

    !> Computational environment settings
    type(TGroupEnv), intent(in) :: env

    !> List of atomic coordinates
    real(dp), intent(in) :: coord(:,:)

    !> Derivative of inverse R matrix
    real(dp), intent(inout) :: invRDeriv(:,:,:)

    real(dp) :: dist, vect(3)
    integer :: nAtom, iAtFirst, iAtLast
    integer :: ii, jj

    nAtom = size(invRDeriv,dim=1)

    call distributeRangeInChunks(env, 1, nAtom, iAtFirst, iAtLast)

    !$OMP PARALLEL DO&
    !$OMP& DEFAULT(SHARED) PRIVATE(jj, vect, dist) REDUCTION(+:invRDeriv) SCHEDULE(RUNTIME)
    do ii = iAtFirst, iAtLast
      do jj = ii + 1, nAtom
        vect(:) = coord(:,ii) - coord(:,jj)
        dist = norm2(vect)
        invRDeriv(jj,ii,:) = invRDeriv(jj, ii, :) - vect / dist**3
      end do
    end do
    !$OMP END PARALLEL DO

    call assembleChunks(env, invRDeriv)

  end subroutine addInvRPrimeClusterMat


  !> Calculates the -1/R**2 deriv iCart contribution for atom iAt for the non-periodic case
  subroutine invRPrimeCluster(this, iCart, iAt, invRDeriv)

    !> Data structure
    class(TCoulomb), intent(in) :: this

    !> Cartesian component of derivative
    integer, intent(in) :: iCart

    !> Atom to differentiate wrt to
    integer, intent(in) :: iAt

    !> Derivative of inverse R potential
    real(dp), intent(out) :: invRDeriv(:)

    real(dp) :: dist, vect(3), fTmp
    integer :: jj

    invRDeriv(:) = 0.0_dp
    do jj = 1, this%nAtom_
      if (iAt == jj) cycle
      vect(:) = this%coords_(:, jj) - this%coords_(:, iAt)
      dist = sqrt(sum(vect(:)**2))
      fTmp = vect(iCart) / (dist**3)
      invRDeriv(jj) = this%deltaQAtom_(iAt) * fTmp
      invRDeriv(iAt) = invRDeriv(iAt) + this%deltaQAtom_(jj) * fTmp
    end do

  end subroutine invRPrimeCluster


  !> Calculates the -1/R**2 deriv contribution for the periodic case
  subroutine addInvRPrimePeriodicMat(this, env, coord, invRDeriv)

    !> Instance
    class(TCoulomb), target, intent(in) :: this

    !> Computational environment settings
    type(TGroupEnv), intent(in) :: env

    !> List of atomic coordinates (all atoms)
    real(dp), intent(in) :: coord(:,:)

    !> Derivative of inverse R matrix
    real(dp), intent(inout) :: invRDeriv(:,:,:)

    type(TDynNeighList), pointer :: pNeighList
    real(dp) :: r(3)
    integer :: iAtFirst, iAtLast, nAtom, iAtom1, iAtom2

    nAtom = size(invRDeriv,dim=1)
    pNeighList => this%neighList_

    call distributeRangeInChunks(env, 1, nAtom, iAtFirst, iAtLast)

    ! d(1/R)/dr real space
    !$OMP PARALLEL DO DEFAULT(SHARED) REDUCTION(+:invRDeriv) SCHEDULE(RUNTIME)
    do iAtom1 = iAtFirst, iAtLast
      call addNeighbourContribsInvRPMat(iAtom1, pNeighList, coord, this%alpha, invRDeriv)
    end do
    !$OMP END PARALLEL DO

    ! d(1/R)/dr reciprocal space
    !$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(iAtom2,r) REDUCTION(+:invRDeriv) SCHEDULE(RUNTIME)
    do iAtom1 = iAtFirst, iAtLast
      do iAtom2 = iAtom1 + 1, nAtom
        r(:) = coord(:,iAtom1) - coord(:,iAtom2)
        invRDeriv(iAtom2,iAtom1,:) = invRDeriv(iAtom2,iAtom1,:)&
            & + derivEwaldReciprocal(r, this%gLatPoints_, this%alpha, this%volume_)
      end do
    end do
    !$OMP END PARALLEL DO

    call assembleChunks(env, invRDeriv)

  end subroutine addInvRPrimePeriodicMat


  !> Calculates the -1/R**2 deriv iCart contribution for atom iAt in periodic boundaries
  subroutine invRPrimePeriodic(this, env, iCart, iAt, invRDeriv)

    !> Instance
    class(TCoulomb), target, intent(in) :: this

    !> Computational environment settings
    type(TLocalEnv), intent(in) :: env

    !> Cartesian component of derivative
    integer, intent(in) :: iCart

    !> Atom to differentiate wrt to
    integer, intent(in) :: iAt

    !> Derivative of inverse R matrix
    real(dp), intent(out) :: invRDeriv(:)

    type(TDynNeighList), pointer :: pNeighList
    real(dp) :: r(3), fTmp(3)
    integer :: jAt

    invRDeriv(:) = 0.0_dp

    pNeighList => this%neighList_

    ! d(1/R)/dr real space
    do jAt = 1, this%nAtom_
      call addNeighbourVInvRPComp(jAt, pNeighList, this%coords_, this%deltaQAtom_, this%alpha,&
          & iCart, invRDeriv)
    end do

    ! d(1/R)/dr reciprocal space
    do jAt = 1, this%nAtom_
      r(:) = this%coords_(:,jAt) - this%coords_(:,iAt)
      fTmp(:) = derivEwaldReciprocal(r, this%gLatPoints_, this%alpha, this%volume_)
      invRDeriv(jAt) = invRDeriv(jAt) + this%deltaQAtom_(iAt) * fTmp(iCart)
      invRDeriv(iAt) = invRDeriv(iAt) + this%deltaQAtom_(jAt) * fTmp(iCart)
    end do

  end subroutine invRPrimePeriodic


  !> Neighbour summation with local scope for predictable OMP <= 4.0 behaviour
  subroutine addNeighbourContribsInvRPMat(iAtom1, pNeighList, coords, alpha, invRDeriv)

    integer, intent(in) :: iAtom1
    type(TDynNeighList), pointer, intent(in) :: pNeighList
    real(dp), intent(in) :: coords(:,:)
    real(dp), intent(in) :: alpha
    real(dp), intent(inout) :: invRDeriv(:,:,:)

    type(TNeighIterator) :: neighIter
    real(dp) :: neighCoords(3, iterChunkSize_)
    integer :: neighImages(iterChunkSize_)
    integer :: iAtom2f, iNeigh, nNeigh
    real(dp) :: rr(3)

    call TNeighIterator_init(neighIter, pNeighList, iAtom1)
    nNeigh = iterChunkSize_
    do while (nNeigh == iterChunkSize_)
      call neighIter%getNextNeighbours(nNeigh, coords=neighCoords, img2CentCell=neighImages)
      do iNeigh = 1, nNeigh
        iAtom2f = neighImages(iNeigh)
        if (iAtom2f /= iAtom1) then
          rr(:) = coords(:,iAtom1) - neighCoords(:,iNeigh)
          invRDeriv(iAtom2f,iAtom1,:) = invRDeriv(iAtom2f,iAtom1,:) + derivRTerm(rr,alpha)
        end if
      end do
    end do

  end subroutine addNeighbourContribsInvRPMat


  !> Get the variables relate to periodic information
  subroutine getPeriodicInfo(this, rVec, gVec, alpha, vol)

    !> Instance
    class(TCoulomb), intent(in) :: this

    !> Real lattice points for Ewald-sum
    real(dp), allocatable, intent(out) :: rVec(:,:)

    !> Lattice points for reciprocal Ewald
    real(dp), allocatable, intent(out) :: gVec(:,:)

    !> Parameter for Ewald
    real(dp), intent(out) :: alpha

    !> Parameter for cell volume
    real(dp), intent(out) :: vol

    gVec = this%gLatPoints_
    rVec = this%rLatPoints_

    alpha = this%alpha
    vol = this%volume_

  end subroutine getPeriodicInfo


  !> Calculates the summed 1/R vector from charges at specified locations (like interaction of atoms
  !! with point charges).
  subroutine getPotential(this, env, coords, chargeCoords, charges, potential, blurWidths,&
      & epsSoften)

    !> Instance
    class(TCoulomb), intent(in) :: this

    !> Computational environment settings
    type(TGroupEnv), intent(in) :: env

    !> Coordinates where the potential should be calculated
    real(dp), intent(in) :: coords(:,:)

    !> Coordinates of the charges
    real(dp), intent(in) :: chargeCoords(:,:)

    !> Charges
    real(dp), intent(in) :: charges(:)

    !> Potential at each specified point
    real(dp), intent(out) :: potential(:)

    !> Gaussian blur width of the point charges
    real(dp), intent(in), optional :: blurWidths(:)

    !> Short distance softening
    real(dp), intent(in), optional :: epsSoften

    if (this%boundaryCond_ == boundaryCondsEnum%cluster) then
      call sumInvRClusterAsymm(env, size(coords, dim=2), size(charges), coords, chargeCoords,&
          & charges, potential, blurWidths1=blurWidths, epsSoften=epsSoften)
    else
      call sumInvRPeriodicAsymm(env, size(coords, dim=2), size(charges), coords, chargeCoords,&
          & charges, this%rLatPoints_, this%gLatPoints_, this%alpha, this%volume_, potential,&
          & blurWidths1=blurWidths, epsSoften=epsSoften)
    end if

  end subroutine getPotential


  !> Calculates the summed -1/R**2 vector from charges at specified locations (like interaction of
  !! atoms with point charges).
  subroutine getPotentialGradient(this, env, coords, chargeCoords, charges, gradient, blurWidths)

    !> Instance
    class(TCoulomb), intent(in) :: this

    !> Computational environment settings
    type(TGroupEnv), intent(in) :: env

    !> Coordinates where the potential should be calculated
    real(dp), intent(in) :: coords(:,:)

    !> Coordinates of the charges
    real(dp), intent(in) :: chargeCoords(:,:)

    !> Charges
    real(dp), intent(in) :: charges(:)

    !> Potential gradient at each specified point
    real(dp), intent(out) :: gradient(:,:)

    !> Gaussian blur width of the point charges
    real(dp), intent(in), optional :: blurWidths(:)

    real(dp) :: placeHolderGradient(0,0), placeHolderCharges(0)

    @:ASSERT(size(charges) == size(chargeCoords, dim=2))
    @:ASSERT(all(shape(gradient) == shape(coords)))

    gradient(:,:) = 0.0_dp
    ! potential at group-0 of coordinates
    if (this%boundaryCond_ == boundaryCondsEnum%cluster) then
      call addInvRPrimeClusterAsymm(env, size(coords, dim=2), size(charges), coords,&
          & chargeCoords, placeHolderCharges, charges, gradient, placeHolderGradient,&
          & tHamDeriv=.true., blurWidths1=blurWidths)
    else
      call addInvRPrimePeriodicAsymm(env, size(coords, dim=2), size(charges), coords,&
          & chargeCoords, placeHolderCharges, charges, this%rLatPoints_,&
          & this%gLatPoints_, this%alpha, this%volume_, gradient, placeHolderGradient,&
          & tHamDeriv=.true., blurWidths1=blurWidths)
    end if

  end subroutine getPotentialGradient


  !> Adds the forces created by the external charges on charged atoms
  subroutine addExternalPotGrad(this, env, atomCoords, extChargeCoords, atomCharges, extCharges,&
      & atomGrads, extChargeGrads, tHamDeriv, extChargeBlurWidths)

    !> Instance
    class(TCoulomb), intent(in) :: this

    !> Computational environment settings
    type(TGroupEnv), intent(in) :: env

    !> List of atomic coordinates
    real(dp), intent(in) :: atomCoords(:,:)

    !> List of the point charge coordinates
    real(dp), intent(in) :: extChargeCoords(:,:)

    !> Charge of the atoms
    real(dp), intent(in) :: atomCharges(:)

    !> Charge of the point charges
    real(dp), intent(in) :: extCharges(:)

    !> Contains the derivative for the first group
    real(dp), intent(inout) :: atomGrads(:,:)

    !> Contains the derivative for the second group
    real(dp), intent(inout) :: extChargeGrads(:,:)

    !> Compute the derivative of Hamiltonians? Otherwise, compute the force
    logical, intent(in) :: tHamDeriv

    !> If gaussian distribution for the charge
    real(dp), intent(in), optional :: extChargeBlurWidths(:)

    if (this%boundaryCond_ == boundaryCondsEnum%cluster) then
      call addInvRPrimeClusterAsymm(env, size(atomCoords,dim=2), size(extChargeCoords,dim=2),&
          & atomCoords, extChargeCoords, atomCharges, extCharges, atomGrads, extChargeGrads,&
          & tHamDeriv, extChargeBlurWidths)
    else
      call addInvRPrimePeriodicAsymm(env, size(atomCoords,dim=2), size(extChargeCoords,dim=2),&
          & atomCoords, extChargeCoords, atomCharges, extCharges, this%rLatPoints_,&
          & this%gLatPoints_, this%alpha, this%volume_, atomGrads, extChargeGrads, tHamDeriv,&
          & extChargeBlurWidths)
    end if

  end subroutine addExternalPotGrad


  !> Calculates the -1/R**2 deriv contribution for potential from external charge iParticle
  subroutine calcInvRPrimeAsymmCluster(nAtom, coord, nChargeExt, coordExt, chargeExt, iParticle,&
      & deriv, blurWidths)

    !> Number of atoms
    integer, intent(in) :: nAtom

    !> List of atomic coordinates (3, nAtom)
    real(dp), intent(in) :: coord(:,:)

    !> Number of external charges
    integer, intent(in) :: nChargeExt

    !> Coordinates of external charges (3, nChargeExt)
    real(dp), intent(in) :: coordExt(:,:)

    !> Magnitudes of external charges (nChargeExt)
    real(dp), intent(in) :: chargeExt(:)

    !> Atom or external charge to differentiate wrt to
    integer, intent(in) :: iParticle

    !> Contains the derivative of potential (3, nAtom) or (3, nChargeExt)
    real(dp), intent(out) :: deriv(:,:)

    !> Smearing of external charges
    real(dp), intent(in), optional :: blurWidths(:)

    integer :: iAtom
    real(dp) :: dist, dist3, vect(3), fTmp(3), sigma, rs

    @:ASSERT(size(coord, dim=1) == 3)
    @:ASSERT(size(coord, dim=2) == nAtom)
    @:ASSERT(size(coordExt, dim=1) == 3)
    @:ASSERT(size(coordExt, dim=2) == nChargeExt)
    @:ASSERT(size(chargeExt) == nChargeExt)
    @:ASSERT(size(deriv, dim=1) == 3)
    @:ASSERT(size(deriv, dim=2) == nAtom)
    @:ASSERT(iParticle > 0 .and. iParticle <= nChargeExt)
    if (present(blurWidths)) then
      @:ASSERT(size(blurWidths) == nChargeExt)
    end if

    deriv(:, :) = 0.0_dp

    if (present(blurWidths)) then

      do iAtom = 1, nAtom
        vect(:) = coord(:,iAtom) - coordExt(:,iParticle)
        dist = norm2(vect)
        fTmp(:) = vect / (dist**3)
        if (dist < erfArgLimit_ * blurWidths(iParticle)) then
          sigma = blurWidths(iParticle)
          rs = dist / sigma
          fTmp(:) = fTmp * (erfwrap(rs) - 2.0_dp / (sqrt(pi) * sigma) * dist * exp(-rs**2))
        end if
        deriv(:,iAtom) = chargeExt(iParticle) * fTmp
      end do

    else

      do iAtom = 1, nAtom
        vect(:) = coord(:,iAtom) - coordExt(:,iParticle)
        dist3 = sqrt(sum(vect(:)**2)) ** 3
        deriv(:,iAtom) = chargeExt(iParticle) * vect(:) / dist3
      end do

    end if

  end subroutine calcInvRPrimeAsymmCluster


  !> Calculates the -1/R**2 deriv contribution for potential from external charge, iPart
  subroutine calcInvRPrimeAsymmPeriodic(nAtom, coord, nChargeExt, coordExt, chargeExt, rVec, gVec,&
      & alpha, vol, iPart, deriv, blurWidths)

    !> Number of atoms in the first group
    integer, intent(in) :: nAtom

    !> List of atomic coordinates (first group)
    real(dp), intent(in) :: coord(:,:)

    !> Number of atoms in the second group
    integer, intent(in) :: nChargeExt

    !> List of the point charge coordinates (second group)
    real(dp), intent(in) :: coordExt(:,:)

    !> Charge of the point charges
    real(dp), intent(in) :: chargeExt(:)

    !> Lattice vectors to be used for the real Ewald summation
    real(dp), intent(in) :: rVec(:,:)

    !> Lattice vectors to be used for the reciprocal Ewald summation
    real(dp), intent(in) :: gVec(:,:)

    !> Parameter of the Ewald summation
    real(dp), intent(in) :: alpha

    !> Volume of the supercell
    real(dp), intent(in) :: vol

    !> Atom or external charge to differentiate wrt to
    integer, intent(in) :: iPart

    !> Contains the derivative for the potential at the atom sites
    real(dp), intent(inout) :: deriv(:, :)

    !> Gaussian blur width of the charges in the 2nd group
    real(dp), intent(in), optional :: blurWidths(:)

    integer :: iAtom
    real(dp) :: vect(3), fTmp(3)

    deriv(:, :) = 0.0_dp

    ! real space part
    if (present(blurWidths)) then
      do iAtom = 1, nAtom
        vect(:) = coord(:,iAtom) - coordExt(:,iPart)
        fTmp = derivEwaldReal(vect, rVec, alpha, blurWidth=blurWidths(iPart)) * chargeExt(iPart)
        deriv(:, iAtom) = deriv(:, iAtom) + fTmp
      end do
    else
      do iAtom = 1, nAtom
        vect(:) = coord(:,iAtom) - coordExt(:,iPart)
        fTmp = derivEwaldReal(vect, rVec, alpha) * chargeExt(iPart)
        deriv(:, iAtom) = deriv(:, iAtom) + fTmp
      end do
    end if

    ! reciprocal space part
    do iAtom = 1, nAtom
      vect(:) = coord(:,iAtom) - coordExt(:,iPart)
      fTmp(:) = derivEwaldReciprocal(vect, gVec, alpha, vol) * chargeExt(iPart)
      deriv(:, iAtom) = deriv(:, iAtom) + fTmp
    end do

  end subroutine calcInvRPrimeAsymmPeriodic


end module dftbp_dftb_coulomb
