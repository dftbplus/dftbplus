!--------------------------------------------------------------------------------------------------!
!  DFTB+: general package for performing fast atomistic simulations                                !
!  Copyright (C) 2006 - 2026  DFTB+ developers group                                               !
!                                                                                                  !
!  See the LICENSE file for terms of usage and distribution.                                       !
!--------------------------------------------------------------------------------------------------!

#:include "common.fypp"
#:include 'error.fypp'

!> Interface to LIBNEGF for DFTB+
!!
!! Parallelisation: DFTB+ distributes the k-points and spins over the process groups and combines
!! the results over the cross environment (envPart%cross). LIBNEGF distributes the energy points
!! within a group: it receives the communicator of the group environment (negf_mpi_init).
!! Additionally, LIBNEGF gets the group and cross communicators and a Cartesian communicator built
!! from the partition without reordering (setNegfGridComms()), so that it sees exactly the process
!! layout of DFTB+. Any further split inside LIBNEGF must keep the rank order of the passed
!! communicators (e.g. no reordering Cartesian communicators), as the data distribution of DFTB+
!! relies on it.
!!
module dftbp_transport_negfint
  use dftbp_common_accuracy, only : dp, lc
  use dftbp_common_constants, only : Hartree__eV, pi
  use dftbp_common_environment, only : TGroupEnv, TEnvPartition
  use dftbp_common_file, only : closeFile, openFile, TFileDescr
  use dftbp_common_status, only : TStatus
  use dftbp_geometry_boundarycond, only : TBoundaryConds
  use dftbp_dftb_periodic, only : TNeighbourList, TNeighbourlist_init, updateNeighbourListAndSpecies
  use dftbp_dftb_sparse2dense, only : unpackHS
  use dftbp_extlibs_negf, only : associate_current, associate_ldos, associate_lead_currents,&
      & associate_transmission, COMP_SGF, COMPSAVE_SGF, compute_current, compute_density_dft,&
      & compute_ldos, convertcurrent, create, create_scratch, destroy, destroy_matrices,&
      & destroy_negf, eovh, get_params, getel, init_contacts, init_ldos, init_negf, init_structure,&
      & lnParams, pass_DM, pass_hs, printcsr, READ_SGF, set_bp_dephasing, set_drop,&
      & set_elph_block_dephasing, set_elph_dephasing, set_elph_s_dephasing, set_ldos_indexes,&
      & set_params, set_readoldDMsgf, set_scratch, Tnegf, units, writememinfo, writepeakinfo, z_CSR
  use dftbp_io_formatout, only : writeXYZFormat
  use dftbp_io_message, only : error, warning
  use dftbp_math_eigensolver, only : heev
  use dftbp_math_lapackroutines, only : gesvd
  use dftbp_math_matrixops, only : adjointLowerTriangle
  use dftbp_transport_matconv, only : destruct, foldToCSR, init, unfoldFromCSR
  use dftbp_transport_negfvars, only : TElph, TNEGFGreenDensInfo, TNEGFTunDos, TTranspar
  use dftbp_type_commontypes, only : TOrbitals
  use dftbp_type_densedescr, only : TDenseDescr
#:if WITH_MPI
  use mpi_f08, only : MPI_Cart_coords, MPI_Cart_create, MPI_Cart_sub, MPI_Comm, MPI_Comm_compare,&
      & MPI_Comm_free, MPI_Comm_rank, MPI_Comm_split, MPI_CONGRUENT
  use dftbp_common_commbinding, only : TCommBinding
  use dftbp_common_ownedcomm, only : TOwnedComm, TOwnedComm_init
  use dftbp_extlibs_mpifx, only : MPI_LAND, MPI_MAX, MPI_SUM, mpifx_allreduceip, mpifx_comm,&
      & mpifx_reduceip
  use dftbp_extlibs_negf, only : negf_mpi_init, set_cart_comm, set_energy_comm, set_kpoint_comm
#:endif
  implicit none (type, external)

  private
  public :: TNegfInt, TNegfInt_init, TNegfInt_final, transportPeriodicSetup
#:if WITH_MPI
  public :: setNegfGridComms
#:endif


  !> Contains data needed by the NEGF interface
  type :: TNegfInt
    private

    !> NEGF data container
    type(TNegf) :: negf

    !> compressed sparse row hamiltonian
    type(z_CSR) :: csrHam
    type(Z_CSR), pointer :: pCsrHam => null()

    !> compressed sparse row overlap
    type(z_CSR) :: csrOver

  #:if WITH_MPI
    !> Cartesian communicator passed to LIBNEGF (describes the partition of the processes)
    type(TOwnedComm), allocatable :: cartComm

    !> Binding to the level (env) the instance was initialised at. LIBNEGF keeps the communicators
    !! of the partition passed at initialisation, so all later calls must use the same one.
    type(TCommBinding) :: commBinding
  #:endif

  contains

    procedure :: setup_csr
    procedure :: setup_str
    procedure :: setup_dephasing
    procedure :: calcdensity_green
    procedure :: calcEdensity_green
    procedure :: calc_current
    procedure :: local_currents

  end type TNegfInt

  !> Format for two values with units
  character(len=*), parameter :: format2U = "(1X,A, ':', T32, F18.10, T51, A, T54, F16.4, T71, A)"

contains


  !> Transport geometric setup when in a periodic structure
  subroutine transportPeriodicSetup(transpar, latVecs, boundaryCond)

    !> Parameters for the transport calculation
    Type(TTranspar), intent(in) :: transpar

    !> Periodic lattice vectors
    real(dp), intent(in) :: latVecs(:,:)

    !> Boundary conditions on the calculation
    type(TBoundaryConds), intent(inout) :: boundaryCond

    logical :: isDir(3)
    integer :: iCont, iDir

    isDir(:) = .false.
    do iCont = 1, transpar%nCont
      do iDir = 1, 3
        isDir(iDir) = isDir(iDir) .or.&
            & abs(dot_product(transpar%contacts(iCont)%lattice, latVecs(:,iDir))) > epsilon(0.0_dp)
      end do
    end do
    call boundaryCond%setTransportDirections(isDir)

  end subroutine transportPeriodicSetup


  !> Init gDFTB environment and variables
  subroutine TNegfInt_init(this, env, envPart, transpar, greendens, tundos, tempElec, coords,&
      & skCutOff, isPeriodic)

    !> Instance
    type(TNegfInt), intent(out) :: this

    !> Environment the routine was entered on (partitioned by envPart)
    type(TGroupEnv), intent(in) :: env

    !> Partition of env into the group and the cross environment
    type(TEnvPartition), intent(in) :: envPart

    !> Parameters for the transport calculation
    Type(TTranspar), intent(in) :: transpar

    !> Parameters for the Green's function calculation
    Type(TNEGFGreenDensInfo), intent(in) :: greendens

    !> Parameters for tuneling and density of states evaluation
    Type(TNEGFTunDos), intent(in) :: tundos

    !> Electronic temperature
    real(dp), intent(in) :: tempElec

    !> Coordinates of atoms
    real(dp), intent(in) :: coords(:,:)

    !> Cut-off for electronic interactions
    real(dp), intent(in) :: skCutOff

    !> Are periodic boundary condition being used
    logical, intent(in) :: isPeriodic

    ! local variables
    real(dp), allocatable :: pot(:), eFermi(:)
    integer :: i, j, l, ncont, nldos, iAt, jAt
    integer, allocatable :: sizes(:)
    type(lnParams) :: params
    character(lc) :: errString
  #:if WITH_MPI
    type(TStatus) :: errStatus
    type(mpifx_comm) :: cartComm
  #:endif

#:if WITH_MPI
    call negf_mpi_init(env%mpi%comm)
#:endif

    if (transpar%defined) then
      ncont = transpar%ncont
    else
      ncont = 0
    endif

    do i = 1, ncont
      do iAt = transpar%contacts(i)%idxrange(1), transpar%contacts(i)%idxrange(2)
        do j = i+1, ncont
          do jAt = transpar%contacts(j)%idxrange(1), transpar%contacts(j)%idxrange(2)
            if (sum((coords(:,iAt)-coords(:,jAt))**2) <= skCutOff**2) then
              write(errString,"(A,I0,A,I0,A)") 'Atom ', iAt, ' in contact "'//&
                  & trim(transpar%contacts(i)%name) // '" and atom ', jAt, ' in contact "'// &
                  & trim(transpar%contacts(j)%name) // '" interact with each other.'
              call error(trim(errString))
            end if
          end do
        end do
      end do
    end do

    if (hasFullySurroundingContacts(isPeriodic, nCont, transpar)) then
      call error('Device has contacts breaking periodicity in all three directions, so should not&
          & be a periodic geometry')
    end if

    ! ------------------------------------------------------------------------------
    ! Set defaults and fill up the parameter structure with them
    call init_negf(this%negf)
    call init_contacts(this%negf, ncont)
    call set_scratch(this%negf, "./GS/")

    if (env%isGlobalLead .and. greendens%saveSGF ) then
      call create_scratch(this%negf)
    end if

    call get_params(this%negf, params)

    ! ------------------------------------------------------------------------------
    ! This must be different for different initialisations, to be separated
    ! Higher between transport and greendens is taken, temporary
    if (tundos%defined .and. greendens%defined) then
       if (tundos%verbose > greendens%verbose) then
          params%verbose = tundos%verbose
       else
          params%verbose = greendens%verbose
       endif
    else
      if (tundos%defined) then
        params%verbose = tundos%verbose
      end if
      if (greendens%defined) then
        params%verbose = greendens%verbose
      end if
    end if
    ! ------------------------------------------------------------------------------
    ! This parameter is used to set the averall drop threshold in libnegf
    ! It affects especially transmission that is not accurate more than
    ! this value.
    call set_drop(1.0e-20_dp)


    ! ------------------------------------------------------------------------------
    ! Assign spin degenracy and check consistency between different input blocks
    if (tundos%defined .and. greendens%defined) then
      if (tundos%gSpin /= greendens%gSpin) then
        call error("spin degeneracy is not consistent between different input blocks")
      else
        params%g_spin = real(tundos%gSpin) ! Spin degeneracy
      end if
    else if (tundos%defined) then
        params%g_spin = real(tundos%gSpin) ! Spin degeneracy
    else if (greendens%defined) then
        params%g_spin = real(greendens%gSpin) ! Spin degeneracy
    end if


    ! Setting contact temperatures
    do i = 1, ncont
      if (greendens%defined) then
        params%kbT_dm(i) = greendens%kbT(i)
      else
        params%kbT_dm(i) = tempElec
      end if
      if (tundos%defined) then
        params%kbT_t(i) = tundos%kbT(i)
      else
        params%kbT_t(i) = tempElec
      end if
    end do

    if (ncont == 0) then
      if (greendens%defined) then
        params%kbT_dm(1) = greendens%kbT(1)
      else
        params%kbT_dm(1) = tempElec
      end if
    end if

    ! Make sure low temperatures (< 10K) converted to 0.
    ! This avoid numerical problems with contour integration
    do i = 1, size(params%kbT_dm)
      if (params%kbT_dm(i) < 3.0e-5_dp) then
        params%kbT_dm(i) = 0.0_dp
      end if
    end do

    ! ------------------------------------------------------------------------------
    !            SETTING ELECTROCHEMICAL POTENTIALS INCLUDING BUILT-IN
    ! ------------------------------------------------------------------------------
    ! Fermi level is given by the contacts. If no contacts => no transport,
    ! Then Fermi is defined by the Green solver
    if (transpar%defined) then
      pot = transpar%contacts(:ncont)%potential
      eFermi = transpar%contacts(:ncont)%eFermi(1)
      do i = 1,ncont
        ! Built-in potential to equilibrate Fermi levels
        pot(i) = pot(i) + eFermi(i) - minval(eFermi(:ncont))

        ! set parameters for wide band approximations
        params%FictCont(i) = transpar%contacts(i)%wideBand
        params%contact_DOS(i) = transpar%contacts(i)%wideBandDOS

        write(env%stdOut,"(1X,A,I0,A)") '(negf_init) CONTACT INFO #', i,&
            & ' "'//trim(transpar%contacts(i)%name)//'"'

        if (params%FictCont(i)) then
          write(env%stdOut,*) 'FICTITIOUS CONTACT '
          write(env%stdOut,*) 'DOS: ', params%contact_DOS(i)
        end if
        write(env%stdOut,*) 'Temperature (DM): ', params%kbT_dm(i)
        write(env%stdOut,*) 'Temperature (Current): ', params%kbT_t(i)
        if (transpar%contacts(i)%tFermiSet) then
          write(env%stdOut,format2U)'Potential (with built-in)', pot(i), 'H', Hartree__eV*pot(i),&
              & 'eV'
          write(env%stdOut,format2U)'eFermi', eFermi(i), 'H', Hartree__eV*eFermi(i), 'eV'
        end if
        write(env%stdOut,*)

        ! Define electrochemical potentials
        params%mu(i) = eFermi(i) - pot(i)

        if (transpar%contacts(i)%tFermiSet) then
          write(env%stdOut,format2U)'Electro-chemical potentials', params%mu(i), 'H',&
              & Hartree__eV*params%mu(i), 'eV'
          write(env%stdOut,*)
        end if

      enddo

      deallocate(pot)

    else
      params%mu(1) = greendens%oneFermi(1)
    end if

    ! ------------------------------------------------------------------------------
    !                  SETTING COUNTOUR INTEGRATION PARAMETERS
    ! ------------------------------------------------------------------------------
    if (greendens%defined) then
      params%Ec = greendens%enLow           ! lowest energy
      params%Np_n(:2) = greendens%nP(:2)  ! contour npoints
      params%n_kt = greendens%nkt           ! n*kT for Fermi

      ! Real-axis points.
      ! Override to 0 real points if bias is 0.0
      params%Np_real = 0
      if (ncont > 0) then
        if (any(abs(params%mu(2:ncont)-params%mu(1)) > 1.0e-10_dp)) then
           params%Np_real = greendens%nP(3)  ! real axis points
        end if
      end if

      ! Setting for Read/Write Surface GFs.
      ! NOTE: for the moment in tunneling and dos SGF are always
      ! recomputed because bias may change points and errors are easy

      ! Read G.F. from very first iteration
      if (greendens%readSGF) then
        params%readOldDM_SGFs = READ_SGF
      end if
      ! Compute G.F. at every iteration
      if (.not.greendens%readSGF .and. .not.greendens%saveSGF) then
        params%readOldDM_SGFs = COMP_SGF
      end if
      ! Default Write on first iter
      if (.not.greendens%readSGF .and. greendens%saveSGF) then
        params%readOldDM_SGFs = COMPSAVE_SGF
      end if

      if(any(params%kbT_dm > 0) .and. greendens%nPoles == 0) then
        call error("Number of Poles = 0 but T > 0")
      else
         params%n_poles = greendens%nPoles
      end if
      if(all(params%kbT_dm.eq.0)) then
        params%n_poles = 0
      end if

      write(env%stdOut,*) 'Density Matrix Parameters'
      if (.not.transpar%defined) then
        write(env%stdOut,*) 'Temperature (DM): ', params%kbT_dm(1)
        write(env%stdOut,*) 'eFermi: ', params%mu(1)
      end if
      write(env%stdOut,*) 'Contour Points: ', params%Np_n(:2)
      write(env%stdOut,*) 'Number of poles: ', params%N_poles
      write(env%stdOut,*) 'Real-axis points: ', params%Np_real
      if (params%readOldDM_SGFs==0) then
        write(env%stdOut,*) 'Read Existing SGFs: Yes '
      else
        write(env%stdOut,*) 'Read Existing SGFs: No, option ', params%readOldDM_SGFs
      end if
      write(env%stdOut,*)

    end if

    ! ------------------------------------------------------------------------------
    ! Setting the delta: priority on Green Solver, if present
    ! dos_delta is used by libnegf to smoothen T(E) and DOS(E)
    ! and is currently set in tunneling
    if (tundos%defined) then
      params%dos_delta = tundos%broadeningDelta
      params%delta = tundos%delta      ! delta for G.F.
    end if
    if (greendens%defined) then
      params%delta = greendens%delta   ! delta for G.F.
    end if

    ! ------------------------------------------------------------------------------
    !                    SETTING TRANSMISSION PARAMETERS
    ! ------------------------------------------------------------------------------
    if (tundos%defined) then

      l = size(tundos%ni)
      params%ni(:l) = tundos%ni(:l)
      params%nf(:l) = tundos%nf(:l)

      ! setting of intervals and indices for projected DOS
      if (allocated(tundos%dosOrbitals)) then
        nldos = size(tundos%dosOrbitals)
        call init_ldos(this%negf, nldos)
        do i = 1, nldos
           call set_ldos_indexes(this%negf, i, tundos%dosOrbitals(i)%data)
        end do
      end if

      params%Emin =  tundos%Emin
      params%Emax =  tundos%Emax
      params%Estep = tundos%Estep

      ! For the moment tunneling and ldos SGFs are always recomputed
      params%readOldT_SGFs = COMP_SGF

    endif

    ! Energy conversion only affects output units.
    ! The library writes energies as (E * negf%eneconv)
    params%eneconv = Hartree__eV

    if (allocated(sizes)) then
      deallocate(sizes)
    end if

    call set_params(this%negf,params)

    !--------------------------------------------------------------------------
    ! DAR begin - negf_init - TransPar to negf
    !--------------------------------------------------------------------------
    if (transpar%defined) then
      !this%negf%tNoGeometry = transpar%tNoGeometry
      this%negf%tOrthonormal = transpar%tOrthonormal
      this%negf%tOrthonormalDevice = transpar%tOrthonormalDevice
      this%negf%cont(:)%name = transpar%contacts(:)%name
      this%negf%cont(:)%tWriteSelfEnergy = transpar%contacts(:)%tWriteSelfEnergy
      this%negf%cont(:)%tReadSelfEnergy = transpar%contacts(:)%tReadSelfEnergy
      this%negf%cont(:)%tWriteSurfaceGF = transpar%contacts(:)%tWriteSurfaceGF
      this%negf%cont(:)%tReadSurfaceGF = transpar%contacts(:)%tReadSurfaceGF
    end if

    ! Defined outside transpar%defined ... HAS TO BE FIXED
    this%negf%tDephasingVE = transpar%tDephasingVE
    this%negf%tDephasingBP = transpar%tDephasingBP

    ! LIBNEGF gets the partition of DFTB+ (groups: energy points, cross: k-points and spins)
    @:ASSERT(envPart%isPartitionOf(env))
  #:if WITH_MPI
    call setNegfGridComms(this%negf, env%mpi%comm, envPart%group%mpi%comm,&
        & envPart%cross%mpi%comm, cartComm, errStatus)
    if (errStatus%hasError()) call error(errStatus%message)
    allocate(this%cartComm)
    call TOwnedComm_init(this%cartComm, cartComm)
    call this%commBinding%bind(env%mpi%comm)
  #:endif

  end subroutine TNegfInt_init


  !> Tests for device region fully surrounded by contacts but is a periodic geometry
  function hasFullySurroundingContacts(isPeriodic, nCont, transpar) result (isSurrounded)

    !> Is this a periodic geometry?
    logical, intent(in) :: isPeriodic

    !> Number of contacts
    integer, intent(in) :: nCont

    !> Parameters for the transport calculation
    Type(TTranspar), intent(in) :: transpar

    !> Is the device surrounded
    logical :: isSurrounded

    logical :: isDir(3)
    integer :: iCont

    if (.not.isPeriodic) then
      isSurrounded = .false.
      return
    end if

    isDir(:) = .false.
    do iCont = 1, nCont
      isDir(:) = isDir .or. (abs(transpar%contacts(iCont)%lattice) > epsilon(0.0_dp))
    end do
    isSurrounded = all(isDir)

  end function hasFullySurroundingContacts


  !> Initialise dephasing effects
  subroutine setup_dephasing(this, output, tundos)

    !> Instance.
    class(TNegfInt), intent(inout) :: this

    !> Output unit for human readable messages
    integer, intent(in) :: output

    !> density of states in tunnel region
    type(TNEGFTunDos), intent(in) :: tundos

    if(this%negf%tDephasingVE) then
      call negf_setup_elph(output, this%negf, tundos%elph)
    end if

    if(this%negf%tDephasingBP) then
      call negf_setup_bp(output, this%negf, tundos%bp)
    end if

  end subroutine setup_dephasing


  !> Initialise electron-phonon coupling model
  subroutine negf_setup_elph(output, negf, elph)

    !> Output unit for human readable messages
    integer, intent(in) :: output

    !> NEGF container
    type(TNegf), intent(inout) :: negf

    !> el-ph coupling structure
    type(TElPh), intent(in) :: elph

    write(output,*)
    select case(elph%model)
    case(1)
      write(output,*) 'Setting local fully diagonal (FD) elastic dephasing model'
      call set_elph_dephasing(negf, elph%coupling, elph%scba_niter)
    case(2)
      write(output,*) 'Setting local block diagonal (BD) elastic dephasing model'
      call set_elph_block_dephasing(negf, elph%coupling, elph%orbsperatm, elph%scba_niter)
    case(3)
      write(output,*) 'Setting overlap mask (OM) block diagonal elastic dephasing model'
      call set_elph_s_dephasing(negf, elph%coupling, elph%orbsperatm, elph%scba_niter)
    case default
      call error("This electron-phonon model is not supported")
    end select

  end subroutine negf_setup_elph


  !> Initialise Buttiker Probe dephasing
  subroutine negf_setup_bp(output, negf, elph)

    !> Output unit for human readable messages
    integer, intent(in) :: output

    !> NEGF container
    type(TNegf), intent(inout) :: negf

    !> el-ph coupling structure
    type(TElPh), intent(in) :: elph

    write(output,*)
    select case(elph%model)
    case(1)
      write(output,*) 'Setting local fully diagonal (FD) BP dephasing model'
      !write(stdOut,*) 'coupling=',elph%coupling
      call set_bp_dephasing(negf, elph%coupling)
    case(2)
      write(output,*) 'Setting local block diagonal (BD) BP dephasing model'
      call error('NOT IMPLEMENTED! INTERRUPTED!')
    case(3)
      write(output,*) 'Setting overlap mask (OM) block diagonal BP dephasing model'
      call error('NOT IMPLEMENTED! INTERRUPTED!')
    case default
      call error("BP model is not supported")
    end select

  end subroutine negf_setup_bp


  !> Initialise compressed sparse row matrices
  subroutine setup_csr(this, iAtomStart, iNeighbor, nNeighbor, img2CentCell, orb)

    !> Instance.
    class(TNegfInt), intent(inout) :: this

    !> Start of orbitals for each atom
    integer, intent(in) :: iAtomStart(:)

    !> neighbours of each atom
    integer, intent(in) :: iNeighbor(0:,:)

    !> number of neighbours for each atom
    integer, intent(in) :: nNeighbor(:)

    !> mapping from image atoms to central cell
    integer, intent(in) :: img2CentCell(:)

    !> atomic orbital information
    type(TOrbitals), intent(in) :: orb

    if (allocated(this%csrHam%nzval)) then
      call destroy(this%csrHam)
    end if
    call init(this%csrHam, iAtomStart, iNeighbor, nNeighbor, img2CentCell, orb)
    if (allocated(this%csrOver%nzval)) then
      call destroy(this%csrOver)
    end if
    call init(this%csrOver, this%csrHam)

  end subroutine setup_csr


  !> Destroy CSR matrices
  subroutine TNegfInt_final(output, this)

    !> Output unit for human readable messages
    integer, intent(in) :: output

    type(TNegfInt), intent(inout) :: this

    write(output, *)
    write(output, *) 'Release NEGF memory:'
    !BA: the following two/three calls are probably absolutely unnecessary
    call destruct(this%csrHam)
    call destruct(this%csrOver)
    call destroy_negf(this%negf)
  #:if WITH_MPI
    ! Collective (finalizer frees the communicator), LIBNEGF does not use it any more
    if (allocated(this%cartComm)) deallocate(this%cartComm)
  #:endif
    call writePeakInfo(output)
    call writeMemInfo(output)

  end subroutine TNegfInt_final


  !> Initialise the structures for the libNEGF library
  subroutine setup_str(this, output, denseDescr, transpar, greendens, iNeigh, nNeigh, img2CentCell)

    !> Instance.
    class(TNegfInt), intent(inout) :: this

    !> Output unit for human readable messages
    integer, intent(in) :: output

    !> Dense matrix information
    Type(TDenseDescr), intent(in) :: denseDescr

    !> transport calculation parameters
    Type(TTranspar), intent(in) :: transpar

    !> Green's function calculational parameters
    Type(TNEGFGreenDensInfo) :: greendens

    !> number of neighbours for each atom
    Integer, intent(in) :: nNeigh(:)

    !> mapping from image atoms to central cell
    Integer, intent(in) :: img2CentCell(:)

    !> neighbours of each atom
    Integer, intent(in) :: iNeigh(0:,:)

    integer, allocatable :: PL_end(:), cont_end(:), surf_start(:), surf_end(:), cblk(:)
    integer, allocatable :: ind(:), atomStart(:), plcont(:)

    integer, allocatable :: minv(:,:)

    !! Number of principle layers in the device
    Integer :: nDevicePLs

    !! Start and end range of atoms in a contact
    Integer :: iAtContStart, iAtContEnd

    Integer :: nAtom, ncont, iatm2
    integer :: ii, m, i1, j1, info

    iatm2 = transpar%idxdevice(2)
    ncont = transpar%ncont
    nDevicePLs = 0

    if (transpar%defined) then
       nDevicePLs = transpar%nPLs
    else if (greendens%defined) then
       nDevicePLs = greendens%nPLs
    endif

    if (nDevicePLs.eq.0) then
      call error('Internal ERROR: nDevicePLs = 0 ?!')
    end if

    nAtom = size(denseDescr%iAtomStart) - 1

    call check_pls(output, transpar, greendens, nAtom, iNeigh, nNeigh, img2CentCell, info)

    allocate(PL_end(nDevicePLs))
    allocate(atomStart(nDevicePLs+1))
    allocate(plcont(nDevicePLs))
    allocate(cblk(ncont), source = 0)
    allocate(cont_end(ncont))
    allocate(surf_end(ncont))
    allocate(surf_start(ncont))
    allocate(ind(nAtom+1))
    allocate(minv(nDevicePLs, ncont), source = 0)

    ind(:) = DenseDescr%iAtomStart(:) - 1
    cblk = 0

    do ii = 1, ncont
       cont_end(ii) = ind(transpar%contacts(ii)%idxrange(2)+1)
       surf_start(ii) = ind(transpar%contacts(ii)%idxrange(1))+1
       surf_end(ii) = ind(transpar%contacts(ii)%idxrange(1))
    enddo

    if (transpar%defined) then
      do ii = 1, nDevicePLs-1
        PL_end(ii) = ind(transpar%PL(ii+1))
      enddo
      atomStart(:nDevicePLs) = transpar%PL(:nDevicePLs)
      PL_end(nDevicePLs) = ind(transpar%idxdevice(2)+1)
      atomStart(nDevicePLs+1) = iatm2 + 1
    else if (greendens%defined) then
      do ii = 1, nDevicePLs-1
        PL_end(ii) = ind(greendens%PL(ii+1))
      enddo
      atomStart(:nDevicePLs) = greendens%PL(:nDevicePLs)
      PL_end(nDevicePLs) = ind(nAtom+1)
      atomStart(nDevicePLs+1) = nAtom + 1
    endif

    if (transpar%defined .and. ncont > .0) then

      if(.not.transpar%tNoGeometry) then

        ! For each PL finds the min atom index among the atoms in each contact
        ! At the end, the array minv(iPL,iCont) can have only one value != 0
        ! for each contact and this is the interacting PL
        ! NOTE: the algorithm works with the asymmetric neighbor-map of dftb+
        !       because atoms in contacts have larger indices than in the device
        do m = 1, transpar%nPLs
          ! Loop over all PL atoms
          do ii = atomStart(m), atomStart(m+1)-1
            ! Loop over all contacts
            do j1 = 1, ncont
              iAtContStart = transpar%contacts(j1)%idxrange(1)
              iAtContEnd = transpar%contacts(j1)%idxrange(2)
              ! lowest numbered atom in the PL. Note, if mask is all false, minval returns huge()
              i1 = minval(img2CentCell(iNeigh(:nNeigh(ii),ii)), &
                  & mask = (img2CentCell(iNeigh(:nNeigh(ii),ii)) >= iAtContStart .and. &
                  & img2CentCell(iNeigh(:nNeigh(ii),ii)) <= iAtContEnd) )
              if (i1 >= iAtContStart .and. i1 <= iAtContEnd) then
                minv(m, j1) = j1
              endif
            end do
          end do
        end do

        do j1 = 1, ncont

          if (all(minv(:,j1) == 0)) then
            write(output,*) '!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!'
            write(output,"(A,I0,A)") 'WARNING: contact ',j1,' does not interact with any PL'
            write(output,*) '!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!'
            minv(1,j1) = j1
          end if

          if (count(minv(:,j1).eq.j1) > 1) then
            write(output,"(A)")     '!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!'
            write(output,"(A,I0,A)")'ERROR: contact ',j1,' interacts with more than one PL'
            write(output,"(A)")     '       check structure and increase PL size         '
            write(output,"(A)")     '!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!'
            call error("")
          end if

          do m = 1, transpar%nPLs
            if (minv(m,j1).eq.j1) then
              cblk(j1) = m
            end if
          end do

        end do

      else

        cblk=transpar%cblk

      end if

      write(output,*) ' Structure info:'
      write(output,"(1X,A,1X,I0)") ' Number of PLs:',nDevicePLs
      write(output,*) ' PLs coupled to contacts:',cblk(:ncont)
      write(output,*)

    end if

    call init_structure(this%negf, ncont, surf_start, surf_end, cont_end, nDevicePLs, PL_end, cblk)

  end subroutine setup_str


  !> Subroutine to check the principal layer (PL) definitions
  subroutine check_pls(output, transPar, greenDens, nAtoms, iNeigh, nNeigh, img2CentCell, info)

    !> Output unit for human readable messages
    integer, intent(in) :: output

    !> transport calculation parameters
    type(TTranspar), intent(in) :: transPar

    !> Green's function calculational parameters
    type(TNEGFGreenDensInfo) :: greenDens

    !> Number of atoms in the system
    integer, intent(in) :: nAtoms

    !> neighbours of each atom
    integer, intent(in) :: iNeigh(0:,:)

    !> number of neighbours for each atom
    integer, intent(in) :: nNeigh(:)

    !> mapping from image atoms to central cell
    integer, intent(in) :: img2CentCell(:)

    !> error message
    integer, intent(out) :: info

    integer :: nbl, iatm1, iatm2, iats, iate
    integer :: mm, nn, ii, kk
    integer, allocatable :: atomst(:)

    ! The contacts have been already checked
    ! Here checks the PL definition and contact/device interactions

    iatm1 = transpar%idxdevice(1)
    iatm2 = transpar%idxdevice(2)

    nbl = 0

    if (transpar%defined) then
       nbl = transpar%nPLs
    else if (greendens%defined) then
       nbl = greendens%nPLs
    endif

    if (nbl.eq.0) then
      call error('Internal ERROR: nbl = 0 ?!')
    end if

    allocate(atomst(nbl+1))

    if (transpar%defined) then
      atomst(:nbl) = transpar%PL(:nbl)
      atomst(nbl+1) = iatm2 + 1
    else if (greendens%defined) then
      atomst(:nbl) = greendens%PL(:nbl)
      atomst(nbl+1) = natoms + 1
    endif

    info = 0
    do mm = 1, nbl-1
       do nn = mm+1, nbl
         iats = atomst(nn)
         iate = atomst(nn+1)-1
         do ii = atomst(mm), atomst(mm+1)-1
            kk = maxval( img2CentCell(iNeigh(:nNeigh(ii),ii)), &
               mask = (img2CentCell(iNeigh(:nNeigh(ii),ii)) >= iats .and. &
               img2CentCell(iNeigh(:nNeigh(ii),ii)) <= iate) )
         end do
         if (nn > mm+1 .and. kk >= iats .and. kk <= iate) then
           write(output,*) '!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!'
           write(output,*) 'WARNING: PL ',mm,' interacts with PL',nn
           write(output,*) '!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!'
           info = mm
         end if
       end do
    end do

    deallocate(atomst)

  end subroutine check_pls


  !> Interface subroutine to call density matrix computation
  subroutine negf_density(negf, miter,spin,nkpoint,HH,SS,mu,DensMat,EnMat)

    !> NEGF container
    type(TNegf), intent(inout) :: negf

    !> SCC step (used in SGF)
    integer, intent (in) :: miter

    !> spin component (SGF)
    integer, intent (in) :: spin

    !> nk point (used in SGF)
    integer, intent (in) :: nkpoint

    !> Hamiltonian
    type(z_CSR), pointer, intent(in) :: HH

    !> Overlap
    type(z_CSR), pointer, intent(in) :: SS

    !> chemical potential
    real(dp), intent(in) :: mu(:)

    !> Density matrix
    type(z_CSR), pointer, intent(in), optional :: DensMat

    !> Energy weighted DM
    type(z_CSR), pointer, intent(in), optional :: EnMat

    type(lnParams) :: params
    integer :: nn

    call get_params(negf, params)

    params%ikpoint = nkpoint
    params%spin = spin
    params%DorE='N'
    nn=size(mu,1)
    params%mu(:nn) = mu(:nn)

    if(present(DensMat)) then
       params%DorE = 'D'
       call set_params(negf,params)
       call pass_DM(negf,rho=DensMat)
    endif
    if(present(EnMat)) then
       params%DorE = 'E'
       call set_params(negf,params)
       call pass_DM(negf,rhoE=EnMat)
    endif
    if (present(DensMat).and.present(EnMat)) then
       params%DorE  = 'B'
       call set_params(negf,params)
       call error('UNSUPPORTED CASE in negf_density')
    endif

    if (params%DorE.eq.'N') then
      return
    end if

    call pass_HS(negf,HH,SS)

    call compute_density_dft(negf)

    call destroy_matrices(negf)

  end subroutine negf_density


  !> Interface subroutine to call ldos computation
  subroutine negf_ldos(negf, HH, SS, spin, kpoint, wght, ledos)

    !> NEGF container
    type(TNegf), target, intent(inout) :: negf

    !> hamiltonian in CSR format
    type(z_CSR), pointer, intent(in) :: HH

    !> overlap  in CSR format
    type(z_CSR), pointer, intent(in) :: SS

    !> spin index
    integer, intent(in) :: spin

    !> kpoint index
    integer, intent(in) :: kpoint

    !> kpoint weight
    real(dp), intent(in) :: wght

    !> local DOS
    real(dp), dimension(:,:), pointer :: ledos

    type(lnParams) :: params

    call get_params(negf, params)

    params%spin = spin
    params%ikpoint = kpoint
    params%kwght = wght

    call pass_HS(negf,HH,SS)

    call compute_ldos(negf)

    call destroy_matrices(negf)

    call associate_ldos(negf, ledos)

  end subroutine negf_ldos


  !> Debug routine to dump H and S as a file in Matlab format
  !>
  !> NOTE: This routine is not MPI-aware, call it only on MPI-lead!
  !>
  subroutine negf_dumpHS(output, HH,SS)

    !> Output unit for human readable messages
    integer, intent(in) :: output

    !> hamiltonian in CSR format
    type(z_CSR), intent(in) :: HH

    !> Overlap in CSR format
    type(z_CSR), intent(in) :: SS

    type(TFileDescr) :: fd

    write(output, *) 'Dumping H and S in files...'

    call openFile(fd, 'HH.dat', mode="w")
    write(fd%unit, *) '% Size =',HH%nrow, HH%ncol
    write(fd%unit, *) '% Nonzeros =',HH%nnz
    write(fd%unit, *) '% '
    write(fd%unit, *) 'zzz = ['
    call printcsr(fd%unit, HH)
    write(fd%unit, *) ']'
    call closeFile(fd)

    call openFile(fd, 'SS.dat', mode="w")
    write(fd%unit, *) '% Size =',SS%nrow, SS%ncol
    write(fd%unit, *) '% Nonzeros =',SS%nnz
    write(fd%unit, *) '% '
    write(fd%unit, *) 'zzz = ['
    call printcsr(fd%unit, SS)
    write(fd%unit, *) ']'
    call closeFile(fd)

  end subroutine negf_dumpHS


  !> Routines to setup orthogonalised H and S have been moved here
  subroutine prepare_HS(output, negf, H_dev,S_dev,HH,SS)

    !> Output unit for human readable messages
    integer, intent(in) :: output

    !> NEGF container
    type(TNegf), intent(inout) :: negf

    !> hamiltonian in dense format
    real(dp), dimension(:,:) :: H_dev

    !> overlap in dense format
    real(dp), dimension(:,:) :: S_dev

    !> hamiltonian in CSR format
    type(z_CSR), intent(inout) :: HH

    !> overlap in CSR format
    type(z_CSR), intent(inout) :: SS

    if (negf%tOrthonormal) then
      write(output, "(' Lowdin orthogonalization for the whole system ')")
      call Orthogonalization(negf, H_dev, S_dev)
    end if

    if (negf%tOrthonormalDevice) then
      write(output, "(' Lowdin orthogonalization for device-only')")
      call Orthogonalization_dev(negf, H_dev, S_dev)
    end if

    if (negf%tOrthonormal .or. negf%tOrthonormalDevice) then
      call MakeHHSS(negf, H_dev,S_dev,HH,SS)
    end if

    !if(negf%tManyBody) call MakeHS_dev

  end subroutine prepare_HS


  !> Interface subroutine to call calculation of currents
  subroutine negf_current(negf, HH, SS, spin, kpoint, wght, tunn, curr, ledos, currents)

    !> NEGF container
    type(TNegf), intent(inout), target :: negf

    !> hamiltonian
    type(z_CSR), pointer, intent(in) :: HH

    !> overlap
    type(z_CSR), pointer, intent(in) :: SS

    !> spin index
    integer, intent(in) :: spin

    !> kpoint index
    integer, intent(in) :: kpoint

    !> kpoint weight
    real(dp), intent(in) :: wght

    !> Tunneling amplitudes
    real(dp), dimension(:,:), pointer :: tunn

    !> current magnitudes
    real(dp), dimension(:,:), pointer :: curr

    !> local density of states
    real(dp), dimension(:,:), pointer :: ledos

    !> current directions
    real(dp), dimension(:), pointer :: currents

    type(lnParams) :: params

    type(TNegf), pointer :: pNegf

    call get_params(negf, params)

    params%spin = spin
    params%ikpoint = kpoint
    params%kwght = wght

    call set_params(negf, params)

    call pass_HS(negf,HH,SS)

    call compute_current(negf)

    !BA: Very questionable technique, should be replaced by explicit passing
    pNegf => negf

    ! Associate internal negf arrays to local pointers
    call associate_ldos(pNegf, ledos)
    call associate_transmission(pNegf, tunn)
    call associate_current(pNegf, curr)

    call associate_lead_currents(pNegf, currents)
    if (.not.associated(currents)) then
      call error('Internal error: currVec not associated')
    end if

  end subroutine negf_current


  !> Calculates density matrix with Green's functions
  subroutine calcdensity_green(this, env, envPart, iSCCIter, groupKS, ham, over,&
      & iNeighbor, nNeighbor, iAtomStart, iPair, img2CentCell, iCellVec, cellVec, orb, kPoints,&
      & kWeights, mu, rho, Eband, Ef, E0, TS)

    !> Instance
    class(TNegfInt), target, intent(inout) :: this

    !> Environment the routine was entered on (partitioned by envPart)
    type(TGroupEnv), intent(inout) :: env

    !> Partition of env into the group and the cross environment
    type(TEnvPartition), intent(in) :: envPart

    !> SCC iteration
    integer, intent(in) :: iSCCIter

    !> kpoint and spin descriptor
    integer, intent(in) :: groupKS(:,:)

    !> hamiltonian matrix
    real(dp), intent(in) :: ham(:,:)

    !> overlap matrix
    real(dp), intent(in) :: over(:)

    !> neighbours of atoms
    integer, intent(in) :: iNeighbor(0:,:)

    !> number of neighbours
    integer, intent(in) :: nNeighbor(:)

    !> dense indexing for orbitals
    integer, intent(in) :: iAtomStart(:)

    !> sparse indexing for orbitals
    integer, intent(in) :: iPair(0:,:)

    !> map from image to central cell atoms
    integer, intent(in) :: img2CentCell(:)

    !> index for unit cell an atom is associated with
    integer, intent(in) :: iCellVec(:)

    !> Vectors to unit cells
    real(dp), intent(in) :: cellVec(:,:)

    !> atomic orbital information
    type(TOrbitals), intent(in) :: orb

    !> The k-points
    real(dp), intent(in) :: kPoints(:,:)

    !> The k-point weights
    real(dp), intent(in) :: kWeights(:)

    !> chemical potentials of reservoirs
    real(dp), intent(in) :: mu(:,:)

    !> density matrix
    real(dp), intent(out) :: rho(:,:)

    !> band energy
    real(dp), intent(out) :: Eband(:)

    !> Fermi energy
    real(dp), intent(out) :: Ef(:)

    !> zero temperature (extrapolated) electronic energy
    real(dp), intent(out) :: E0(:)

    !> Electron entropy
    real(dp), intent(out) :: TS(:)

    integer :: nSpin, nKS, iK, iS, iKS
    type(z_CSR), target :: csrDens
    type(z_CSR), pointer :: pCsrHam, pCsrOver

    @:ASSERT(envPart%isPartitionOf(env))
  #:if WITH_MPI
    @:ASSERT(this%commBinding%isBoundTo(env%mpi%comm))
  #:endif

    ! Workaround: intel18
    ! Explicit pointer needed instead of using this%* directly as pointer argument in calls
    pCsrHam => this%csrHam
    pCsrOver => this%csrOver

#:if WITH_MPI
    call negf_mpi_init(envPart%group%mpi%comm)
#:endif
    !Decide what to do with surface GFs.
    !sets readOldSGF: if it is 0 or 1 it is left so
    if (this%negf%readOldDM_SGFs.eq.COMPSAVE_SGF) then
      if(iSCCIter.eq.1) then
        call set_readOldDMsgf(this%negf, COMPSAVE_SGF)  ! compute and save SGF on files
      else
        call set_readOldDMsgf(this%negf, READ_SGF)  ! read from files
      endif
    endif
    ! We need this now for different fermi levels in colinear spin
    ! Note: the spin polirized does not work with
    ! built-int potentials (the unpolarized does) in the poisson
    nKS = size(groupKS, dim=2)
    nSpin = size(ham, dim=2)
    rho = 0.0_dp

    write(env%stdOut, *)
    write(env%stdOut, '(80("="))')
    write(env%stdOut, *) '                         COMPUTING DENSITY MATRIX      '
    write(env%stdOut, '(80("="))')

    do iKS = 1, nKS
      iK = groupKS(1, iKS)
      iS = groupKS(2, iKS)

    #:if WITH_MPI
      if (envPart%group%nGroups == 1) then
        write(env%stdOut,*) 'k-point',iK,'Spin',iS
      end if
    #:else
      write(env%stdOut,*) 'k-point',iK,'Spin',iS
    #:endif

      call foldToCSR(this%csrHam, ham(:,iS), kPoints(:,iK), iAtomStart, iPair, iNeighbor,&
          & nNeighbor, img2CentCell, iCellVec, cellVec, orb)
      call foldToCSR(this%csrOver, over, kPoints(:,ik), iAtomStart, iPair, iNeighbor, nNeighbor,&
          & img2CentCell, iCellVec, cellVec, orb)

      call negf_density(this%negf, iSCCIter, iS, iK, pCsrHam, pCsrOver, mu(:,iS),&
          & DensMat=csrDens)

      ! NOTE:
      ! unfold adds up to rho the csrDens(k) contribution
      call unfoldFromCSR(rho(:,iS), csrDens, kPoints(:,iK), kWeights(iK), iAtomStart, iPair,&
          & iNeighbor, nNeighbor, img2CentCell, iCellVec, cellVec, orb)

      call destruct(csrDens)

      ! Set some fake energies:
      Eband(iS) = 0.0_dp
      Ef(iS) = mu(1,iS)
      TS(iS) = 0.0_dp
      E0(iS) = 0.0_dp

    end do

#:if WITH_MPI
    do iS = 1, nSpin
      ! In place all-reduce of the density matrix
      call mpifx_allreduceip(envPart%group%mpi%comm, rho(:,iS), MPI_SUM)
    end do
    call mpifx_allreduceip(envPart%cross%mpi%comm, rho, MPI_SUM)
#:endif

    ! Now SGFs can be read unless not stored
    if (this%negf%readOldDM_SGFs.ne.COMP_SGF) then
      call set_readOldDMsgf(this%negf, READ_SGF)  ! read from files
    end if

    write(env%stdOut,'(80("="))')
    write(env%stdOut,*)

  end subroutine calcdensity_green


  !> Calculates energy-weighted density matrix with Green's functions
  subroutine calcEdensity_green(this, env, envPart, iSCCIter, groupKS, ham, over,&
      & iNeighbor, nNeighbor, iAtomStart, iPair, img2CentCell, iCellVec, cellVec, orb, kPoints,&
      & kWeights, mu, rhoE)

    !> Instance.
    class(TNegfInt), target, intent(inout) :: this

    !> Environment the routine was entered on (partitioned by envPart)
    type(TGroupEnv), intent(inout) :: env

    !> Partition of env into the group and the cross environment
    type(TEnvPartition), intent(in) :: envPart

    !> SCC iteration
    integer, intent(in) :: iSCCIter

    !> kpoint and spin descriptor
    integer, intent(in) :: groupKS(:,:)

    !> hamiltonian matrix
    real(dp), intent(in) :: ham(:,:)

    !> overlap matrix
    real(dp), intent(in) :: over(:)

    !> neighbours of atoms
    integer, intent(in) :: iNeighbor(0:,:)

    !> number of neighbours
    integer, intent(in) :: nNeighbor(:)

    !> dense indexing for orbitals
    integer, intent(in) :: iAtomStart(:)

    !> sparse indexing for orbitals
    integer, intent(in) :: iPair(0:,:)

    !> map from image to central cell atoms
    integer, intent(in) :: img2CentCell(:)

    !> index for unit cell an atom is associated with
    integer, intent(in) :: iCellVec(:)

    !> Vectors to unit cells
    real(dp), intent(in) :: cellVec(:,:)

    !> atomic orbital information Needs only orb%nOrbAtom, orb%mOrb
    type(TOrbitals), intent(in) :: orb

    !> The k-points
    real(dp), intent(in) :: kPoints(:,:)

    !> The k-point weights
    real(dp), intent(in) :: kWeights(:)

    !> chemical potentials
    real(dp), intent(in) :: mu(:,:)

    !> Energy weighted density matrix
    real(dp), intent(out) :: rhoE(:)

    integer :: nSpin, nKS, iK, iS, iKS
    type(z_CSR), target :: csrEDens
    type(z_CSR), pointer :: pCsrEDens, pCsrHam, pCsrOver

    @:ASSERT(envPart%isPartitionOf(env))
  #:if WITH_MPI
    @:ASSERT(this%commBinding%isBoundTo(env%mpi%comm))
  #:endif

    ! Workaround: intel18
    ! Explicit pointer needed instead of using this%* directly as pointer argument in calls
    pCsrHam => this%csrHam
    pCsrOver => this%csrOver

    pCsrEDens => csrEDens

#:if WITH_MPI
    call negf_mpi_init(envPart%group%mpi%comm)
#:endif
    !Decide what to do with surface GFs.
    !sets readOldSGF: if it is 0 or 1 it is left so
    if (this%negf%readOldDM_SGFs.eq.COMPSAVE_SGF) then
      if(iSCCIter.eq.1) then
        call set_readOldDMsgf(this%negf, COMPSAVE_SGF)  ! compute and save SGF on files
      else
        call set_readOldDMsgf(this%negf, READ_SGF)  ! read from files
      endif
    endif

    ! We need this now for different Fermi energies in colinear spin
    ! Note: the spin polarised does not work with
    ! built-int potentials (the unpolarized does) in the Poisson
    ! I do not set the Fermi because it seems that in libnegf it is
    ! not really needed

    nKS = size(groupKS, dim=2)
    nSpin = size(ham, dim=2)
    rhoE = 0.0_dp

    write(env%stdOut, *)
    write(env%stdOut, '(80("="))')
    write(env%stdOut, *) '                     COMPUTING E-WEIGHTED DENSITY MATRIX '
    write(env%stdOut, '(80("="))')

    do iKS = 1, nKS
      iK = groupKS(1, iKS)
      iS = groupKS(2, iKS)

      write(env%stdOut,*) 'k-point',iK,'Spin',iS

      call foldToCSR(this%csrHam, ham(:,iS), kPoints(:,iK), iAtomStart, iPair, iNeighbor,&
          & nNeighbor, img2CentCell, iCellVec, cellVec, orb)
      call foldToCSR(this%csrOver, over, kPoints(:,ik), iAtomStart, iPair, iNeighbor, nNeighbor,&
          & img2CentCell, iCellVec, cellVec, orb)

      call negf_density(this%negf, iSCCIter, iS, iK, pCsrHam, pCsrOver, mu(:,iS), EnMat=pCsrEDens)

      ! NOTE:
      ! unfold adds up to rhoEPrim the csrEDens(k) contribution
      !
      call unfoldFromCSR(rhoE, csrEDens, kPoints(:,iK), kWeights(iK), iAtomStart, iPair, iNeighbor,&
          & nNeighbor, img2CentCell, iCellVec, cellVec, orb)

      call destruct(csrEDens)

    end do

    ! In place all-reduce of the energy-weighted density matrix
#:if WITH_MPI
    call mpifx_allreduceip(envPart%group%mpi%comm, rhoE, MPI_SUM)
    call mpifx_allreduceip(envPart%cross%mpi%comm, rhoE, MPI_SUM)
#:endif

    ! Now SGFs can be read unless not stored
    if (this%negf%readOldDM_SGFs.ne.COMP_SGF) then
      call set_readOldDMsgf(this%negf, READ_SGF)  ! read from files
    end if

    write(env%stdOut,'(80("="))')
    write(env%stdOut,*)

  end subroutine calcEdensity_green


  !> Calculate the current and optionally density of states
  subroutine calc_current(this, env, envPart, groupKS, ham, over, iNeighbor,&
      & nNeighbor, iAtomStart, iPair, img2CentCell, iCellVec, cellVec, orb, kPoints, kWeights,&
      & tunnMat, currMat, ldosMat, currLead, tWriteTunn, tWriteLDOS, regionLabelLDOS, mu)

    !> Instance.
    class(TNegfInt), target, intent(inout) :: this

    !> Environment the routine was entered on (partitioned by envPart)
    type(TGroupEnv), intent(inout) :: env

    !> Partition of env into the group and the cross environment
    type(TEnvPartition), intent(in) :: envPart

    !> kpoint and spin descriptor
    integer, intent(in) :: groupKS(:,:)

    !> hamiltonian matrix
    real(dp), intent(in) :: ham(:,:)

    !> overlap matrix
    real(dp), intent(in) :: over(:)

    !> neighbours of atoms
    integer, intent(in) :: iNeighbor(0:,:)

    !> number of neighbours
    integer, intent(in) :: nNeighbor(:)

    !> dense indexing for orbitals
    integer, intent(in) :: iAtomStart(:)

    !> sparse indexing for orbitals
    integer, intent(in) :: iPair(0:,:)

    !> map from image to central cell atoms
    integer, intent(in) :: img2CentCell(:)

    !> index for unit cell an atom is associated with
    integer, intent(in) :: iCellVec(:)

    !> Vectors to unit cells
    real(dp), intent(in) :: cellVec(:,:)

    !> atomic orbital information Needs only orb%nOrbAtom, orb%mOrb
    type(TOrbitals), intent(in) :: orb

    !> The k-points
    real(dp), intent(in) :: kPoints(:,:)

    !> The k-point weights
    real(dp), intent(in) :: kWeights(:)

    !> matrix of tunnelling amplitudes at each energy from contacts
    real(dp), allocatable, intent(inout) :: tunnMat(:,:)

    !> matrix of current at each energy from currents
    real(dp), allocatable, intent(inout) :: currMat(:,:)

    !> density of states for each energy and region of projection
    real(dp), allocatable, intent(inout) :: ldosMat(:,:)

    !> current into/out of contacts
    real(dp), allocatable, intent(inout) :: currLead(:)

    !> should tunneling data be written
    logical, intent(in) :: tWriteTunn

    !> should DOS data be written
    logical, intent(in) :: tWriteLDOS

    !> labels for DOS projected regions
    character(lc), allocatable, intent(in) :: regionLabelLDOS(:)

    !> We need this now for different fermi levels in colinear spin
    !> Note: the spin polarised does not work with
    !> built-int potentials (the unpolarized does) in the poisson
    !> I do not set the fermi because it seems that in libnegf it is
    !> not really needed
    real(dp), intent(in) :: mu(:,:)

    real(dp), allocatable :: tunnSKRes(:,:,:), currSKRes(:,:,:), ldosSKRes(:,:,:)
    real(dp), pointer    :: tunnPMat(:,:)=>null()
    real(dp), pointer    :: currPMat(:,:)=>null()
    real(dp), pointer    :: ldosPMat(:,:)=>null()
    real(dp), pointer    :: currPVec(:)=>null()
    integer :: iKS, iK, iS, nKS, nS,  nTotKS, ii, err, ncont, readSGFbkup
    type(units) :: unitsOfEnergy        ! Set the units of H
    type(units) :: unitsOfCurrent       ! Set desired units for Jel
    type(lnParams) :: params

    integer :: NumStates
    real(dp), dimension(:,:), allocatable :: H_all, S_all
    character(:), allocatable :: filename
    type(z_CSR), pointer :: pCsrHam, pCsrOver

    @:ASSERT(envPart%isPartitionOf(env))
  #:if WITH_MPI
    @:ASSERT(this%commBinding%isBoundTo(env%mpi%comm))
  #:endif

    ! Workaround: intel18
    ! Explicit pointer needed instead of using this%* directly as pointer argument in calls
    pCsrHam => this%csrHam
    pCsrOver => this%csrOver

#:if WITH_MPI
    call negf_mpi_init(envPart%group%mpi%comm)
#:endif
    call get_params(this%negf, params)

    unitsOfEnergy%name = "H"
    unitsOfCurrent%name = "A"

    ! groupKS is local, hence nKS il local
    nKS = size(groupKS, dim=2)
    nS=size(ham,2)
    if (nS>2) then
      nS=1
    end if
    nTotKS = nS * size(kpoints, dim=2)
    ncont = size(mu,1)

    if (params%verbose > 30) then
      write(env%stdOut, *)
      write(env%stdOut, '(80("="))')
      write(env%stdOut, *) '                            COMPUTATION OF CURRENT         '
      write(env%stdOut, '(80("="))')
      write(env%stdOut, *)
    end if

    do iKS = 1, nKS
      iK = groupKS(1, iKS)
      iS = groupKS(2, iKS)

      write(env%stdOut,*) 'Spin',iS,'k-point',iK,'k-weight',kWeights(iK)

      params%mu(:ncont) = mu(:ncont,iS)

      call set_params(this%negf, params)

      if (this%negf%NumStates.eq.0) then
        this%negf%NumStates=this%csrHam%ncol
      end if

      !*** ORTHOGONALIZATIONS ***
      ! THIS MAKES SENSE ONLY FOR REAL MATRICES, i.e. k==0 && collinear spin
      if (all(kPoints(:,iK) == 0.0_dp)&
          & .and. (this%negf%tOrthonormal .or. this%negf%tOrthonormalDevice)) then

        NumStates = this%negf%NumStates

        if (.not.allocated(H_all)) then
          allocate(H_all(NumStates,NumStates))
        end if
        if (.not.allocated(S_all)) then
          allocate(S_all(NumStates,NumStates))
        end if

        call unpackHS(H_all, ham(:,iS), iNeighbor, nNeighbor, iAtomStart, iPair, img2CentCell)
        call adjointLowerTriangle(H_all)

        call unpackHS(S_all, over, iNeighbor, nNeighbor, iAtomStart, iPair, img2CentCell)
        call adjointLowerTriangle(S_all)

        call prepare_HS(env%stdOut, this%negf, H_all, S_all, this%csrHam, this%csrOver)

      else

        call foldToCSR(this%csrHam, ham(:,iS), kPoints(:,iK), iAtomStart, iPair, iNeighbor,&
            & nNeighbor, img2CentCell, iCellVec, cellVec, orb)

        call foldToCSR(this%csrOver, over, kPoints(:,ik), iAtomStart, iPair, iNeighbor, nNeighbor,&
            & img2CentCell, iCellVec, cellVec, orb)

      end if

      call negf_current(this%negf, pCsrHam, pCsrOver, iS, iK, kWeights(iK), tunnPMat, currPMat,&
          & ldosPMat, currPVec)

      if(.not.allocated(currLead)) then
        allocate(currLead(size(currPVec)), stat=err)
        if (err /= 0) then
          call error('Allocation error (currTot)')
        end if
        currLead(:) = 0.0_dp
      endif
      currLead(:) = currLead + currPVec

      !GUIDE: tunnPMat libNEGF output stores Transmission, T(iE, i->j)
      !       tunnPMat is MPI distributed on energy points (0.0 on other nodes)
      !       tunnMat MPI gather partial results and accumulate k-summation
      !       currPMat stores contact current I_i(iE)
      !       tunnSKRes stores tunneling for all k-points and spin: T(iE, i->j, iSK)

#:if WITH_MPI
      ii = (iS-1)*size(kpoints,2) + iK
      call add_partial_results(envPart%group%mpi%comm, tunnPMat, tunnMat, tunnSKRes, ii, nTotKS)
      call add_partial_results(envPart%group%mpi%comm, currPMat, currMat, currSKRes, ii, nTotKS)
      call add_partial_results(envPart%group%mpi%comm, ldosPMat, ldosMat, ldosSKRes, ii, nTotKS)
#:else
      call add_partial_results(tunnPMat, tunnMat, tunnSKRes, iKS, nKS)
      call add_partial_results(currPMat, currMat, currSKRes, iKS, nKS)
      call add_partial_results(ldosPMat, ldosMat, ldosSKRes, iKS, nKS)
#:endif

    end do

#:if WITH_MPI
    call mpifx_reduceip(envPart%group%mpi%comm, currLead, MPI_SUM)
    call mpifx_reduceip(envPart%cross%mpi%comm, currLead, MPI_SUM)
    call add_ks_results(envPart%cross%mpi%comm, tunnMat, tunnSKRes)
    call add_ks_results(envPart%cross%mpi%comm, currMat, currSKRes)
    call add_ks_results(envPart%cross%mpi%comm, ldosMat, ldosSKRes)
#:endif

    ! converts from internal atomic units into amperes
    currLead(:) = currLead * convertCurrent(unitsOfEnergy, unitsOfCurrent)

    do ii = 1, size(currLead)
      write(env%stdOut, *)
      write(env%stdOut, '(1x,a,i3,i3,a,ES14.5,a,a)') ' contacts: ',params%ni(ii),params%nf(ii),&
          & ' current: ', currLead(ii),' ',unitsOfCurrent%name
    enddo

    ! Write Total transmission, T(E), on a separate file (optional)
    if (allocated(tunnMat)) then
      filename = 'transmission'
      if (env%isGlobalLead .and. twriteTunn) then
        call write_file(this%negf, tunnMat, tunnSKRes, filename, nS, kpoints, kWeights)
      end if
    else
      ! needed to avoid some segfault
      allocate(tunnMat(0,0))
    end if
    if (allocated(tunnSKRes)) then
      deallocate(tunnSKRes)
    end if

    ! Write Total lead current, I_i(E), on a separate file (optional)
    if (allocated(currMat)) then
      filename = 'current'
      if (env%isGlobalLead .and. tWriteTunn) then
        call write_file(this%negf, currMat, currSKRes, filename, nS, kpoints, kWeights)
      end if
    else
      ! needed to avoid some segfault
      allocate(currMat(0,0))
    endif
    if (allocated(currSKRes)) then
      deallocate(currSKRes)
    end if

    if (allocated(ldosMat)) then
      ! Write Total localDOS on a separate file (optional)
      if (env%isGlobalLead .and. tWriteLDOS) then
    @:ASSERT(allocated(regionLabelLDOS))
        call write_files(this%negf, ldosMat, ldosSKRes, nS, kpoints, kWeights, regionLabelLDOS)
      end if
    else
        ! needed to avoid some segfault
        allocate(ldosMat(0,0))
    end if
    if (allocated(ldosSKRes)) then
      deallocate(ldosSKRes)
    end if

  end subroutine calc_current


  !> utility to allocate and sum partial results from different channels
#:if WITH_MPI
  subroutine add_partial_results(mpicomm, pMat, matTot, matSKRes, iK, nK)

    !> MPI communicator
    type(mpifx_comm), intent(in) :: mpicomm
#:else
  subroutine add_partial_results(pMat, matTot, matSKRes, iK, nK)
#:endif

    !> pointer to matrix of data
    real(dp), intent(in), pointer :: pMat(:,:)

    !> sum total
    real(dp), allocatable, intent(inout) :: matTot(:,:)

    !> k-resolved sum
    real(dp), allocatable, intent(inout)  :: matSKRes(:,:,:)

    !> particular k-point
    integer, intent(in) :: iK

    !> number of k-points
    integer, intent(in) :: nK

    #:if WITH_MPI
    real(dp), allocatable :: tmpMat(:,:)
    #:endif

    integer :: err

    if (associated(pMat)) then
    #:if WITH_MPI
      allocate(tmpMat(size(pMat,dim=1), size(pMat,dim=2)), stat=err)

      if (err /= 0) then
        call error('Allocation error (tmpMat)')
      end if

      tmpMat(:,:) = pMat
      call mpifx_reduceip(mpicomm, tmpMat, MPI_SUM)
    #:endif
      if(.not.allocated(matTot)) then
        allocate(matTot(size(pMat,dim=1), size(pMat,dim=2)), stat=err)

        if (err /= 0) then
          call error('Allocation error (tunnTot)')
        end if

        matTot(:,:) = 0.0_dp
      end if
    #:if WITH_MPI
      matTot(:,:) = matTot + tmpMat
    #:else
      matTot(:,:) = matTot + pMat
    #:endif

      if (nK > 1) then
        if (.not.allocated(matSKRes)) then
          allocate(matSKRes(size(pMat,dim=1), size(pMat,dim=2), nK), stat=err)

          if (err/=0) then
            call error('Allocation error (tunnSKRes)')
          end if

          matSKRes(:,:,:) = 0.0_dp
        endif
#:if WITH_MPI
        matSKRes(:,:,iK) = tmpMat
#:else
        matSKRes(:,:,iK) = pMat
#:endif
      end if

#:if WITH_MPI
      deallocate(tmpMat)
#:endif

    end if

  end subroutine add_partial_results


#:if WITH_MPI
  !> utility to sum up partial results over SK communicator
  subroutine add_ks_results(kscomm, mat, matSKRes)

    !> MPI communicator
    type(mpifx_comm), intent(in) :: kscomm

    !> sum total
    real(dp), allocatable, intent(inout) :: mat(:,:)

    !> k-resolved sum
    real(dp), allocatable, intent(inout)  :: matSKRes(:,:,:)

    if (allocated(mat)) then
      call mpifx_reduceip(kscomm, mat, MPI_SUM)
    endif

    if (allocated(matSKRes)) then
      call mpifx_reduceip(kscomm, matSKRes, MPI_SUM)
    endif

  end subroutine add_ks_results
#:endif


  !> utility to write tunneling files
  subroutine write_file(negf, matTot, matSKRes, filename, nS, kpoints, kWeights)

    !> Contains input data, runtime quantities and output data
    type(TNegf) :: negf

    !> results to print if allocated
    real(dp), intent(in), allocatable :: matTot(:,:)

    !> k- and spin-resolved quantities, if allocated
    real(dp), intent(in), allocatable :: matSKRes(:,:,:)

    !> file to print out to
    character(*), intent(in) :: filename

    !> number of spins
    integer, intent(in) :: nS

    !> The k-points
    real(dp), intent(in) :: kPoints(:,:)

    !> Weights for k-points
    real(dp), intent(in) :: kWeights(:)

    type(TFileDescr) :: fd
    integer :: ii, jj, nK, iK, iS, iKS
    type(lnParams) :: params

    call get_params(negf, params)

    nK = size(kpoints, dim=2)

    call openFile(fd, trim(filename)//'.dat', mode="w")
    do ii = 1, size(matTot, dim=1)
      write(fd%unit,'(F20.6)',ADVANCE='NO') (params%Emin+(ii-1)*params%Estep) * Hartree__eV
      do jj = 1, size(matTot, dim=2)
        write(fd%unit,'(ES20.8)',ADVANCE='NO') matTot(ii,jj)
      enddo
      write(fd%unit,*)
    enddo
    call closeFile(fd)

    if (nK*nS > 1) then

      call openFile(fd, file=trim(filename)//'_kpoints.dat', mode="w")
      write(fd%unit, *)'# NKpoints = ', nK
      write(fd%unit, *)'# NSpin = ', nS
      write(fd%unit, *)'# Energy [eV], <spin k1 k2 k3 weight> '
      write(fd%unit, '(A1)', ADVANCE='NO') '# '

      ! iKS = 1 2 3 4 5 6 7 8 9 10
      ! iK=groupKS(1,iKS), iS=groupKS(2,iKS)
      ! iK  = 1 2 3 4 5 1 2 3 4 5
      ! iS  = 1 1 1 1 1 2 2 2 2 2
      do iS = 1, nS
        do iK = 1, nK
          write(fd%unit, '(i5.2)', ADVANCE='NO') iS
          write(fd%unit, '(es15.5, es15.5, es15.5, es15.5)', ADVANCE='NO')kpoints(:,iK),&
              & kWeights(iK)
        end do
      end do
      write(fd%unit, *)

      if (allocated(matSKRes)) then
        do ii = 1, size(matSKRes(:,:,:), dim=1)
          write(fd%unit, '(f20.6)',ADVANCE='NO') (params%Emin+(ii-1)*params%Estep) * Hartree__eV
          do jj = 1, size(matSKRes(:,:,:), dim=2)
            do iKS = 1, nK*nS
              write(fd%unit, '(es20.8)',ADVANCE='NO') matSKRes(ii,jj, iKS)
            enddo
            write(fd%unit, *)
          enddo
        enddo
      end if
      call closeFile(fd)

    end if

  end subroutine write_file


  !> utility to write tunneling/ldos files with names from labels
  subroutine write_files(negf, matTot, matSKRes, nS, kpoints, kWeights, regionLabels)

    !> Contains input data, runtime quantities and output data
    type(TNegf) :: negf

    !> results to print if allocated
    real(dp), intent(in) :: matTot(:,:)

    !> k- and spin-resolved quantities, if allocated
    real(dp), intent(in), allocatable :: matSKRes(:,:,:)

    !> number of spins
    integer, intent(in) :: nS

    !> The k-points
    real(dp), intent(in) :: kPoints(:,:)

    !> Weights for k-points
    real(dp), intent(in) :: kWeights(:)

    !> Labels for the separate regions
    character(lc), intent(in) :: regionLabels(:)

    type(TFileDescr) :: fd
    integer :: ii, jj, nKS, iKS, nK, iK, iS
    type(lnParams) :: params

    call get_params(negf, params)

    nK = size(kpoints, dim=2)
    nKS = nK*nS

    do jj=1,size(matTot, dim=2)
      call openFile(fd, trim(regionLabels(jj))//'.dat', mode="w")
      write(fd%unit,"(A)")'# Energy / eV     States / e'
      do ii=1,size(matTot, dim=1)
        write(fd%unit,'(F12.6)',ADVANCE='NO') (params%Emin+(ii-1)*params%Estep) * Hartree__eV
        write(fd%unit,'(ES20.8)') matTot(ii,jj)
      enddo
      call closeFile(fd)
    enddo

    if (allocated(matSKRes)) then
      if (nKS > 1) then
        do jj = 1, size(matSKRes(:,:,:), dim=2)
          call openFile(fd, trim(regionLabels(jj))//'_kpoints.dat', mode="w")
          write(fd%unit, "(A,I0)")'# NKpoints = ', nK
          write(fd%unit, "(A,I1)")'# NSpin = ', nS
          write(fd%unit, "(A)")'# <spin k1 k2 k3 weight> '
          write(fd%unit, '(A1)', ADVANCE='NO') '# '
          do iS = 1, nS
            do iK = 1, nK
              write(fd%unit, '(i5.1)', ADVANCE='NO') iS
              write(fd%unit, '(es15.5, es15.5, es15.5, es15.5)', ADVANCE='NO') kpoints(:,iK),&
                  & kWeights(iK)
            end do
          end do
          write(fd%unit, *)

          do ii = 1, size(matSKRes(:,:,:), dim=1)
            write(fd%unit, '(f20.6)',ADVANCE='NO') (params%Emin+(ii-1)*params%Estep) * Hartree__eV
            do iKS = 1,nKS
              write(fd%unit, '(es20.8)',ADVANCE='NO') matSKRes(ii,jj, iKS)
            enddo
            write(fd%unit, *)
          enddo
          call closeFile(fd)
        enddo
      end if
    end if

  end subroutine write_files


  !> THIS is a first version of local current computation.
  ! It has been placed here since it depends on internal representations of DFTB
  !
  ! NOTE: Limited to non-periodic systems
  subroutine local_currents(this, env, envPart, groupKS, ham, over, neighbourList,&
      & nNeighbour, skCutoff, iAtomStart, iPair, img2CentCell, iCellVec, cellVec, rCellVec, orb,&
      & kPoints, kWeights, coord0, species0, speciesName, chempot, testArray, errStatus)

    !> Instance.
    class(TNegfInt), target, intent(inout) :: this

    !> Environment the routine was entered on (partitioned by envPart)
    type(TGroupEnv), intent(inout) :: env

    !> Partition of env into the group and the cross environment
    type(TEnvPartition), intent(in) :: envPart

    !> kpoint and spin descriptor
    integer, intent(in) :: groupKS(:,:)

    !> Hamiltonian and Overlap matrices
    real(dp), intent(in) :: ham(:,:), over(:)

    !> Neighbor list container
    type(TNeighbourList), intent(in) :: neighbourList

    !> nNeighbor list for SK interactions
    integer, intent(in) :: nNeighbour(:)

    !> SK interaction cutoff
    real(dp), intent(in) :: skCutoff

    !> Indices of staring atom block and Pairs
    integer, intent(in) :: iAtomStart(:), iPair(0:,:)

    !> map of atoms to central cell
    integer, intent(in) :: img2CentCell(:), iCellVec(:)

    !> translation vectors to lattice cells in units of lattice constants
    real(dp), allocatable, intent(in) :: cellVec(:,:)

    !> Vectors to unit cells in absolute units
    real(dp), allocatable, intent(in) :: rCellVec(:,:)

    !> Orbital descriptor
    type(TOrbitals), intent(in) :: orb

    !> The k-points and weights
    real(dp), intent(in) :: kPoints(:,:), kWeights(:)

    !> central cell coordinates (folded to central cell)
    real(dp), intent(in) :: coord0(:,:)

    !> Species indices for atoms in central cell
    integer, intent(in) :: species0(:)

    !> Species Names (as in gen file)
    character(*), intent(in) :: speciesName(:)

    ! We need this now for different fermi levels in colinear spin
    ! Note: spin polarized does not work with
    ! built-in potential (the unpolarized does) in the poisson
    ! I do not set the fermi because it seems that in libnegf it is
    ! not really needed
    real(dp), intent(in) :: chempot(:,:)

    !> Array passed back to main for autotests (will become the output)
    real(dp), allocatable, intent(out) :: testArray(:,:)

    !> Operation status, if an error needs to be returned
    type(TStatus), intent(out) :: errStatus

    ! Local stuff ---------------------------------------------------------
    integer :: n0, nn, mm,  mu, nu, nAtom, irow
    integer :: nKS, nK, nSpin, iKS, iK, iS, iKgl, inn, startn, endn, morb
    real(dp), dimension(:,:,:), allocatable :: lcurr
    real(dp) :: Im
    type(TNeighbourList) :: lc_neigh
    integer, dimension(:), allocatable :: lc_img2CentCell, lc_iCellVec, lc_species
    real(dp), dimension(:,:), allocatable :: lc_coord
    integer :: lc_nAllAtom
    integer, parameter :: nInitNeigh=40
    complex(dp) :: c1,c2
    character(:), allocatable :: skp
    character(6) :: fmtstring
    integer :: iSCCiter
    type(z_CSR), target :: csrDens, csrEDens
    type(z_CSR), pointer :: pCsrHam, pCsrOver, pCsrDens, pCsrEDens
    type(lnParams) :: params
    type(TFileDescr) :: fd
    logical :: tPrint

    @:ASSERT(envPart%isPartitionOf(env))
  #:if WITH_MPI
    @:ASSERT(this%commBinding%isBoundTo(env%mpi%comm))
  #:endif

    ! Workaround: intel18
    ! Explicit pointer needed instead of using this%* directly as pointer argument in calls
    pCsrHam => this%csrHam
    pCsrOver => this%csrOver

    pCsrDens => csrDens
    pCsrEDens => csrEDens

#:if WITH_MPI
    call negf_mpi_init(envPart%group%mpi%comm)
#:endif
    call get_params(this%negf, params)

    !Decide what to do with surface GFs.
    !sets readOldSGF: if it is 0 or 1 it is left so
    if (this%negf%readOldDM_SGFs.eq.COMPSAVE_SGF) then
      if(iSCCIter.eq.1) then
        call set_readOldDMsgf(this%negf, COMPSAVE_SGF)  ! compute and save SGF on files
      else
        call set_readOldDMsgf(this%negf, READ_SGF)  ! read from files
      endif
    endif

    write(env%stdOut, *)
    write(env%stdOut, '(80("="))')
    write(env%stdOut, *) '                        COMPUTING LOCAL CURRENTS          '
    write(env%stdOut, '(80("="))')
    write(env%stdOut, *)

    nKS = size(groupKS, dim=2)
    nK = size(kPoints, dim=2)
    nSpin = size(ham, dim=2)
    nAtom = size(orb%nOrbAtom)
    call get_fmtstring(nK, skp, fmtstring)

    ! Create a symmetrized neighbour list extended to periodic cell in lc_coord
    if (any(iCellVec.ne.1)) then
      lc_nAllAtom = int((real(nAtom, dp)**(1.0_dp/3.0_dp) + 3.0_dp)**3)
    else
      lc_nAllAtom = nAtom
    end if
    allocate(lc_coord(3, lc_nAllAtom))
    allocate(lc_species(lc_nAllAtom))
    allocate(lc_img2CentCell(lc_nAllAtom))
    allocate(lc_iCellVec(lc_nAllAtom))
    call TNeighbourlist_init(lc_neigh, nAtom, nInitNeigh)

    call updateNeighbourListAndSpecies(env, lc_coord, lc_species, lc_img2CentCell, lc_iCellVec, &
        & lc_neigh, lc_nAllAtom, coord0, species0, skCutoff, rCellVec, errStatus, symmetric=.true.)
    @:PROPAGATE_ERROR(errStatus)

    allocate(lcurr(maxval(lc_neigh%nNeighbour), nAtom, nSpin))
    lcurr(:,:,:) = 0.0_dp

    looppKS: do iKS = 1, nKS
      iK = groupKS(1, iKS)
      iS = groupKS(2, iKS)

      write(env%stdOut,*) 'k-point',iK,'Spin',iS

      ! We need to recompute Rho and RhoE .....
      call foldToCSR(this%csrHam, ham(:,iS), kPoints(:,iK), iAtomStart, iPair,&
          & neighbourList%iNeighbour, nNeighbour, img2CentCell, iCellVec, CellVec, orb)
      call foldToCSR(this%csrOver, over, kPoints(:,iK), iAtomStart, iPair,&
          & neighbourList%iNeighbour, nNeighbour, img2CentCell, iCellVec, CellVec, orb)

      call negf_density(this%negf, iSCCIter, iS, iK, pCsrHam, pCsrOver, chempot(:,iS),&
          & DensMat=pCsrDens)

      ! Unless SGFs are not stored, read them from file
      if (this%negf%readOldDM_SGFs.ne.COMP_SGF) then
         call set_readOldDMsgf(this%negf, READ_SGF)
      end if

      call negf_density(this%negf, iSCCIter, iS, iK, pCsrHam, pCsrOver, chempot(:,iS),&
          & EnMat=pCsrEDens)

    #:if WITH_MPI
      ! Reduce on node 0 as group lead node
      call mpifx_reduceip(envPart%group%mpi%comm, csrDens%nzval, MPI_SUM)
      call mpifx_reduceip(envPart%group%mpi%comm, csrEDens%nzval, MPI_SUM)

      ! Each group lead node prints the local currents
      tPrint = envPart%group%mpi%comm%lead

    #:else

      tPrint = .true.

    #:endif

      if (tPrint) then
        ! print local currents
        iKgl = (iS-1) * nK + iK
        write(skp, fmtstring) iKgl
        call openFile(fd, 'lcurrents_'//skp//"_"//spin2ch(iS)//'.dat', mode="w")

        ! loop on central cell atoms and write local currents to all other
        ! interacting atoms within the cell and neighbour cells
        do mm = 1, nAtom

          mOrb = orb%nOrbAtom(mm)
          iRow = iAtomStart(mm)

          write(fd%unit,'(I5,3(F12.6),I4)',advance='NO') mm, lc_coord(:,mm), lc_neigh%nNeighbour(mm)

          do inn = 1, lc_neigh%nNeighbour(mm)
            nn = lc_neigh%iNeighbour(inn, mm)
            n0 = lc_img2CentCell(nn)
            startn = iAtomStart(n0)
            endn = startn + orb%nOrbAtom(n0) - 1
            Im = 0.0_dp
            ! tracing orbitals of atoms  n  m
            ! More efficient without getel ?
            do mu = iRow, iRow+mOrb-1
              do nu = startn, endn
                c1 = conjg(getel(csrDens,mu,nu))
                c2 = conjg(getel(csrEDens,mu,nu))
                Im = Im + aimag(getel(this%csrHam,mu,nu)*c1 - getel(this%csrOver,mu,nu)*c2)
              end do
            end do
            ! pi-factor  comes from  Gn = rho * pi
            Im = Im * 2.0_dp*params%g_spin*pi*eovh*kWeights(iK)
            write(fd%unit,'(I5,ES17.8)',advance='NO') nn, Im
            lcurr(inn, mm, iS) = lcurr(inn, mm, iS) + Im
          end do

          write(fd%unit,*)
        end do

        call closeFile(fd)
      end if

      call destruct(csrDens)
      call destruct(csrEDens)

    end do looppKS

#:if WITH_MPI
    call mpifx_reduceip(envPart%cross%mpi%comm, lcurr, MPI_SUM)
#:endif

    if (env%isGlobalLead) then
      allocate(testArray(maxval(lc_neigh%nNeighbour),nAtom*nSpin))
      testArray(:,:) = 0.0_dp
      ! Write the total current per spin channel
      do iS = 1, nSpin
        call openFile(fd, 'lcurrents_'//spin2ch(iS)//'.dat', mode="w")
        do mm = 1, nAtom
          write(fd%unit,'(I5,3(F12.6),I4)',advance='NO') mm, lc_coord(:,mm), lc_neigh%nNeighbour(mm)
          do inn = 1, lc_neigh%nNeighbour(mm)
            write(fd%unit,'(I5,ES17.8)',advance='NO') lc_neigh%iNeighbour(inn, mm), lcurr(inn,mm,iS)
            testArray(inn,(iS-1)*nAtom+mm) = lcurr(inn,mm,iS)
          end do
          write(fd%unit,*)
        end do
      end do
      call closeFile(fd)
    end if
    deallocate(lcurr)

    if (env%isGlobalLead) then
      write(env%stdOut,*)
      call writeXYZFormat("supercell.xyz", lc_coord, lc_species,&
          & speciesName)
      write(env%stdOut,*) " <<< supercell.xyz written to file"
    end if

  contains

    !> labels from spin channel number
    pure function spin2ch(iS) result(ch)

      !> channel number
      integer, intent(in) :: iS

      !> label
      character(1) :: ch

      character(1), parameter :: labels(2) = ['u', 'd']

      ch = labels(iS)

    end function spin2ch

    subroutine get_fmtstring(nK, skp, fmtstring)
      integer, intent(in) :: nK
      character(:), allocatable :: skp
      character(6) :: fmtstring
      integer :: nchars

      nchars = 3
      do while (nK/(10**nchars) > 1 )
        nchars = nchars + 1
      end do
      allocate(character(len=nchars)::skp)
      ! create fmtstring = '(In.n)'
      write(fmtstring, '( "(I",I1,".",I1,")" )') nchars, nchars

    end subroutine get_fmtstring

  end subroutine local_currents


  !> pack dense matrices into CSR format
  subroutine MakeHHSS(negf, H_all, S_all, HH, SS)

    !> NEGF container
    type(TNegf), intent(inout) :: negf

    !> hamiltonian matrix
    real(dp), intent(in) :: H_all(:,:)

    !> overlap matrix
    real(dp), intent(in) :: S_all(:,:)

    !> hamiltonian in CSR
    type(z_CSR), intent(inout) :: HH

    !> overlap in CSR
    type(z_CSR), intent(inout) :: SS

    integer :: i, j, k, NumStates, nnz

    NumStates = negf%NumStates

    nnz=0
    do i=1,NumStates
      do j=1,NumStates
        if ((i.eq.j).or.(abs(H_all(i,j)) > 0.00001_dp)) then
          nnz = nnz+1
        end if
      end do
    end do

    call destroy(HH)
    call create(HH, NumStates, NumStates, nnz)
    call destroy(SS)
    call create(SS, NumStates, NumStates, nnz)

    HH%rowpnt(1)=1
    nnz=0
    do i=1,NumStates
       k=0
       do j=1,NumStates
          if((i.eq.j).or.(abs(H_all(i,j)) > 0.00001_dp)) then
             k=k+1
             nnz=nnz+1
             if(i.eq.j) then
                HH%nzval(nnz)= H_all(i,j)
                SS%nzval(nnz)= S_all(i,j)
             else
                HH%nzval(nnz)= H_all(i,j)
                SS%nzval(nnz)= S_all(i,j)
             end if
             HH%colind(nnz)=j
             !print *, HH%nnz, negf%H_all(i,j),  HH%nzval(HH%nnz), SS%nzval(HH%nnz)   !debug
          end if
       end do
       HH%rowpnt(i+1)=HH%rowpnt(i)+k
    end do

    SS%colind=HH%colind
    SS%rowpnt=HH%rowpnt

  end subroutine MakeHHSS


  !> form orthogonal matrices via Lowdin transform for whole system
  subroutine orthogonalization(negf, H, S)

    !> NEGF container
    type(TNegf), intent(inout) :: negf

    !> hamiltonian matrix
    real(dp), intent(inout) :: H(:,:)

    !> overlap matrix
    real(dp), intent(inout) :: S(:,:)

    integer :: i, m, n1_first, n1_last, n2_first, n2_last
    integer :: N
    real(dp), allocatable :: A(:,:), W(:)
    real(dp), allocatable :: B(:,:),C(:,:)

    N = size(H, dim=1)

    if (N /= negf%NumStates) then
      call error('orthogonalization: negf init NumStates error')
    end if

    allocate(A(N,N),W(N))
    allocate(B(N,N),C(N,N))
    W(:) = 0.0_dp
    A(:,:) = 0.0_dp
    B(:,:) = 0.0_dp
    C(:,:) = 0.0_dp

    A(:,:) = S

    call heev(A, W, 'L', 'V')
    !call DSYEV('V','U',N,A,N,W,WORK,3*N,INFO )

    !print  *,'U matrix, Eigenvectors for S diagonalization'
    !do i=1,N
    !   write(stdOut,*)A(i,1:N)
    !end do

    !print *,'U matrix unitarity check'
    !B=matmul(transpose(A),A)
    !do i=1,N
    !   write(stdOut,*)B(i,1:N)
    !end do

    B(:,:) = matmul(transpose(A), matmul(S, A))

    do i=1,N
      B(i,i) = 1.0_dp / sqrt(B(i,i))
    end do

    !C=sqrt(S)
    C(:,:) = matmul(A, matmul(B, transpose(A)))

    !print *,'sqrt(S) inverted'
    !do i=1,N
    !  write(stdOut,*) C(i,1:N)
    !end do

    !print *,'S unity check'
    !B=matmul(transpose(C),matmul(S,C))
    !do i=1,N
    !   write(stdOut,*) B(i,1:N)
    !end do

    !print *,'H_dftb before orthogonalization'
    !do i=1,N
    !   write(stdOut,*) H(i,1:N)
    !end do

    H(:,:) = matmul(transpose(C), matmul(H, C))

    !print *,'H_dftb_orth before replacement'
    !do i=1,N
    !   write(stdOut,*) H(i,1:N)
    !end do

    ! COPY THE FIRST CONTACT PL ONTO THE SECOND
    do m = 1, negf%str%num_conts
       n1_first = negf%str%mat_B_start(m)
       n1_last = (negf%str%mat_C_end(m)+negf%str%mat_B_start(m))/2
       n2_first = n1_last + 1
       n2_last = negf%str%mat_C_end(m)
       !print *,n1_first,n1_last,n2_first,n2_last
       H(n2_first:n2_last,n2_first:n2_last) = H(n1_first:n1_last,n1_first:n1_last)
    end do

    !print *,'H_dftb_orth after replacement'
    !do i=1,N
    !   write(stdOut,*) H(i,1:N)
    !end do

    S(:,:) = 0.0_dp
    do i=1,N
      S(i,i) = 1.0_dp
    end do

    !Save H_dftb_orth.mtr to file
    !call openFile(fd, 'H_dftb_orth.mtr', mode="w")
    !do i = 1,N
    !  write(fd%unit,*) H(i,1:N)* Hartree__eV
    !end do
    !call closeFile(fd)

  end subroutine orthogonalization


  !> Orthogonalise basis in device region
  subroutine orthogonalization_dev(negf, H, S)

    !> NEGF container
    type(TNegf), intent(inout) :: negf

    !> hamilonian matrix
    real(dp), intent(inout) :: H(:,:)

    !> overlap matrix
    real(dp), intent(inout) :: S(:,:)


    integer :: i, m, n1_first, n1_last, n2_first, n2_last
    integer :: N, N2
    real(dp), allocatable :: A(:,:), W(:)
    real(dp), allocatable :: B(:,:), U(:,:), C(:,:)

    N = size(H, dim=1)
    if (N /= negf%NumStates) then
      call error('orthogonalization: negf init NumStates error')
    end if

    N2=negf%str%central_dim

    allocate(A(N2,N2),W(N2))
    allocate(B(N2,N2), U(N2,N2))
    W(:) = 0.0_dp

    A(:,:) = S(:N2,1:N2)
    U(:,:) = A

    call heev(U, W, 'L', 'V')
    !call DSYEV('V','U',N2,U,N2,W,WORK,3*N2,INFO )

    !print  *,'U matrix, Eigenvectors for S diagonalization'
    !do i=1,N2
    !   write(stdOut,*) U(i,1:N2)
    !end do

    !U matrix unitarity check
    !B = matmul(transpose(U),U)
    !do i=1,N2
    !  if (abs(B(i,i)-1.0_dp) > 1.d-9 .or. any(abs(B(i,1:i-1)) > 1.d-9 ) then
    !    print*, 'ERROR: U is not unitary', B(i,:)
    !    stop
    !  end if
    !end do

    B(:,:) = matmul(transpose(U),matmul(A,U))

    do i = 1, N2
      B(i,i) = 1.0_dp / sqrt(B(i,i))
    end do


    ! Now A = S^-1/2
    A(:,:) = matmul(U,matmul(B,transpose(U)))
    !print *,'sqrt(S) inverted'
    !do i=1,N2
    !  write(stdOut,*) A(i,1:N2)
    !end do

    deallocate(U, B)

    allocate(C(N,N))
    C(:,:) = 0.0_dp
    do i = N2+1, N
      C(i,i) = 1.0_dp
    end do
    C(:N2,1:N2) = A

    deallocate(A)

    H(:,:) = matmul(transpose(C),matmul(H,C))
    S(:,:) = matmul(transpose(C),matmul(S,C))

    ! COPY THE FIRST CONTACT PL ONTO THE SECOND
    do m=1,negf%str%num_conts
       n1_first=negf%str%mat_B_start(m)
       n1_last=(negf%str%mat_C_end(m)+negf%str%mat_B_start(m))/2
       n2_first=n1_last+1
       n2_last=negf%str%mat_C_end(m)
       !print *,n1_first,n1_last,n2_first,n2_last
       H(n2_first:n2_last,n2_first:n2_last) = H(n1_first:n1_last,n1_first:n1_last)
       S(n2_first:n2_last,n2_first:n2_last) = S(n1_first:n1_last,n1_first:n1_last)
    end do

  end subroutine orthogonalization_dev


#:if WITH_MPI

  !> Passes the communicators of a process grid set up by DFTB+ to LIBNEGF.
  !!
  !! The grid consists of the ranks of parentComm, which DFTB+ has partitioned into groups
  !! (energyComm: the ranks of the own group, which share the energy points of the Hamiltonian
  !! of the group) and cross groups (kComm: rank r of every group, combining the k-points and
  !! spins of the groups). LIBNEGF gets these communicators and a Cartesian communicator over the
  !! same ranks, created without reordering, so that its coordinates are (group index, rank within
  !! the group) = (kComm%rank, energyComm%rank). LIBNEGF thus sees exactly the partition of DFTB+
  !! and does not lay out the processes itself.
  !!
  !! Collective over parentComm. The Cartesian communicator is owned by the caller, which must free
  !! it after LIBNEGF stopped using it.
  !!
  subroutine setNegfGridComms(negf, parentComm, energyComm, kComm, cartComm, errStatus)

    !> LIBNEGF instance
    type(TNegf), intent(inout) :: negf

    !> Communicator of the partitioned ranks
    type(mpifx_comm), intent(in) :: parentComm

    !> Communicator of the group of the current rank (distributes the energy points)
    type(mpifx_comm), intent(in) :: energyComm

    !> Communicator connecting the ranks with the same rank index in all groups
    type(mpifx_comm), intent(in) :: kComm

    !> Cartesian communicator over the ranks of parentComm, coordinates (group, rank in group)
    type(mpifx_comm), intent(out) :: cartComm

    !> Error status (the same on all ranks of parentComm)
    type(TStatus), intent(out) :: errStatus

    type(MPI_Comm) :: orderedComm, cartMpiComm
    integer :: nGroups, groupSize, cartRank, coords(2), layout(4)
    logical :: isConsistent

    nGroups = kComm%size
    groupSize = energyComm%size

    ! Check whether [nGroups, groupSize] is identical on all ranks (global min. = global max.)
    layout(:) = [nGroups, groupSize, -nGroups, -groupSize]
    call mpifx_allreduceip(parentComm, layout, MPI_MAX)
    if (any(layout(1:2) /= -layout(3:4)) .or. nGroups * groupSize /= parentComm%size) then
      @:RAISE_ERROR(errStatus, -1, "Group and cross communicators do not form a partition of the&
          & processes")
    end if

    ! Ranks ordered by their position in the grid, so no reordering is needed for the grid
    call MPI_Comm_split(parentComm%comm, 0, kComm%rank * groupSize + energyComm%rank, orderedComm)
    call MPI_Cart_create(orderedComm, 2, [nGroups, groupSize], [.false., .false.], .false.,&
        & cartMpiComm)
    call MPI_Comm_free(orderedComm)

    call MPI_Comm_rank(cartMpiComm, cartRank)
    call MPI_Cart_coords(cartMpiComm, cartRank, 2, coords)
    isConsistent = all(coords == [kComm%rank, energyComm%rank])
    isConsistent = isConsistent .and. isSameRanks_(cartMpiComm, [.false., .true.], energyComm)
    isConsistent = isConsistent .and. isSameRanks_(cartMpiComm, [.true., .false.], kComm)
    call mpifx_allreduceip(parentComm, isConsistent, MPI_LAND)
    if (.not. isConsistent) then
      call MPI_Comm_free(cartMpiComm)
      @:RAISE_ERROR(errStatus, -1, "Cartesian grid for LIBNEGF does not match the partition of the&
          & processes")
    end if

    call cartComm%init(cartMpiComm)
    call set_cart_comm(negf, cartComm)
    call set_energy_comm(negf, energyComm)
    call set_kpoint_comm(negf, kComm)

  end subroutine setNegfGridComms


  !> Whether a sub-grid of a Cartesian communicator has the same ranks in the same order as comm.
  function isSameRanks_(cartComm, remainDims, comm) result(isSame)

    !> Cartesian communicator
    type(MPI_Comm), intent(in) :: cartComm

    !> Dimensions spanned by the sub-grid
    logical, intent(in) :: remainDims(:)

    !> Communicator to compare with
    type(mpifx_comm), intent(in) :: comm

    !> Whether the sub-grid and comm are congruent
    logical :: isSame

    type(MPI_Comm) :: subComm
    integer :: cmp

    call MPI_Cart_sub(cartComm, remainDims, subComm)
    call MPI_Comm_compare(subComm, comm%comm, cmp)
    call MPI_Comm_free(subComm)
    isSame = cmp == MPI_CONGRUENT

  end function isSameRanks_

#:endif


end module dftbp_transport_negfint
