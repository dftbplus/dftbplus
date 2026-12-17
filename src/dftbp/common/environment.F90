!--------------------------------------------------------------------------------------------------!
!  DFTB+: general package for performing fast atomistic simulations                                !
!  Copyright (C) 2006 - 2026  DFTB+ developers group                                               !
!                                                                                                  !
!  See the LICENSE file for terms of usage and distribution.                                       !
!--------------------------------------------------------------------------------------------------!

#:include 'common.fypp'
#:include 'error.fypp'

!> Contains computer environment settings
module dftbp_common_environment
  use iso_fortran_env, only : globalStdErr => error_unit, globalStdOut => output_unit
  use dftbp_common_globalenv, only : shutdown
  use dftbp_common_status, only : TStatus
  use dftbp_common_timerarray, only : TTimerArray, TTimerArray_init, TTimerItem
#:if WITH_MAGMA
  use dftbp_common_gpuenv, only : TGpuEnv, TGpuEnv_init
#:endif
#:if WITH_MPI
  use dftbp_common_globalenv, only : globalMpiComm
  use dftbp_common_mpienv, only : TMpiEnv, TMpiEnv_final, TMpiEnv_init
#:endif
#:if WITH_SCALAPACK
  use dftbp_common_blacsenv, only : TBlacsEnv, TBlacsEnv_final, TBlacsEnv_init
#:endif
  implicit none (type, external)

  private
  public :: TLocalEnv, TLocalEnv_init
  public :: TCollectiveEnv, TCollectiveEnv_init
  public :: globalTimers


  !> Contains the rank-local environment settings.
  !!
  !! "Local" means that the environment only allows rank-local operations (no communication). It
  !! may still contain information about the position of the current rank within the parallel
  !! layout (e.g. isGlobalLead, myGroup).
  !!
  !! Routines, which do not carry out any parallel communication, should receive this type (as
  !! type(TLocalEnv), so that a TCollectiveEnv instance can only be passed via its
  !! TLocalEnv component).
  !!
  type :: TLocalEnv
    private

    !> Whether this process is the lead?
    logical, public :: isGlobalLead = .true.

    !> Nr. of groups in the system
    integer, public :: nGroup = 1

    !> Id of current group (starts with 0)
    integer, public :: myGroup = 0

    !> Global timers
    type(TTimerArray), public, allocatable :: globalTimer

  #:if WITH_MAGMA
    !> Global GPU settings
    type(TGpuEnv), public :: gpu
  #:endif

    !> Is this calculation called by the API?
    logical, public :: isApiCalculation = .false.

    !> Standard output unit
    integer, public :: stdOut = -1

  contains
    procedure :: destruct => TLocalEnv_destruct
    procedure :: initGlobalTimer => TLocalEnv_initGlobalTimer

  #:if WITH_MAGMA
    procedure :: initGpu => TLocalEnv_initGpu
  #:endif

  end type TLocalEnv


  !> Contains the environment settings for collective routines.
  !!
  !! A routine receiving this type is collective: all processes of the communicator(s) it uses
  !! (global, group or inter-group, as documented by the routine) must call it in the same order,
  !! even if it internally only uses point-to-point communication (e.g. lead/follower patterns).
  !!
  !! Extends the rank-local environment with the parallel (MPI and BLACS) settings. In builds
  !! without MPI it contains the rank-local settings only, so that code compiled both with and
  !! without MPI can use it unconditionally.
  !!
  type, extends(TLocalEnv) :: TCollectiveEnv

  #:if WITH_MPI

    !> Global mpi settings
    type(TMpiEnv) :: mpi

    !> Whether MPI environment had been initialised
    logical, private :: mpiInitialised = .false.

  #:endif

  #:if WITH_SCALAPACK

    !> Global scalapack settings
    type(TBlacsEnv) :: blacs

    !> Whether BLACS environment had been initialised
    logical, private :: blacsInitialised = .false.

  #:endif

  contains
    procedure :: destruct => TCollectiveEnv_destruct
    procedure :: shutdown => TCollectiveEnv_shutdown

  #:if WITH_MPI
    procedure :: initMpi => TCollectiveEnv_initMpi
  #:endif

  #:if WITH_SCALAPACK
    procedure :: initBlacs => TCollectiveEnv_initBlacs
  #:endif

  end type TCollectiveEnv

  !> Timers and their required verbosity levels. Order must match the helper index type
  type(TTimerItem), parameter :: globalTimerItems(37) = [&
      & TTimerItem("Global initialisation", 1),&
      & TTimerItem("Pre-SCC initialisation", 1),&
      & TTimerItem("Sparse H0 and S build", 4),&
      & TTimerItem("SCC", 1),&
      & TTimerItem("Poisson", 2),&
      & TTimerItem("Poisson Ewald", 4),&
      & TTimerItem("Poisson bulk read", 4),&
      & TTimerItem("Poisson bulk compute", 4),&
      & TTimerItem("Poisson solution", 4),&
      & TTimerItem("Poisson shifts", 4),&
      & TTimerItem("Poisson charge density build", 4),&
      & TTimerItem("Diagonalisation", 2),&
      & TTimerItem("Sparse to dense", 4),&
      & TTimerItem("Dense to sparse", 4),&
      & TTimerItem("Hybrid Hamiltonian", 4),&
      & TTimerItem("Density matrix creation", 2),&
      & TTimerItem("Energy evaluation", 2),&
      & TTimerItem("Post-SCC processing", 1),&
      & TTimerItem("Eigenvector writing", 2),&
      & TTimerItem("Energy-density matrix creation", 2),&
      & TTimerItem("Force calculation", 2),&
      & TTimerItem("Stress calculation", 2),&
      & TTimerItem("Post-geometry optimisation", 1),&
      & TTimerItem("Electron dynamics initialisation", 2),&
      & TTimerItem("Electron dynamics loop", 2),&
      & TTimerItem("Linear response excitation", 2),&
      & TTimerItem("Linear response setup", 3),&
      & TTimerItem("Linear response coulomb", 4),&
      & TTimerItem("Linear response transition charges", 4),&
      & TTimerItem("Linear response solver", 3),&
      & TTimerItem("Linear response Z vector", 3),&
      & TTimerItem("Linear response gradients", 3),&
      & TTimerItem("Linear response NAC", 3),&
      & TTimerItem("Perturbation response", 2),&
      & TTimerItem("w.r.t. atom coordinates", 3),&
      & TTimerItem("w.r.t. external electric field", 3),&
      & TTimerItem("w.r.t. coords of ext. charges", 3)&
      & ]


  !> Numerical identifiers to distinguish timers, matching labels above
  type :: TGlobalTimersHelper
    integer :: globalInit = 1
    integer :: preSccInit = 2
    integer :: sparseH0S = 3
    integer :: scc = 4
    integer :: poisson = 5
    integer :: poissonEwald = 6
    integer :: poissonBulkRead = 7
    integer :: poissonBulkCalc = 8
    integer :: poissonSoln = 9
    integer :: poissonShifts = 10
    integer :: poissonDensity = 11
    integer :: diagonalization = 12
    integer :: sparseToDense = 13
    integer :: denseToSparse = 14
    integer :: hybridXcH = 15
    integer :: densityMatrix = 16
    integer :: energyEval = 17
    integer :: postScc = 18
    integer :: eigvecWriting = 19
    integer :: energyDensityMatrix = 20
    integer :: forceCalc = 21
    integer :: stressCalc = 22
    integer :: postGeoOpt = 23
    integer :: elecDynInit = 24
    integer :: elecDynLoop = 25
    integer :: lrExcitation = 26
    integer :: lrSetup = 27
    integer :: lrCoulomb = 28
    integer :: lrTransCharges = 29
    integer :: lrSolver = 30
    integer :: lrZVector = 31
    integer :: lrGradients = 32
    integer :: lrNAC = 33
    integer :: perturb = 34
    integer :: perturb_dx = 35
    integer :: perturb_efield = 36
    integer :: perturb_dxMM = 37
  end type TGlobalTimersHelper


  !> Instance of timer labels
  type(TGlobalTimersHelper), parameter :: globalTimers = TGlobalTimersHelper()


contains

  !> Returns an initialized instance.
  subroutine TLocalEnv_init(this, stdOut)

    !> Instance
    type(TLocalEnv), intent(out) :: this

    !> Standard output unit
    integer, intent(in), optional :: stdOut

    if (present(stdOut)) then
      this%stdOut = stdOut
    else
      this%stdOut = globalStdOut
    end if

  end subroutine TLocalEnv_init


  !> Finalizes the environment.
  subroutine TLocalEnv_destruct(this)

    !> Instance
    class(TLocalEnv), intent(inout) :: this

    if (allocated(this%globalTimer)) then
      call this%globalTimer%writeTimings()
    end if

    if (this%stdOut > 0) then
      flush(this%stdOut)
    end if

  end subroutine TLocalEnv_destruct


  !> Returns an initialized instance.
  subroutine TCollectiveEnv_init(this, stdOut)

    !> Instance
    type(TCollectiveEnv), intent(out) :: this

    !> Standard output unit
    integer, intent(in), optional :: stdOut

    call TLocalEnv_init(this%TLocalEnv, stdOut=stdOut)

  end subroutine TCollectiveEnv_init


  !> Finalizes the environment.
  subroutine TCollectiveEnv_destruct(this)

    !> Instance
    class(TCollectiveEnv), intent(inout) :: this

    call this%TLocalEnv%destruct()

    #:if WITH_SCALAPACK
      if (this%blacsInitialised) then
        call TBlacsEnv_final(this%blacs)
        this%blacsInitialised = .false.
      end if
    #:endif

    #:if WITH_MPI
      if (this%mpiInitialised) then
        call TMpiEnv_final(this%mpi)
        this%mpiInitialised = .false.
      end if
    #:endif

  end subroutine TCollectiveEnv_destruct


  !> Gracefully cleans up and shuts down.
  !>
  !> Note: This routine must be collectively called by all processes.
  !>
  subroutine TCollectiveEnv_shutdown(this)

    !> Instance
    class(TCollectiveEnv), intent(inout) :: this

    call this%destruct()
    call shutdown()

  end subroutine TCollectiveEnv_shutdown


  !> Initlaizes the global timer of the environment.
  subroutine TLocalEnv_initGlobalTimer(this, timingLevel, header, unit)

    !> Instance
    class(TLocalEnv), intent(inout) :: this

    !> Timing level up to which timings should be printed (-1 for all)
    integer, intent(in) :: timingLevel

    !> Header of the timing table
    character(*), intent(in) :: header

    !> File unit into which the table should be written
    integer, intent(in) :: unit

    allocate(this%globalTimer)
    call TTimerArray_init(this%globalTimer, globalTimerItems, unit, maxLevel=timingLevel,&
        & header=header)

  end subroutine TLocalEnv_initGlobalTimer



#:if WITH_MPI

  !> Initializes MPI environment.
  subroutine TCollectiveEnv_initMpi(this, nGroup)

    !> Instance
    class(TCollectiveEnv), intent(inout) :: this

    !> Number of process groups to create
    integer, intent(in) :: nGroup

    ! MPI settings
    call TMpiEnv_init(this%mpi, globalMpiComm=globalMpiComm, nGroup=nGroup)
    this%isGlobalLead = this%mpi%isGlobalLead
    this%nGroup = this%mpi%nGroup
    this%myGroup = this%mpi%myGroup
    this%mpiInitialised = .true.

  end subroutine TCollectiveEnv_initMpi

#:endif


#:if WITH_SCALAPACK

  !> Initializes BLACS environment
  subroutine TCollectiveEnv_initBlacs(this, rowBlock, colBlock, nOrb, nAtom, errStatus)

    !> Instance
    class(TCollectiveEnv), intent(inout) :: this

    !> Row block size
    integer, intent(in) :: rowBlock

    !> Column block size
    integer, intent(in) :: colBlock

    !> Nr. of orbitals
    integer, intent(in) :: nOrb

    !> Nr. of atoms
    integer, intent(in) :: nAtom

    !> Operation status, if an error needs to be returned
    type(TStatus), intent(inout) :: errStatus

    call TBlacsEnv_init(this%blacs, this%mpi, rowBlock, colBlock, nOrb, nAtom, errStatus)
    @:PROPAGATE_ERROR(errStatus)
    this%blacsInitialised = .true.

  end subroutine TCollectiveEnv_initBlacs

#:endif


#:if WITH_MAGMA

  !> Initialize GPU environment
  subroutine TLocalEnv_initGpu(this, output)

    !> Instance
    class(TLocalEnv), intent(inout) :: this

    !> Output unit for human readable messages
    integer, intent(in) :: output

    call TGpuEnv_init(this%gpu, output)

  end subroutine TLocalEnv_initGpu

#:endif


end module dftbp_common_environment
