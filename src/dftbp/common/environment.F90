!--------------------------------------------------------------------------------------------------!
!  DFTB+: general package for performing fast atomistic simulations                                !
!  Copyright (C) 2006 - 2026  DFTB+ developers group                                               !
!                                                                                                  !
!  See the LICENSE file for terms of usage and distribution.                                       !
!--------------------------------------------------------------------------------------------------!

#:include 'common.fypp'
#:include 'error.fypp'

!> Contains computing environment settings
module dftbp_common_environment
  use iso_fortran_env, only : globalStdErr => error_unit, globalStdOut => output_unit
  use dftbp_common_accuracy, only : lc
  use dftbp_common_process, only : abortProgram
  use dftbp_common_status, only : TStatus
  use dftbp_common_globaltimers, only : globalTimerItems, globalTimers
  use dftbp_common_timerarray, only : TTimerArray, TTimerArray_init
  use dftbp_io_message, only : error
#:if WITH_MAGMA
  use dftbp_common_gpuenv, only : TGpuEnv, TGpuEnv_init
#:endif
#:if WITH_MPI
  use mpi_f08, only : MPI_Cart_coords, MPI_Cart_create, MPI_Comm, MPI_COMM_WORLD, MPI_Comm_dup,&
      & MPI_Comm_free, MPI_Comm_rank
  use dftbp_common_ownedcomm, only : TOwnedComm, TOwnedComm_init
  use dftbp_common_process, only : isMpiActive, stdErr0
  use dftbp_extlibs_mpifx, only : MPI_THREAD_FUNNELED, mpifx_barrier, mpifx_bcast, mpifx_comm,&
      & mpifx_finalize, mpifx_init_thread
#:endif
#:if WITH_SCALAPACK
  use dftbp_common_blacsenv, only : TBlacsEnv, TBlacsEnv_init
#:endif
  implicit none (type, external)

  private
  public :: TGroupLevel
  public :: TLocalEnv, TLocalEnv_init
  public :: TGroupEnv, TEnvPartition, partitionTypes
  public :: initProgramEnv, destructProgramEnv, initLibraryEnv, destructLibraryEnv
  public :: ensureSerialRun
  public :: globalTimers


  !> Position of the current rank within one level of the process group hierarchy
  !!
  !! The default values are invalid, instances are created by the environment with all components
  !! set explicitly.
  !!
  type :: TGroupLevel

    !> Nr. of sibling groups the parent group was partitioned into
    integer :: nGroups = 0

    !> Index of the group this process belongs to within the parent group (starting with 0)
    integer :: myGroup = -1

    !> Nr. of ranks in the group this process belongs to
    integer :: groupSize = 0

    !> Rank within the group this process belongs to (starting with 0)
    integer :: myRank = -1

    !> Identifies the level uniquely within the environments derived from the same global one
    !!
    !! Rank-local (equal levels may have different ids on different ranks), only used to check
    !! whether two environments on the same rank are related.
    !!
    integer, private :: id = 0

  end type TGroupLevel


  !> Contains the rank-local environment settings.
  !!
  !! "Local" means that the environment only allows rank-local operations (no communication). It
  !! still contains information about the position of the current rank within the process group
  !! hierarchy. The information is read-only and should not be changed from outside. Routines,
  !! which do not carry out any parallel communication, should receive this type, usually extracted
  !! as the TLocalEnv field from a TGroupEnv instance.
  !!
  type :: TLocalEnv

    !> Nr. of sibling groups the parent group of the current level was partitioned into (read-only)
    integer :: nGroups = 0

    !> Index of the own group within the parent group (starting with 0, read-only)
    integer :: myGroup = -1

    !> Nr. of ranks in the own group (read-only)
    integer :: groupSize = 0

    !> Rank within the own group (starting with 0, read-only)
    integer :: myRank = -1

    !> Whether the current rank is the lead (rank 0) of its group (read-only)
    logical :: isGroupLead = .false.

    !> Whether the current rank is the lead (rank 0) of the global level (read-only)
    logical :: isGlobalLead = .false.

    !> Position of the current rank in each level of the process group hierarchy (read-only)
    !!
    !! Ordered from the global level (first element, nGroups = 1, myGroup = 0) to the current level
    !! (last element); a partitioning appends a level, so an index refers to the same level in an
    !! environment and in the environments created from it. The components above mirror the last
    !! element for simpler access.
    !!
    type(TGroupLevel), allocatable :: groupLevels(:)

    !> Global timers (indices in dftbp_common_globaltimers)
    !!
    !! Created (without output) and owned by the first environment (TLocalEnv_init()) and shared by
    !! the environments created from it, so that timings can be recorded at every level. The owner
    !! must outlive the environments sharing it. The output is configured by initGlobalTimer().
    !!
    type(TTimerArray), pointer :: globalTimer => null()

    !> Highest level id used so far (see TGroupLevel)
    !!
    !! Owned and shared the same way as the global timer. As every global environment has its own
    !! counter, its address also identifies the instance the environment belongs to.
    !!
    integer, pointer, private :: levelCounter_ => null()

    !> Whether the instance owns the shared data (global timer, level counter) and must release it
    logical, private :: ownsSharedData_ = .false.

  #:if WITH_MAGMA
    !> Global GPU settings
    type(TGpuEnv) :: gpu
  #:endif

    !> Whether this run uses DFTB+ as a library
    logical :: isLibraryRun = .false.

    !> Standard output unit
    integer :: stdOut = -1

  contains
    procedure :: initGlobalTimer => TLocalEnv_initGlobalTimer
    procedure :: writeTimings => TLocalEnv_writeTimings
    procedure, private :: setLevels_ => TLocalEnv_setLevels_
    procedure, private :: TLocalEnv_assign
    generic :: assignment(=) => TLocalEnv_assign
    final :: TLocalEnv_final
  #:if WITH_MAGMA
    procedure :: initGpu => TLocalEnv_initGpu
  #:endif

  end type TLocalEnv


  !> Contains the environment settings for a group of ranks which might communicate.
  !!
  !! A routine receiving this type can communicate via the communicator of the passed instance
  !! (env%mpi%comm). The BLACS grids are only initialised in the environment they were created.
  !! (The BLACS context is derived from the environments communicator.)
  !!
  !! Instances must not be copied.
  !!
  !! The first (global) instance is created by initProgramEnv() / initLibraryEnv() and released by
  !! destructProgramEnv() / destructLibraryEnv(), all further instances are partitioned
  !! from it (by calling partition()).
  !!
  !! The MPI communicators and BLACS grids are released by the finalizers of their components when
  !! the instance goes out of scope or is deallocated, or explicitly by destruct(). This is
  !! collective: all ranks must release the instance together, and before MPI_Finalize is called.
  !!
  type, extends(TLocalEnv) :: TGroupEnv

  #:if WITH_MPI
    !> Communicator of the level represented by the environment (owned, accessed as mpi%comm)
    type(TOwnedComm) :: mpi
  #:endif
  #:if WITH_SCALAPACK
    !> Global scalapack settings
    type(TBlacsEnv) :: blacs
  #:endif

  contains
    procedure :: partition => TGroupEnv_partition
    procedure :: isChildOf => TGroupEnv_isChildOf
    procedure :: cleanShutdown => TGroupEnv_cleanShutdown
    procedure :: destruct => TGroupEnv_destruct
  #:if WITH_SCALAPACK
    procedure :: initBlacs => TGroupEnv_initBlacs
  #:endif

  end type TGroupEnv


  !> Parts of an environment created by partitioning: the group and the cross environment.
  !!
  !! The two environments are always created together (by partition()) and are complementary: the
  !! group environment contains the ranks of the own group, the cross environment connects the ranks
  !! with the same rank index in all groups (inter-group communicator, transposed layout).
  !!
  !! The components are either both allocated (after partitioning) or both unallocated. Like the
  !! environments, partitions must not be copied, and they must be released on all ranks of the
  !! partitioned environment together (collective finalizers of the components), when going out of
  !! scope or explicitly by destruct().
  !!
  type :: TEnvPartition

    !> Environment of the group the current rank belongs to
    type(TGroupEnv), allocatable :: group

    !> Environment connecting the ranks with the same rank index in all groups
    type(TGroupEnv), allocatable :: cross

  contains
    procedure :: isPartitionOf => TEnvPartition_isPartitionOf
    procedure :: destruct => TEnvPartition_destruct
  end type TEnvPartition


  !> Namespace for the types of partitioning an environment when calling TGroupEnv%partition.
  type :: TPartitionTypesEnum_

    !> Groups are contiguous blocks of the ranks of the partitioned environment
    integer :: contiguous = 1

    !> Groups are the rows of a Cartesian grid laid out by the MPI library (may be topology aware)
    integer :: topological = 2

  end type TPartitionTypesEnum_

  !> Actual values for partitionTypes
  type(TPartitionTypesEnum_), parameter :: partitionTypes = TPartitionTypesEnum_()


  !> Id of the global level, all further levels have higher ids
  integer, parameter :: globalLevelId_ = 1


contains

  !> Initializes the global environment of a program (must be its first statement).
  !!
  !! Returns the first environment, all others are created from it by partitioning. MPI:
  !! initialises MPI, the environment runs on (a duplicate of) MPI_COMM_WORLD, the standard output
  !! of all processes but the lead one is redirected to the null device. Release it with
  !! destructProgramEnv().
  !!
  subroutine initProgramEnv(globalEnv)

    !> Global environment
    type(TGroupEnv), intent(out) :: globalEnv

  #:if WITH_MPI
    call mpifx_init_thread(requiredThreading=MPI_THREAD_FUNNELED)
  #:endif
    call initGlobalEnv_(globalEnv)

  end subroutine initProgramEnv


  !> Destroys the global environment of a program (must be its last statement).
  !!
  !! Releases the resources of the environment (all environments created from it must have been
  !! released before) and finalizes MPI afterwards. Collective over the communicator of the
  !! environment.
  !!
  subroutine destructProgramEnv(globalEnv)

    !> Global environment, default initialised on return
    type(TGroupEnv), intent(inout) :: globalEnv

    call globalEnv%destruct()
  #:if WITH_MPI
    call mpifx_finalize()
  #:endif

  end subroutine destructProgramEnv


  !> Initializes the global environment when DFTB+ is used as a library (API, tests).
  !!
  !! Returns the first environment, all others are created from it by partitioning. MPI: the
  !! caller manages MPI, it must have been initialised before (and is never finalized by DFTB+).
  !! The environment owns a duplicate of the passed communicator (default: MPI_COMM_WORLD), so that
  !! DFTB+ messages are isolated from those of the caller; the standard output of all processes but
  !! the lead one is redirected to the null device. Collective over the passed communicator.
  !! Release it with destructLibraryEnv().
  !!
  subroutine initLibraryEnv(globalEnv, outputUnit, mpiComm, devNull)

    !> Global environment
    type(TGroupEnv), intent(out) :: globalEnv

    !> Customised standard output (default: standard output of the process)
    integer, intent(in), optional :: outputUnit

    !> MPI communicator (Fortran handle) the environment should run on (ignored without MPI)
    integer, intent(in), optional :: mpiComm

    !> Unit of the null device (needed for follow processes to suppress their output)
    integer, intent(in), optional :: devNull

  #:if WITH_MPI
    if (.not. isMpiActive()) then
      write(stdErr0, "(A)") "ERROR: MPI must be initialised before creating a DFTB+ library&
          & environment (programs: use initProgramEnv())"
      error stop
    end if
  #:endif
    call initGlobalEnv_(globalEnv, outputUnit=outputUnit, mpiComm=mpiComm, devNull=devNull)
    globalEnv%isLibraryRun = .true.

  end subroutine initLibraryEnv


  !> Destroys the global environment created by initLibraryEnv().
  !!
  !! Releases the resources of the environment (all environments created from it must have been
  !! released before). MPI is left to the caller. Collective over the communicator of the
  !! environment.
  !!
  subroutine destructLibraryEnv(globalEnv)

    !> Global environment, default initialised on return
    type(TGroupEnv), intent(inout) :: globalEnv

    call globalEnv%destruct()

  end subroutine destructLibraryEnv


  !> Stops the program if it has been started on more than one process.
  !!
  !! Should be called by purely serial programs right after initProgramEnv(). Collective over the
  !! passed environment.
  !!
  subroutine ensureSerialRun(globalEnv)

    !> Global environment
    type(TGroupEnv), intent(in) :: globalEnv

    character(lc) :: msg

    if (globalEnv%nGroups == 1 .and. globalEnv%groupSize == 1) return
    write(msg, "(A,I0,A)") "ERROR! -> This is serial code, but it was invoked on ",&
        & globalEnv%groupSize, " MPI processes"
    call globalEnv%cleanShutdown(msg)

  end subroutine ensureSerialRun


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
    call this%setLevels_([TGroupLevel(nGroups=1, myGroup=0, groupSize=1, myRank=0,&
        & id=globalLevelId_)])
    allocate(this%levelCounter_, source=globalLevelId_)
    allocate(this%globalTimer)
    this%ownsSharedData_ = .true.
    call TTimerArray_init(this%globalTimer, globalTimerItems, this%stdOut, maxLevel=0)

  end subroutine TLocalEnv_init


  !> Releases the shared data (global timer, level counter), if owned by the instance.
  subroutine TLocalEnv_final(this)

    !> Instance
    type(TLocalEnv), intent(inout) :: this

    if (this%ownsSharedData_) deallocate(this%globalTimer, this%levelCounter_)

  end subroutine TLocalEnv_final


  !> Stops with an error, as environments own resources (e.g. the global timer) and must not be
  !! copied.
  subroutine TLocalEnv_assign(lhs, rhs)

    !> Left hand side of the assignment
    class(TLocalEnv), intent(inout) :: lhs

    !> Right hand side of the assignment
    class(TLocalEnv), intent(in) :: rhs

    call error("Internal error: environments must not be copied")

  end subroutine TLocalEnv_assign


  !> Configures the output of the global timer (and resets it).
  !!
  !! The timer is re-initialised in place, so that the environments sharing it keep a valid
  !! reference. Must be called on the environment owning the timer.
  !!
  subroutine TLocalEnv_initGlobalTimer(this, timingLevel, header, unit)

    !> Instance
    class(TLocalEnv), intent(in) :: this

    !> Timing level up to which timings should be printed (-1 for all)
    integer, intent(in) :: timingLevel

    !> Header of the timing table
    character(*), intent(in) :: header

    !> File unit into which the table should be written
    integer, intent(in) :: unit

    @:ASSERT(this%ownsSharedData_)

    call TTimerArray_init(this%globalTimer, globalTimerItems, unit, maxLevel=timingLevel,&
        & header=header)

  end subroutine TLocalEnv_initGlobalTimer


  !> Writes the timings of the global timer (if initialised) and flushes standard output.
  subroutine TLocalEnv_writeTimings(this)

    !> Instance
    class(TLocalEnv), intent(in) :: this

    if (associated(this%globalTimer)) then
      call this%globalTimer%writeTimings()
    end if

    if (this%stdOut > 0) then
      flush(this%stdOut)
    end if

  end subroutine TLocalEnv_writeTimings


  !> Sets the position data of all levels and the position components derived from it.
  !!
  !! All changes of the position data must go through this routine, so that the position components
  !! stay consistent with groupLevels.
  !!
  subroutine TLocalEnv_setLevels_(this, levels)

    !> Instance
    class(TLocalEnv), intent(inout) :: this

    !> Position data, global level first, current level last
    type(TGroupLevel), intent(in) :: levels(:)

    @:ASSERT(size(levels) > 0)

    this%groupLevels = levels
    associate (current => levels(size(levels)))
      this%nGroups = current%nGroups
      this%myGroup = current%myGroup
      this%groupSize = current%groupSize
      this%myRank = current%myRank
      this%isGroupLead = current%myRank == 0
    end associate
    this%isGlobalLead = levels(1)%myRank == 0

  end subroutine TLocalEnv_setLevels_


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


  !> Returns an initialized instance (usually called indirectly via initProgramEnv/initLibraryEnv)
  !!
  !! MPI: the instance owns a duplicate of the passed communicator (default: MPI_COMM_WORLD). MPI
  !! must have been initialised. Collective over the passed communicator.
  !!
  subroutine TGroupEnv_init(this, stdOut, mpiComm)

    !> Instance
    type(TGroupEnv), intent(out) :: this

    !> Standard output unit
    integer, intent(in), optional :: stdOut

    !> MPI communicator (Fortran handle) the instance should run on (ignored without MPI)
    integer, intent(in), optional :: mpiComm

  #:if WITH_MPI
    type(mpifx_comm) :: comm
    type(MPI_Comm) :: inComm, dupComm
  #:endif

    call TLocalEnv_init(this%TLocalEnv, stdOut=stdOut)

  #:if WITH_MPI
    if (present(mpiComm)) then
      inComm%mpi_val = mpiComm
    else
      inComm = MPI_COMM_WORLD
    end if
    call MPI_Comm_dup(inComm, dupComm)
    call comm%init(dupComm)
    call TOwnedComm_init(this%mpi, comm)
    call this%setLevels_([TGroupLevel(nGroups=1, myGroup=0, groupSize=comm%size,&
        & myRank=comm%rank, id=globalLevelId_)])
  #:endif

  end subroutine TGroupEnv_init


  !> Releases the resources of the instance (communicator, BLACS grids, owned global timer).
  !!
  !! The instance is finalized on entry (intent(out)) and is default initialised on return; calling
  !! it again, or the finalizer running afterwards, has no effect. Collective over the communicator
  !! of the instance. Anything still using its communicator (e.g. solver handles, BLACS-distributed
  !! data) must have been destroyed before, and so should all environments created from it (they
  !! share its global timer).
  !!
  subroutine TGroupEnv_destruct(this)

    !> Instance, default initialised on return
    class(TGroupEnv), intent(out) :: this

  end subroutine TGroupEnv_destruct


  !> Partitions the ranks of the current level into groups.
  !!
  !! Collective over the communicator of the instance. The instance stays unchanged and valid.
  !! Example (groupSize of the instance = 6, nGroups = 2):
  !!
  !!   rank in instance:        0 1 2 3 4 5
  !!   envPart%group: myGroup   0 0 0 1 1 1   (contiguous blocks of ranks)
  !!                  myRank    0 1 2 0 1 2
  !!   envPart%cross: myGroup   0 1 2 0 1 2   (= rank within the group)
  !!                  myRank    0 0 0 1 1 1   (= group index)
  !!
  !! The cross environment connects the ranks with the same myRank in all groups. Typical use:
  !! groups process different k-points/spins, summing over the cross environment combines matching
  !! (local) blocks of all groups.
  !!
  !! With partitionTypes%topological the MPI library lays out an nGroups x groupSize
  !! Cartesian grid (with reordering allowed, e.g. to keep the ranks of a group on one node) and the
  !! groups are its rows. The rows and columns are relabelled by a cyclic shift, so that the lead
  !! rank of the instance is the lead of group 0 and of its cross environment.
  !!
  !! The groups are the rows (first coordinate) of the grid. As MPI numbers Cartesian grids in
  !! row-major order, the members of a group are neighbouring ranks of the grid, so that the
  !! communication-heavy group level (e.g. ScaLAPACK) is kept local, while the cross level (mainly
  !! reductions) spans the nodes. Without reordering by the MPI library the topological
  !! partitioning is therefore identical to the contiguous one.
  !!
  subroutine TGroupEnv_partition(this, nGroups, envPart, partitionType)

    !> Instance
    class(TGroupEnv), intent(in) :: this

    !> Number of groups to create (must divide the number of ranks of the instance)
    integer, intent(in) :: nGroups

    !> Partition of the instance into the group and the cross environment
    type(TEnvPartition), intent(out) :: envPart

    !> Type of the partitioning (partitionTypes%contiguous (default) or partitionTypes%topological)
    integer, intent(in), optional :: partitionType

    type(TGroupLevel) :: groupLevel, crossLevel
    integer :: groupSize, myGroup, myRank, partitionType_
  #:if WITH_MPI
    type(mpifx_comm) :: newComm
  #:endif

    @:ASSERT(allocated(this%groupLevels))

    partitionType_ = partitionTypes%contiguous
    if (present(partitionType)) partitionType_ = partitionType
    call checkGroupLayout_(nGroups, this%groupSize)
    groupSize = this%groupSize / nGroups
    select case (partitionType_)
    case (partitionTypes%contiguous)
      myGroup = this%myRank / groupSize
      myRank = mod(this%myRank, groupSize)
    case (partitionTypes%topological)
      call getTopologyPosition_(this, nGroups, groupSize, myGroup, myRank)
    case default
      call error("Internal error: invalid type for partitioning an environment")
    end select

    ! The cross level has the transposed layout. Its id directly follows the one of the group level
    ! (TEnvPartition_isPartitionOf() relies on it).
    groupLevel = TGroupLevel(nGroups=nGroups, myGroup=myGroup, groupSize=groupSize, myRank=myRank,&
        & id=this%levelCounter_ + 1)
    crossLevel = TGroupLevel(nGroups=groupSize, myGroup=myRank, groupSize=nGroups, myRank=myGroup,&
        & id=this%levelCounter_ + 2)
    this%levelCounter_ = this%levelCounter_ + 2

    allocate(envPart%group, envPart%cross)
    call initChild_(this, groupLevel, envPart%group)
    call initChild_(this, crossLevel, envPart%cross)
  #:if WITH_MPI
    call this%mpi%comm%split(groupLevel%myGroup, groupLevel%myRank, newComm)
    call attachComm_(envPart%group, newComm)
    call this%mpi%comm%split(groupLevel%myRank, groupLevel%myGroup, newComm)
    call attachComm_(envPart%cross, newComm)
  #:endif

  end subroutine TGroupEnv_partition


  !> Whether the instance was created by partitioning a given environment (for consistency checks).
  !!
  !! True if the instance is exactly one level below env. This holds for the group and the cross
  !! environments of all partitions of env, but not for those of other environments, even if they
  !! have the same layout.
  !!
  pure function TGroupEnv_isChildOf(this, env) result(isChild)

    !> Instance
    class(TGroupEnv), intent(in) :: this

    !> Environment the instance should have been created from
    class(TLocalEnv), intent(in) :: env

    !> Whether the instance is a child of env
    logical :: isChild

    integer :: nLevel

    isChild = allocated(this%groupLevels) .and. allocated(env%groupLevels)
    if (.not. isChild) return
    ! Level ids are only unique among the environments sharing the same counter
    isChild = associated(this%levelCounter_, env%levelCounter_)
    if (.not. isChild) return
    nLevel = size(env%groupLevels)
    isChild = size(this%groupLevels) == nLevel + 1
    if (.not. isChild) return
    isChild = this%groupLevels(nLevel)%id == env%groupLevels(nLevel)%id

  end function TGroupEnv_isChildOf


  !> Prints a message and stops the code cleanly.
  !!
  !! Collective over the communicator of the instance: all its ranks must call it, so that the
  !! message is written before the program stops.
  !!
  subroutine TGroupEnv_cleanShutdown(this, message)

    !> Instance
    class(TGroupEnv), intent(in) :: this

    !> Shutdown message
    character(*), intent(in) :: message

    write(this%stdOut, '(A)') trim(message)
    flush(this%stdOut)
  #:if WITH_MPI
    call mpifx_barrier(this%mpi%comm)
  #:endif
    call abortProgram()

  end subroutine TGroupEnv_cleanShutdown


#:if WITH_SCALAPACK

  !> Initializes the BLACS grids on the ranks of the instance (collective over its communicator).
  !!
  !! The grids are owned by the instance. They are usually initialised in the group environment.
  !!
  subroutine TGroupEnv_initBlacs(this, rowBlock, colBlock, nOrb, nAtom, errStatus)

    !> Instance
    class(TGroupEnv), intent(inout) :: this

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

    call TBlacsEnv_init(this%blacs, this%mpi%comm, rowBlock, colBlock, nOrb, nAtom, errStatus)
    @:PROPAGATE_ERROR(errStatus)

  end subroutine TGroupEnv_initBlacs

#:endif


  !> Whether the instance is a partition of a given environment (for consistency checks).
  !!
  !! True if both components are allocated, are children of env and were created together by the
  !! same partitioning.
  !!
  pure function TEnvPartition_isPartitionOf(this, env) result(isPartition)

    !> Instance
    class(TEnvPartition), intent(in) :: this

    !> Environment the instance should have been created from
    class(TLocalEnv), intent(in) :: env

    !> Whether the instance is a partition of env
    logical :: isPartition

    integer :: nLevel

    isPartition = allocated(this%group) .and. allocated(this%cross)
    if (.not. isPartition) return
    isPartition = this%group%isChildOf(env) .and. this%cross%isChildOf(env)
    if (.not. isPartition) return
    nLevel = size(env%groupLevels)
    isPartition = this%cross%groupLevels(nLevel + 1)%id&
        & == this%group%groupLevels(nLevel + 1)%id + 1

  end function TEnvPartition_isPartitionOf


  !> Releases the environments of the partition (see TGroupEnv%destruct()).
  !!
  !! The components are released in a fixed order (cross environment first) and are unallocated
  !! on return; calling it again has no effect. Collective over the communicator of the
  !! partitioned environment.
  !!
  subroutine TEnvPartition_destruct(this)

    !> Instance, components unallocated on return
    class(TEnvPartition), intent(inout) :: this

    if (allocated(this%cross)) then
      call this%cross%destruct()
      deallocate(this%cross)
    end if
    if (allocated(this%group)) then
      call this%group%destruct()
      deallocate(this%group)
    end if

  end subroutine TEnvPartition_destruct


  !> Helper routine initializing the global environment.
  subroutine initGlobalEnv_(globalEnv, outputUnit, mpiComm, devNull)

    !> Global environment
    type(TGroupEnv), intent(out) :: globalEnv

    !> Customised standard output (default: standard output of the process)
    integer, intent(in), optional :: outputUnit

    !> MPI communicator (Fortran handle) the environment should run on (ignored without MPI)
    integer, intent(in), optional :: mpiComm

    !> Unit of the null device (needed for follow processes to suppress their output)
    integer, intent(in), optional :: devNull

    integer :: stdOut

    if (present(outputUnit)) then
      stdOut = outputUnit
    else
      stdOut = globalStdOut
    end if
    call TGroupEnv_init(globalEnv, stdOut=stdOut, mpiComm=mpiComm)

  #:if WITH_MPI
    if (.not. globalEnv%isGlobalLead) then
      if (present(devNull)) then
        globalEnv%stdOut = devNull
      else
        open(newunit=globalEnv%stdOut, file="/dev/null", action="write")
      end if
    end if
  #:endif

  end subroutine initGlobalEnv_


  !> Position of the current rank in an nGroups x groupSize grid laid out by the MPI library.
  !!
  !! The Cartesian communicator only serves to obtain the layout and is freed again. Rows and
  !! columns are relabelled by a cyclic shift, so that the lead rank of the instance gets the
  !! position (0, 0). The shift keeps all neighbour relations of the grid except at the wrap-around.
  !! Collective over the communicator of the instance.
  !!
  subroutine getTopologyPosition_(this, nGroups, groupSize, myGroup, myRank)

    !> Instance
    class(TGroupEnv), intent(in) :: this

    !> Number of groups (rows of the grid)
    integer, intent(in) :: nGroups

    !> Number of ranks per group (columns of the grid)
    integer, intent(in) :: groupSize

    !> Group index of the current rank (row)
    integer, intent(out) :: myGroup

    !> Rank of the current rank within its group (column)
    integer, intent(out) :: myRank

  #:if WITH_MPI
    type(MPI_Comm) :: cartComm
    integer :: cartRank, coords(2), leadCoords(2)

    call MPI_Cart_create(this%mpi%comm%comm, 2, [nGroups, groupSize], [.false., .false.], .true.,&
        & cartComm)
    call MPI_Comm_rank(cartComm, cartRank)
    call MPI_Cart_coords(cartComm, cartRank, 2, coords)
    call MPI_Comm_free(cartComm)
    leadCoords(:) = coords
    call mpifx_bcast(this%mpi%comm, leadCoords)
    coords(:) = modulo(coords - leadCoords, [nGroups, groupSize])
    myGroup = coords(1)
    myRank = coords(2)
  #:else
    @:ASSERT(nGroups == 1 .and. groupSize == 1)
    myGroup = 0
    myRank = 0
  #:endif

  end subroutine getTopologyPosition_


  !> Initializes an environment created by partitioning a parent one.
  !!
  !! The child gets the position data of the parent plus the new level. It shares the global timer
  !! and the level counter of the parent and has no BLACS grids. With MPI, the communicator of the
  !! new level must be attached afterwards (attachComm_()).
  !!
  subroutine initChild_(parent, level, child)

    !> Parent environment
    class(TGroupEnv), intent(in) :: parent

    !> Position of the current rank in the new level
    type(TGroupLevel), intent(in) :: level

    !> Child environment
    type(TGroupEnv), intent(out) :: child

    child%stdOut = parent%stdOut
    child%globalTimer => parent%globalTimer
    child%levelCounter_ => parent%levelCounter_
    child%isLibraryRun = parent%isLibraryRun
  #:if WITH_MAGMA
    child%gpu = parent%gpu
  #:endif
    call child%setLevels_([parent%groupLevels, level])

  end subroutine initChild_


#:if WITH_MPI

  !> Attaches the communicator of its current level to an environment created by initChild_().
  !!
  !! Stops with an error, if the communicator does not match the position data of the level.
  !!
  subroutine attachComm_(child, comm)

    !> Child environment
    type(TGroupEnv), intent(inout) :: child

    !> Communicator of the current level of the child (ownership is transferred to the child)
    type(mpifx_comm), intent(in) :: comm

    if (comm%size /= child%groupSize .or. comm%rank /= child%myRank) then
      call error("Internal error: communicator does not match the position data of the new level")
    end if
    call TOwnedComm_init(child%mpi, comm)

  end subroutine attachComm_

#:endif


  !> Stops with an error if the ranks can not be partitioned into the given number of groups.
  subroutine checkGroupLayout_(nGroups, nRanks)

    !> Number of groups to create
    integer, intent(in) :: nGroups

    !> Number of ranks to partition
    integer, intent(in) :: nRanks

    character(lc) :: msg

    if (nGroups < 1 .or. mod(nRanks, nGroups) /= 0) then
      write(msg, "(A,I0,A,I0,A)") "Number of groups (", nGroups,&
          & ") not compatible with number of processes (", nRanks, ")"
      call error(msg)
    end if

  end subroutine checkGroupLayout_

end module dftbp_common_environment
