!--------------------------------------------------------------------------------------------------!
!  DFTB+: general package for performing fast atomistic simulations                                !
!  Copyright (C) 2006 - 2026  DFTB+ developers group                                               !
!                                                                                                  !
!  See the LICENSE file for terms of usage and distribution.                                       !
!--------------------------------------------------------------------------------------------------!

#:include "common.fypp"
#:include "fortuno_mpi.fypp"

module test_mpi_environment
  use mpi_f08, only : MPI_COMM_WORLD
  use fortuno_mpi, only : test_list
  use dftbp_common_environment, only : destructLibraryEnv, initLibraryEnv, partitionTypes,&
      & TEnvPartition, TGroupEnv, TGroupLevel
  use dftbp_common_status, only : TStatus
  use dftbp_extlibs_mpifx, only : mpifx_allreduce, MPI_SUM
  $:FORTUNO_MPI_IMPORTS()
  implicit none (type, external)

  private
  public :: tests

contains


  !! Notes:
  !! * Every test uses a number of groups (2 if possible) dividing the number of ranks, so that the
  !!   tests work with any nr. of MPI processes.
  !! * The environments are local variables, so they are finalized (collectively) when the test
  !!   procedure returns, before Fortuno calls MPI_Finalize.


  $:TEST("globalEnv")
    type(TGroupEnv) :: env
    integer :: worldRank, worldSize

    call initLibraryEnv_(env, worldRank, worldSize)

    @:CHECK(size(env%groupLevels) == 1)
    @:CHECK(env%nGroups == 1)
    @:CHECK(env%myGroup == 0)
    @:CHECK(env%groupSize == worldSize)
    @:CHECK(env%myRank == worldRank)
    @:CHECK(env%isGroupLead .eqv. (worldRank == 0))
    @:CHECK(env%isGlobalLead .eqv. (worldRank == 0))
    @:CHECK(env%mpi%comm%size == worldSize)
    @:CHECK(env%mpi%comm%rank == worldRank)
  $:END_TEST()


  $:TEST("instanceComm")
    use mpi_f08, only : MPI_Comm, MPI_Comm_free, MPI_Comm_split
    type(TGroupEnv) :: env
    type(MPI_Comm) :: instanceComm
    integer :: worldRank, worldSize, nInstances, instanceSize

    call getWorldPosition_(worldRank, worldSize)
    ! Two instances on separate halves of the ranks (if possible)
    nInstances = getNGroups_(worldSize)
    instanceSize = worldSize / nInstances
    call MPI_Comm_split(MPI_COMM_WORLD, worldRank / instanceSize, worldRank, instanceComm)
    call initLibraryEnv(env, mpiComm=instanceComm%mpi_val)

    ! Position data is set by the initialisation already
    @:CHECK(env%groupSize == instanceSize)
    @:CHECK(env%myRank == mod(worldRank, instanceSize))
    @:CHECK(env%isGlobalLead .eqv. (mod(worldRank, instanceSize) == 0))

    ! The rank order of the passed communicator is kept
    @:CHECK(env%mpi%comm%size == instanceSize)
    @:CHECK(env%mpi%comm%rank == mod(worldRank, instanceSize))

    call MPI_Comm_free(instanceComm)
  $:END_TEST()


  $:TEST("partition")
    type(TGroupEnv) :: env
    type(TEnvPartition) :: envPart
    integer :: worldRank, worldSize, nGroups

    call initLibraryEnv_(env, worldRank, worldSize)
    nGroups = getNGroups_(worldSize)
    call env%partition(nGroups, envPart)

    call checkPartitioning_(env, envPart, nGroups)
    ! The origina environment must remain unchanged
    @:CHECK(size(env%groupLevels) == 1)
    @:CHECK(env%mpi%comm%size == worldSize)
    @:CHECK(env%mpi%comm%rank == worldRank)
  $:END_TEST()


  $:TEST("repartition")
    type(TGroupEnv) :: env
    type(TEnvPartition) :: envPart
    integer :: worldRank, worldSize

    call initLibraryEnv_(env, worldRank, worldSize)
    call env%partition(getNGroups_(worldSize), envPart)
    ! The previous partition is released on entry
    call env%partition(1, envPart)

    call checkPartitioning_(env, envPart, 1)
  $:END_TEST()


  $:TEST("isPartitionOf")
    type(TGroupEnv) :: env
    type(TEnvPartition) :: envPart, subPart
    integer :: worldRank, worldSize

    call initLibraryEnv_(env, worldRank, worldSize)
    @:CHECK(.not. envPart%isPartitionOf(env))

    call env%partition(getNGroups_(worldSize), envPart)
    call envPart%group%partition(1, subPart)

    @:CHECK(subPart%isPartitionOf(envPart%group))
    @:CHECK(.not. subPart%isPartitionOf(env))
    @:CHECK(.not. envPart%isPartitionOf(envPart%group))
  $:END_TEST()


  $:TEST("isChildOf")
    type(TGroupEnv) :: env
    type(TEnvPartition) :: envPart, subPart
    integer :: worldRank, worldSize

    call initLibraryEnv_(env, worldRank, worldSize)
    call env%partition(getNGroups_(worldSize), envPart)
    call envPart%group%partition(1, subPart)

    @:CHECK(envPart%group%isChildOf(env))
    @:CHECK(envPart%cross%isChildOf(env))
    @:CHECK(subPart%group%isChildOf(envPart%group))
    @:CHECK(subPart%cross%isChildOf(envPart%group))

    ! Neither the environment itself, nor its parent or grandchildren are children
    @:CHECK(.not. env%isChildOf(env))
    @:CHECK(.not. env%isChildOf(envPart%group))
    @:CHECK(.not. subPart%group%isChildOf(env))
  $:END_TEST()


  $:TEST("equalLayoutParents")
    type(TGroupEnv) :: env
    type(TEnvPartition) :: envPart1, envPart2, subPart
    integer :: worldRank, worldSize, nGroups

    call initLibraryEnv_(env, worldRank, worldSize)
    nGroups = getNGroups_(worldSize)
    call env%partition(nGroups, envPart1)
    call env%partition(nGroups, envPart2)
    call envPart1%group%partition(1, subPart)

    ! Only the partitioned environment is the parent, not the one with the same layout
    @:CHECK(subPart%group%isChildOf(envPart1%group))
    @:CHECK(.not. subPart%group%isChildOf(envPart2%group))
  $:END_TEST()


  $:TEST("mixedPartition")
    type(TGroupEnv) :: env
    type(TEnvPartition) :: envPart1, envPart2, mixedPart
    integer :: worldRank, worldSize, nGroups

    call initLibraryEnv_(env, worldRank, worldSize)
    nGroups = getNGroups_(worldSize)
    call env%partition(nGroups, envPart1)
    call env%partition(nGroups, envPart2)
    @:CHECK(envPart1%isPartitionOf(env))
    @:CHECK(envPart2%isPartitionOf(env))

    ! Group and cross environments from different partitionings do not form a partition
    call move_alloc(envPart1%group, mixedPart%group)
    call move_alloc(envPart2%cross, mixedPart%cross)
    @:CHECK(mixedPart%group%isChildOf(env))
    @:CHECK(mixedPart%cross%isChildOf(env))
    @:CHECK(.not. mixedPart%isPartitionOf(env))
  $:END_TEST()


  $:TEST("separateInstances")
    type(TGroupEnv) :: env1, env2
    type(TEnvPartition) :: envPart1, envPart2
    integer :: worldRank, worldSize, nGroups

    call initLibraryEnv_(env1, worldRank, worldSize)
    call initLibraryEnv_(env2, worldRank, worldSize)
    nGroups = getNGroups_(worldSize)
    call env1%partition(nGroups, envPart1)
    call env2%partition(nGroups, envPart2)

    @:CHECK(envPart1%isPartitionOf(env1))
    @:CHECK(envPart2%isPartitionOf(env2))
    @:CHECK(.not. envPart1%isPartitionOf(env2))
    @:CHECK(.not. envPart2%isPartitionOf(env1))
    @:CHECK(.not. envPart1%group%isChildOf(env2))
    @:CHECK(.not. envPart2%cross%isChildOf(env1))
  $:END_TEST()


  $:TEST("sharedTimer")
    type(TGroupEnv) :: env
    type(TEnvPartition) :: envPart
    integer :: worldRank, worldSize

    call initLibraryEnv_(env, worldRank, worldSize)
    call env%initGlobalTimer(-1, "Test timings", env%stdOut)
    call env%partition(getNGroups_(worldSize), envPart)

    ! Environments split from env share its timer (released only by env)
    @:CHECK(associated(env%globalTimer))
    @:CHECK(associated(envPart%group%globalTimer, env%globalTimer))
    @:CHECK(associated(envPart%cross%globalTimer, env%globalTimer))
  $:END_TEST()


  $:TEST("nestedPartition")
    type(TGroupEnv) :: env
    type(TEnvPartition) :: envPart, subPart
    integer :: worldRank, worldSize, nGroups, nSubGroups

    call initLibraryEnv_(env, worldRank, worldSize)
    nGroups = getNGroups_(worldSize)
    call env%partition(nGroups, envPart)
    nSubGroups = envPart%group%groupSize
    call envPart%group%partition(nSubGroups, subPart)

    associate (groupEnv => envPart%group, subGroupEnv => subPart%group)

    @:CHECK(size(subGroupEnv%groupLevels) == 3)
    @:CHECK(all(isSameLevel_(subGroupEnv%groupLevels(1:2), groupEnv%groupLevels)))
    @:CHECK(subGroupEnv%nGroups == nSubGroups)
    @:CHECK(subGroupEnv%myGroup == groupEnv%myRank)
    @:CHECK(subGroupEnv%groupSize == 1)
    @:CHECK(subGroupEnv%myRank == 0)
    @:CHECK(subGroupEnv%isGroupLead)
    @:CHECK(subGroupEnv%isGlobalLead .eqv. (worldRank == 0))
    @:CHECK(subGroupEnv%mpi%comm%size == 1)
    end associate
  $:END_TEST()


  $:TEST("destructLibraryEnv")
    use dftbp_common_process, only : isMpiActive
    type(TGroupEnv) :: env
    integer :: worldRank, worldSize

    call initLibraryEnv_(env, worldRank, worldSize)
    call env%initGlobalTimer(-1, "Test timings", env%stdOut)
    call destructLibraryEnv(env)

    ! Released and default initialised, MPI is left to the caller
    @:CHECK(.not. allocated(env%groupLevels))
    @:CHECK(.not. associated(env%globalTimer))
    ! Position data is invalid, so that the released instance can not pass as a valid environment
    @:CHECK(env%nGroups == 0 .and. env%groupSize == 0 .and. env%myRank == -1)
    @:CHECK(.not. (env%isGroupLead .or. env%isGlobalLead))
    @:CHECK(isMpiActive())
  $:END_TEST()


  $:TEST("destruct")
    type(TGroupEnv) :: env
    type(TEnvPartition) :: envPart
    integer :: worldRank, worldSize
  #:if WITH_SCALAPACK
    type(TStatus) :: errStatus
  #:endif

    call initLibraryEnv_(env, worldRank, worldSize)
    call env%initGlobalTimer(-1, "Test timings", env%stdOut)
    call env%partition(getNGroups_(worldSize), envPart)
  #:if WITH_SCALAPACK
    call envPart%group%initBlacs(2, 2, 16, 8, errStatus)
    @:CHECK(.not. errStatus%hasError())
  #:endif

    ! Split environments first (they share the timer of env), then env itself. A component released
    ! separately and repeated calls must be handled (no double release).
    call envPart%group%destruct()
    call envPart%destruct()
    call envPart%destruct()
    call env%destruct()
    call env%destruct()

    @:CHECK(.not. allocated(envPart%group))
    @:CHECK(.not. allocated(envPart%cross))
    @:CHECK(.not. envPart%isPartitionOf(env))
    @:CHECK(.not. allocated(env%groupLevels))
    @:CHECK(.not. associated(env%globalTimer))
    ! The finalizers running at the end of the test must not release anything again
  $:END_TEST()


  $:TEST("partitionTopological")
    type(TGroupEnv) :: env
    type(TEnvPartition) :: envPart
    integer :: worldRank, worldSize, nGroups, groupSize, rankSum(2)
    integer, allocatable :: occupation(:), occupationSum(:)

    call initLibraryEnv_(env, worldRank, worldSize)
    nGroups = getNGroups_(worldSize)
    groupSize = worldSize / nGroups
    call env%partition(nGroups, envPart, partitionType=partitionTypes%topological)

    @:CHECK(envPart%isPartitionOf(env))
    ! The split environment is unchanged
    @:CHECK(env%mpi%comm%size == worldSize)
    @:CHECK(env%mpi%comm%rank == worldRank)
    ! Lead of env leads group 0 and its cross environment (checks are collective in Fortuno)
    @:CHECK(.not. env%isGlobalLead .or. envPart%group%myGroup == 0)
    @:CHECK(.not. env%isGlobalLead .or. envPart%group%isGroupLead)
    @:CHECK(.not. env%isGlobalLead .or. envPart%cross%isGroupLead)
    ! Every position of the grid is taken by exactly one rank
    allocate(occupation(0 : worldSize - 1), source=0)
    allocate(occupationSum(0 : worldSize - 1))
    occupation(envPart%group%myGroup * groupSize + envPart%group%myRank) = 1
    call mpifx_allreduce(env%mpi%comm, occupation, occupationSum, MPI_SUM)
    @:CHECK(all(occupationSum == 1))
    ! All ranks of a group have the same group index (zero variance)
    call mpifx_allreduce(envPart%group%mpi%comm,&
        & [envPart%group%myGroup, envPart%group%myGroup**2], rankSum, MPI_SUM)
    @:CHECK(rankSum(1) == groupSize * envPart%group%myGroup)
    @:CHECK(rankSum(2) == groupSize * envPart%group%myGroup**2)
  $:END_TEST()


#:if WITH_TRANSPORT

  $:TEST("negfGridComms")
    use dftbp_extlibs_mpifx, only : mpifx_comm
    use dftbp_extlibs_negf, only : TNegf
    use dftbp_transport_negfint, only : setNegfGridComms
    type(TGroupEnv) :: env
    type(TEnvPartition) :: envPart
    type(TNegf) :: negf
    type(mpifx_comm) :: cartComm
    type(TStatus) :: errStatus
    integer :: worldRank, worldSize
    integer :: iType
    integer, parameter :: types(2) = [partitionTypes%contiguous, partitionTypes%topological]

    call initLibraryEnv_(env, worldRank, worldSize)
    do iType = 1, size(types)
      call env%partition(getNGroups_(worldSize), envPart, partitionType=types(iType))
      call setNegfGridComms(negf, env%mpi%comm, envPart%group%mpi%comm, envPart%cross%mpi%comm,&
          & cartComm, errStatus)
      @:CHECK(.not. errStatus%hasError())
      @:CHECK(cartComm%size == worldSize)
      call cartComm%free()
    end do
  $:END_TEST()


  $:TEST("negfGridCommsMismatch")
    use dftbp_extlibs_mpifx, only : mpifx_comm
    use dftbp_extlibs_negf, only : TNegf
    use dftbp_transport_negfint, only : setNegfGridComms
    type(TGroupEnv) :: env
    type(TEnvPartition) :: envPart
    type(TNegf) :: negf
    type(mpifx_comm) :: cartComm
    type(TStatus) :: errStatus
    integer :: worldRank, worldSize

    call initLibraryEnv_(env, worldRank, worldSize)
    if (worldSize < 2) return
    call env%partition(getNGroups_(worldSize), envPart)
    ! Group communicator twice: not a partition, must be detected on all ranks
    call setNegfGridComms(negf, env%mpi%comm, envPart%group%mpi%comm, envPart%group%mpi%comm,&
        & cartComm, errStatus)
    @:CHECK(errStatus%hasError())
  $:END_TEST()

#:endif


#:if WITH_SCALAPACK

  $:TEST("blacsGrids")
    type(TGroupEnv) :: env
    type(TEnvPartition) :: envPart
    type(TStatus) :: errStatus
    integer :: worldRank, worldSize, nGroups

    call initLibraryEnv_(env, worldRank, worldSize)
    nGroups = getNGroups_(worldSize)
    call env%partition(nGroups, envPart)
    call envPart%group%initBlacs(2, 2, 16, 8, errStatus)
    @:CHECK(.not. errStatus%hasError())

    ! Orbital grid spans all ranks of the group
    associate (groupEnv => envPart%group)
      @:CHECK(groupEnv%blacs%orbitalGrid%nproc == groupEnv%groupSize)
      @:CHECK(groupEnv%blacs%orbitalGrid%iproc == groupEnv%myRank)
      @:CHECK(groupEnv%blacs%orbitalGrid%lead .eqv. groupEnv%isGroupLead)
    end associate
  $:END_TEST()

#:endif


  !> Checks the position data and the communicators of a partition of env.
  subroutine checkPartitioning_(env, envPart, nGroups)
    type(TGroupEnv), intent(in) :: env
    type(TEnvPartition), intent(in) :: envPart
    integer, intent(in) :: nGroups

    integer :: groupSize, myGroup, myRank, rankSum

    groupSize = env%groupSize / nGroups
    myGroup = env%myRank / groupSize
    myRank = mod(env%myRank, groupSize)

    @:CHECK(envPart%isPartitionOf(env))

    associate (groupEnv => envPart%group, crossEnv => envPart%cross)

      ! Group environment: contiguous blocks of ranks
      @:CHECK(size(groupEnv%groupLevels) == size(env%groupLevels) + 1)
      @:CHECK(all(isSameLevel_(groupEnv%groupLevels(1 : size(env%groupLevels)), env%groupLevels)))
      @:CHECK(groupEnv%nGroups == nGroups)
      @:CHECK(groupEnv%myGroup == myGroup)
      @:CHECK(groupEnv%groupSize == groupSize)
      @:CHECK(groupEnv%myRank == myRank)
      @:CHECK(groupEnv%isGroupLead .eqv. (myRank == 0))
      @:CHECK(groupEnv%isGlobalLead .eqv. env%isGlobalLead)
      @:CHECK(groupEnv%mpi%comm%size == groupSize)
      @:CHECK(groupEnv%mpi%comm%rank == myRank)
      ! Members of the group: ranks myGroup * groupSize ... (myGroup + 1) * groupSize - 1
      call mpifx_allreduce(groupEnv%mpi%comm, env%myRank, rankSum, MPI_SUM)
      @:CHECK(rankSum == myGroup * groupSize * groupSize + groupSize * (groupSize - 1) / 2)

      ! Cross environment: transposed split
      @:CHECK(size(crossEnv%groupLevels) == size(env%groupLevels) + 1)
      @:CHECK(crossEnv%nGroups == groupSize)
      @:CHECK(crossEnv%myGroup == myRank)
      @:CHECK(crossEnv%groupSize == nGroups)
      @:CHECK(crossEnv%myRank == myGroup)
      @:CHECK(crossEnv%mpi%comm%size == nGroups)
      @:CHECK(crossEnv%mpi%comm%rank == myGroup)
      ! Members of the cross group: rank myRank of every group
      call mpifx_allreduce(crossEnv%mpi%comm, env%myRank, rankSum, MPI_SUM)
      @:CHECK(rankSum == groupSize * nGroups * (nGroups - 1) / 2 + nGroups * myRank)

    end associate

  end subroutine checkPartitioning_


  !> Initializes the global environment on top of the MPI environment initialized by Fortuno.
  subroutine initLibraryEnv_(env, worldRank, worldSize)
    type(TGroupEnv), intent(out) :: env
    integer, intent(out) :: worldRank, worldSize

    call initLibraryEnv(env, mpiComm=MPI_COMM_WORLD%mpi_val)
    call getWorldPosition_(worldRank, worldSize)

  end subroutine initLibraryEnv_


  !> Rank and size of MPI_COMM_WORLD
  subroutine getWorldPosition_(rank, nRanks)
    use mpi_f08, only : MPI_Comm_rank, MPI_Comm_size
    integer, intent(out) :: rank, nRanks

    call MPI_Comm_rank(MPI_COMM_WORLD, rank)
    call MPI_Comm_size(MPI_COMM_WORLD, nRanks)

  end subroutine getWorldPosition_


  !> Number of groups to use for a given number of ranks.
  pure function getNGroups_(nRanks) result(nGroups)
    integer, intent(in) :: nRanks
    integer :: nGroups

    if (mod(nRanks, 2) == 0) then
      nGroups = 2
    else
      nGroups = 1
    end if

  end function getNGroups_


  !> Whether two levels are identical
  elemental function isSameLevel_(level1, level2) result(isSame)
    type(TGroupLevel), intent(in) :: level1, level2
    logical :: isSame

    isSame = level1%nGroups == level2%nGroups .and. level1%myGroup == level2%myGroup&
        & .and. level1%groupSize == level2%groupSize .and. level1%myRank == level2%myRank

  end function isSameLevel_


  !> Returns the tests from this module
  function tests()
    type(test_list) :: tests

    tests = test_list([&
        $:TEST_ITEMS()
    ])
    $:STOP_ON_MISSING_TEST_ITEMS()

  end function tests

end module test_mpi_environment
