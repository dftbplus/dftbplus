!--------------------------------------------------------------------------------------------------!
!  DFTB+: general package for performing fast atomistic simulations                                !
!  Copyright (C) 2006 - 2026  DFTB+ developers group                                               !
!                                                                                                  !
!  See the LICENSE file for terms of usage and distribution.                                       !
!--------------------------------------------------------------------------------------------------!

#:include 'common.fypp'
#:include 'error.fypp'

!> Contains BLACS environmental settings.
module dftbp_common_blacsenv
  use dftbp_common_process, only : isMpiFinalized
  use dftbp_common_status, only : TStatus
  use dftbp_extlibs_mpifx, only : mpifx_comm
  use dftbp_extlibs_scalapackfx, only : blacsgrid
  use dftbp_io_message, only : error
  implicit none (type, external)

  private
  public :: TBlacsEnv, TBlacsEnv_init


  !> Contains various BLACS related settings
  !!
  !! Owns its BLACS grids and releases them in its finalizer.
  !!
  !! Note: collective finalizer (blacs_gridexit frees MPI communicators). All ranks of the
  !! communicator the grids were built on must finalize the instance together. Instances must not be
  !! copied (assignment stops with an error).
  !!
  type :: TBlacsEnv

    !> Group grid for (nOrb, nOrb) shaped square matrices
    !> Note: the grid always contains all processes in the group
    type(blacsgrid) :: orbitalGrid

    !> Group grid for (nAtom, nAtom) shaped square matrices (nAtom) shaped vectors
    !> Note: Some processes in the group may be outside of this grid!
    type(blacsgrid) :: atomGrid

    !> Group grid for (nOrb, nOrb) shaped square matrices ordered with entire rows on same processor
    !> Note: the grid always contains all processes in the group
    type(blacsgrid) :: rowOrbitalGrid

    !> Row block size for square matrices
    integer :: rowBlockSize

    !> Column block size for square matrices
    integer :: columnBlockSize

    !> Number of functions (needed for rowOrbitalGrids). In the case of Pauli this is twice nOrb,
    !> but equal otherwise.
    integer :: nn

  contains

    procedure, private :: TBlacsEnv_assign
    generic :: assignment(=) => TBlacsEnv_assign
    final :: TBlacsEnv_final

  end type TBlacsEnv


contains


  !> Initializes BLACS grids
  !!
  !! The grids are built on the ranks of the passed communicator, which also serves as BLACS system
  !! context, so that no BLACS communication happens outside of it. All processes of the
  !! communicator must call this routine.
  !!
  subroutine TBlacsEnv_init(this, comm, rowBlock, colBlock, nOrb, nAtom, errStatus)

    !> Initialized instance at exit.
    type(TBlacsEnv), intent(out) :: this

    !> Communicator of the process group the grids should be built on
    type(mpifx_comm), intent(in) :: comm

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

    integer, allocatable :: gridMap(:,:)
    integer :: nProcRow, nProcCol, maxProcRow, maxProcColMax
    character(200) :: buffer
    integer :: sysCtx

    ! Process ids in the grid maps are relative to the system context (the group communicator)
    sysCtx = comm%id

    ! Create orbital grid for the processor group
    call getSquareGridParams(comm%size, nProcRow, nProcCol)
    ! Check whether all processes have some portions of the H and S matrices otherwise
    ! diagonalisers may return garbage
    maxProcRow = (nOrb - 1) / rowBlock + 1
    maxProcColMax = (nOrb - 1) / colblock + 1
    if (nProcRow > maxProcRow .or. nProcCol > maxProcColMax) then
      write(buffer, "(A,I0,A,I0,A,I0,A,I0,A)") "Processor grid (", nProcRow, " x ",  nProcCol,&
          & ") too big (> ", maxProcRow, " x ", maxProcColMax, ")"
      @:RAISE_ERROR(errStatus, -1, trim(buffer))
    end if
    call getGridMap(nProcRow, nProcCol, gridMap)
    call this%orbitalGrid%initmappedgrids(gridMap, context=sysCtx)

    ! rectangular grid for the rowBlock
    call getGridMap(1, nProcRow * nProcCol, gridMap)
    call this%rowOrbitalGrid%initmappedgrids(gridMap, context=sysCtx)

    ! Create atom grid for the processor group
    maxProcRow = (nAtom - 1) / rowBlock + 1
    maxProcColMax = (nAtom - 1) / colBlock + 1
    nProcRow = min(nProcRow, maxProcRow)
    nProcCol = min(nProcCol, maxProcColMax)

    call getGridMap(nProcRow, nProcCol, gridMap)
    call this%atomGrid%initmappedgrids(gridMap, context=sysCtx)

    this%rowBlockSize = rowBlock
    this%columnBlockSize = colBlock
    this%nn = nOrb

  end subroutine TBlacsEnv_init


  !> Releases the grids (collective, skipped if MPI had already been finalized).
  !!
  !! Releasing is a no-op for grids which had not been initialized or which do not contain the
  !! current process.
  !!
  subroutine TBlacsEnv_final(this)

    !> Instance
    type(TBlacsEnv), intent(inout) :: this

    if (isMpiFinalized()) return
    call this%orbitalGrid%destruct()
    call this%atomGrid%destruct()
    call this%rowOrbitalGrid%destruct()

  end subroutine TBlacsEnv_final


  !> Stops with an error, as instances own their grids and must not be copied.
  subroutine TBlacsEnv_assign(lhs, rhs)

    !> Left hand side of the assignment
    class(TBlacsEnv), intent(inout) :: lhs

    !> Right hand side of the assignment
    class(TBlacsEnv), intent(in) :: rhs

    call error("Internal error: TBlacsEnv instances must not be copied")

  end subroutine TBlacsEnv_assign


!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! Private routines
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  !> Returns rows and columns for a 2D processor grid closest possible to a square one.
  subroutine getSquareGridParams(nProc, nRow, nCol)

    !> Total number of processors
    integer, intent(in) :: nProc

    !> Number of rows in the 2D processor grid
    integer, intent(out) :: nRow

    !> Number of columns in the 2D processor grid
    integer, intent(out) :: nCol

    do nRow = int(sqrt(real(nProc))), 1, -1
      if (mod(nProc, nRow) == 0) then
        exit
      end if
    end do
    nCol = nProc / nRow

  end subroutine getSquareGridParams


  !> Returns the gridmap which can be used to initialise a 2D BLACS grid.
  !!
  !! The first nProcRow * nProcCol processes of the system context are mapped in row-major order.
  !!
  subroutine getGridMap(nProcRow, nProcCol, gridMap)

    !> Number of process rows in the BLACS-grid
    integer, intent(in) :: nProcRow

    !> Number of process columns in the BLACS-grid
    integer, intent(in) :: nProcCol

    !> Grid map, where gridMap(i,j) contains the id of the process (relative to the system context)
    !> which is in the ith row and jth column in the 2D BLACS-grid. This can be used as argument to
    !> the initmappedgrids() method of blacsgrid.
    integer, allocatable, intent(out) :: gridMap(:,:)

    integer :: iProcRow, iProcCol

    allocate(gridMap(nProcRow, nProcCol))
    do iProcRow = 1, nProcRow
      do iProcCol = 1, nProcCol
        gridMap(iProcRow, iProcCol) = (iProcRow - 1) * nProcCol + iProcCol - 1
      end do
    end do

  end subroutine getGridMap

end module dftbp_common_blacsenv
