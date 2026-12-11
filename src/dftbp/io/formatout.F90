!--------------------------------------------------------------------------------------------------!
!  DFTB+: general package for performing fast atomistic simulations                                !
!  Copyright (C) 2006 - 2026  DFTB+ developers group                                               !
!                                                                                                  !
!  See the LICENSE file for terms of usage and distribution.                                       !
!--------------------------------------------------------------------------------------------------!

#:include 'common.fypp'

!> Contains subroutines for formatted output of data
module dftbp_io_formatout
  use dftbp_common_accuracy, only : dp, mc
  use dftbp_common_buildconfig, only : withMpi
  use dftbp_common_constants, only : au__fs, Bohr__AA, Hartree__eV, pi
  use dftbp_common_environment, only : TLocalEnv
  use dftbp_common_file, only : closeFile, openFile, TFileDescr
  use dftbp_dftb_sparse2dense, only : unpackHS
  use dftbp_io_message, only : error
  use dftbp_math_matrixops, only : adjointLowerTriangle
  use dftbp_math_simplealgebra, only : invert33
  implicit none (type, external)

  private
  public :: writeGenFormat, writeXYZFormat
  public :: printDFTBHeader
  public :: writeSparseAsSquare, writeSparse


  !> Writes geometry information in gen format to a file
  interface writeGenFormat
    module procedure writeGenFormat_fname
    module procedure writeGenFormat_fid
  end interface writeGenFormat


  !> Writes DFTB+ type sparse matrix in square form to disc
  interface writeSparseAsSquare
    module procedure writeSparseAsSquare_real
    module procedure writeSparseAsSquare_cplx
  end interface writeSparseAsSquare

contains


  !> A wrapper around writeGenFormat_fid to open a file first.
  subroutine writeGenFormat_fname(fileName, coord, species, speciesName, latVec, origin,&
      & tFracCoord, append)

    !> File name of the file which should be created
    character(len=*), intent(in) :: fileName

    !> Coordinates in atomic units
    real(dp), intent(in) :: coord(:,:)

    !> Species of the atoms
    integer, intent(in) :: species(:)

    !> Name of the different species
    character(mc), intent(in) :: speciesName(:)

    !> Lattice vectors
    real(dp), intent(in), optional :: latVec(:,:)

    !> origin of coordinate system, if not molecular
    real(dp), intent(in), optional :: origin(:)

    !> Print out fractional coordinates?
    logical, intent(in), optional :: tFracCoord

    !> Whether geometry should be appended (default: it is overwritten)
    logical, intent(in), optional :: append

    type(TFileDescr) :: fd
    character(1) :: mode

    logical :: append0

    if (present(append)) then
      append0 = append
    else
      append0 = .false.
    end if

    @:ASSERT((.not.(present(tFracCoord).neqv.present(latVec))) .or.(present(latVec)))
    @:ASSERT(present(latVec) .eqv. present(origin))

    if (append0) then
      mode = "a"
    else
      mode = "w"
    end if
    call openFile(fd, fileName, mode=mode)
    call writeGenFormat_fid(fd%unit, coord, species, speciesName, latVec, origin, tFracCoord)
    call closeFile(fd)

  end subroutine writeGenFormat_fname


  !> Writes coordinates in the famous GEN format to a file
  subroutine writeGenFormat_fid(fd, coord, species, speciesName, latVec, origin, tFracCoord)

    !> File id of an open file where output should be written
    integer, intent(in) :: fd

    !> Coordinates in atomic units
    real(dp), intent(in) :: coord(:,:)

    !> Species of the atoms
    integer, intent(in) :: species(:)

    !> Name of the different species
    character(mc), intent(in) :: speciesName(:)

    !> Lattice vectors
    real(dp), intent(in), optional :: latVec(:,:)

    !> origin of coordinate system, if not molecular
    real(dp), intent(in), optional :: origin(:)

    !> Print out fractional coordinates?
    logical, intent(in), optional :: tFracCoord

    integer :: ii, nAtom, nSpecies
    character(mc) :: formatCoordinates
    logical :: tFractional, tHelical, tPeriodic
    real(dp) :: invLatVec(3,3)

    ! Format first line of a gen file
    character(len=*), parameter :: formatHead1 = '(1X,I0,1X,A2)'

    ! Format a vector
    character(len=*), parameter :: formatVec = '(3E20.10)'

    nAtom = size(coord, dim=2)
    nSpecies = maxval(species)

    @:ASSERT(size(coord, dim=1) == 3)
    @:ASSERT(size(species) == nAtom)
    @:ASSERT(size(speciesName) == nSpecies)
  #:block DEBUG_CODE
    if (present(latVec)) then
      @:ASSERT(all(shape(latVec) == [3,3]) .or. all(shape(latVec) == [2,1])&
          & .or. all(shape(latVec) == [3,1]))
      @:ASSERT(.not.(present(tFracCoord) .and.&
          & (all(shape(latVec) == [2, 1]) .or. all(shape(latVec) == [2, 1]) ) ) )
    end if
  #:endblock DEBUG_CODE
    @:ASSERT((.not.(present(tFracCoord).neqv.present(latVec))) .or.(present(latVec)))
    @:ASSERT(present(latVec) .eqv. present(origin))

    tPeriodic = .false.
    tFractional = .false.
    tHelical = .false.

    if (present(latVec)) then
      if (present(tFracCoord) ) then
        tFractional = tFracCoord
      end if
      if (all(shape(latVec) == [2, 1]) .or. all(shape(latVec) == [3,1])) then
        tHelical = .true.
      else
        tPeriodic = .true.
      end if
      if (tFractional) then
        write(fd, formatHead1) nAtom, "F"
      else if (tHelical) then
        write(fd, formatHead1) nAtom, "H"
      else if (tPeriodic) then
        write(fd, formatHead1) nAtom, "S"
      else
        call error("Unknown boundary conditions")
      end if
    else
      write(fd, formatHead1) nAtom, "C"
    end if

    do ii = 1, nSpecies
      write(fd, '(1X,A)', advance='NO')trim(speciesName(ii))
    end do
    write(fd,'(A)')

    write(formatCoordinates, '("(I5,2X,I",I0,",3E20.10)")') floor(log10(real(nSpecies)))+1
    if (tFractional) then
      invLatVec(:,:) = latVec
      call invert33(invLatVec)
      do ii = 1, nAtom
        write(fd, formatCoordinates) ii, species(ii), matmul(invLatVec,coord(:, ii) + origin)
      end do
    else if (tPeriodic .or. tHelical) then
      do ii = 1, nAtom
        write(fd, formatCoordinates) ii, species(ii), (coord(:, ii) + origin) * Bohr__AA
      end do
    else
      do ii = 1, nAtom
        write(fd, formatCoordinates) ii, species(ii), coord(:, ii) * Bohr__AA
      end do
    end if
    if (present(latVec)) then
      if (tHelical) then
        write(fd, formatVec) origin * Bohr__AA
        if (size(latvec,dim=1)==2) then
          write(fd, "(E20.10,F14.8)") latVec(1, 1) * Bohr__AA, latVec(2, 1) * 180.0_dp/pi
        else
          write(fd, "(E20.10,F14.8,1X,I0)") latVec(1, 1) * Bohr__AA, latVec(2, 1) * 180.0_dp/pi, &
              & nint(latVec(3,1))
        end if
      else if (tPeriodic) then
        if (tFractional) then
          write(fd, formatVec) matmul(invLatVec, origin)
        else
          write(fd, formatVec) origin * Bohr__AA
        end if
        do ii = 1, 3
          write(fd, formatVec) latVec(:, ii) * Bohr__AA
        end do
      else
        call error("Unknown boundary conditions")
      end if
    end if

  end subroutine writeGenFormat_fid


  !> Writes coordinates in the XYZ format
  subroutine writeXYZFormat(fileName, coord, species, speciesName, charges, velocities, vectors,&
      & forces, comment, append)

    !> File name of a file to be created
    character(len=*), intent(in) :: fileName

    !> Coordinates in atomic units
    real(dp), intent(in) :: coord(:,:)

    !> Species of the atoms
    integer, intent(in) :: species(:)

    !> Name of the different species
    character(mc), intent(in) :: speciesName(:)

    !> Optional vector with charges for each atom.
    real(dp), intent(in), optional :: charges(:)

    !> Optional array of velocities for each atom, printed in units of AA/ps
    real(dp), intent(in), optional :: velocities(:,:)

    !> Optional array of vectors for each atom, printed unscaled
    real(dp), intent(in), optional :: vectors(:,:)

    !> Optional array of forces for each atom (in atomic units)
    real(dp), intent(in), optional :: forces(:,:)

    !> Optional comment for line 2 of the file
    character(len=*), intent(in), optional :: comment

    !> Whether geometry should be appended (default: it is overwritten)
    logical, intent(in), optional :: append

    type(TFileDescr) :: fd
    character(1) :: mode
    logical :: append0

    append0 = .false.
    if (present(append)) append0 = append

    if (append0) then
      mode = "a"
    else
      mode = "w"
    end if
    call openFile(fd, fileName, mode=mode)
    call writeXYZFormat_fid(fd, coord, species, speciesName, charges, velocities, vectors, forces,&
        & comment)
    call closeFile(fd)

  end subroutine writeXYZFormat


  !> Writes coordinates in the XYZ format with additional charges and vectors
  subroutine writeXYZFormat_fid(fd, coords, species, speciesNames, charges, velocities, vectors,&
      & forces, comment)

    !> Open file where output should be written
    type(TFileDescr) :: fd

    !> Coordinates in atomic units
    real(dp), intent(in) :: coords(:,:)

    !> Species of the atoms
    integer, intent(in) :: species(:)

    !> Name of the different species
    character(mc), intent(in) :: speciesNames(:)

    !> Optional vector with charges for each atom, printed in units of electron charge
    real(dp), intent(in), optional :: charges(:)

    !> Optional array of velocities for each atom, printed in units of AA/ps
    real(dp), intent(in), optional :: velocities(:,:)

    !> Optional array of vectors for each atom, printed unscaled
    real(dp), intent(in), optional :: vectors(:,:)

    !> Optional array of forces for each atom (in atomic units)
    real(dp), intent(in), optional :: forces(:,:)

    !> Optional comment for line 2 of the file
    character(len=*), intent(in), optional :: comment

    integer :: nAtom, nSpecies, iAt, nFields
    real(dp), parameter :: forceConv = Hartree__eV / Bohr__AA
    real(dp), parameter :: velocityConv = Bohr__AA * 1000.0_dp / au__fs
    real(dp), allocatable :: values(:)

    nAtom = size(coords, dim=2)
    nSpecies = maxval(species)
    @:ASSERT(size(coords, dim=1) == 3)
    @:ASSERT(size(species) == nAtom)
    @:ASSERT(size(speciesNames) == nSpecies)
  #:block DEBUG_CODE
    if (present(charges)) then
      @:ASSERT(size(charges) == nAtom)
    end if
    @:ASSERT(.not. (present(velocities) .and. present(vectors)))
    @:ASSERT(.not. (present(forces) .and. present(vectors)))
    if (present(velocities)) then
      @:ASSERT(all(shape(velocities) == [3, nAtom]))
    end if
    if (present(vectors)) then
      @:ASSERT(all(shape(vectors) == [3, nAtom]))
    end if
    if (present(forces)) then
      @:ASSERT(all(shape(forces) == [3, nAtom]))
    end if
  #:endblock DEBUG_CODE

    write(fd%unit, "(I5)") nAtom
    if (present(comment)) then
      write(fd%unit, "(A)") trim(comment)
    elseif (present(velocities)) then
      write(fd%unit, *) "Velocity in AA/ps"
    else
      write(fd%unit, *) ""
    end if

    nFields = 3
    if (present(charges)) nFields = nFields + 1
    if (present(velocities)) nFields = nFields + 3
    if (present(forces)) nFields = nFields + 3
    if (present(vectors)) nFields = nFields + 3
    allocate(values(nFields))

    do iAt = 1, nAtom

      values(1:3) = coords(:, iAt) * Bohr__AA
      nFields = 4
      if (present(charges)) then
        values(nFields) = charges(iAt)
        nFields = nFields + 1
      end if
      if (present(velocities)) then
        values(nFields:nFields+2) = velocities(:,iAt) * velocityConv
        nFields = nFields + 3
      end if
      if (present(forces)) then
        values(nFields:nFields+2) = forces(:,iAt) * forceConv
        nFields = nFields + 3
      end if
      if (present(vectors)) then
        values(nFields:nFields+2) = vectors(:,iAt)
        nFields = nFields + 3
      end if

      write(fd%unit, "(A5, *(F16.8))")trim(speciesNames(species(iAt))), values

    end do

  end subroutine writeXYZFormat_fid


  !> Writes the greeting message of dftb+ code(s) on env%stdout
  subroutine printDFTBHeader(output, text, year)

    !> Output unit for human readable messages
    integer, intent(in) :: output

    !> Additional text to print next to project name
    character(len=*), intent(in) :: text

    !> Release year
    integer, intent(in) :: year

    character, parameter :: verticalBar = '|'
    character, parameter :: horizontalBar = '='
    integer, parameter :: headerWidth = 80

    write(output, '(2A,/,A)') verticalBar, repeat(horizontalBar, headerWidth - 1), verticalBar
    write(output, '(3A)') verticalBar, '  DFTB+ ', trim(text)
    write(output, '(A)') verticalBar
    write(output, '(2A,I0,A)') verticalBar, '  Copyright (C) 2006 - ', year,&
        & '  DFTB+ developers group'
    write(output, '(A,/,2A,/,A)') verticalBar, verticalBar, repeat(horizontalBar, headerWidth - 1),&
        & verticalBar
    write(output, '(2A)') verticalBar,&
        & '  When publishing results obtained with DFTB+, please cite the following',&
        & verticalBar, '  reference:'
    write(output, '(A)') verticalBar
    write(output, '(2A)') verticalBar,&
        & '    Recent Developments in DFTB+, a Software Package for Efficient Atomistic',&
        & verticalBar,&
        & '    Quantum Mechanical Simulations, J. Phys. Chem. A 129, 5373−5390 (2025).',&
        & verticalBar, '    [https://doi.org/10.1021/acs.jpca.5c01146]'
    write(output, '(A)') verticalBar
    write(output, '(2A,2(/,2A))') verticalBar,&
        & '  You should also cite additional publications crediting the parametrization',&
        & verticalBar,&
        & '  data you use. Please consult the documentation of the SK-files for the', verticalBar,&
        & '  references.'
    write(output, '(A,/,2A,/)') verticalBar, verticalBar, repeat(horizontalBar, headerWidth - 1)

  end subroutine printDFTBHeader


  !> Converts a sparse matrix to its square form and write it to a file.
  subroutine writeSparseAsSquare_real(env, fname, sparse, iNeighbour, nNeighbourSK, iAtomStart,&
      & iPair, img2CentCell)

    !> Environment settings
    type(TLocalEnv), intent(in) :: env

    !> Name of the file to write the matrix to.
    character(len=*), intent(in) :: fname

    !> Sparse matrix.
    real(dp), intent(in) :: sparse(:)

    !> Neighbour list index.
    integer, intent(in) :: iNeighbour(0:,:)

    !> Number of neighbours.
    integer, intent(in) :: nNeighbourSK(:)

    !> Offset array in the square matrix.
    integer, intent(in) :: iAtomStart(:)

    !> Offset array in the sparse matrix
    integer, intent(in) :: iPair(0:,:)

    !> Pair indexing array.
    integer, intent(in) :: img2CentCell(:)

    !> Mapping of the atoms to the central cell.
    real(dp), allocatable :: square(:,:)
    character(mc) :: strForm
    integer :: nOrb
    type(TFileDescr) :: fd

    if (withMpi) then
      call error("Writing of HS not working with MPI yet")
    end if

    nOrb = iAtomStart(size(nNeighbourSK) + 1) - 1

    allocate(square(nOrb, nOrb))
    call openFile(fd, fname, mode="w")
    write(fd%unit, "(A1,A10,A10,A10,A10)") "#", "REAL", "NALLORB", "NKPOINT"
    write(fd%unit, "(1X,L10,I10,I10,I10)") .true., nOrb, 1

    write (strForm, "(A,I0,A)") "(", nOrb, "ES24.15)"
    call unpackHS(square, sparse, iNeighbour, nNeighbourSK, iAtomStart, iPair, img2CentCell)
    call adjointLowerTriangle(square)
    write(fd%unit, "(A1,A10,A10)") "#", "IKPOINT"
    write(fd%unit, "(1X,I10,I10)") 1
    write(fd%unit, "(A1,A)") "#", " MATRIX"
    write(fd%unit, strForm) square
    call closeFile(fd)

  end subroutine writeSparseAsSquare_real


  !> Converts a sparse matrix to its square form and write it to a file.
  subroutine writeSparseAsSquare_cplx(env, fname, sparse, kPoints, iNeighbour, nNeighbourSK,&
      & iAtomStart, iPair, img2CentCell, iCellVec, cellVec)

    !> Environment settings
    type(TLocalEnv), intent(in) :: env

    !> Name of the file to write the matrix into.
    character(len=*), intent(in) :: fname

    !> Sparse matrix.
    real(dp), intent(in) :: sparse(:)

    !> List of k-points.
    real(dp), intent(in) :: kPoints(:,:)

    !> Neighbour list index.
    integer, intent(in) :: iNeighbour(0:,:)

    !> Number of neighbours.
    integer, intent(in) :: nNeighbourSK(:)

    !> Offset array in the square matrix.
    integer, intent(in) :: iAtomStart(:)

    !> Pair indexing array.
    integer, intent(in) :: iPair(0:,:)

    !> Mapping of the atoms to the central cell.
    integer, intent(in) :: img2CentCell(:)

    !> Index of the cell translation vectors for each atom.
    integer, intent(in) :: iCellVec(:)

    !> Cell translation vectors.
    real(dp), intent(in) :: cellVec(:,:)

    type(TFileDescr) :: fd
    complex(dp), allocatable :: square(:,:)
    character(mc) :: strForm
    integer :: nOrb, nKPoint
    integer :: iK

    if (withMpi) then
      call error("Writing of HS not working with MPI yet")
    end if

    nOrb = iAtomStart(size(nNeighbourSK) + 1) - 1
    nKPoint = size(kPoints, dim =2)

    allocate(square(nOrb, nOrb))
    call openFile(fd, fname, mode="w")
    write(fd%unit, "(A1,A10,A10,A10,A10)") "#", "REAL", "NALLORB", "NKPOINT"
    write(fd%unit, "(1X,L10,I10,I10)") .false., nOrb, nKPoint

    write (strForm, "(A,I0,A)") "(", 2 * nOrb, "ES24.15)"
    do iK = 1, nKPoint
      call unpackHS(square, sparse, kPoints(:,iK), iNeighbour, nNeighbourSK, iCellVec, cellVec,&
          & iAtomStart, iPair, img2CentCell)
      call adjointLowerTriangle(square)
      write(fd%unit, "(A1,A10,A10)") "#", "IKPOINT"
      write(fd%unit, "(1X,I10,I10)") iK
      write(fd%unit, "(A1,A)") "#", " MATRIX"
      write(fd%unit, strForm) square
    end do
    call closeFile(fd)

  end subroutine writeSparseAsSquare_cplx


  !> Writes a sparse matrix to a file.
  subroutine writeSparse(env, fname, sparse, iNeighbour, nNeighbourSK, iAtomStart, iPair,&
      & img2CentCell, iCellVec, cellVec)

    !> Environment settings
    type(TLocalEnv), intent(in) :: env

    !> Name of the file to write the matrix to.
    character(len=*), intent(in) :: fname

    !> Sparse matrix.
    real(dp), intent(in) :: sparse(:)

    !> Neighbour list index.
    integer, intent(in) :: iNeighbour(0:,:)

    !> Number of neighbours.
    integer, intent(in) :: nNeighbourSK(:)

    !> Offset array in the square matrix.
    integer, intent(in) :: iAtomStart(:)

    !> Pair indexing array.
    integer, intent(in) :: iPair(0:,:)

    !> Mapping of the atoms to the central cell.
    integer, intent(in) :: img2CentCell(:)

    !> Index of the cell translation vectors for each atom.
    integer, intent(in) :: iCellVec(:)

    !> Cell translation vectors.
    real(dp), intent(in) :: cellVec(:,:)

    type(TFileDescr) :: fd
    integer :: nAtom
    integer :: iAt1, iAt2, iAt2f, iNeigh, iOrig, nOrb1, nOrb2
    character(mc) :: strForm

    if (.not. env%isGlobalLead) then
      return
    end if

    nAtom = size(nNeighbourSK)

    call openFile(fd, fname, mode="w")
    write(fd%unit, "(A1,A10)") "#", "NATOM"
    write(fd%unit, "(1X,I10)") nAtom
    write(fd%unit, "(A1,A10,A10,A10)") "#", "IATOM", "NNEIGH", "NORB"
    do iAt1 = 1, nAtom
      write(fd%unit, "(1X,I10,I10,I10)") iAt1, nNeighbourSK(iAt1) + 1, iAtomStart(iAt1+1)&
          & - iAtomStart(iAt1)
    end do

    do iAt1 = 1, nAtom
      nOrb1 = iAtomStart(iAt1+1) - iAtomStart(iAt1)
      do iNeigh = 0, nNeighbourSK(iAt1)
        iOrig = iPair(iNeigh,iAt1) + 1
        iAt2 = iNeighbour(iNeigh, iAt1)
        iAt2f = img2CentCell(iAt2)
        nOrb2 = iAtomStart(iAt2f+1) - iAtomStart(iAt2f)
        write(strForm, "(A,I0,A)") "(", nOrb2, "ES24.15)"
        write(fd%unit, "(A1,A10,A10,A10,3A10)") "#", "IATOM1", "INEIGH", "IATOM2F", "ICELL(1)",&
            & "ICELL(2)", "ICELL(3)"
        write(fd%unit, "(1X,I10,I10,I10,3I10)") iAt1, iNeigh, iAt2f, int(cellVec(:,iCellVec(iAt2)))
        write(fd%unit, "(A1,A)") "#", " MATRIX"
        write(fd%unit, strForm) sparse(iOrig:iOrig+nOrb1*nOrb2-1)
      end do
    end do
    call closeFile(fd)

  end subroutine writeSparse

end module dftbp_io_formatout
