!--------------------------------------------------------------------------------------------------!
!  DFTB+: general package for performing fast atomistic simulations                                !
!  Copyright (C) 2006 - 2026  DFTB+ developers group                                               !
!                                                                                                  !
!  See the LICENSE file for terms of usage and distribution.                                       !
!--------------------------------------------------------------------------------------------------!

#:include 'common.fypp'
#:include 'error.fypp'

program phonons
  use phonons_initphonons, only : atomicMasses, autotestTag, destructProgramVariables, dynMatrix,&
      & geo, img2CentCell, iMovedAtoms, initProgramVariables, kPoint, modesToPlot, nAtomUnitCell,&
      & nCells, nCycles, neighbourList, nKPoints, nModesToPlot, nMovedAtom, nNeighbour, nSteps,&
      & outputUnits, selTypeModes, tAnimateModes, tCompModes, tPhonDispersion, tPlotModes,&
      & transpar, tTransport, tundos, tWriteTagged, tXmakeMol
  use phonons_libnegfint, only : calc_phonon_current, init_tun_proj, negf_init, negf_init_str
  use dftbp_common_accuracy, only : dp, lc
  use dftbp_common_constants, only : Bohr__AA, Hartree__cm, Hartree__eV, Hartree__J, hbar, pi
  use dftbp_common_environment, only : TEnvironment, TEnvironment_init
  use dftbp_common_exceptions, only : syncReportExc, TException, TOptMpiDownFrame,&
      & TOptMpiExceptionFrame
  use dftbp_common_file, only : closeFile, openFile, TFileDescr
  use dftbp_common_globalenv, only : destructGlobalEnv, globalOptMpiComm, initGlobalEnv, tIOProc
  use dftbp_common_optmpicomm, only : TOptMpiComm
  use dftbp_io_message, only : error
  use dftbp_io_taggedoutput, only : TTaggedWriter, TTaggedWriter_init
  use dftbp_math_eigensolver, only : heev
  use dftbp_math_simplealgebra, only : invert33
  implicit none (type, external)

  type(TException), allocatable :: exc
  integer :: stdOut, exitCode

  call initGlobalEnv(stdOut=stdOut)
  frameGuard: block
    type(TOptMpiDownFrame) :: downFrame
    call runProgram(downFrame, globalOptMpiComm)
    @:FEXCEPT_OPTMPI_CATCH(downFrame, exc)
  end block frameGuard
  call syncReportExc(exc, stdOut, exitCode)
  call destructGlobalEnv()
  if (exitCode /= 0) stop exitCode, quiet=.true.

contains


  !> Driver routine, running within the guarding exception frame
  subroutine runProgram(upFrame, optComm)

    !> Exception frame
    class(TOptMpiExceptionFrame), intent(inout) :: upFrame

    !> Wrapped communicator for collective MPI routines (empty without MPI-support)
    type(TOptMpiComm), intent(in) :: optComm

    type(TEnvironment) :: env
    logical :: tInitialized
    real(dp), allocatable :: tunnTot(:,:), ldosTot(:,:), conductance(:,:)
    real(dp), allocatable :: currLead(:)
    logical :: twriteLDOS
    logical :: twriteTunn
    type (TTaggedWriter) :: taggedWriter
    integer :: nProcs
    type(TOptMpiDownFrame) :: downFrame

    @:FEXCEPT_OPTMPI_INIT_UP_FRAME(upFrame, optComm%mpiComm%comm)

    call TEnvironment_init(env)
    call printHeader(env%stdOut)
    call initProgramVariables(downFrame, optComm, env)
    @:FEXCEPT_OPTMPI_SYNC_PROPAGATE(downFrame, upFrame)
    call TTaggedWriter_init(taggedWriter)

    nProcs = 1
    write(env%stdOut,*)'Computing environment'
  #:if WITH_MPI
    write(*,*)env%mpi%globalComm%rank, env%mpi%globalComm%size, tIOProc, env%mpi%globalComm%lead
    nProcs = env%mpi%globalComm%size
  #:else
    write(env%stdOut,*)'Not compiled with MPI enabled'
  #:endif

    if (tCompModes) then
      if (nProcs > 1) then
        call error("Mode calculation is not parallel yet. Run just on 1 node")
        call destructProgramVariables(env%stdOut)
      end if
      call ComputeModes(env%stdOut)
    end if

    if (tPhonDispersion) then
      if (nProcs > 1) then
        call error("Phonon dispersion is not parallel yet. Run just on 1 node")
        call destructProgramVariables(env%stdOut)
      end if
      call PhononDispersion(env%stdOut, taggedWriter)
    end if

    if (tTransport) then
      twriteTunn = .true.
      twriteLDOS = .true.
      call negf_init(env, transpar, tundos, tInitialized)
      call init_tun_proj(selTypeModes, geo%nAtom)

      if (.not. tInitialized) then
        call error("libnegf not initialized")
      end if

      call negf_init_str(env%stdOut, geo%nAtom, transpar, neighbourList%iNeighbour, nNeighbour,&
          & img2CentCell)

      call calc_phonon_current(env, dynMatrix, tunnTot, ldosTot, currLead, conductance, &
          & twriteTunn, twriteLDOS)

      if (tWriteTagged) then
        call writeTaggedOut(taggedWriter, tunnTot, ldosTot, conductance)
      end if

    end if

    call destructProgramVariables(env%stdOut)
    write(env%stdOut, "(A)") "Program completed successfully"
  

    call env%destruct()

  end subroutine runProgram


  subroutine printHeader(output)

    !> Output unit for human readable messages
    integer, intent(in) :: output

    write (output, "(A)") repeat("=", 80)
    write (output, "(30X,A)") "PHONONS"
    write (output, "(A,/)") repeat("=", 80)
    write (output, "(A)") ""
    write (output, "(A)") "Version 0.1"
    write (output, "(A)") "A tool to compute phonon transmission in nanostructures based on&
        & Hessians"
    write (output, "(A)") "Authors: Alessandro Pecchia, Leonardo Medrano Sandonas"
    write (output, "(A)") "When using this code, please cite this work:"
    write (output, "(A)") "Leonardo Medrano Sandonas, Rafaei Gutierrez, Alessandro Pecchia,"
    write (output, "(A)") "Alexander Croy, Gianaurelio Cuniberti, Quantum phonon transport in"
    write (output, "(A)") "nanomaterials: combining atomistic with non-equilibrium Green's&
        & functions"
    write (output, "(A)") "techniques, Entropy 21, 735 (2019)"
    write (output, "(A)") ""
  end subroutine printHeader

  subroutine ComputeModes(output)

    !> Output unit for human readable messages
    integer, intent(in) :: output

    type(TFileDescr) :: fd
    integer  :: ii, jj, kk, ll, nAtom, iMode, jCount, iAt, iAtMoved
    real(dp), allocatable :: eigenValues(:)
    real(dp), allocatable :: displ(:,:,:)
    character(lc) :: lcTmp, lcTmp2

    nAtom = geo%nAtom

    allocate(eigenValues(3*nMovedAtom))

    ! solve the eigenproblem
    if (tPlotModes) then
      write(output,*) 'Computing vibrational frequencies and modes'
      call heev(dynMatrix,eigenValues,'U','V')
    else
      write(output,*) 'Computing vibrational frequencies'
      call heev(dynMatrix,eigenValues,'U','N')
    end if

    ! take square root of modes (allowing for imaginary modes) and print
    eigenValues =  sign(sqrt(abs(eigenValues)),eigenValues)
    write(output,*)'Vibrational modes (cm-1):'
    do ii = 1, 3 * nMovedAtom
      write(output,'(f8.2)')eigenValues(ii)*Hartree__cm
    end do
    write(output,*)

    if (tPlotModes) then
      write(output,*)'Plotting eigenmodes:'
      write(output,*)ModesToPlot(:)
      ! scale mode compoents on each atom by mass and then normalise total mode
      do ii = 1, nModesToPlot
        iMode = ModesToPlot(ii)
        jCount = 0
        do jj = 1, nMovedAtom
          do ll = 1, 3
            jCount = jCount + 1
            dynMatrix(jCount,iMode) = dynMatrix(jCount,iMode) &
                & /sqrt(atomicMasses(jj))
          end do
        end do
        dynMatrix(:,iMode) = dynMatrix(:,iMode) &
            & / sqrt(sum(dynMatrix(:,iMode)**2))
      end do

     ! Create displacment vectors for every atom in every mode.
      allocate(displ(3, nAtom, nModesToPlot))
      displ(:,:,:) = 0.0_dp
      do iAt = 1, nAtom
        if (any(iMovedAtoms == iAt)) then
          ! Index of atom in the list of moved atoms
          iAtMoved = minloc(abs(iMovedAtoms - iAt), 1)
          do ii = 1, nModesToPlot
            iMode = ModesToPlot(ii)
            displ(:,iAt, ii) =  dynMatrix(3*iAtMoved-2:3*iAtMoved, iMode)
          end do
        end if
      end do


      if (tAnimateModes) then
        do ii = 1, nModesToPlot
          iMode = ModesToPlot(ii)
          write(lcTmp,"('mode_',I0)")iMode
          write(lcTmp2, "(A,A)") trim(lcTmp), ".xyz"
          call openFile(fd, trim(lcTmp2), mode="w")
          do kk = 1, nCycles
            do ll = 1, nSteps
              write(fd%unit, *)nAtom
              write(fd%unit, *)'Eigenmode',iMode,eigenValues(iMode)*Hartree__cm,'cm-1'
              do iAt = 1, nAtom
                write(fd%unit, '(A3,T4,3F10.6)') &
                    & geo%speciesNames(geo%species(iAt)), &
                    & (geo%coords(:,iAt)&
                    & + cos(2.0_dp * pi * real(ll) / real(nSteps))&
                    & * displ(:,iAt,ii)) * Bohr__AA
              end do
            end do
          end do
          call closeFile(fd)
        end do
      else
        call openFile(fd, "modes.xyz", mode="w")
        do ii = 1, nModesToPlot
          iMode = ModesToPlot(ii)
          write(fd%unit, *)nAtom
          write(fd%unit, *)'Eigenmode',iMode,eigenValues(iMode)*Hartree__cm,'cm-1'
          if (tXmakeMol) then ! need to account for its non-standard xyz vector
            ! format:
            do iAt = 1, nAtom
              write(fd%unit, '(A3,T4,3F10.6,A,3F10.6)') &
                  & geo%speciesNames(geo%species(iAt)), &
                  & geo%coords(:,iAt)* Bohr__AA, ' atom_vector ',&
                  & displ(:,iAt,ii)
            end do
          else ! genuine xyz format
            do iAt = 1, nAtom
              write(fd%unit, '(A3,T4,6F10.6)') &
                  & geo%speciesNames(geo%species(iAt)), &
                  & geo%coords(:,iAt)* Bohr__AA, &
                  & displ(:,iAt,ii)
            end do
          end if
        end do
        call closeFile(fd)
      end if

    end if

    deallocate(eigenValues)

  end subroutine ComputeModes

  subroutine PhononDispersion(output, tWriter)

    !> Output unit for human readable messages
    integer, intent(in) :: output

    type(TTaggedWriter) :: tWriter

    type(TFileDescr) :: fu, ftag
    integer  :: ii, iAtom,  iK, jAtom,  kAtom
    integer  :: i2, j2, k2
    real(dp), allocatable :: eigenValues(:)
    real(dp)::  ModKPoint
    complex(dp), dimension(:,:), allocatable :: KdynMatrix
    real(dp) :: latVecs(3,3), invLatt(3,3)
    real(dp) :: DeltaR(3), q(3), qold(3)
    complex(dp), parameter ::    j = (0.d0,1.d0)
    real(dp) :: unitsConv

    call setConversionUnits(unitsConv)

    write(output,*) 'Supercell repetitions:'
    write(output,*) nCells(1),'x',nCells(2),'x',nCells(3)

    latVecs(1,:) = geo%latVecs(1,:)/real(nCells(1),dp)
    latVecs(2,:) = geo%latVecs(2,:)/real(nCells(2),dp)
    latVecs(3,:) = geo%latVecs(3,:)/real(nCells(3),dp)

    call invert33(invLatt, latVecs)
    write(output,*) 'reciprocal lattice vectors:'
    write(output,*) 'b1:',invLatt(:,1)
    write(output,*) 'b2:',invLatt(:,2)
    write(output,*) 'b3:',invLatt(:,3)
    invLatt = transpose(invLatt) * 2.0_dp * pi

    allocate(KdynMatrix(3*nAtomUnitCell,3*nAtomUnitCell))
    allocate(eigenValues(3*nAtomUnitCell))

    write(output,*) 'Computing Phonon Dispersion (units '//trim(outputUnits)//')'
    if (tIOProc) then
      call openFile(fu, 'phononDispersion.dat', mode="w")
      if (tWriteTagged) then
        call openFile(ftag, autotestTag, mode="w")
      end if
    end if

    qold(1) = dot_product(invLatt(:,1), kPoint(:,1))
    qold(2) = dot_product(invLatt(:,2), kPoint(:,1))
    qold(3) = dot_product(invLatt(:,3), kPoint(:,1))
    ModKpoint=0.0_dp

    do iK  = 1, nKPoints
      KdynMatrix(:,:) = 0.d0
      q(1) = dot_product(invLatt(:,1), kPoint(:,iK))
      q(2) = dot_product(invLatt(:,2), kPoint(:,iK))
      q(3) = dot_product(invLatt(:,3), kPoint(:,iK))

      write(output,*) ' q:',q(:)
      do  iAtom = 1,  nAtomUnitCell
        do  jAtom = 1, nAtomUnitCell
          ! This loops over all periodic copies
          do  kAtom  = jAtom,  geo%nAtom,  nAtomUnitCell
            DeltaR(:) = geo%Coords(:,kAtom)-geo%Coords(:,jAtom)
            i2 = 3*(iAtom-1)
            j2 = 3*(jAtom-1)
            k2 = 3*(kAtom-1)
            KdynMatrix(i2+1:i2+3,j2+1:j2+3) = KdynMatrix(i2+1:i2+3,j2+1:j2+3) &
               & + dynMatrix(i2+1:i2+3,k2+1:k2+3)*exp(j*dot_product(q,DeltaR))
          end do
        end do
      end do

      ! solve the eigenproblem
      call heev(KdynMatrix,eigenValues,'U','N')

      ! take square root of modes (allowing for imaginary modes) and print
      eigenValues =  sign(sqrt(abs(eigenValues)),eigenValues)

      if (tIOProc) then
        ModKPoint = ModKPoint + sqrt(dot_product(q-qold,q-qold))
        qold = q
        do ii = 1, 3*nAtomUnitCell
          write(fu%unit,*) ModKPoint,  eigenValues(ii)*unitsConv
        end do

        if (tWriteTagged) then
          call tWriter%write(ftag%unit, "kpoint", kPoint(:,iK))
          call tWriter%write(ftag%unit, "bands", eigenValues)
        end if
      end if
    end do

  end subroutine PhononDispersion

  subroutine setConversionUnits(unitsConv)
    real(dp), intent(out) :: unitsConv

    select case(trim(outputUnits))
    case("H")
      unitsConv = 1.0_dp
    case("eV")
      unitsConv = Hartree__eV
    case("meV")
      unitsConv = Hartree__eV*100.0_dp
    case("cm")
      unitsConv = Hartree__cm
    case("THz")
      unitsConv = Hartree__J/(hbar*2.0_dp*pi)*1e-12_dp
    case default
      unitsConv = 1.0_dp
    end select
  end subroutine setConversionUnits

  subroutine writeTaggedOut(tWriter, tunnTot, ldosTot, conductance)
    type(TTaggedWriter) :: tWriter
    real(dp), dimension(:,:) :: tunnTot
    real(dp), dimension(:,:) :: ldosTot
    real(dp), dimension(:,:) :: conductance

    type(TFileDescr) :: fu

    call openFile(fu, autotestTag, mode="w")
    if (size(tunnTot) > 0) then
      call tWriter%write(fu%unit,"transmission",tunnTot)
    end if
    if (size(ldosTot) > 0) then
      call tWriter%write(fu%unit,"PDOS",ldosTot)
    end if
    if (size(conductance) > 0) then
      call tWriter%write(fu%unit,"conductance",conductance)
    end if
    call closeFile(fu)

  end subroutine writeTaggedOut

end program phonons
