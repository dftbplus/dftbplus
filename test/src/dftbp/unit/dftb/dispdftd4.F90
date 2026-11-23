!--------------------------------------------------------------------------------------------------!
!  DFTB+: general package for performing fast atomistic simulations                                !
!  Copyright (C) 2006 - 2026  DFTB+ developers group                                               !
!                                                                                                  !
!  See the LICENSE file for terms of usage and distribution.                                       !
!--------------------------------------------------------------------------------------------------!

#:include "fortuno_serial.fypp"

!> Tests of the three-body (Axilrod-Teller-Muto) term of DFT-D4 in periodic cells, including cells
!! with edges below twice the three-body cutoff, where a triple can contain several periodic images
!! of one atom. The three-body part is taken as the difference of the runs with s9 = 1 and s9 = 0.
module test_dftb_dispdftd4
  use, intrinsic :: iso_fortran_env, only : output_unit
  use fortuno_serial, only : suite => serial_suite_item, test_list
  use dftbp_common_accuracy, only : dp
  use dftbp_common_constants, only : Bohr__AA
  use dftbp_common_environment, only : TEnvironment, TEnvironment_init
  use dftbp_common_status, only : TStatus
  use dftbp_dftb_coordnumber, only : cnType, getD3Radius, getElectronegativity
  use dftbp_dftb_dftd4param, only : getEeqChi, getEeqGam, getEeqKcn, getEeqRad, TDispDftD4Inp
  use dftbp_dftb_dispdftd4, only : TDispDftD4, TDispDftD4_init
  use dftbp_dftb_periodic, only : getCellTranslations, TNeighbourList, TNeighbourList_init,&
      & updateNeighbourList
  use dftbp_math_simplealgebra, only : determinant33, invert33
  $:FORTUNO_SERIAL_IMPORTS()
  implicit none (type, external)

  private
  public :: tests

  !> Atomic numbers and names of the species of the test cells
  integer, parameter :: izpTest(3) = [1, 8, 15]
  character(len=1), parameter :: namesTest(3) = ["H", "O", "P"]

  !> Cutoffs (bohr): two-body, coordination number, EEQ real space
  real(dp), parameter :: cutInter = 30.0_dp, cutCn = 25.0_dp, cutEeq = 30.0_dp

  !> Relative tolerance of the three-body finite-difference checks (of the largest component)
  real(dp), parameter :: atmFdTol = 1.0e-6_dp

  !> Relative tolerance of three-body terms summed in another order (a supercell, the dftd4
  !! library), of the largest component
  real(dp), parameter :: atmSumTol = 1.0e-10_dp

  !> Bohr radius (Angstrom) with which the dftd4 library converts its covalent radii (CODATA 2018)
  real(dp), parameter :: bohrDftd4 = 0.5291772109044924_dp

contains


  !> Three-body energy, gradients and stress of cells with edges below twice CutoffThree, where
  !! triples contain several periodic images of one atom, equal those of a supercell without such
  !! triples (edges above 2 CutoffThree): every triple with all three sides within the cutoff counts
  !! once, whichever of its atoms is in the central cell. Case 1: one atom (all triples are images
  !! of one atom), cases 2 and 3: two and four atoms (all kinds of image triples).
  $:TEST("atmImageTriplesSupercell")
    real(dp), allocatable :: coords(:,:), gSmall(:,:), gSuper(:,:), superCoords(:,:)
    integer, allocatable :: species(:), superSpecies(:)
    real(dp) :: latVecs(3, 3), superLat(3, 3), sSmall(3, 3), sSuper(3, 3), eSmall, eSuper
    integer :: iCase, iCopy, nAtom, nCopy
    real(dp), parameter :: cutThreeCase(3) = [12.0_dp, 10.0_dp, 12.0_dp]
    integer, parameter :: nRepCase(3) = [5, 4, 3]

    do iCase = 1, 3
      call getSmallCell_(iCase, latVecs, coords, species)
      call evalAtm_(cutThreeCase(iCase), latVecs, coords, species, eSmall, gSmall, sSmall)
      call makeSupercell_(nRepCase(iCase), latVecs, coords, species, superLat, superCoords,&
          & superSpecies)
      call evalAtm_(cutThreeCase(iCase), superLat, superCoords, superSpecies, eSuper, gSuper,&
          & sSuper)
      nAtom = size(coords, dim=2)
      nCopy = nRepCase(iCase)**3
      eSuper = eSuper / real(nCopy, dp)
      @:ASSERT(abs(eSuper) > 1.0e-7_dp)
      @:ASSERT(abs(eSmall - eSuper) <= atmSumTol * abs(eSuper))
      @:ASSERT(maxval(abs(sSmall - sSuper)) <= atmSumTol * maxval(abs(sSuper)))
      ! one atom per cell (case 1): no net force
      if (nAtom > 1) then
        do iCopy = 1, nCopy
          @:ASSERT(maxval(abs(gSuper(:, (iCopy - 1) * nAtom + 1 : iCopy * nAtom) - gSmall))&
              & <= atmSumTol * maxval(abs(gSuper)))
        end do
      end if
    end do
  $:END_TEST()


  !> Three-body gradients in a cell with edges below CutoffThree (image triples of every kind)
  !! against central finite differences of the three-body energy
  $:TEST("atmImageTriplesGradient")
    real(dp), allocatable :: coords(:,:), gradients(:,:), gDummy(:,:), coordsDisp(:,:)
    integer, allocatable :: species(:)
    real(dp) :: latVecs(3, 3), stress(3, 3), sDummy(3, 3), energy, eFd(2), fd
    integer :: iAt, iDir, iSign
    real(dp), parameter :: hh = 1.0e-4_dp, cutThreeSmall = 10.0_dp

    call getSmallCell_(2, latVecs, coords, species)
    @:ASSERT(cutoffGap_(latVecs, coords, [cutThreeSmall, cutCn]) > 10.0_dp * hh)
    call evalAtm_(cutThreeSmall, latVecs, coords, species, energy, gradients, stress)
    @:ASSERT(maxval(abs(gradients)) > 1.0e-7_dp)
    do iAt = 1, size(coords, dim=2)
      do iDir = 1, 3
        do iSign = 1, 2
          coordsDisp = coords
          coordsDisp(iDir, iAt) = coordsDisp(iDir, iAt) + real(3 - 2 * iSign, dp) * hh
          call evalAtm_(cutThreeSmall, latVecs, coordsDisp, species, eFd(iSign), gDummy, sDummy)
        end do
        fd = (eFd(1) - eFd(2)) / (2.0_dp * hh)
        @:ASSERT(abs(fd - gradients(iDir, iAt)) <= atmFdTol * maxval(abs(gradients)))
      end do
    end do
  $:END_TEST()


  !> Three-body stress (DFTB+ convention -1/V dE/de) in cells with edges below CutoffThree against
  !! central finite differences of the three-body energy under homogeneous strain
  $:TEST("atmImageTriplesStress")
    real(dp), allocatable :: coords(:,:), gradients(:,:), gDummy(:,:)
    integer, allocatable :: species(:)
    real(dp) :: latVecs(3, 3), stress(3, 3), sDummy(3, 3), strain(3, 3), energy, eFd(2), fd, vol
    integer :: iCase, ii, jj, iSign
    real(dp), parameter :: hh = 1.0e-5_dp, cutThreeCase(2) = [12.0_dp, 10.0_dp]

    do iCase = 1, 2
      call getSmallCell_(iCase, latVecs, coords, species)
      @:ASSERT(cutoffGap_(latVecs, coords, [cutThreeCase(iCase), cutCn]) > 10.0_dp * hh * cutCn)
      call evalAtm_(cutThreeCase(iCase), latVecs, coords, species, energy, gradients, stress)
      @:ASSERT(maxval(abs(stress)) > 1.0e-9_dp)
      vol = abs(determinant33(latVecs))
      do ii = 1, 3
        do jj = ii, 3
          do iSign = 1, 2
            strain(:,:) = 0.0_dp
            strain(1, 1) = 1.0_dp
            strain(2, 2) = 1.0_dp
            strain(3, 3) = 1.0_dp
            strain(ii, jj) = strain(ii, jj) + 0.5_dp * real(3 - 2 * iSign, dp) * hh
            strain(jj, ii) = strain(jj, ii) + 0.5_dp * real(3 - 2 * iSign, dp) * hh
            call evalAtm_(cutThreeCase(iCase), matmul(strain, latVecs), matmul(strain, coords),&
                & species, eFd(iSign), gDummy, sDummy)
          end do
          fd = -(eFd(1) - eFd(2)) / (2.0_dp * hh) / vol
          @:ASSERT(abs(fd - 0.5_dp * (stress(ii, jj) + stress(jj, ii)))&
              & <= atmFdTol * maxval(abs(stress)))
        end do
      end do
    end do
  $:END_TEST()


  !> Reference for the finite-difference checks above: the same checks in a cell with all edges
  !! above twice CutoffThree (no image triples)
  $:TEST("atmLargeCellFiniteDifferences")
    real(dp), allocatable :: coords(:,:), gradients(:,:), gDummy(:,:), coordsDisp(:,:)
    real(dp), allocatable :: superCoords(:,:)
    integer, allocatable :: species(:), superSpecies(:)
    real(dp) :: latVecs(3, 3), superLat(3, 3), stress(3, 3), sDummy(3, 3), strain(3, 3)
    real(dp) :: energy, eFd(2), fd, vol
    integer :: iAt, iDir, iSign, ii, jj
    real(dp), parameter :: hh = 1.0e-4_dp, hs = 1.0e-5_dp, cutThreeLarge = 8.0_dp

    call getSmallCell_(2, latVecs, coords, species)
    call makeSupercell_(3, latVecs, coords, species, superLat, superCoords, superSpecies)
    @:ASSERT(cutoffGap_(superLat, superCoords, [cutThreeLarge, cutCn]) > 10.0_dp * hs * cutCn)
    call evalAtm_(cutThreeLarge, superLat, superCoords, superSpecies, energy, gradients, stress)
    @:ASSERT(maxval(abs(gradients)) > 1.0e-8_dp)
    do iAt = 1, 3
      do iDir = 1, 3
        do iSign = 1, 2
          coordsDisp = superCoords
          coordsDisp(iDir, iAt) = coordsDisp(iDir, iAt) + real(3 - 2 * iSign, dp) * hh
          call evalAtm_(cutThreeLarge, superLat, coordsDisp, superSpecies, eFd(iSign), gDummy,&
              & sDummy)
        end do
        fd = (eFd(1) - eFd(2)) / (2.0_dp * hh)
        @:ASSERT(abs(fd - gradients(iDir, iAt)) <= atmFdTol * maxval(abs(gradients)))
      end do
    end do
    vol = abs(determinant33(superLat))
    do ii = 1, 3
      do jj = ii, 3
        do iSign = 1, 2
          strain(:,:) = 0.0_dp
          strain(1, 1) = 1.0_dp
          strain(2, 2) = 1.0_dp
          strain(3, 3) = 1.0_dp
          strain(ii, jj) = strain(ii, jj) + 0.5_dp * real(3 - 2 * iSign, dp) * hs
          strain(jj, ii) = strain(jj, ii) + 0.5_dp * real(3 - 2 * iSign, dp) * hs
          call evalAtm_(cutThreeLarge, matmul(strain, superLat), matmul(strain, superCoords),&
              & superSpecies, eFd(iSign), gDummy, sDummy)
        end do
        fd = -(eFd(1) - eFd(2)) / (2.0_dp * hs) / vol
        @:ASSERT(abs(fd - 0.5_dp * (stress(ii, jj) + stress(jj, ii)))&
            & <= atmFdTol * maxval(abs(stress)))
      end do
    end do
  $:END_TEST()


  !> Three-body energy, gradients and virial of small periodic cells against the dftd4 library:
  !! s9 = 1 minus s9 = 0 of dftd4 4.3.1 (get_dispersion with the PBE parameters of getD4Input_, hard
  !! cutoffs, coordination number cutoff cutCn, geometry of getSmallCell_ in bohr). The library
  !! keeps a triple only if all three of its sides are within CutoffThree.
  $:TEST("atmAgainstDftd4")
    real(dp), allocatable :: coords(:,:), gradients(:,:)
    integer, allocatable :: species(:)
    real(dp) :: latVecs(3, 3), stress(3, 3), energy, vol
    integer :: iCase

    real(dp), parameter :: cutThreeCase(3) = [12.0_dp, 10.0_dp, 12.0_dp]
    real(dp), parameter :: eRef(3) = [3.0602490671431237e-05_dp, 2.008514830090305e-04_dp,&
        & 2.5335881239106628e-04_dp]
    real(dp), parameter :: sigmaRef(3, 3, 3) = reshape([&
        & -4.1317107040849408e-05_dp, 0.0_dp, 0.0_dp,&
        & 0.0_dp, -4.1317107040849408e-05_dp, 0.0_dp,&
        & 0.0_dp, 0.0_dp, -4.1317107040849408e-05_dp,&
        & 4.2007364048433915e-05_dp, -6.2439436108140123e-06_dp, -2.3316980689521119e-06_dp,&
        & -6.2439436108141749e-06_dp, 5.0961140459548915e-05_dp, 4.4397143761400735e-07_dp,&
        & -2.3316980689520983e-06_dp, 4.4397143761400735e-07_dp, 4.0977595579860804e-05_dp,&
        & -3.0453067370526422e-04_dp, 9.5608479633207456e-07_dp, 2.3452618824635393e-05_dp,&
        & 9.5608479633210166e-07_dp, -2.5398290402226832e-04_dp, -7.6433868476257372e-05_dp,&
        & 2.3452618824635447e-05_dp, -7.6433868476257264e-05_dp, -2.6044961964699284e-04_dp],&
        & [3, 3, 3])
    real(dp), parameter :: gradRef2(3, 2) = reshape([&
        & 9.539839335274546e-06_dp, 1.1326396749729729e-06_dp, 2.4234326703094793e-06_dp,&
        & -9.539839335274546e-06_dp, -1.1326396749728644e-06_dp, -2.4234326703094793e-06_dp],&
        & [3, 2])
    real(dp), parameter :: gradRef3(3, 4) = reshape([&
        & -1.7443790426026933e-06_dp, 1.7127544786415396e-07_dp, 8.5679638558370132e-07_dp,&
        & -7.5206670245261579e-06_dp, 2.0986068120039728e-06_dp, -9.9571632455193427e-07_dp,&
        & 8.4401036396795822e-06_dp, -1.1971092947256429e-06_dp, -2.3620401015210372e-07_dp,&
        & 8.2494242744932323e-07_dp, -1.0727729651424669e-06_dp, 3.7512394912033158e-07_dp],&
        & [3, 4])

    do iCase = 1, 3
      call getSmallCell_(iCase, latVecs, coords, species)
      call evalAtm_(cutThreeCase(iCase), latVecs, coords, species, energy, gradients, stress)
      vol = abs(determinant33(latVecs))
      @:ASSERT(abs(energy - eRef(iCase)) <= atmSumTol * abs(eRef(iCase)))
      ! dftd4 virial = -stress * volume
      @:ASSERT(maxval(abs(-stress * vol - sigmaRef(:,:, iCase)))&
          & <= atmSumTol * maxval(abs(sigmaRef(:,:, iCase))))
      select case (iCase)
      case (1)
        ! one atom per cell: no net force
        @:ASSERT(maxval(abs(gradients)) <= atmSumTol * maxval(abs(sigmaRef(:,:, iCase))))
      case (2)
        @:ASSERT(maxval(abs(gradients - gradRef2)) <= atmSumTol * maxval(abs(gradRef2)))
      case (3)
        @:ASSERT(maxval(abs(gradients - gradRef3)) <= atmSumTol * maxval(abs(gradRef3)))
      end select
    end do
  $:END_TEST()


  function tests()
    type(test_list) :: tests

    tests = test_list([&
        suite("dispdftd4", test_list([&
            $:TEST_ITEMS()
        ]))&
    ])
    $:STOP_ON_MISSING_TEST_ITEMS()

  end function tests



  !> Three-body (ATM) part of DFT-D4 for a periodic geometry: energy, gradients and stress of
  !! s9 = 1 minus those of s9 = 0 (the two-body and EEQ parts are evaluated identically in both and
  !! cancel)
  subroutine evalAtm_(cutThreeIn, latVecs, coords0, species, energy, gradients, stress)
    real(dp), intent(in) :: cutThreeIn, latVecs(:,:), coords0(:,:)
    integer, intent(in) :: species(:)
    real(dp), intent(out) :: energy
    real(dp), allocatable, intent(out) :: gradients(:,:)
    real(dp), intent(out) :: stress(3, 3)

    real(dp), allocatable :: e1(:), g1(:,:), e0(:), g0(:,:)
    real(dp) :: s1(3, 3), s0(3, 3)

    call evalD4Geo_(1.0_dp, cutThreeIn, latVecs, coords0, species, e1, g1, s1)
    call evalD4Geo_(0.0_dp, cutThreeIn, latVecs, coords0, species, e0, g0, s0)
    ! difference per atom first: the sum of the much larger two-body energies would otherwise add
    ! its round-off, which the finite differences divide by the small step
    energy = sum(e1 - e0)
    gradients = g1 - g0
    stress(:,:) = s1 - s0

  end subroutine evalAtm_


  !> Smallest distance between any interatomic distance of the periodic geometry (all images) and
  !! the given cutoffs, to keep finite differences away from the hard cutoffs
  function cutoffGap_(latVecs, coords0, cutoffs) result(gap)
    real(dp), intent(in) :: latVecs(:,:), coords0(:,:), cutoffs(:)
    real(dp) :: gap

    integer :: n1, n2, n3, iAt, jAt, nMax
    real(dp) :: dist

    nMax = ceiling(maxval(cutoffs) / minval(norm2(latVecs, dim=1))) + 2
    gap = huge(1.0_dp)
    do n3 = -nMax, nMax
      do n2 = -nMax, nMax
        do n1 = -nMax, nMax
          do iAt = 1, size(coords0, dim=2)
            do jAt = 1, size(coords0, dim=2)
              dist = norm2(coords0(:, jAt) + matmul(latVecs, real([n1, n2, n3], dp))&
                  & - coords0(:, iAt))
              if (dist > 0.0_dp) gap = min(gap, minval(abs(dist - cutoffs)))
            end do
          end do
        end do
      end do
    end do

  end function cutoffGap_


  !> Copies a periodic geometry n x n x n times
  subroutine makeSupercell_(nRep, latVecs, coords0, species, superLat, superCoords, superSpecies)
    integer, intent(in) :: nRep
    real(dp), intent(in) :: latVecs(:,:), coords0(:,:)
    integer, intent(in) :: species(:)
    real(dp), intent(out) :: superLat(3, 3)
    real(dp), allocatable, intent(out) :: superCoords(:,:)
    integer, allocatable, intent(out) :: superSpecies(:)

    integer :: n1, n2, n3, iAt, nAtom, iSuper

    nAtom = size(coords0, dim=2)
    allocate(superCoords(3, nAtom * nRep**3), superSpecies(nAtom * nRep**3))
    iSuper = 0
    do n3 = 0, nRep - 1
      do n2 = 0, nRep - 1
        do n1 = 0, nRep - 1
          do iAt = 1, nAtom
            iSuper = iSuper + 1
            superCoords(:, iSuper) = coords0(:, iAt) + matmul(latVecs, real([n1, n2, n3], dp))
            superSpecies(iSuper) = species(iAt)
          end do
        end do
      end do
    end do
    superLat(:,:) = real(nRep, dp) * latVecs

  end subroutine makeSupercell_


  !> Small cells (edges below CutoffThree): one O atom on a simple cubic lattice (case 1), an O and
  !! a P atom at general positions in a triclinic cell (case 2), and H, O, P, O at general positions
  !! in a triclinic cell (case 3)
  subroutine getSmallCell_(iCase, latVecs, coords, species)
    integer, intent(in) :: iCase
    real(dp), intent(out) :: latVecs(3, 3)
    real(dp), allocatable, intent(out) :: coords(:,:)
    integer, allocatable, intent(out) :: species(:)

    select case (iCase)
    case (1)
      latVecs(:,:) = 0.0_dp
      latVecs(1, 1) = 5.13_dp
      latVecs(2, 2) = 5.13_dp
      latVecs(3, 3) = 5.13_dp
      coords = reshape([0.0_dp, 0.0_dp, 0.0_dp], [3, 1])
      species = [2]
    case (3)
      latVecs(:, 1) = [8.3_dp, 0.0_dp, 0.0_dp]
      latVecs(:, 2) = [-0.6_dp, 8.9_dp, 0.0_dp]
      latVecs(:, 3) = [0.4_dp, -0.7_dp, 8.1_dp]
      coords = reshape([0.2_dp, 0.1_dp, -0.3_dp, 1.9_dp, 0.4_dp, 0.5_dp, 4.6_dp, 4.1_dp, 3.9_dp,&
          & 3.5_dp, 6.8_dp, 6.2_dp], [3, 4])
      species = [1, 2, 3, 2]
    case default
      latVecs(:, 1) = [6.2_dp, 0.0_dp, 0.0_dp]
      latVecs(:, 2) = [0.45_dp, 6.6_dp, 0.0_dp]
      latVecs(:, 3) = [-0.3_dp, 0.55_dp, 5.9_dp]
      coords = reshape([0.1_dp, -0.2_dp, 0.15_dp, 2.71_dp, 2.43_dp, 3.17_dp], [3, 2])
      species = [2, 3]
    end select

  end subroutine getSmallCell_


  !> DFT-D4 (EEQ charges) energies, gradients and stress of a periodic geometry
  subroutine evalD4Geo_(s9, cutThreeIn, latVecs, coords0, species, energies, gradients, stress)
    real(dp), intent(in) :: s9, cutThreeIn, latVecs(:,:), coords0(:,:)
    integer, intent(in) :: species(:)
    real(dp), allocatable, intent(out) :: energies(:), gradients(:,:)
    real(dp), intent(out) :: stress(3, 3)

    type(TDispDftD4Inp) :: inp
    type(TDispDftD4) :: d4
    type(TEnvironment) :: env
    type(TNeighbourList) :: neigh
    type(TStatus) :: stat
    real(dp) :: invLat(3, 3), vol, cutoff
    real(dp), allocatable :: coords(:,:), cellVec(:,:), rCellVec(:,:)
    integer, allocatable :: img2CentCell(:), iCellVec(:)
    integer :: nAtom, nAllAtom

    nAtom = size(coords0, dim=2)

    call getD4Input_(s9, cutThreeIn, inp)

    call TEnvironment_init(env, stdOut=output_unit)
    call TDispDftD4_init(d4, inp, nAtom, namesTest, latVecs)
    cutoff = d4%getRCutoff()

    vol = determinant33(latVecs)
    call invert33(invLat, latVecs, vol)
    call getCellTranslations(cellVec, rCellVec, latVecs, transpose(invLat), cutoff)
    call TNeighbourList_init(neigh, nAtom, 10)
    allocate(coords(3, nAtom), img2CentCell(nAtom), iCellVec(nAtom))
    call updateNeighbourList(coords, img2CentCell, iCellVec, neigh, nAllAtom, coords0, cutoff,&
        & rCellVec, stat)
    @:ASSERT(.not. stat%hasError())

    call d4%updateCoords(env, neigh, img2CentCell, coords, species, stat)
    @:ASSERT(.not. stat%hasError())
    allocate(energies(nAtom), gradients(3, nAtom))
    call d4%getEnergies(energies)
    gradients(:,:) = 0.0_dp
    call d4%addGradients(env, neigh, img2CentCell, coords, species, gradients)
    call d4%getStress(stress)

  end subroutine evalD4Geo_


  !> D4 input of the tests: EEQ charges, the test cell's species, given s9 and three-body cutoff,
  !! the radii and electronegativities of the coordination number of the dftd4 library
  subroutine getD4Input_(s9, cutThreeIn, inp)
    real(dp), intent(in) :: s9, cutThreeIn
    type(TDispDftD4Inp), intent(out) :: inp

    inp%s6 = 1.0_dp
    inp%s8 = 0.95948085_dp
    inp%s9 = s9
    inp%a1 = 0.38574991_dp
    inp%a2 = 4.80688534_dp
    inp%cutoffInter = cutInter
    inp%cutoffThree = cutThreeIn
    inp%izp = izpTest
    inp%cnInput%cnType = cnType%cov
    inp%cnInput%rCutoff = cutCn
    inp%cnInput%maxCN = 0.0_dp
    inp%cnInput%covRad = getD3Radius(namesTest) * Bohr__AA / bohrDftd4
    inp%cnInput%en = getElectronegativity(namesTest)
    allocate(inp%eeqInput)
    inp%eeqInput%nrChrg = 0.0_dp
    inp%eeqInput%chi = getEeqChi(izpTest)
    inp%eeqInput%gam = getEeqGam(izpTest)
    inp%eeqInput%kcn = getEeqKcn(izpTest)
    inp%eeqInput%rad = getEeqRad(izpTest)
    inp%eeqInput%cutoff = cutEeq
    inp%eeqInput%parEwald = 0.0_dp
    inp%eeqInput%tolEwald = 1.0e-9_dp
    inp%eeqInput%cnInput%cnType = cnType%erf
    inp%eeqInput%cnInput%rCutoff = cutCn
    inp%eeqInput%cnInput%maxCN = 8.0_dp
    inp%eeqInput%cnInput%covRad = inp%cnInput%covRad
    inp%eeqInput%cnInput%en = [0.0_dp, 0.0_dp, 0.0_dp]

  end subroutine getD4Input_

end module test_dftb_dispdftd4
