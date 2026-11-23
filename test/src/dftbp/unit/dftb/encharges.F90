!--------------------------------------------------------------------------------------------------!
!  DFTB+: general package for performing fast atomistic simulations                                !
!  Copyright (C) 2006 - 2026  DFTB+ developers group                                               !
!                                                                                                  !
!  See the LICENSE file for terms of usage and distribution.                                       !
!--------------------------------------------------------------------------------------------------!

#:include "fortuno_serial.fypp"

!> Tests of the periodic (Ewald summed) interaction matrix of the electronegativity equilibration
!! (EEQ) charge model. The matrix enters the energy as E = 1/2 q^T A q - x^T q, so its diagonal
!! element A_ii is the potential at atom i of its own periodic images (each image counted once) plus
!! the neutralising background and the on-site (hardness and Gaussian self) terms.
module test_dftb_encharges
  use, intrinsic :: iso_fortran_env, only : output_unit
  use fortuno_serial, only : suite => serial_suite_item, test_list
  use dftbp_common_accuracy, only : dp
  use dftbp_common_constants, only : pi
  use dftbp_common_environment, only : TEnvironment, TEnvironment_init
  use dftbp_common_status, only : TStatus
  use dftbp_dftb_coordnumber, only : cnType
  use dftbp_dftb_encharges, only : getCoulombDerivsPeriodic, getCoulombMatrixPeriodic, TEeqCont,&
      & TEeqInput, eeqInit => init
  use dftbp_dftb_periodic, only : getCellTranslations, getLatticePoints, getNrOfNeighboursForAll,&
      & TNeighbourList, TNeighbourList_init, updateNeighbourList
  use dftbp_math_simplealgebra, only : determinant33, invert33
  use dftbp_type_dynneighlist, only : TDynNeighList, TDynNeighList_init
  $:FORTUNO_SERIAL_IMPORTS()
  implicit none (type, external)

  private
  public :: tests

  !> Madelung constant of the simple cubic lattice of like charges in a neutralising background,
  !! i.e. the Ewald potential at a lattice site excluding the site's own charge, times the lattice
  !! constant: xi_EW = -2.837297/L in G. Hummer, L. R. Pratt, A. E. Garcia, "On the free energy of
  !! ionic hydration", arXiv:chem-ph/9505005, here with the digits of an independent Ewald sum.
  real(dp), parameter :: madelungSc = -2.837297479481_dp

  !> Real-space cutoff, large enough for erfc(alpha * cutoff) to vanish for all alpha below
  real(dp), parameter :: cutoff = 60.0_dp

  !> Reciprocal space cutoff in units of alpha: exp(-G^2 / (4 alpha^2)) < 1e-20 beyond
  real(dp), parameter :: gCutPerAlpha = 13.6_dp

  !> Lattice vectors (columns) and positions of a low symmetry 4 atom test cell (bohr)
  real(dp), parameter :: latTri(3, 3) = reshape([&
      & 9.0_dp, 0.0_dp, 0.0_dp,&
      & 1.3_dp, 10.0_dp, 0.0_dp,&
      & -0.8_dp, 1.1_dp, 11.0_dp], [3, 3])
  real(dp), parameter :: coordsTri(3, 4) = reshape([&
      & 0.3_dp, 0.2_dp, 0.1_dp,&
      & 2.1_dp, 1.4_dp, 0.9_dp,&
      & 5.5_dp, 6.0_dp, 4.2_dp,&
      & 7.9_dp, 3.3_dp, 8.6_dp], [3, 4])
  integer, parameter :: speciesTri(4) = [1, 2, 2, 3]

  !> EEQ-like hardnesses and charge widths for the three species of the test cell
  real(dp), parameter :: gamTri(3) = [0.47_dp, 0.31_dp, 0.12_dp]
  real(dp), parameter :: radTri(3) = [1.2_dp, 1.9_dp, 2.6_dp]

  !> Net neutral charge vector for the derivative tests
  real(dp), parameter :: qTri(4) = [0.3_dp, -0.5_dp, 0.45_dp, -0.25_dp]

  !> EEQ electronegativities and CN scaling, and covalent radii for the CN of the test cell
  real(dp), parameter :: chiTri(3) = [1.23_dp, 1.05_dp, 0.82_dp]
  real(dp), parameter :: kcnTri(3) = [0.04_dp, 0.12_dp, -0.05_dp]
  real(dp), parameter :: covRadTri(3) = [1.4_dp, 2.0_dp, 2.6_dp]

  !> Weights of a test function f = w^T q of the EEQ charges
  real(dp), parameter :: wTri(4) = [0.7_dp, -0.3_dp, 1.1_dp, 0.4_dp]

  !> Unit matrix
  real(dp), parameter :: unity(3, 3) = reshape([1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp,&
      & 0.0_dp, 0.0_dp, 1.0_dp], [3, 3])

contains


  !> One point-like charge in a simple cubic cell: the diagonal element without the on-site terms
  !! is the Madelung potential, independent of the Ewald parameter.
  $:TEST("madelungSimpleCubic")
    real(dp), parameter :: aa = 9.0_dp, rad(1) = 0.5_dp, gam(1) = 0.0_dp
    real(dp) :: latVecs(3, 3), coords0(3, 1), aMat(1, 1), alphas(4), expected
    integer :: iAlpha

    latVecs(:,:) = 0.0_dp
    latVecs(1, 1) = aa
    latVecs(2, 2) = aa
    latVecs(3, 3) = aa
    coords0(:, 1) = [1.0_dp, 2.0_dp, 0.5_dp]
    alphas(:) = [0.15_dp, 0.25_dp, 0.4_dp, 0.6_dp]
    expected = madelungSc / aa
    do iAlpha = 1, size(alphas)
      call getAMat_(latVecs, coords0, [1], gam, rad, alphas(iAlpha), aMat)
      ! erf(L / (sqrt(2) rad)) = 1 for all images here, so only the Gaussian self term is removed
      @:ASSERT(abs(aMat(1, 1) - sqrt(2.0_dp / pi) / rad(1) - expected) < 1.0e-10_dp)
    end do
  $:END_TEST()


  !> Full interaction matrix of a low symmetry cell with mixed species is independent of the Ewald
  !! parameter.
  $:TEST("alphaIndependence")
    real(dp) :: aRef(4, 4), aMat(4, 4), alphas(3)
    integer :: iAlpha

    call getAMat_(latTri, coordsTri, speciesTri, gamTri, radTri, 0.3_dp, aRef)
    alphas(:) = [0.18_dp, 0.45_dp, 0.7_dp]
    do iAlpha = 1, size(alphas)
      call getAMat_(latTri, coordsTri, speciesTri, gamTri, radTri, alphas(iAlpha), aMat)
      @:ASSERT(all(abs(aMat - aRef) < 1.0e-10_dp))
    end do
  $:END_TEST()


  !> Strain derivative q^T dA/de q from the analytic derivative routine against central finite
  !! differences of the interaction matrix.
  $:TEST("strainDerivative")
    real(dp), parameter :: alpha = 0.35_dp, hh = 1.0e-5_dp
    real(dp) :: aMatdL(3, 3, 4), aMat(4, 4), strain(3, 3), eFd(2), anal(3, 3), fd
    integer :: ii, jj, iSign

    call getDerivs_(latTri, coordsTri, speciesTri, radTri, alpha, qTri, aMatdL=aMatdL)
    ! sum_i q_i aMatdL(:,:,i) = q^T dA/de q (each row of dA/de q is a full row derivative)
    anal(:,:) = 0.0_dp
    do ii = 1, size(qTri)
      anal(:,:) = anal + aMatdL(:,:,ii) * qTri(ii)
    end do
    anal(:,:) = 0.5_dp * (anal + transpose(anal))
    do ii = 1, 3
      do jj = ii, 3
        do iSign = 1, 2
          strain(:,:) = unity
          strain(ii, jj) = strain(ii, jj) + 0.5_dp * real(3 - 2 * iSign, dp) * hh
          strain(jj, ii) = strain(jj, ii) + 0.5_dp * real(3 - 2 * iSign, dp) * hh
          call getAMat_(matmul(strain, latTri), matmul(strain, coordsTri), speciesTri, gamTri,&
              & radTri, alpha, aMat)
          eFd(iSign) = dot_product(qTri, matmul(aMat, qTri))
        end do
        fd = (eFd(1) - eFd(2)) / (2.0_dp * hh)
        @:ASSERT(abs(fd - anal(ii, jj)) < 1.0e-7_dp)
      end do
    end do
  $:END_TEST()


  !> Position derivative 1/2 q^T dA/dR_k q from the analytic derivative routine against central
  !! finite differences of the interaction matrix.
  $:TEST("positionDerivative")
    real(dp), parameter :: alpha = 0.35_dp, hh = 1.0e-5_dp
    real(dp) :: aMatdr(3, 4, 4), aMat(4, 4), coords(3, 4), eFd(2), anal(3), fd
    integer :: iAt, ic, iSign

    call getDerivs_(latTri, coordsTri, speciesTri, radTri, alpha, qTri, aMatdr=aMatdr)
    do iAt = 1, size(qTri)
      ! without the trace term, sum_i aMatdr(:, k, i) q_i = 1/2 q^T dA/dR_k q
      anal(:) = matmul(aMatdr(:, iAt, :), qTri)
      do ic = 1, 3
        do iSign = 1, 2
          coords(:,:) = coordsTri
          coords(ic, iAt) = coords(ic, iAt) + real(3 - 2 * iSign, dp) * hh
          call getAMat_(latTri, coords, speciesTri, gamTri, radTri, alpha, aMat)
          eFd(iSign) = 0.5_dp * dot_product(qTri, matmul(aMat, qTri))
        end do
        fd = (eFd(1) - eFd(2)) / (2.0_dp * hh)
        @:ASSERT(abs(fd - anal(ic)) < 1.0e-7_dp)
      end do
    end do
  $:END_TEST()


  !> Derivatives of a function w^T q of the charges of the EEQ container (with coordination
  !! number): position derivative d(w^T q)/dR and, in the stress convention of DFTB+, the negative
  !! strain derivative -d(w^T q)/de, against central finite differences.
  $:TEST("containerChargeDerivatives")
    real(dp), parameter :: hh = 1.0e-4_dp
    type(TEeqCont) :: eeq
    real(dp) :: grad(3, 4), sigma(3, 3), coords(3, 4), strain(3, 3), qq(4), fFd(2)
    integer :: iAt, ic, ii, jj, iSign

    call getEeqContainer_(latTri, coordsTri, .false., eeq)
    grad(:,:) = 0.0_dp
    call eeq%addGradients(grad, wTri)
    sigma(:,:) = 0.0_dp
    call eeq%addStress(sigma, wTri)

    do iAt = 1, size(coordsTri, dim=2)
      do ic = 1, 3
        do iSign = 1, 2
          coords(:,:) = coordsTri
          coords(ic, iAt) = coords(ic, iAt) + real(3 - 2 * iSign, dp) * hh
          call getEeqContainer_(latTri, coords, .false., eeq)
          call eeq%getCharges(qq)
          fFd(iSign) = dot_product(wTri, qq)
        end do
        @:ASSERT(abs((fFd(1) - fFd(2)) / (2.0_dp * hh) - grad(ic, iAt)) < 1.0e-8_dp)
      end do
    end do

    do ii = 1, 3
      do jj = ii, 3
        do iSign = 1, 2
          strain(:,:) = unity
          strain(ii, jj) = strain(ii, jj) + 0.5_dp * real(3 - 2 * iSign, dp) * hh
          strain(jj, ii) = strain(jj, ii) + 0.5_dp * real(3 - 2 * iSign, dp) * hh
          call getEeqContainer_(matmul(strain, latTri), matmul(strain, coordsTri), .false., eeq)
          call eeq%getCharges(qq)
          fFd(iSign) = dot_product(wTri, qq)
        end do
        @:ASSERT(abs(-(fFd(1) - fFd(2)) / (2.0_dp * hh) - 0.5_dp * (sigma(ii, jj) + sigma(jj, ii)))&
            & < 1.0e-8_dp)
      end do
    end do
  $:END_TEST()


  !> Derivatives of the EEQ electrostatic energy of the container: gradient dE/dR and, in the stress
  !! convention of DFTB+, the negative strain derivative -dE/de, against central finite differences.
  $:TEST("containerEnergyDerivatives")
    real(dp), parameter :: hh = 1.0e-4_dp
    type(TEeqCont) :: eeq
    real(dp) :: grad(3, 4), sigma(3, 3), coords(3, 4), strain(3, 3), energies(4), eFd(2)
    integer :: iAt, ic, ii, jj, iSign

    call getEeqContainer_(latTri, coordsTri, .true., eeq)
    grad(:,:) = 0.0_dp
    call eeq%addGradients(grad)
    sigma(:,:) = 0.0_dp
    call eeq%addStress(sigma)

    do iAt = 1, size(coordsTri, dim=2)
      do ic = 1, 3
        do iSign = 1, 2
          coords(:,:) = coordsTri
          coords(ic, iAt) = coords(ic, iAt) + real(3 - 2 * iSign, dp) * hh
          call getEeqContainer_(latTri, coords, .true., eeq)
          energies(:) = 0.0_dp
          call eeq%getEnergies(energies)
          eFd(iSign) = sum(energies)
        end do
        @:ASSERT(abs((eFd(1) - eFd(2)) / (2.0_dp * hh) - grad(ic, iAt)) < 1.0e-8_dp)
      end do
    end do

    do ii = 1, 3
      do jj = ii, 3
        do iSign = 1, 2
          strain(:,:) = unity
          strain(ii, jj) = strain(ii, jj) + 0.5_dp * real(3 - 2 * iSign, dp) * hh
          strain(jj, ii) = strain(jj, ii) + 0.5_dp * real(3 - 2 * iSign, dp) * hh
          call getEeqContainer_(matmul(strain, latTri), matmul(strain, coordsTri), .true., eeq)
          energies(:) = 0.0_dp
          call eeq%getEnergies(energies)
          eFd(iSign) = sum(energies)
        end do
        @:ASSERT(abs(-(eFd(1) - eFd(2)) / (2.0_dp * hh) - 0.5_dp * (sigma(ii, jj) + sigma(jj, ii)))&
            & < 1.0e-8_dp)
      end do
    end do
  $:END_TEST()



  !> With the automatic Ewald parameter of a large cell (alpha about 2.53 / L), the real-space sum
  !! needs more than the default 40 bohr: the charges must not depend on the real-space cutoff given
  !! in the input (40 bohr vs 100 bohr, both with the neighbour list of the container's cutoff).
  $:TEST("containerCutoffFollowsAlpha")
    real(dp), parameter :: scale = 4.5_dp
    real(dp) :: q40(4), q100(4)

    call getAutoAlphaCharges_(scale * latTri, scale * coordsTri, 40.0_dp, q40)
    call getAutoAlphaCharges_(scale * latTri, scale * coordsTri, 100.0_dp, q100)
    @:ASSERT(maxval(abs(q40)) > 1.0e-3_dp)
    @:ASSERT(maxval(abs(q40 - q100)) < 1.0e-9_dp)
  $:END_TEST()


  function tests()
    type(test_list) :: tests

    tests = test_list([&
        suite("encharges", test_list([&
            $:TEST_ITEMS()
        ]))&
    ])
    $:STOP_ON_MISSING_TEST_ITEMS()

  end function tests


  !> Builds neighbour list and reciprocal lattice points as the EEQ container does
  subroutine getPeriodicSetup_(latVecs, coords0, alpha, neigh, coords, img2CentCell, nNeighbour,&
      & recPoint, volume)
    real(dp), intent(in) :: latVecs(:,:), coords0(:,:), alpha
    type(TNeighbourList), intent(out) :: neigh
    real(dp), allocatable, intent(out) :: coords(:,:), recPoint(:,:)
    integer, allocatable, intent(out) :: img2CentCell(:), nNeighbour(:)
    real(dp), intent(out) :: volume

    real(dp) :: invLat(3, 3), recVecs(3, 3)
    real(dp), allocatable :: cellVec(:,:), rCellVec(:,:)
    integer, allocatable :: iCellVec(:)
    integer :: nAtom, nAllAtom
    type(TStatus) :: errStatus

    nAtom = size(coords0, dim=2)
    volume = determinant33(latVecs)
    call invert33(invLat, latVecs, volume)
    volume = abs(volume)
    recVecs(:,:) = 2.0_dp * pi * transpose(invLat)

    call getCellTranslations(cellVec, rCellVec, latVecs, transpose(invLat), cutoff)
    call TNeighbourList_init(neigh, nAtom, 10)
    allocate(coords(3, nAtom), img2CentCell(nAtom), iCellVec(nAtom), nNeighbour(nAtom))
    call updateNeighbourList(coords, img2CentCell, iCellVec, neigh, nAllAtom, coords0, cutoff,&
        & rCellVec, errStatus)
    @:ASSERT(.not. errStatus%hasError())
    call getNrOfNeighboursForAll(output_unit, nNeighbour, neigh, cutoff)

    call getLatticePoints(recPoint, recVecs, latVecs / (2.0_dp * pi),&
        & gCutPerAlpha * alpha, onlyInside=.true., reduceByInversion=.true.,&
        & withoutOrigin=.true.)
    recPoint(:,:) = matmul(recVecs, recPoint)

  end subroutine getPeriodicSetup_


  !> Dynamic neighbour list of the real-space Ewald sum (cutoff of the module) and reciprocal
  !! lattice points as the EEQ container uses them
  subroutine getRealSpaceSetup_(latVecs, coords0, alpha, realNeigh, recPoint, volume)
    real(dp), intent(in) :: latVecs(:,:), coords0(:,:), alpha
    type(TDynNeighList), intent(out) :: realNeigh
    real(dp), allocatable, intent(out) :: recPoint(:,:)
    real(dp), intent(out) :: volume

    real(dp) :: invLat(3, 3), recVecs(3, 3)

    volume = determinant33(latVecs)
    call invert33(invLat, latVecs, volume)
    volume = abs(volume)
    recVecs(:,:) = 2.0_dp * pi * transpose(invLat)
    call TDynNeighList_init(realNeigh, cutoff, size(coords0, dim=2), .true.)
    call realNeigh%updateLatVecs(latVecs, transpose(invLat))
    call realNeigh%updateCoords(coords0)
    call getLatticePoints(recPoint, recVecs, latVecs / (2.0_dp * pi),&
        & gCutPerAlpha * alpha, onlyInside=.true., reduceByInversion=.true.,&
        & withoutOrigin=.true.)
    recPoint(:,:) = matmul(recVecs, recPoint)

  end subroutine getRealSpaceSetup_


  !> Periodic EEQ interaction matrix (without the charge constraint)
  subroutine getAMat_(latVecs, coords0, species, gam, rad, alpha, aMat)
    real(dp), intent(in) :: latVecs(:,:), coords0(:,:), gam(:), rad(:), alpha
    integer, intent(in) :: species(:)
    real(dp), intent(out) :: aMat(:,:)

    type(TDynNeighList) :: realNeigh
    real(dp), allocatable :: recPoint(:,:)
    real(dp) :: volume

    call getRealSpaceSetup_(latVecs, coords0, alpha, realNeigh, recPoint, volume)
    call getCoulombMatrixPeriodic(size(coords0, dim=2), coords0, species, realNeigh, recPoint,&
        & gam, rad, alpha, volume, aMat)

  end subroutine getAMat_


  !> Derivatives of the periodic EEQ interaction matrix contracted with a charge vector
  subroutine getDerivs_(latVecs, coords0, species, rad, alpha, qVec, aMatdr, aMatdL)
    real(dp), intent(in) :: latVecs(:,:), coords0(:,:), rad(:), alpha, qVec(:)
    integer, intent(in) :: species(:)
    real(dp), intent(out), optional :: aMatdr(:,:,:), aMatdL(:,:,:)

    type(TDynNeighList) :: realNeigh
    real(dp), allocatable :: recPoint(:,:), dr(:,:,:), dL(:,:,:), trace(:,:)
    real(dp) :: volume
    integer :: nAtom

    nAtom = size(coords0, dim=2)
    call getRealSpaceSetup_(latVecs, coords0, alpha, realNeigh, recPoint, volume)
    allocate(dr(3, nAtom, nAtom), dL(3, 3, nAtom), trace(3, nAtom))
    call getCoulombDerivsPeriodic(nAtom, coords0, species, realNeigh, recPoint, alpha, volume, rad,&
        & qVec, dr, dL, trace)
    if (present(aMatdr)) aMatdr(:,:,:) = dr
    if (present(aMatdL)) aMatdL(:,:,:) = dL

  end subroutine getDerivs_

  !> EEQ container (fixed Ewald parameter, error function CN) for the low symmetry test cell
  subroutine getEeqContainer_(latVecs, coords0, withEnergies, eeq)
    real(dp), intent(in) :: latVecs(:,:), coords0(:,:)
    logical, intent(in) :: withEnergies
    type(TEeqCont), intent(out) :: eeq

    type(TEeqInput) :: input
    type(TNeighbourList) :: neigh
    real(dp), allocatable :: coords(:,:), recPoint(:,:)
    integer, allocatable :: img2CentCell(:), nNeighbour(:)
    real(dp) :: volume
    type(TStatus) :: stat
    type(TEnvironment) :: env

    input%chi = chiTri
    input%gam = gamTri
    input%rad = radTri
    input%kcn = kcnTri
    input%nrChrg = 0.0_dp
    input%parEwald = 0.35_dp
    input%tolEwald = 1.0e-12_dp
    input%cutoff = cutoff
    input%cnInput%cnType = cnType%erf
    input%cnInput%rCutoff = 40.0_dp
    input%cnInput%maxCN = 8.0_dp
    input%cnInput%covRad = covRadTri
    input%cnInput%en = [2.2_dp, 3.0_dp, 2.5_dp]
    call eeqInit(eeq, input, withEnergies, .true., size(coords0, dim=2), latVecs)

    call getPeriodicSetup_(latVecs, coords0, input%parEwald, neigh, coords, img2CentCell,&
        & nNeighbour, recPoint, volume)
    call TEnvironment_init(env, stdOut=output_unit)
    call eeq%updateCoords(env, neigh, img2CentCell, coords, speciesTri, stat)
    @:ASSERT(.not. stat%hasError())

  end subroutine getEeqContainer_


  !> EEQ charges of the container with the automatic Ewald parameter (tolerance 1e-9) and the given
  !! real-space cutoff in the input; the neighbour list covers the container's cutoff
  subroutine getAutoAlphaCharges_(latVecs, coords0, cutoffIn, charges)
    real(dp), intent(in) :: latVecs(:,:), coords0(:,:), cutoffIn
    real(dp), intent(out) :: charges(:)

    type(TEeqCont) :: eeq
    type(TEeqInput) :: input
    type(TNeighbourList) :: neigh
    type(TEnvironment) :: env
    type(TStatus) :: stat
    real(dp) :: invLat(3, 3), vol, listCutoff
    real(dp), allocatable :: coords(:,:), cellVec(:,:), rCellVec(:,:)
    integer, allocatable :: img2CentCell(:), iCellVec(:)
    integer :: nAtom, nAllAtom

    nAtom = size(coords0, dim=2)
    input%chi = chiTri
    input%gam = gamTri
    input%rad = radTri
    input%kcn = kcnTri
    input%nrChrg = 0.0_dp
    input%parEwald = 0.0_dp
    input%tolEwald = 1.0e-9_dp
    input%cutoff = cutoffIn
    input%cnInput%cnType = cnType%erf
    input%cnInput%rCutoff = 40.0_dp
    input%cnInput%maxCN = 8.0_dp
    input%cnInput%covRad = covRadTri
    input%cnInput%en = [2.2_dp, 3.0_dp, 2.5_dp]
    call eeqInit(eeq, input, .false., .true., nAtom, latVecs)
    listCutoff = eeq%getRCutoff()

    vol = determinant33(latVecs)
    call invert33(invLat, latVecs, vol)
    call getCellTranslations(cellVec, rCellVec, latVecs, transpose(invLat), listCutoff)
    call TNeighbourList_init(neigh, nAtom, 10)
    allocate(coords(3, nAtom), img2CentCell(nAtom), iCellVec(nAtom))
    call updateNeighbourList(coords, img2CentCell, iCellVec, neigh, nAllAtom, coords0, listCutoff,&
        & rCellVec, stat)
    @:ASSERT(.not. stat%hasError())
    call TEnvironment_init(env, stdOut=output_unit)
    call eeq%updateCoords(env, neigh, img2CentCell, coords, speciesTri, stat)
    @:ASSERT(.not. stat%hasError())
    call eeq%getCharges(charges)

  end subroutine getAutoAlphaCharges_

end module test_dftb_encharges
