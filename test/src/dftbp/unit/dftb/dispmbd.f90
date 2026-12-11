!--------------------------------------------------------------------------------------------------!
!  DFTB+: general package for performing fast atomistic simulations                                !
!  Copyright (C) 2006 - 2026  DFTB+ developers group                                               !
!                                                                                                  !
!  See the LICENSE file for terms of usage and distribution.                                       !
!--------------------------------------------------------------------------------------------------!

program test_dispmbd
  use dftbp_common_accuracy, only : dp
  use dftbp_common_environment, only : destructLibraryEnv, initLibraryEnv, TGroupEnv
  use dftbp_dftb_dispmbd, only : TDispMbd, TDispMbdInp, TDispMbd_init
  use dftbp_type_commontypes, only : TOrbitals
  use dftbp_type_typegeometry, only : TGeometry
  use fortuno_serial, only : check => serial_check, execute_serial_cmd_app, is_close,&
      & test => serial_case_item, test_list
  implicit none (type, external)

  call execute_serial_cmd_app(test_list([&
      & test("pressureAfterCellUpdate", testPressureAfterCellUpdate)]))

contains


  subroutine testPressureAfterCellUpdate()
    real(dp), parameter :: cellLength = 15.0_dp, step = 1.0e-3_dp
    real(dp), parameter :: lengths(2) = [cellLength - step, cellLength + step]
    real(dp), parameter :: referenceN0(2,1) = reshape([2.0_dp, 6.0_dp], [2,1])
    type(TDispMbd) :: dispersion
    type(TDispMbdInp) :: input
    type(TGroupEnv) :: env
    type(TGeometry) :: geom
    type(TOrbitals) :: orb
    integer :: ii
    real(dp), allocatable :: charges(:)
    real(dp) :: unitCell(3,3), stress(3,3), energies(2), pressure, referencePressure

    ! A single Ar atom at the origin stays in place under isotropic strain.
    unitCell(:,:) = 0.0_dp
    do ii = 1, 3
      unitCell(ii,ii) = 1.0_dp
    end do
    allocate(geom%speciesNames(1), input%atom_types(1), input%coords(3,1))
    geom%speciesNames(1) = "Ar"
    input%atom_types(1) = "Ar"
    input%coords(:,:) = 0.0_dp
    input%lattice_vectors = (cellLength / 2) * unitCell
    input%k_grid(:) = 2
    input%mbd_beta = 0.86_dp
    orb%nShell = [2]
    charges = [8.0_dp]
    call initLibraryEnv(env)
    call TDispMbd_init(dispersion, env, input, geom)

    ! Populate the stress cache before expanding the cell.
    call dispersion%updateOnsiteCharges(charges, orb, referenceN0, [1], .true.)
    call dispersion%getEnergies(energies(1:1))
    call dispersion%checkError(env%TLocalEnv)
    call dispersion%getStress(stress)

    call dispersion%updateLatVecs(cellLength * unitCell)
    call dispersion%updateOnsiteCharges(charges, orb, referenceN0, [1], .true.)
    call dispersion%getEnergies(energies(1:1))
    call dispersion%checkError(env%TLocalEnv)
    call dispersion%getStress(stress)
    pressure = (stress(1,1) + stress(2,2) + stress(3,3)) / 3

    ! Compare the pressure with -dE/dV at the expanded volume.
    do ii = 1, size(lengths)
      call dispersion%updateLatVecs(lengths(ii) * unitCell)
      call dispersion%updateOnsiteCharges(charges, orb, referenceN0, [1], .true.)
      call dispersion%getEnergies(energies(ii:ii))
      call dispersion%checkError(env%TLocalEnv)
    end do
    referencePressure = -(energies(2) - energies(1)) / (lengths(2)**3 - lengths(1)**3)
    call check(abs(referencePressure) > 1.0e-12_dp,&
        & msg="Expected nonzero finite-difference pressure")
    call check(is_close(pressure, referencePressure, rtol=1.0e-6_dp, atol=0.0_dp),&
        & msg="MBD pressure after changing the cell volume")
    call destructLibraryEnv(env)

  end subroutine testPressureAfterCellUpdate

end program test_dispmbd
