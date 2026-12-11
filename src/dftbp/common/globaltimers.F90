!--------------------------------------------------------------------------------------------------!
!  DFTB+: general package for performing fast atomistic simulations                                !
!  Copyright (C) 2006 - 2026  DFTB+ developers group                                               !
!                                                                                                  !
!  See the LICENSE file for terms of usage and distribution.                                       !
!--------------------------------------------------------------------------------------------------!

!> Timers of the DFTB+ main code
module dftbp_common_globaltimers
  use dftbp_common_timerarray, only : TTimerItem
  implicit none (type, external)

  private
  public :: globalTimers, globalTimerItems


  !> Indices of the global timers
  !!
  !! The indices must be 1, 2, ... in the order of globalTimerItems (checked when the timer array is
  !! initialised).
  !!
  type :: TGlobalTimersEnum_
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
  end type TGlobalTimersEnum_

  !> Actual values for the global timer indices
  type(TGlobalTimersEnum_), parameter :: globalTimers = TGlobalTimersEnum_()


  !> Labels and levels of the global timers
  !!
  !! The level determines the indentation in the timing table and the minimal timing level (input
  !! option) at which the timer is printed.
  !!
  type(TTimerItem), parameter :: globalTimerItems(*) = [&
      & TTimerItem(globalTimers%globalInit, "Global initialisation", 1),&
      & TTimerItem(globalTimers%preSccInit, "Pre-SCC initialisation", 1),&
      & TTimerItem(globalTimers%sparseH0S, "Sparse H0 and S build", 4),&
      & TTimerItem(globalTimers%scc, "SCC", 1),&
      & TTimerItem(globalTimers%poisson, "Poisson", 2),&
      & TTimerItem(globalTimers%poissonEwald, "Poisson Ewald", 4),&
      & TTimerItem(globalTimers%poissonBulkRead, "Poisson bulk read", 4),&
      & TTimerItem(globalTimers%poissonBulkCalc, "Poisson bulk compute", 4),&
      & TTimerItem(globalTimers%poissonSoln, "Poisson solution", 4),&
      & TTimerItem(globalTimers%poissonShifts, "Poisson shifts", 4),&
      & TTimerItem(globalTimers%poissonDensity, "Poisson charge density build", 4),&
      & TTimerItem(globalTimers%diagonalization, "Diagonalisation", 2),&
      & TTimerItem(globalTimers%sparseToDense, "Sparse to dense", 4),&
      & TTimerItem(globalTimers%denseToSparse, "Dense to sparse", 4),&
      & TTimerItem(globalTimers%hybridXcH, "Hybrid Hamiltonian", 4),&
      & TTimerItem(globalTimers%densityMatrix, "Density matrix creation", 2),&
      & TTimerItem(globalTimers%energyEval, "Energy evaluation", 2),&
      & TTimerItem(globalTimers%postScc, "Post-SCC processing", 1),&
      & TTimerItem(globalTimers%eigvecWriting, "Eigenvector writing", 2),&
      & TTimerItem(globalTimers%energyDensityMatrix, "Energy-density matrix creation", 2),&
      & TTimerItem(globalTimers%forceCalc, "Force calculation", 2),&
      & TTimerItem(globalTimers%stressCalc, "Stress calculation", 2),&
      & TTimerItem(globalTimers%postGeoOpt, "Post-geometry optimisation", 1),&
      & TTimerItem(globalTimers%elecDynInit, "Electron dynamics initialisation", 2),&
      & TTimerItem(globalTimers%elecDynLoop, "Electron dynamics loop", 2),&
      & TTimerItem(globalTimers%lrExcitation, "Linear response excitation", 2),&
      & TTimerItem(globalTimers%lrSetup, "Linear response setup", 3),&
      & TTimerItem(globalTimers%lrCoulomb, "Linear response coulomb", 4),&
      & TTimerItem(globalTimers%lrTransCharges, "Linear response transition charges", 4),&
      & TTimerItem(globalTimers%lrSolver, "Linear response solver", 3),&
      & TTimerItem(globalTimers%lrZVector, "Linear response Z vector", 3),&
      & TTimerItem(globalTimers%lrGradients, "Linear response gradients", 3),&
      & TTimerItem(globalTimers%lrNAC, "Linear response NAC", 3),&
      & TTimerItem(globalTimers%perturb, "Perturbation response", 2),&
      & TTimerItem(globalTimers%perturb_dx, "w.r.t. atom coordinates", 3),&
      & TTimerItem(globalTimers%perturb_efield, "w.r.t. external electric field", 3),&
      & TTimerItem(globalTimers%perturb_dxMM, "w.r.t. coords of ext. charges", 3)]

end module dftbp_common_globaltimers
