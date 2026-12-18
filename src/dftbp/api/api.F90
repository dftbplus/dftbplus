!--------------------------------------------------------------------------------------------------!
!  DFTB+: general package for performing fast atomistic simulations                                !
!  Copyright (C) 2006 - 2026  DFTB+ developers group                                               !
!                                                                                                  !
!  See the LICENSE file for terms of usage and distribution.                                       !
!--------------------------------------------------------------------------------------------------!

#:include 'common.fypp'
#:include 'error.fypp'

!> Provides DFTB+ API
module dftbp_api
  use dftbp_common_accuracy, only : dp
  use dftbp_common_environment, only : TEnvironment, TEnvironment_init
  use dftbp_common_exceptions, only : exceptionSeverities, TDownFrame, TException,&
      & syncReportExc
  use dftbp_common_file, only : closeFile, openFile, TFileDescr
  use dftbp_common_globalenv, only : destructGlobalEnv, initGlobalEnv, instanceSafeBuild, withMpi
  use dftbp_dftbplus_hsdhelpers, only : doPostParseJobs
  use dftbp_dftbplus_initprogram, only : TDftbPlusMain
  use dftbp_dftbplus_inputdata, only : TInputData
  use dftbp_dftbplus_mainapi, only : checkSpeciesNames, doOneTdStep, finalizeTimeProp,&
      & getAtomicMasses, getCM5Charges, getCutOff, getElStatPotential, getEnergy,&
      & getExtChargeGradients, getGradients, getGrossCharges, getLocalKS, getRefCharges,&
      & getStressTensor, getTdForces, initializeTimeProp, nrOfAtoms, nrOfKPoints, nrOfLocalKS,&
      & nrOfSpin, setExternalCharges, setExternalEfield, setExternalPotential, setGeometry,&
      & setNeighbourList, setQDepExtPotProxy, setRefCharges, setTdCoordsAndVelos,&
      & setTdElectricField, updateDataDependentOnSpeciesOrdering, getChargeDerivatives
  use dftbp_dftbplus_parser, only : parseHsdTree, readHsdFile, rootTag, TParserFlags
  use dftbp_dftbplus_qdepextpotgen, only : TQDepExtPotGen, TQDepExtPotGenWrapper
  use dftbp_dftbplus_qdepextpotproxy, only : TQDepExtPotProxy, TQDepExtPotProxy_init
  use dftbp_extlibs_xmlf90, only : appendChild, createDocumentNode, createElement, destroyNode,&
      & fnode
  use dftbp_io_charmanip, only : newline
  use dftbp_io_hsdparser, only : THsdTree
  use dftbp_io_hsdutils, only : getChild
  use dftbp_io_message, only : error
  use dftbp_type_linkedlist, only : append, asArray, get, init, len, TListString
  use dftbp_type_typegeometry, only : TGeometry
  implicit none (type, external)
  private

  public :: TDftbPlus, getDftbPlusBuild, getDftbPlusApiVersion
  public :: TDftbPlus_init, TDftbPlus_destruct
  public :: TDftbPlusAtomList
  public :: TDftbPlusInput, TDftbPlusInput_destruct
  public :: TQDepExtPotGen
  public :: getMaxAngFromSlakoFile, convertAtomTypesToSpecies


  !> List of QM atoms and species for DFTB+ calculation
  type :: TDftbPlusAtomList
    !> Number of atoms
    integer :: nAtom
    !> Linked list of chemical symbols of elements (species names), size=nSpecies
    type(TListString) :: speciesNames
    !> Array of species for each atom, size=nAtom
    integer, allocatable :: species(:)
  contains
    !> Read list of atoms
    procedure :: get => TDftbPlusAtomList_get
    !> Insert the list of atoms into the input data structure
    procedure :: add => TDftbPlusAtomList_addToInpData
  end type TDftbPlusAtomList


  !> Input tree for DFTB+ calculation
  type :: TDftbPlusInput
    !> Tree for HSD format input
    type(fnode), pointer :: hsdTree => null()
  contains
    !> Obtain the root of the tree of input
    procedure :: getRootNode => TDftbPlusInput_getRootNode
    !> Finaliser
    final :: TDftbPlusInput_final
  end type TDftbPlusInput


  !> A DFTB+ calculation
  type :: TDftbPlus
    private
    !> Computational environment
    type(TEnvironment), allocatable :: env
    !> Calculation instance
    type(TDftbPlusMain), allocatable :: main
    !> Has this been initialised and ready to use
    logical :: isInitialised = .false.
  contains
    !> Read input from a file
    procedure :: getInputFromFile => TDftbPlus_getInputFromFile
    !> Get an empty input to populate
    procedure :: getEmptyInput => TDftbPlus_getEmptyInput
    !> Set up a DFTB+ calculator from input tree
    procedure :: setupCalculator => TDftbPlus_setupCalculator
    !> Set/replace the geometry of a calculator
    procedure :: setGeometry => TDftbPlus_setGeometry
    !> Get the geometry a calculator is using
    procedure :: getGeometry => TDftbPlus_getGeometry
    !> Set/replace the neighbour list
    procedure :: setNeighbourList => TDftbPlus_setNeighbourList
    !> Add an external potential to a calculator
    procedure :: setExternalPotential => TDftbPlus_setExternalPotential
    !> Add an external electric field to a calculator
    procedure :: setExternalEfield => TDftbPlus_setExternalEfield
    !> Add external charges to a calculator
    procedure :: setExternalCharges => TDftbPlus_setExternalCharges
    !> Return the number of external charges currently in the system
    procedure :: nrOfExternalCharges => TDftbPlus_nrOfExternalCharges
    !> Add reactive external charges to a calculator
    procedure :: setQDepExtPotGen => TDftbPlus_setQDepExtPotGen
    !> Obtain the DFTB+ energy
    procedure :: getEnergy => TDftbPlus_getEnergy
    !> Obtain the DFTB+ gradients
    procedure :: getGradients => TDftbPlus_getGradients
    !> Obtain the DFTB+ stress tensor
    procedure :: getStressTensor => TDftbPlus_getStressTensor
    !> Obtain the gradients of the external charges
    procedure :: getExtChargeGradients => TDftbPlus_getExtChargeGradients
    !> Get the gross (Mulliken) DFTB+ charges
    procedure :: getGrossCharges => TDftbPlus_getGrossCharges
    !> Get the CM5 DFTB+ charges
    procedure :: getCM5Charges => TDftbPlus_getCM5Charges
    !> Get the reference charges for neutral DFTB+ atoms
    procedure :: getRefCharges => TDftbPlus_getRefCharges
    !> Set the reference charges for neutral DFTB+ atoms
    procedure :: setRefCharges => TDftbPlus_setRefCharges
    !> Get electrostatic potential at specified points
    procedure :: getElStatPotential => TDftbPlus_getElStatPotential
    !> Return the number of DFTB+ atoms in the system
    procedure :: nrOfAtoms => TDftbPlus_nrOfAtoms
    !> Return the number of spin channels in the system
    procedure :: nrOfSpin => TDftbPlus_nrOfSpin
    !> Return the number of (k-point,spin chanel) pairs in the process group
    procedure :: nrOfLocalKS => TDftbPlus_nrOfLocalKS
    !> get (k-point,spin chanel) pairs in current process group
    procedure :: getLocalKS => TDftbPlus_getLocalKS
    !> Queries weights of k-points
    procedure :: getKWeights => TDftbPlus_getKWeights
    !> Returns size of the basis set
    procedure :: getBasisSize => TDftbPlus_getBasisSize
    !> Whether the system is described with real matrices (complex otherwise)
    procedure :: isHSReal => TDftbPlus_isHSReal
    !> Register callback function to be invoked on each evaluation of the density matrix
    procedure :: registerDMCallback => TDftbPlus_registerDMCallback
    !> Register callback function to be invoked on the first evaluation of the overlap matrix
    procedure :: registerSCallback => TDftbPlus_registerSCallback
    !> Register callback function to be invoked to import the overlap matrix
    procedure :: registerSetSCallback => TDftbPlus_registerSetSCallback
    !> Register callback function to be invoked on the first evaluation of the hamiltonian matrix
    procedure :: registerHCallback => TDftbPlus_registerHCallback
    !> Register callback function to be invoked to import the hamiltonian matrix
    procedure :: registerSetHCallback => TDftbPlus_registerSetHCallback
    !> Return the number of k-points in the DFTB+ calculation (1 if non-repeating)
    procedure :: nrOfKPoints => TDftbPlus_nrOfKPoints
    !> Return the number of spin channels in the DFTB+ calculation (1 if spin free, 2 for z spin
    !> polarised and 4 for non-collinear/spin-orbit)
    procedure :: nrOfSpinChannels => TDftbPlus_nrOfSpinChannels
    !> Check that the list of species names has not changed
    procedure :: checkSpeciesNames => TDftbPlus_checkSpeciesNames
    !> Replace species and redefine all quantities that depend on it
    procedure :: setSpeciesAndDependents => TDftbPlus_setSpeciesAndDependents
    !> Initialise electron and nuclear Ehrenfest dynamics
    procedure :: initializeTimeProp => TDftbPlus_initializeTimeProp
    !> Finalizes electron and nuclear Ehrenfest dynamics
    procedure :: finalizeTimeProp => TDftbPlus_finalizeTimeProp
    !> Do one propagator step for electrons and, if enabled, nuclei
    procedure :: doOneTdStep => TDftbPlus_doOneTdStep
    !> Set electric field for current propagation step of electrons and nuclei
    procedure :: setTdElectricField => TDftbPlus_setTdElectricField
    !> Set electric field for current propagation step of electrons and nuclei
    procedure :: setTdCoordsAndVelos => TDftbPlus_setTdCoordsAndVelos
    !> Set electric field for current propagation step of electrons and nuclei
    procedure :: getTdForces => TDftbPlus_getTdForces
    !> Check instance of DFTB+ is initialised
    procedure, private :: checkInit => TDftbPlus_checkInit
    !> Return the masses for each atom in the system
    procedure :: getAtomicMasses => TDftbPlus_getAtomicMasses
    !> Return the number of basis functions for each atom in the system
    procedure :: getNOrbitalsOnAtoms => TDftbPlus_getNOrbAtoms
    !> Get the maximum cutoff distance
    procedure :: getCutOff => TDftbPlus_getCutOff
    !> obtain the derivatives of atomic charges w.r.t. coordinates of atoms and ext. point charges
    procedure :: getChargeDerivatives => TDftbPlus_getChargeDerivatives
    !> Finalizer
    final :: TDftbPlus_final
  end type TDftbPlus


#:if not INSTANCE_SAFE_BUILD

  !> Nr. of existing instances (if build is not instance safe)
  integer :: nInstance_ = 0

#:endif


contains


  !> Return the version string for the current DFTB+ build
  subroutine getDftbPlusBuild(version)

    !> Version string for DFTB+
    character(:), allocatable, intent(out) :: version

    version = '${RELEASE}$'

  end subroutine getDftbPlusBuild


  !> Returns the DFTB+ API version
  subroutine getDftbPlusApiVersion(major, minor, patch, instanceSafe)

    !> Major version number
    integer, intent(out) :: major

    !> Minor version number
    integer, intent(out) :: minor

    !> Patch level for API
    integer, intent(out) :: patch

    !> Whether API is instance safe
    logical, optional, intent(out) :: instanceSafe

    major = ${APIMAJOR}$
    minor = ${APIMINOR}$
    patch = ${APIPATCH}$
    if (present(instanceSafe)) then
      instanceSafe = instanceSafeBuild
    end if

  end subroutine getDftbPlusApiVersion


  !> Finalizer for the DFTB+ input type
  subroutine TDftbPlusInput_final(this)

    !> Instance.
    type(TDftbPlusInput), intent(inout) :: this

    call TDftbPlusInput_destruct(this)

  end subroutine TDftbPlusInput_final


  !> Destructs the DFTB+ input type
  subroutine TDftbPlusInput_destruct(this)

    !> Instance.
    type(TDftbPlusInput), intent(inout) :: this

    if (associated(this%hsdTree)) then
      call destroyNode(this%hsdTree)
      this%hsdTree => null()
    end if

  end subroutine TDftbPlusInput_destruct


  !> Returns the root node of the input, so that it can be further processed
  subroutine TDftbPlusInput_getRootNode(this, root)

    !> Instance.
    class(TDftbPlusInput), intent(in) :: this

    !> Pointer to root node
    type(fnode), pointer, intent(out) :: root

    if (.not. associated(this%hsdTree)) then
      call error("Input has not been created yet!")
    end if
    call getChild(this%hsdTree, rootTag, root)

  end subroutine TDftbPlusInput_getRootNode


  !> Passes the information about the QM region to DFTB+
  subroutine TDftbPlusAtomList_get(instance, nAtom, speciesNames, species)

    !> Input containing the tree representation of the parsed HSD file.
    class(TDftbPlusAtomList), intent(out) :: instance

    !> Number of atoms
    integer, intent(in) :: nAtom

    !> Linked list of chemical symbols of elements (species names), size=nSpecies
    type(TListString), intent(inout) :: speciesNames

    !> Array of species for each atom, size=nAtom
    integer, intent(in) :: species(:)

    integer :: ii
    character(3) :: name

    instance%nAtom = nAtom

    call init(instance%speciesNames)
    do ii = 1, len(speciesNames)
      call get(speciesNames, name, ii)
      call append(instance%speciesNames, name)
    end do

    allocate(instance%species(nAtom))
    instance%species(1:nAtom) = species(1:nAtom)

  end subroutine TDftbPlusAtomList_get


  !> Insert the list of atoms into the input data structure
  subroutine TDftbPlusAtomList_addToInpData(instance, inpData)

    !> Input structure of the API
    class(TDftbPlusAtomList), intent(inout) :: instance

    !> Input data structure that will be in turn filled by parsing the HSD tree
    type(TInputData), intent(out), target :: inpData

    type(TGeometry), pointer :: geo

    ! adopted from subroutine readTGeometryGen_help
    geo => inpData%geom

    geo%nAtom = instance%nAtom
    geo%tPeriodic = .false.
    geo%tFracCoord = .false.
    geo%tHelical = .false.

    geo%nSpecies = len(instance%speciesNames)
    allocate(geo%speciesNames(geo%nSpecies))
    call asArray(instance%speciesNames, geo%speciesNames)

    ! Read in sequential and species indices.
    allocate(geo%species(geo%nAtom))
    allocate(geo%coords(3, geo%nAtom))

    geo%species(1:geo%nAtom) = instance%species(1:geo%nAtom)

    if (geo%nSpecies /= maxval(geo%species) .or. minval(geo%species) /= 1) then
      call error("Nr. of species and nr. of specified elements do not match.")
    end if

  end subroutine TDftbPlusAtomList_addToInpData


  !> Initialises a DFTB+ instance
  !!
  !! Note: due to some remaining global variables in the DFTB+ core, only one instance can be
  !! initialised within one process. Therefore, this routine can not be called twice, unless the
  !! TDftbPlus_destruct() has been called in between the inits (or the instance had already been
  !! finalized).  Otherwise the subroutine will stop.
  !!
  subroutine TDftbPlus_init(this, outputUnit, mpiComm, devNull)

    !> Instance
    type(TDftbPlus), intent(out) :: this

    !> Unit where to write the output (note: also error messages are written here)
    integer, intent(in), optional :: outputUnit

    !> MPI-communicator to use
    integer, intent(in), optional :: mpiComm

    !> Unit of the null device (you must open the null device and pass its unit number, if you open
    !! multiple TDftbPlus instances within an MPI-process)
    integer, intent(in), optional :: devNull

    integer :: stdOut

  #:if not INSTANCE_SAFE_BUILD
    if (nInstance_ /= 0) then
      call error("This build does not support multiple DFTB+ instances")
    end if
    nInstance_ = 1
  #:endif

    if (present(mpiComm) .and. .not. withMpi) then
      call error("MPI Communicator supplied to initialise a serial DFTB+ instance")
    end if

    call initGlobalEnv(outputUnit=outputUnit, mpiComm=mpiComm, devNull=devNull, stdOut=stdOut)
    allocate(this%env)
    allocate(this%main)
    call TEnvironment_init(this%env, stdOut=stdOut)
    this%env%tAPICalculation = .true.
    this%isInitialised = .true.

  end subroutine TDftbPlus_init


  !> Finalizer for TDftbPlus.
  subroutine TDftbPlus_final(this)

    !> Instance
    type(TDftbPlus), intent(inout) :: this

    call TDftbPlus_destruct(this)

  end subroutine TDftbPlus_final


  !> Destroys a DFTB+ calculation instance
  subroutine TDftbPlus_destruct(this)

    !> Instance
    type(TDftbPlus), intent(inout) :: this

    if (.not. this%isInitialised) return
    call this%checkInit()

    call this%main%destructProgramVariables()
    call this%env%destruct()
    deallocate(this%main, this%env)
    call destructGlobalEnv()
    this%isInitialised = .false.

    #:if not INSTANCE_SAFE_BUILD
      nInstance_ = 0
    #:endif

  end subroutine TDftbPlus_destruct


  !> Fills up the input by parsing an HSD file
  subroutine TDftbPlus_getInputFromFile(this, fileName, input)

    !> Instance
    class(TDftbPlus), intent(inout) :: this

    !> Name of the file to parse
    character(len=*), intent(in) :: fileName

    !> Input containing the tree representation of the parsed HSD file.
    type(TDftbPlusInput), intent(out) :: input

    type(TException), allocatable :: exc
    type(TDownFrame) :: downFrame
    type(THsdTree) :: hsdTree
    integer :: exitCode, severity

    call this%checkInit()

    call readHsdFile(downFrame, fileName, hsdTree)
    @:FEXCEPT_CATCH(downFrame, exc)
    call syncReportExc(exc, this%env%stdOut, exitCode, severity)
    if (severity /= exceptionSeverities%none) stop exitCode, quiet=.true.
    ! The input instance takes over the ownership of the tree
    call hsdTree%release(input%hsdTree)

  end subroutine TDftbPlus_getInputFromFile


  !> Creates an input with no entries.
  subroutine TDftbPlus_getEmptyInput(this, input)

    !> Instance
    class(TDftbPlus), intent(inout) :: this

    !> Instance.
    type(TDftbPlusInput), intent(out) :: input

    type(fnode), pointer :: root, placeholder

    call this%checkInit()

    input%hsdTree => createDocumentNode()
    root => createElement(rootTag)
    placeholder => appendChild(input%hsdTree, root)

  end subroutine TDftbPlus_getEmptyInput


  !> Sets up the calculator using a given input.
  subroutine TDftbPlus_setupCalculator(this, input)

    !> Instance.
    class(TDftbPlus), target, intent(inout) :: this

    !> Representation of the DFTB+ input.
    type(TDftbPlusInput), intent(inout) :: input

    type(TParserFlags) :: parserFlags
    type(TInputData) :: inpData
    type(TException), allocatable :: exc
    type(TDownFrame) :: downFrame
    integer :: exitCode, severity

    call this%checkInit()

    call parseHsdTree(this%env, input%hsdTree, inpData, parserFlags)
    call doPostParseJobs(downFrame, this%env%stdOut, input%hsdTree, parserFlags)
    @:FEXCEPT_CATCH(downFrame, exc)
    call syncReportExc(exc, this%env%stdOut, exitCode, severity)
    ! Stop on any exceptions including stop requests to reproduce legacy behaviour.
    if (severity /= exceptionSeverities%none) stop exitCode, quiet=.true.
    call this%main%initProgramVariables(inpData, this%env)

  end subroutine TDftbPlus_setupCalculator


  !> Sets the geometry in the calculator.
  subroutine TDftbPlus_setGeometry(this, coords, latVecs, origin)

    !> Instance
    class(TDftbPlus), intent(inout) :: this

    !> Atomic coordinates in Bohr units. Shape: (3, nAtom).
    real(dp), intent(in) :: coords(:,:)

    !> Lattice vectors in Bohr units, stored column-wise. Shape: (3, 3).
    real(dp), intent(in), optional :: latVecs(:,:)

    !> Coordinate origin in Bohr units. Shape: (3).
    real(dp), intent(in), optional :: origin(:)

    call this%checkInit()

    call setGeometry(this%env, this%main, coords, latVecs, origin)

  end subroutine TDftbPlus_setGeometry


  !> Gets the geometry stored in the calculator.
  subroutine TDftbPlus_getGeometry(this, coords, latVecs)

    !> Instance
    class(TDftbPlus), intent(inout) :: this

    !> Atomic coordinates in Bohr units. Shape: (3, nAtom).
    real(dp), intent(out), allocatable, optional :: coords(:,:)

    !> Lattice vectors in Bohr units, stored column-wise. Shape: (3, 3) if relevant.
    real(dp), intent(out), allocatable, optional :: latVecs(:,:)

    call this%checkInit()

    if (present(coords)) coords = this%main%coord0
    if (present(latVecs) .and. this%main%tPeriodic) latVecs = this%main%latVec

  end subroutine TDftbPlus_getGeometry


  !> Sets the neighbour list and skips the neighbour list creation in DFTB+
  subroutine TDftbPlus_setNeighbourList(this, nNeighbour, iNeighbour, neighDist, cutOff,&
      & coordNeighbours, neighbour2CentCell)

    !> Instance
    class(TDftbPlus), intent(inout) :: this

    !> Number of neighbours of an atom in the central cell
    integer, intent(in) :: nNeighbour(:)

    !> References to the neighbour atoms for an atom in the central cell
    integer, intent(in) :: iNeighbour(:,:)

    !> Distances to the neighbour atoms for an atom in the central cell
    real(dp), intent(in) :: neighDist(:,:)

    !> Cutoff distance used for this neighbour list
    real(dp), intent(in) :: cutOff

    !> Coordinates of all neighbours
    real(dp), intent(in) :: coordNeighbours(:,:)

    !> Mapping between neighbour reference and atom index in the central cell
    integer, intent(in) :: neighbour2CentCell(:)

    call this%checkInit()

    call setNeighbourList(this%env, this%main, nNeighbour, iNeighbour, neighDist, cutOff,&
        & coordNeighbours, neighbour2CentCell)

  end subroutine TDftbPlus_setNeighbourList


  !> Sets an external potential.
  subroutine TDftbPlus_setExternalPotential(this, atomPot, potGrad)

    !> Instance
    class(TDftbPlus), intent(inout) :: this

    !> Potential acting on each atom. Shape: (nAtom)
    real(dp), intent(in), optional :: atomPot(:)

    !> Gradient of the potential  on each atom. Shape: (3, nAtom)
    real(dp), intent(in), optional :: potGrad(:,:)

    call this%checkInit()

    if (allocated(this%main%solvation)) then
      if (this%main%solvation%isEFieldModified()) then
        call error("External fields currently unsupported for this solvent model")
      end if
    end if

    call setExternalPotential(this%main, atomPot=atomPot, potGrad=potGrad)

  end subroutine TDftbPlus_setExternalPotential


  !> Sets an external electric field.
  subroutine TDftbPlus_setExternalEfield(this, EFieldStr, EfieldVec)

    !> Instance
    class(TDftbPlus), intent(inout) :: this

    !> Electric field amplitude
    real(dp), intent(in) :: EFieldStr

    !> Unitary electric field vector. Shape: (3)
    real(dp), intent(in) :: EfieldVec(:)

    call this%checkInit()

    call setExternalEfield(this%main, EFieldStr, EfieldVec)

  end subroutine TDftbPlus_setExternalEfield


  !> Sets external point charges.
  subroutine TDftbPlus_setExternalCharges(this, chargeCoords, chargeQs, blurWidths)

    !> Instance
    class(TDftbPlus), intent(inout) :: this

    !> Coordinate of the external charges
    real(dp), intent(in) :: chargeCoords(:,:)

    !> Charges of the external point charges (sign convention: electron is negative)
    real(dp), intent(in) :: chargeQs(:)

    !> Widths of the Gaussian for each charge used for blurring (0.0 = no blurring)
    real(dp), intent(in), optional :: blurWidths(:)

    call this%checkInit()

    if (allocated(this%main%solvation)) then
      if (this%main%solvation%isEFieldModified()) then
        call error("External fields currently unsupported for this solvent model")
      end if
    end if

    call setExternalCharges(this%main, chargeCoords, chargeQs, blurWidths)

  end subroutine TDftbPlus_setExternalCharges


  !> Returns the nr. of external (MM) charges in the system.
  function TDftbPlus_nrOfExternalCharges(this) result(nCharges)

    !> Instance
    class(TDftbPlus), intent(in) :: this

    !> Nr. of external charges
    integer :: nCharges

    call this%checkInit()

    nCharges = this%main%nExtChrg

  end function TDftbPlus_nrOfExternalCharges


  !> Sets the generator for the population dependant external potential.
  subroutine TDftbPlus_setQDepExtPotGen(this, extPotGen)

    !> Instance
    class(TDftbPlus), intent(inout) :: this

    !> Population dependant external potential generator
    class(TQDepExtPotGen), intent(in) :: extPotGen

    type(TQDepExtPotGenWrapper) :: extPotGenWrapper
    type(TQDepExtPotProxy) :: extPotProxy

    call this%checkInit()

    if (allocated(this%main%solvation)) then
      if (this%main%solvation%isEFieldModified()) then
        call error("External fields currently unsupported for this solvent model")
      end if
    end if

    allocate(extPotGenWrapper%instance, source=extPotGen)
    call TQDepExtPotProxy_init(extPotProxy, [extPotGenWrapper])
    call setQDepExtPotProxy(this%main, extPotProxy)

  end subroutine TDftbPlus_setQDepExtPotGen


  !> Return the energy of the current system.
  subroutine TDftbPlus_getEnergy(this, merminEnergy)

    !> Instance.
    class(TDftbPlus), intent(inout) :: this

    !> Mermin free energy.
    real(dp), intent(out) :: merminEnergy

    call this%checkInit()

    call getEnergy(this%env, this%main, merminEnergy)

  end subroutine TDftbPlus_getEnergy


  !> Returns the gradient on the atoms in the system.
  !!
  !! NOTE: it is more efficient if the HSD tree already requests forces are evaluated
  !!
  subroutine TDftbPlus_getGradients(this, gradients)

    !> Instance.
    class(TDftbPlus), intent(inout) :: this

    !> Gradients on the atoms.
    real(dp), intent(out) :: gradients(:,:)

    call this%checkInit()

    call getGradients(this%env, this%main, gradients)

  end subroutine TDftbPlus_getGradients


  !> Returns the stress tensor of the periodic system.
  !!
  !! NOTE: it is more efficient if the HSD tree already requests stress to be evaluated
  !!
  subroutine TDftbPlus_getStressTensor(this, stresstensor)

    !> Instance.
    class(TDftbPlus), intent(inout) :: this

    !> Gradients on the atoms.
    real(dp), intent(out) :: stresstensor(:,:)

    call this%checkInit()

    call getStressTensor(this%env, this%main, stresstensor)

  end subroutine TDftbPlus_getStressTensor


  !> Returns the gradients on the external charges.
  !!
  !! This function may only be called if TDftbPlus_setExternalCharges was called before it
  !!
  subroutine TDftbPlus_getExtChargeGradients(this, gradients)

    !> Instance
    class(TDftbPlus), intent(inout) :: this

    !> Gradients acting on the external charges.
    real(dp), intent(out) :: gradients(:,:)

    call this%checkInit()

    call getExtChargeGradients(this%env, this%main, gradients)

  end subroutine TDftbPlus_getExtChargeGradients


  !> Returns the gross (Mulliken) charges of each atom
  subroutine TDftbPlus_getGrossCharges(this, atomCharges)

    !> Instance
    class(TDftbPlus), intent(inout) :: this

    !> Atomic gross charges.
    real(dp), intent(out) :: atomCharges(:)

    call this%checkInit()

    call getGrossCharges(this%env, this%main, atomCharges)

  end subroutine TDftbPlus_getGrossCharges


  !> Returns the CM5 charges of each atom
  subroutine TDftbPlus_getCM5Charges(this, atomCharges)

    !> Instance
    class(TDftbPlus), intent(inout) :: this

    !> Atomic gross charges.
    real(dp), intent(out) :: atomCharges(:)

    call this%checkInit()

    call getCM5Charges(this%env, this%main, atomCharges)

  end subroutine TDftbPlus_getCM5Charges


  !> Get the reference atomic charges for the atoms of the system to be neutral
  subroutine TDftbPlus_getRefCharges(this, z0)

    !> Instance
    class(TDftbPlus), intent(in) :: this

    !> Atomic valence reference charges
    real(dp), intent(out) :: z0(:)

    real(dp), allocatable :: q0(:, :, :)
    integer :: mOrb, nAtom, nSpin

    call this%checkInit()

    if (this%main%uniqHubbU%mHubbU > 1) then
      call error("Reference charge call unsupported for shell resolved models")
    end if
    mOrb = this%main%orb%mOrb
    nAtom = nrOfAtoms(this%main)
    nSpin = this%main%nSpin
    allocate(q0(mOrb, nAtom, nspin))
    call getRefCharges(this%main, q0)
    z0(:) = sum(q0(:,:,1), dim=1)

  end subroutine TDftbPlus_getRefCharges


  !> Set the reference atomic charges for the atoms of the system to be neutral
  subroutine TDftbPlus_setRefCharges(this, z0)

    !> Instance
    class(TDftbPlus), intent(inout) :: this

    !> Atomic valence reference charges
    real(dp), intent(in) :: z0(:)

    real(dp), allocatable :: q0(:, :, :)
    integer :: mOrb, nAtom, nSpin

    call this%checkInit()

    if (this%main%uniqHubbU%mHubbU > 1) then
      call error("Reference charge call unsupported for shell resolved models")
    end if
    mOrb = this%main%orb%mOrb
    nAtom = nrOfAtoms(this%main)
    nSpin = this%main%nSpin
    allocate(q0(mOrb, nAtom, nspin), source=0.0_dp)
    q0(1,:,1) = z0
    call setRefCharges(this%env, this%main, q0)

  end subroutine TDftbPlus_setRefCharges


  !> Returns electrostatic potential, and optionally the gradient, at specified points
  subroutine TDftbPlus_getElStatPotential(this, pot, locations, gradients)

    !> Instance
    class(TDftbPlus), intent(inout) :: this

    !> Resulting potentials
    real(dp), intent(out) :: pot(:)

    !> Sites at which to calculate potential
    real(dp), intent(in) :: locations(:,:)

    !> Gradient of the potential at the the locations [3,size(pot)]
    real(dp), intent(out), optional :: gradients(:,:)

    call this%checkInit()

    call getElStatPotential(this%env, this%main, pot, locations, gradients)

  end subroutine TDftbPlus_getElStatPotential


  !> Returns the nr. of atoms in the system.
  function TDftbPlus_nrOfAtoms(this) result(nAtom)

    !> Instance
    class(TDftbPlus), intent(in) :: this

    !> Nr. of atoms
    integer :: nAtom

    call this%checkInit()

    nAtom = nrOfAtoms(this%main)

  end function TDftbPlus_nrOfAtoms


  !> Get (k-point,spin chanel) pairs in current process group
  subroutine TDftbPlus_getLocalKS(this, localKS)

    !> Instance
    class(TDftbPlus), intent(in) :: this

    !> The (K, S) tuples of the local processor group (localKS(1:2,iKS))
    !! Usage: iK = localKS(1, iKS); iS = localKS(2, iKS)
    integer, intent(out) :: localKS(:,:)

    call getLocalKS(this%main, localKS)

  end subroutine TDftbPlus_getLocalKS


  !> Queries weights of k-points
  subroutine TDftbPlus_getKWeights(this, KWeights)

    !> Instance
    class(TDftbPlus), intent(in) :: this

    !> Weights of k-points
    real(dp), intent(out) :: KWeights(:)

    KWeights(:) = this%main%kweight(:)


  end subroutine TDftbPlus_getKWeights


  !> Returns the nr. of spin channels in the system.
  function TDftbPlus_nrOfSpin(this) result(nSpin)

    !> Instance
    class(TDftbPlus), intent(in) :: this

    !> Nr. of spins channels
    integer :: nSpin

    call this%checkInit()

    nSpin = nrOfSpin(this%main)

  end function TDftbPlus_nrOfSpin


  !> Return the number of (k-point,spin chanel) pairs in the process group.
  function TDftbPlus_nrOfLocalKS(this) result(nLocalKS)

    !> Instance
    class(TDftbPlus), intent(in) :: this

    !> Nr. of (k-point,spin chanel) pairs
    integer :: nLocalKS

    call this%checkInit()

    nLocalKS = nrOfLocalKS(this%main)

  end function TDftbPlus_nrOfLocalKS


  !> Returns size of the basis set
  function TDftbPlus_getBasisSize(this) result(basisSize)

    !> Instance
    class(TDftbPlus), intent(in) :: this

    integer :: basisSize

    call this%checkInit()

    basisSize = this%main%denseDesc%fullSize

  end function TDftbPlus_getBasisSize


  !> Whether the system is described with real matrices
  function TDftbPlus_isHSReal(this) result(isHSReal)

    !> Instance
    class(TDftbPlus), intent(in) :: this

    logical isHSReal

    call this%checkInit()

    isHSReal = this%main%tRealHS

  end function TDftbPlus_isHSReal


  !> Register callback function to be invoked on each evaluation of the density matrix
  subroutine TDftbPlus_registerDMCallback(this, callback, aux_ptr)
    use dftbp_dftbplus_apicallback, only : TAPICallback, TDMHSCallbackFunc

    !> Instance
    class(TDftbPlus), intent(inout) :: this

    !> callback function for DM export
    procedure(TDMHSCallbackFunc) :: callback

    !> pointer to a context object for the DM callback
    class(*), pointer :: aux_ptr

    call this%checkInit()
    call this%main%apicallback%registerDM(callback, aux_ptr)

  end subroutine TDftbPlus_registerDMCallback


  !> Register callback function to be invoked on the first evaluation of the overlap matrix
  subroutine TDftbPlus_registerSCallback(this, callback, aux_ptr)
    use dftbp_dftbplus_apicallback, only : TAPICallback, TDMHSCallbackFunc

    !> Instance
    class(TDftbPlus), intent(inout) :: this

    !> callback function for S export
    procedure(TDMHSCallbackFunc) :: callback

    !> pointer to a context object for the S callback
    class(*), pointer :: aux_ptr

    call this%checkInit()
    call this%main%apicallback%registerS(callback, aux_ptr)

  end subroutine TDftbPlus_registerSCallback


  !> Register callback function to be invoked to import overlap matrix
  subroutine TDftbPlus_registerSetSCallback(this, callback, aux_ptr)
    use dftbp_dftbplus_apicallback, only : TAPICallback, TSetDMHSCallbackFunc

    !> Instance
    class(TDftbPlus), intent(inout) :: this

    !> callback function for S import
    procedure(TSetDMHSCallbackFunc) :: callback

    !> pointer to a context object for the S callback
    class(*), pointer :: aux_ptr

    call this%checkInit()
    call this%main%apicallback%registerSetS(callback, aux_ptr)

  end subroutine TDftbPlus_registerSetSCallback


  !> Register callback function to be invoked on the first evaluation of the hamiltonian matrix
  subroutine TDftbPlus_registerHCallback(this, callback, aux_ptr)
    use dftbp_dftbplus_apicallback, only : TAPICallback, TDMHSCallbackFunc

    !> Instance
    class(TDftbPlus), intent(inout) :: this

    !> callback function for H export
    procedure(TDMHSCallbackFunc) :: callback

    !> pointer to a context object for the H callback
    class(*), pointer :: aux_ptr

    call this%checkInit()
    call this%main%apicallback%registerH(callback, aux_ptr)

  end subroutine TDftbPlus_registerHCallback


  !> Register callback function to be invoked to import hamiltonian matrix
  subroutine TDftbPlus_registerSetHCallback(this, callback, aux_ptr)
    use dftbp_dftbplus_apicallback, only : TAPICallback, TSetDMHSCallbackFunc

    !> Instance
    class(TDftbPlus), intent(inout) :: this

    !> callback function for H export
    procedure(TSetDMHSCallbackFunc) :: callback

    !> pointer to a context object for the H callback
    class(*), pointer :: aux_ptr

    call this%checkInit()
    call this%main%apicallback%registerSetH(callback, aux_ptr)

  end subroutine TDftbPlus_registerSetHCallback


  !> Returns the nr. of k-points describing the system.
  function TDftbPlus_nrOfKPoints(this) result(nKpts)

    !> Instance
    class(TDftbPlus), intent(in) :: this

    !> Nr. of k-points
    integer :: nKpts

    call this%checkInit()

    nKpts = nrOfKPoints(this%main)

  end function TDftbPlus_nrOfKPoints


  !> Returns the nr. of spin channels
  function TDftbPlus_nrOfSpinChannels(this) result(nSpin)

    !> Instance
    class(TDftbPlus), intent(in) :: this

    !> Nr. of spin channels
    integer :: nSpin

    call this%checkInit()

    nSpin = this%main%nSpin

  end function TDftbPlus_nrOfSpinChannels


  !> Returns the atomic masses for each atom in the system.
  subroutine TDftbPlus_getAtomicMasses(this, mass)

    !> Instance
    class(TDftbPlus), intent(in) :: this

    !> Masses for each species of the system
    real(dp), intent(out) :: mass(:)

    call this%checkInit()

    call getAtomicMasses(this%main, mass)

  end subroutine TDftbPlus_getAtomicMasses


  !> Returns the number of orbitals for each atom in the system
  subroutine TDftbPlus_getNOrbAtoms(this, nOrbs)

    !> Instance
    class(TDftbPlus), intent(inout) :: this

    !> Number of basis functions associated with each atom
    integer, intent(out) :: nOrbs(:)

    nOrbs(:) = this%main%orb%nOrbAtom

  end subroutine TDftbPlus_getNOrbAtoms


  !> Gets the cutoff distance used for interactions
  function TDftbPlus_getCutOff(this) result(cutOff)

    !> Instance
    class(TDftbPlus), intent(inout) :: this

    !> Cutoff distance
    real(dp) :: cutOff

    call this%checkInit()

    cutOff = getCutOff(this%main)

  end function TDftbPlus_getCutOff


  !> Checks whether the type is already initialized and stops the code if not.
  subroutine TDftbPlus_checkInit(this)

    !> Instance.
    class(TDftbPlus), intent(in) :: this

    if (.not. this%isInitialised) then
      call error("Received uninitialized TDftbPlus instance")
    end if

  end subroutine TDftbPlus_checkInit


  !> Reads out the atomic angular momenta from an SK-file
  !!
  !! NOTE: This only works with handcrafted (non-standard) SK-files, where the nr. of shells
  !!   has been added as 3rd entry to the first line of the homo-nuclear SK-files.
  !!
  function getMaxAngFromSlakoFile(slakoFile) result(maxAng)

    !> Instance.
    character(len=*), intent(in) :: slakoFile

    !> Maximal angular momentum found in the file
    integer :: maxAng

    real(dp) :: dr
    integer :: nGridPoints, nShells
    type(TFileDescr) :: fd

    call openFile(fd, slakoFile, mode="r")
    read(fd%unit, *) dr, nGridPoints, nShells
    call closeFile(fd)
    maxAng = nShells - 1

  end function getMaxAngFromSlakoFile


  !> Converts atom types to species
  subroutine convertAtomTypesToSpecies(typeNumbers, species, speciesNames, typeNames)

    !> Type number of each atom is the system. It can be arbitrary number (e.g. atomic number)
    integer, intent(in) :: typeNumbers(:)

    !> Species index for each atom (1 for the first atom type found, 2 for the second, etc.)
    integer, allocatable, intent(out) :: species(:)

    !> Names of each species, usually X1, X2 unless typeNames have been specified.
    character(len=*), allocatable, intent(out) :: speciesNames(:)

    !> Array of type names, indexed by the type numbers.
    character(len=*), intent(in), optional :: typeNames(:)

    integer, allocatable :: uniqueTypeNumbers(:)
    integer :: nAtom, nSpecies
    integer :: iAt, iSp, curType

    nAtom = size(typeNumbers)

    allocate(uniqueTypeNumbers(nAtom))
    nSpecies = 0
    do iAt = 1, nAtom
      curType = typeNumbers(iAt)
      if (.not. any(uniqueTypeNumbers(1:nSpecies) == curType)) then
        nSpecies = nSpecies + 1
        uniqueTypeNumbers(nSpecies) = curType
      end if
    end do

    allocate(species(nAtom))
    do iSp = 1, nSpecies
      where (typeNumbers == uniqueTypeNumbers(iSp))
        species = iSp
      end where
    end do

    allocate(speciesNames(nSpecies))
    do iSp = 1, nSpecies
      if (present(typeNames)) then
        speciesNames(iSp) = typeNames(uniqueTypeNumbers(iSp))
      else
        write(speciesNames(iSp), "(A,I0)") "X", iSp
      end if
    end do

  end subroutine convertAtomTypesToSpecies


  !> Check whether speciesNames has changed between calls to DFTB+
  subroutine TDftbPlus_checkSpeciesNames(this, inputSpeciesNames)

    !> Instance
    class(TDftbPlus),  intent(inout) :: this

    !> Chemical species labels
    character(len=*), intent(in) :: inputSpeciesNames(:)

    logical :: tSpeciesNameChanged

    call this%checkInit()

    tSpeciesNameChanged = checkSpeciesNames(this%env, this%main, inputSpeciesNames)

    if(tSpeciesNameChanged)then
      call error('speciesNames has changed between calls to DFTB+. This will cause erroneous&
          & results.' // newline // 'Instead call destruct and then fully re-initialize.')
    else
       continue
    endif

  end subroutine TDftbPlus_checkSpeciesNames


  !> Set species and all variables/data dependent on it
  subroutine TDftbPlus_setSpeciesAndDependents(this, inputSpeciesNames, inputSpecies)

    !> Instance
    class(TDftbPlus), intent(inout) :: this

    !> Type of each atom (nAllAtom)
    integer, intent(in) :: inputSpecies(:)

    !> Labels of atomic species (nSpecies)
    character(len=*), intent(in) :: inputSpeciesNames(:)

    call this%checkInit()
    call this%checkSpeciesNames(inputSpeciesNames)
    call updateDataDependentOnSpeciesOrdering(this%env, this%main, inputSpecies)

  end subroutine TDftbPlus_setSpeciesAndDependents


  !> Derivatives of atomic charges w.r.t. coordinates of atoms, and optionally, w.r.t. coordinates
  !! of external point charges
  subroutine TDftbPlus_getChargeDerivatives(this, dqdx, wrtAtoms, dqdxExt, dxExtCharges)
    use dftbp_derivs_perturb, only : responseSolverTypes, TResponse_init

    !> Instance
    class(TDftbPlus), intent(inout) :: this

    !> Output: charge derivatives w.r.t. coordinates of atoms
    real(dp), optional, intent(out) :: dqdx(:,:,:)

    !> List of atoms to calculate the derivatives w.r.t. coordinates
    integer, optional, intent(in) :: wrtAtoms(:)

    !> Output: charge derivatives w.r.t. coordinates of external point charges
    real(dp), optional, intent(out) :: dqdxExt(:,:,:)

    !> List of MM atoms to calculate the derivatives of charges w.r.t. coordinates of those MM atoms
    integer, optional, intent(in) :: dxExtCharges(:)

    call this%checkInit()
    if (this%main%tCoordsChanged) then
      call error(["Charge derivatives require a ground state solution first.",&
          & "Request an energy before calling this routine.           "])
    end if
    if (this%main%tPeriodic) then
      if (this%main%tLatticeChanged) then
        call error(["Charge derivatives require a ground state solution first.",&
            & "Request an energy before calling this routine.           "])
      end if
    end if
    if (present(dxExtCharges) .and. .not. this%main%tExtChrg) then
      call error("Perturbation wrt to external charges requested, but no external charges present")
    end if
    if (.not. allocated(this%main%response)) then
      write(this%env%stdOut, *)"Making a generic initialization of settings for coupled-perturbed&
          & response"
      allocate(this%main%response)
      ! eigenvalue-based, non-fixed Fermi level, degeneracy tolerances of 1E-9 and static:
      call TResponse_init(this%main%response, responseSolverTypes%spectralSum, .false., 1.0E-9_dp,&
          & 0.0_dp)
      if (this%main%tSccCalc) then
        this%main%maxPerturbIter = 100
        this%main%perturbSccTol = 1.0e-5_dp
      end if
    end if

    @:ASSERT(present(dqdx) .or. .not.present(wrtAtoms))
    @:ASSERT(present(dqdxExt) .or. .not.present(dxExtCharges))
    @:ASSERT(.not.present(dqdxExt) .or. this%main%nExtChrg > 0)

    call getChargeDerivatives(this%env, this%main, dqdx=dqdx, dxAtoms=wrtAtoms, dqdxExt=dqdxExt,&
        & dxExtCharges=dxExtCharges)

  end subroutine TDftbPlus_getChargeDerivatives


  !> Initialise propagators for electron and nuclei dynamics
  subroutine TDftbPlus_initializeTimeProp(this, dt, tdFieldThroughAPI, tdCoordsAndVelosThroughAPI)

    !> Instance
    class(TDftbPlus), intent(inout) :: this

    !> Time step
    real(dp), intent(in) :: dt

    !> Field will be provided through the API?
    logical, intent(in) :: tdFieldThroughAPI

    !> Coords and velocities will be provided at each step through the API?
    logical, intent(in) :: tdCoordsAndVelosThroughAPI

    call initializeTimeProp(this%env, this%main, dt, tdFieldThroughAPI, tdCoordsAndVelosThroughAPI)

  end subroutine TDftbPlus_initializeTimeProp


  !> Initialise propagators for electron and nuclei dynamics
  subroutine TDftbPlus_finalizeTimeProp(this)

    !> Instance
    class(TDftbPlus), intent(inout) :: this

    call finalizeTimeProp(this%env, this%main)

  end subroutine TDftbPlus_finalizeTimeProp


  !> Propagate one time step for electron and nuclei dynamics
  subroutine TDftbPlus_doOneTdStep(this, iStep, dipole, energy, atomNetCharges,&
      & coord, force, occ)

    !> Instance
    class(TDftbPlus), intent(inout) :: this

    !> Present step of dynamics
    integer, intent(in) :: iStep

    !> Dipole moment
    real(dp), optional, intent(out) :: dipole(:,:)

    !> Data type for energy components and total
    real(dp), optional, intent(out) :: energy

    !> Negative gross charge
    real(dp), optional, intent(out) :: atomNetCharges(:,:)

    !> Atomic coordinates
    real(dp), optional, intent(out) :: coord(:,:)

    !> Forces (3, nAtom)
    real(dp), optional, intent(out) :: force(:,:)

    !> Molecular orbital projected populations
    real(dp), optional, intent(out) :: occ(:)

    call doOneTdStep(this%env, this%main, iStep, dipole=dipole, energy=energy,&
        & atomNetCharges=atomNetCharges, coordOut = coord, force=force, occ=occ)

  end subroutine TDftbPlus_doOneTdStep


  !> Sets electric field for td propagation
  subroutine TDftbPlus_setTdElectricField(this, field)

    !> Instance
    class(TDftbPlus), intent(inout) :: this

    !> Electric field components
    real(dp), intent(in) :: field(3)

    if (allocated(this%main%solvation)) then
      if (this%main%solvation%isEFieldModified()) then
        call error("External fields currently unsupported for this solvent model")
      end if
    end if

    call setTdElectricField(this%main, field)

  end subroutine TDftbPlus_setTdElectricField


  !> Set atomic coordinates and velocities for MD
  subroutine TDftbPlus_setTdCoordsAndVelos(this, coords, velos)

    !> Instance
    class(TDftbPlus), intent(inout) :: this

    !> Coordinates
    real(dp), intent(in) :: coords(3, this%main%nAtom)

    !> Velocities
    real(dp), intent(in) :: velos(3, this%main%nAtom)

    call setTdCoordsAndVelos(this%main, coords, velos)

  end subroutine TDftbPlus_setTdCoordsAndVelos


  !> Returns forces from time dependent propagation
  subroutine TDftbPlus_getTdForces(this, forces)

    !> Instance
    class(TDftbPlus), intent(inout) :: this

    !> Forces (3, nAtom)
    real(dp), intent(out) :: forces(:,:)

    call getTdForces(this%main, forces)

  end subroutine TDftbPlus_getTdForces

end module dftbp_api
