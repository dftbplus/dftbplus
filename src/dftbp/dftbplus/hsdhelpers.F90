!--------------------------------------------------------------------------------------------------!
!  DFTB+: general package for performing fast atomistic simulations                                !
!  Copyright (C) 2006 - 2026  DFTB+ developers group                                               !
!                                                                                                  !
!  See the LICENSE file for terms of usage and distribution.                                       !
!--------------------------------------------------------------------------------------------------!

#:include "common.fypp"
#:include "error.fypp"

!> HSD-parsing related helper routines.
module dftbp_dftbplus_hsdhelpers
  use dftbp_common_environment, only : TEnvironment
  use dftbp_common_exceptions, only : TDownFrame, TExceptionFrame, TGeneralError,&
      & TStopRequest
  use dftbp_common_globalenv, only : tIoProc
  use dftbp_dftbplus_inputdata, only : TInputData
  use dftbp_dftbplus_parser, only : parseHsdTree, readHsdFile, rootTag, TParserFlags
  use dftbp_extlibs_xmlf90, only : fnode
  use dftbp_io_hsdparser, only : dumpHSD, THsdTree
  use dftbp_io_hsdutils, only : getChild
  use dftbp_io_hsdutils2, only : warnUnprocessedNodes
  implicit none (type, external)

  private
  public :: parseHsdInput, doPostParseJobs


  !> Name of the DFTB+ input file
  character(*), parameter :: hsdFileName = "dftb_in.hsd"

  !> Name of the DFTB+ processed input file
  character(*), parameter :: hsdProcFileName = "dftb_pin.hsd"

contains

  !> Parses input file and returns initialised input structure
  subroutine parseHsdInput(upFrame, env, input)

    !> Exception frame
    class(TExceptionFrame), intent(inout) :: upFrame

    !> Environment
    type(TEnvironment), intent(in) :: env

    !> Input data parsed from the input file
    type(TInputData), intent(out) :: input

    type(THsdTree) :: hsdTree
    type(TParserFlags) :: parserFlags
    type(TDownFrame) :: downFrame

    @:FEXCEPT_INIT_UP_FRAME(upFrame)
    
    call ensureInputFilePresence(downFrame)
    @:FEXCEPT_PROPAGATE(downFrame, upFrame)
    write(env%stdout, "(A)") "Reading input file '" // hsdFileName // "'"
    call readHsdFile(downFrame, hsdFileName, hsdTree)
    @:FEXCEPT_PROPAGATE(downFrame, upFrame)

    call parseHsdTree(env, hsdTree%document, input, parserFlags)
    call doPostParseJobs(downFrame, env%stdOut, hsdTree%document, parserFlags)
    @:FEXCEPT_PROPAGATE(downFrame, upFrame)

  end subroutine parseHsdInput


  !> Checks whether input file is present and stops if not
  subroutine ensureInputFilePresence(upFrame)

    !> Exception frame
    class(TExceptionFrame), intent(inout) :: upFrame

    character(:), allocatable :: msg
    logical :: fileFound

    @:FEXCEPT_INIT_UP_FRAME(upFrame)

    inquire(file=hsdFileName, exist=fileFound)
    if (.not. fileFound) then
      msg = "Input file '" // hsdFileName // "' not found."
      @:FEXCEPT_RAISE_ERROR(upFrame, TGeneralError(message=msg))
    end if

  end subroutine ensureInputFilePresence


  !> Execute parser related tasks (warning, processed input dumping) needed after parsing
  subroutine doPostParseJobs(upFrame, output, hsdTree, parserFlags)

    !> Exception frame
    class(TExceptionFrame), intent(inout) :: upFrame

    !> Output unit for human readable messages
    integer, intent(in) :: output

    !> Tree representation of the HSD input
    type(fnode), pointer, intent(in) :: hsdTree

    !> Parser specific settings in the output
    type(TParserFlags), intent(in) :: parserFlags

    type(fnode), pointer :: root
    type(TDownFrame) :: downFrame

    @:FEXCEPT_INIT_UP_FRAME(upFrame)

    call getChild(hsdTree, rootTag, root)

    ! Issue warning about unprocessed nodes
    call warnUnprocessedNodes(output, root, parserFlags%tIgnoreUnprocessed)

    ! Dump processed tree in HSD and XML format
    if (tIoProc .and. parserFlags%tWriteHSD) then
      call dumpHSD(downFrame, hsdTree, hsdProcFileName)
      @:FEXCEPT_PROPAGATE(downFrame, upFrame)
      write(output, '(/,/,A)') "Processed input in HSD format written to '" // hsdProcFileName&
          & // "'"
    end if

    ! Stop, if only parsing is required
    if (parserFlags%tStop) then
      @:FEXCEPT_RAISE_ERROR(upFrame,&
          & TStopRequest(message="Keyword 'StopAfterParsing' is set to Yes."))
    end if

  end subroutine doPostParseJobs


end module dftbp_dftbplus_hsdhelpers
