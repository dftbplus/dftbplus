!--------------------------------------------------------------------------------------------------!
!  DFTB+: general package for performing fast atomistic simulations                                !
!  Copyright (C) 2006 - 2026  DFTB+ developers group                                               !
!                                                                                                  !
!  See the LICENSE file for terms of usage and distribution.                                       !
!--------------------------------------------------------------------------------------------------!

#:include 'common.fypp'
#:include 'error.fypp'

!> Contains the HSD (Human readable Structured Data) parser.
!>
!> The HSD format is a more or less user friendly input format, which can be easily converted to a
!> simplified XML format. The parser returns a DOM-tree, which can be further processed. The
!> returned tree contains also information about the original name and position of the keywords in
!> the original HSD format, in order to enable user friendly error messages if inconsistent data are
!> detected during the processing of the DOM-tree.
!>
!> For the specification of the HSD format see the sample input
module dftbp_io_hsdparser
  use dftbp_common_exceptions, only : TDownFrame, TExceptionFrame, TGeneralError
  use dftbp_common_file, only : closeFile, openFile, TFileDescr, TOpenOptions
  use dftbp_extlibs_xmlf90, only : appendChild, assignment(=), char, createDocumentNode,&
      & createElement, createTextNode, destroyNode, fnode, getAttribute, getAttributeNode,&
      & getFirstChild, getNextSibling, getNodeName, getNodeType, getNodeValue, getParentNode, len,&
      & normalize, prepend_to_string, removeChild, setAttribute, string, TEXT_NODE
  use dftbp_io_charmanip, only : convertWhitespaces, getFirstOccurance, i2c, newline, tolower,&
      & trim2, unquote, unquotedIndex, unquotedScan, whiteSpaces
  use dftbp_io_linereader, only : TLineReader
  use dftbp_io_xmlutils, only : getFirstChildByName
  implicit none (type, external)


  private
  public :: parseHSD, dumpHSD, newline
  public :: THsdTree
  public :: getNodeHSDName, getHSDPath
  public :: attrStart, attrEnd, attrFile, attrName, attrModifier, attrList


  !> Owner of a tree representing an HSD document.
  !!
  !! The tree is destroyed when the instance is finalized, e.g. when it goes out of scope, also if
  !! an exception is propagated through the routine owning it. It can be destroyed earlier by
  !! calling destruct(). Can not be used in an assignment and should not be used in sourced
  !! allocations.
  !!
  type :: THsdTree

    !> Document node of the tree (unassociated, if the instance does not hold any tree)
    type(fnode), pointer :: document => null()

  contains
    procedure :: destruct => THsdTree_destruct
    procedure :: release => THsdTree_release
    procedure, private :: THsdTree_assign
    generic :: assignment(=) => THsdTree_assign
    final :: THsdTree_final_
  end type THsdTree


  !> Wrapper around the parsing function
  interface parseHSD
    module procedure parseHSD_file
    module procedure parseHSD_opened
  end interface parseHSD


  !> Wrapper around the HSD dumping
  interface dumpHSD
    module procedure dumpHSD_file
    module procedure dumpHSD_opened
  end interface dumpHSD

  ! Main token separator characters

  !> number of separator character strings
  integer, parameter :: nSeparator = 7

  !> XML includer
  character(len=*), parameter :: sIncludeXML = "<<!"

  !> include parsed material
  character(len=*), parameter :: sIncludeParsed = "<<+"

  !> include unparsed material
  character(len=*), parameter :: sIncludeUnparsed = "<<<"

  !> open for a single thing
  character(len=*), parameter :: sSingleOpen = "=  "

  !> open region
  character(len=*), parameter :: sOpen = "{  "

  !> close region
  character(len=*), parameter :: sClose = "}  "

  !> close region
  character(len=*), parameter :: sSingleClose = ";  "

  !> Collect together as an array
  character(len=*), parameter :: separators(nSeparator) = &
      &(/ sIncludeXML, sIncludeParsed, sIncludeUnparsed, &
      &sSingleOpen, sOpen, sClose, sSingleClose /)

  ! Other parsed characters

  !> open modifier
  character(len=*), parameter :: sModifierOpen = "["

  !> close modifier
  character(len=*), parameter :: sModifierClose = "]"

  !> comment mark
  character(len=*), parameter :: sComment = "#"

  ! Extension related stuff

  !> number of parser tag extensions
  integer, parameter :: nExtension = 5

  !> Extend with things, or halt
  character(len=*), parameter :: sExtendIfPresentOrDie = "+"

  !> Optionally extend if present
  character(len=*), parameter :: sExtendIfPresent = "?"

  !> Extend with 0 or more instances
  character(len=*), parameter :: sExtendIfPresentOrCreate = "*"

  !> create if missing
  character(len=*), parameter :: sCreateIfNotPresent = "/"

  !> replace if present, or create
  character(len=*), parameter :: sReplaceIfPresentOrCreate = "!"

  !> Collect together as an array
  character(len=*), parameter :: extensions(nExtension) = &
      &(/ sExtendIfPresentOrDie, sExtendIfPresent, sExtendIfPresentOrCreate, &
      &sCreateIfNotPresent, sReplaceIfPresentOrCreate /)

  ! Name and file descriptors for standard input/output

  !> Forbidden (even if quoted) characters in the iput
  character(len=*), parameter :: forbiddenChars = "<>"

  ! Attribute names

  !> Start of attribute
  character(len=*), parameter :: attrStart = "start"

  !> end of attribute
  character(len=*), parameter :: attrEnd = "end"

  !> file name
  character(len=*), parameter :: attrFile = "file"

  !> attribte name
  character(len=*), parameter :: attrName = "name"

  !> modifier label
  character(len=*), parameter :: attrModifier = "m"

  !> list label
  character(len=*), parameter :: attrList = "l"


contains


  !> Parser HSD format from a file
  subroutine parseHSD_file(upFrame, initRootName, file, hsdTree)

    !> Exception frame
    class(TExceptionFrame), intent(inout) :: upFrame

    !> Name of the root tag, which should contain the parsed tree
    character(len=*), intent(in) :: initRootName

    !> Name of the file (used in error messages)
    character(len=*), intent(in) :: file

    !> Tree of the parsed input on exit (in case of an exception, it may contain a partial tree)
    type(THsdTree), intent(out) :: hsdTree

    type(TFileDescr) :: fd
    type(TDownFrame) :: downFrame
    integer :: iostat

    @:FEXCEPT_INIT_UP_FRAME(upFrame)

    ! Explicitely setting "stream" access to avoid record length issues
    call openFile(fd, file,&
        & options=TOpenOptions(status='old', action='read', access='stream'), iostat=iostat)
    if (iostat /= 0) then
      @:FEXCEPT_RAISE_ERROR(upFrame, TGeneralError(message="Could not open file '" // file // "'"))
    end if
    ! The file is closed by the finalizer of fd, if an exception is propagated
    call parseHSD_opened(downFrame, initRootName, fd%unit, file, hsdTree)
    @:FEXCEPT_PROPAGATE(downFrame, upFrame)

  end subroutine parseHSD_file


  !> Parses HSD format from an already opened file
  subroutine parseHSD_opened(upFrame, initRootName, fd, file, hsdTree)

    !> Exception frame
    class(TExceptionFrame), intent(inout) :: upFrame

    !> Name of the root tag, which should contain the parsed tree
    character(len=*), intent(in) :: initRootName

    !> File descriptor of the open file containing the input
    integer, intent(in) :: fd

    !> Name of the file (used in error messages)
    character(len=*), intent(in), optional :: file

    !> Tree of the parsed input on exit (in case of an exception, it may contain a partial tree)
    type(THsdTree), intent(out) :: hsdTree

    logical, parameter :: parsedTypes(nSeparator) = .true.
    type(fnode), pointer :: rootNode, returnedPlaceholder
    logical :: tFinished
    integer :: curLine
    character(:), allocatable :: rootName, curFile, residual
    type(TLineReader) :: lineReader
    type(TDownFrame) :: downFrame

    @:FEXCEPT_INIT_UP_FRAME(upFrame)

    if (present(file)) then
      curFile = file
    else
      curFile = "???"
    end if

    rootName = tolower(initRootName)
    hsdTree%document => createDocumentNode()
    rootNode => createElement(trim(rootName))
    returnedPlaceholder => appendChild(hsdTree%document, rootNode)
    curLine = 0
    lineReader = TLineReader(fd)
    call parse_recursive(downFrame, rootNode, 0, residual, .false., lineReader, curFile, 0,&
        & curLine, parsedTypes, .false., tFinished)
    ! All nodes created so far are attached to the tree, so a partial tree is freed together with
    ! hsdTree, if an exception is propagated
    @:FEXCEPT_PROPAGATE(downFrame, upFrame)

  end subroutine parseHSD_opened


  !> Recursive parsing routine for the HSD parser making the actual work
  recursive subroutine parse_recursive(upFrame, curNode, depth, residual, tRightValue, lineReader,&
      & curFile, fileDepth, curLine, parsedTypes, tNew, tFinished)

    !> Exception frame
    class(TExceptionFrame), intent(inout) :: upFrame

    !> Node which should contain parsed input
    type(fnode), pointer :: curNode

    !> Number of open blocks/assignments.
    integer, intent(in) :: depth

    !> Unparsed text from the previous line
    character(:), allocatable, intent(inout) :: residual

    !> Is next parsed token a right value of an assignment?
    logical, intent(in) :: tRightValue

    !> Line reader
    type(TLineReader), intent(inout) :: lineReader

    !> Name of the current input file
    character(*), intent(in) :: curFile

    !> Number of open files
    integer, intent(in) :: fileDepth

    !> Number of current line in the current file
    integer, intent(inout) :: curLine

    !> True for those separators, which should be parsed
    logical, intent(in) :: parsedTypes(nSeparator)

    !> True, if the current node has been newly created
    logical, intent(in) :: tNew

    !> True, if parsing is done
    logical, intent(out) :: tFinished

    character(:), allocatable :: strLine, word

    type(fnode), pointer :: childNode, returnedPlaceholder
    type(string) :: buffer
    type(TFileDescr) :: newFile
    type(TLineReader) :: newLineReader
    integer :: iostat
    integer :: iType, sepPos
    integer :: newCurLine
    logical :: tTagClosed, tNewNodeCreated
    logical :: newParsedTypes(nSeparator)
    integer :: nTextLine
    integer :: iTmp
    integer :: nodetype
    type(TDownFrame) :: downFrame

    @:FEXCEPT_INIT_UP_FRAME(upFrame)

    tTagClosed = .false.
    tFinished = .false.
    tNewNodeCreated = .false.
    nTextLine = 0
    nodetype = 0

    if (.not. allocated(residual)) residual = ""

    lpMain: do while ((.not. tTagClosed) .and. (.not. tFinished))

      !! Read in next line or process residual from last line.
      if (len_trim(residual) /= 0) then
        strLine = adjustl(residual)
        residual = ""
      else
        curLine = curLine + 1
        call lineReader%readLine(strLine, iostat)
        if (iostat /= 0) then
          tTagClosed = .true.
          if (depth /= 0) then
            call getAttribute(curNode, attrStart, buffer)
            @:FEXCEPT_RAISE_ERROR(upFrame, parsingError_("Unexpected end of input (probably open&
                & node at line " // char(buffer) // " or after).", curFile, curLine))
          end if
          !! If outermost file, we are ready
          if (fileDepth == 0) then
            tFinished = .true.
          end if
          exit
        end if
        call convertWhitespaces(strLine)
        strLine = adjustl(strLine)
      end if

      !! Remove comments
      iTmp = unquotedIndex(strLine, sComment)
      if (iTmp /= 0) then
        strLine = strLine(:iTmp-1)
      end if

      !! Get first occurrence of any separator
      call getFirstOccurance(strLine, separators, parsedTypes, iType, sepPos)

      !! Handle various closing operators.
      select case (iType)
      case (6)
        !! Block closing char on level zero is invalid
        if (depth == 0) then
          @:FEXCEPT_RAISE_ERROR(upFrame, parsingError_("Invalid block closing sign.", curFile,&
              & curLine))
        end if
        !! If block closing char is not first char of the line, text before it
        !! will be appended as text, and residual line reparsed in next cycle
        if (sepPos == 1) then
          tTagClosed = .true.
          residual = strLine(sepPos+1:)
        else
          iType = 0
          residual = strLine(sepPos:)
          strLine = strLine(:sepPos-1)
        end if
      case (7)
        if (tRightValue) then
          !! Single assignment is terminated by a semi-colon. Text after
          !! semicolon must be reparsed in next cycle.
          iType = 0
          residual = strLine(sepPos+1:)
          strLine = strLine(:sepPos-1)
          tTagClosed = .true.
        else
          @:FEXCEPT_RAISE_ERROR(upFrame, parsingError_("Invalid assignment separator", curFile,&
              & curLine))
        end if
      end select

      !! Ignore empty lines
      if (len_trim(strLine) == 0) then
        cycle lpMain
      end if

      !! Check for forbidden characters in the current line
      if (.not. (iType == 1 .or. iType == 2 .or. iType == 3)) then
        call checkForbiddenChars(downFrame, strLine, curFile, curLine)
        @:FEXCEPT_PROPAGATE(downFrame, upFrame)
      end if

      !! Process non-closing separators
      select case (iType)
      case(0)
        if (nodetype > 0) then
          @:FEXCEPT_RAISE_ERROR(upFrame, parsingError_("Node already contains subnodes, no text&
              & content allowed any more", curFile, curLine))
        end if
        !! No separator found -> Add entire line as text
        !! If current node already contains text, prepend newline before
        !! appending. (Otherwise newlines in the text would get lost.)
        if (associated(curNode)) then
          nTextLine = nTextLine + 1
          if (nTextLine > 1) then
            childNode => createTextNode(newline // trim(strLine))
          else
            childNode => createTextNode(trim(strLine))
          end if
          returnedPlaceholder => appendChild(curNode, childNode)
        end if
        nodetype = -1

      case(1)
        !! XML inclusion
        @:FEXCEPT_RAISE_ERROR(upFrame,&
            & TGeneralError(message="Mixed XML input in HSD input no longer supported"))

      case(2, 3)
        !! File inclusion operator -> append content of new file to current node
        if (associated(curNode)) then
          if (sepPos /= 1) then
            @:FEXCEPT_RAISE_ERROR(upFrame, parsingError_("Invalid character before file inclusion&
                & operator", curFile, curLine))
          end if
          strLine = adjustl(unquote(strLine))
          if (iType == 2) then
            word = adjustl(strLine(len(sIncludeParsed)+1:len_trim(strLine)))
          else
            word = adjustl(strLine(len(sIncludeUnparsed)+1:len_trim(strLine)))
          end if

          if (len_trim(word) == 0) then
            @:FEXCEPT_RAISE_ERROR(upFrame, parsingError_("No file name specified after the&
                & inclusion operator.", curFile, curLine))
          end if

          ! Explicitely setting "stream" access to avoid record length issues
          call openFile(newFile, word,&
              & options=TOpenOptions(status='old', action='read', access='stream'), iostat=iostat)
          if (iostat /= 0) then
            @:FEXCEPT_RAISE_ERROR(upFrame, parsingError_("Error in opening file '" // trim(word)&
                & // "'.", curFile, curLine))
          end if
          newLineReader = TLineReader(newFile%unit)
          strLine = ""
          newCurLine = 0
          if (iType == 2) then
            !! Everything is parsed
            newParsedTypes = (/ .true., .true., .true., .true., .true., &
                &.true., .true. /)
          else
            !! Nothing is parsed
            newParsedTypes = (/ .false., .false., .false., .false., .false., &
                &.false., .false. /)
          end if
          ! The file is closed by the finalizer of newFile, if an exception is propagated
          call parse_recursive(downFrame, curNode, 0, strLine, .false., newLineReader, word,&
              & fileDepth + 1, newCurLine, newParsedTypes, .false., tFinished)
          @:FEXCEPT_PROPAGATE(downFrame, upFrame)
          call closeFile(newFile)
        end if

      case(4)
        !! Assignment
        if (nodetype < 0) then
          @:FEXCEPT_RAISE_ERROR(upFrame, parsingError_("Node already contains free text, no child&
              & nodes allowed any more", curFile, curLine))
        end if
        word = adjustl(strLine(:sepPos-1))
        strLine = adjustl(strLine(sepPos+1:))
        if (len_trim(word) == 0) then
          @:FEXCEPT_RAISE_ERROR(upFrame, parsingError_("Missing field name on the left of the&
              & assignment.", curFile, curLine))
        elseif (len_trim(strLine) == 0) then
          @:FEXCEPT_RAISE_ERROR(upFrame, parsingError_("Missing value on the right of the&
              & assignment.", curFile, curLine))
        elseif (nTextLine > 0) then
          @:FEXCEPT_RAISE_ERROR(upFrame, parsingError_("Unparsed text before current node",&
              & curFile, curLine))
        end if
        if (associated(curNode)) then
          call createChildNode(downFrame, curNode, word, curLine, curFile, childNode)
          @:FEXCEPT_PROPAGATE(downFrame, upFrame)
          tNewNodeCreated = .true.
        else
          childNode => null()
        end if
        !! Only block opening/closing sign and single child separator are parsed
        newParsedTypes = (/ .false., .false., .false., .false., .true., &
            &.true., .true. /)
        call parse_recursive(downFrame, childNode, depth+1, strLine, .true., lineReader, curFile,&
            & fileDepth, curLine, newParsedTypes, tNewNodeCreated, tFinished)
        @:FEXCEPT_PROPAGATE(downFrame, upFrame)
        residual = strLine
        nodetype = 1

      case(5)
        if (nodetype < 0) then
          @:FEXCEPT_RAISE_ERROR(upFrame, parsingError_("Node already contains free text, no child&
              & nodes allowed any more", curFile, curLine))
        end if
        !! Block opening sign
        word = adjustl(strLine(:sepPos-1))
        strLine = adjustl(strLine(sepPos+1:))
        if (nTextLine > 0) then
          @:FEXCEPT_RAISE_ERROR(upFrame, parsingError_("Unparsed text before current node",&
              & curFile, curLine))
        end if
        if (associated(curNode)) then
          ! Currently node without name is allowed to support "= {" construct
          ! Should be turned to parsing error to deprecate that construct.
          if (len_trim(word) == 0) then
            childNode => curNode
            call setAttribute(curNode, attrList, "")
            !call parsingError("Node without name not allowed.", curFile,&
            !    & curLine)
          else
            call createChildNode(downFrame, curNode, word, curLine, curFile, childNode)
            @:FEXCEPT_PROPAGATE(downFrame, upFrame)
            tNewNodeCreated = .true.
          end if
        else
          childNode => null()
        end if
        newParsedTypes = (/ .true., .true., .true., .true., .true., .true., &
            &.true. /)
        call parse_recursive(downFrame, childNode, depth+1, strLine, .false., lineReader, curFile,&
            & fileDepth, curLine, newParsedTypes, tNewNodeCreated, tFinished)
        @:FEXCEPT_PROPAGATE(downFrame, upFrame)
        residual = strLine
        nodetype = 1

      end select

      tTagClosed = tTagClosed .or. tRightValue

    end do lpMain

    !! Set end attribute on tag end and normalise text nodes
    if (tTagClosed .and. associated(curNode)) then
      if (tNew) then
        call setAttribute(curNode, attrEnd, i2c(curLine))
      end if
      if (nTextLine > 1) then
        call normalize(curNode)
      end if
    end if

  end subroutine parse_recursive


  !> Creates a child node with attributes related to the HSD input.
  subroutine createChildNode(upFrame, parentNode, childName, curLine, file, newChild)

    !> Exception frame
    class(TExceptionFrame), intent(inout) :: upFrame

    !> Parent node containing of the child to be created
    type(fnode), pointer :: parentNode

    !> Name of the new child
    character(*), intent(in) :: childName

    !> Number of the current line
    integer, intent(in) :: curLine

    !> Name of the current file
    character(*), intent(in) :: file

    !> Pointer to the new (appended) child node
    type(fnode), pointer :: newChild

    type(fnode), pointer :: returnedPlaceholder, sameChild
    character(:), allocatable :: lowerName, truncName, modifier
    logical :: tModifier, tCreate
    integer :: pos1, pos2, iType
    integer :: ii

    @:FEXCEPT_INIT_UP_FRAME(upFrame)

    truncName = childName
    lowerName = tolower(childName)

    !! Look for any extension operator
    iType = 0
    pos1 = 0
    do ii = 1, nExtension
      pos1 = len_trim(extensions(ii))
      if (lowerName(:pos1) == trim(extensions(ii))) then
        iType = ii
        exit
      end if
    end do

    !! Cut extension operator from the field name
    if (iType /= 0) then
      lowerName = lowerName(pos1+1:)
      truncName = truncName(pos1+1:)
    end if

    !! Look for modifier after field name
    tModifier = .false.
    pos1 = index(lowerName, sModifierOpen)
    pos2 = index(lowerName, sModifierClose)
    if (pos1 == 0) then
      if (pos2 /= 0) then
        @:FEXCEPT_RAISE_ERROR(upFrame, parsingError_("Unbalanced modifier opening sign.", file,&
            & curLine))
      end if
    else
      if (pos2 /= len_trim(lowerName)) then
        @:FEXCEPT_RAISE_ERROR(upFrame, parsingError_("Invalid character(s) after modifier closing&
            & sign.", file, curLine))
      end if
      !! Remove modifier from field name
      modifier = adjustl(truncName(pos1+1:pos2-1))
      lowerName = adjustl(lowerName(:pos1-1))
      truncName = adjustl(truncName(:pos1-1))
      tModifier = .true.
    end if

    !! Check if field name is nonempty
    if (len_trim(lowerName) == 0) then
      @:FEXCEPT_RAISE_ERROR(upFrame, parsingError_("Missing field name", file, curLine))
    end if

    !! Create child according extension operator
    tCreate = .false.
    if (iType == 0) then
      !! Create and append new node
      tCreate = .true.
    else
      !! Look for already present node with the same name
      sameChild => getFirstChildByName(parentNode, trim(lowerName))
      if (associated(sameChild)) then
        !! We have found a block with the same name
        if (iType == 4) then
          newChild => null()
          return
        elseif (iType == 5) then
          returnedPlaceholder => removeChild(parentNode, sameChild)
          call destroyNode(sameChild)
          tCreate = .true.
        else
          newChild => sameChild
        end if
      else
        !! We did not found a child with the same name
        select case (iType)
        case(1)
          @:FEXCEPT_RAISE_ERROR(upFrame, parsingError_("Containing block does not contain a(n) '"&
              & // trim(truncName) // "' block yet.", file, curLine))
        case(2)
          newChild => null()
          return
        case(3,4,5)
          tCreate = .true.
        end select
      end if
    end if

    !! Create and append the node
    if (tCreate) then
      newChild => createElement(trim(lowerName))
      returnedPlaceholder => appendChild(parentNode, newChild)
    end if

    !! Set useful attributes
    call setAttribute(newChild, attrStart, i2c(curLine))
    call setAttribute(newChild, attrName, trim(truncName))
    call setAttribute(newChild, attrFile, trim(file))
    if (tModifier) then
      call setAttribute(newChild, attrModifier, trim(modifier))
    end if

  end subroutine createChildNode


  !> Checks for forbidden characters and issue error message, if any found.
  subroutine checkForbiddenChars(upFrame, str, curFile, curLine)

    !> Exception frame
    class(TExceptionFrame), intent(inout) :: upFrame

    !> String to investigate
    character(len=*), intent(in) :: str

    !> Name of the current file
    character(len=*), intent(in) :: curFile

    !> Number of the current line in the current file
    integer, intent(in) :: curLine

    @:FEXCEPT_INIT_UP_FRAME(upFrame)

    if (scan(str, forbiddenChars) /= 0) then
      @:FEXCEPT_RAISE_ERROR(upFrame, parsingError_("Invalid character(s).", curFile, curLine))
    end if

  end subroutine checkForbiddenChars


  !> Returns a parsing error containing the file name and the line number.
  function parsingError_(message, file, line) result(error)

    !> Parsing error message
    character(len=*), intent(in) :: message

    !> Name of the current file
    character(*), intent(in) :: file

    !> Number of current line
    integer, intent(in) :: line

    !> Error containing the message, the file name and the line number
    type(TGeneralError) :: error

    error = TGeneralError(message="HSD parser error: File '" // trim(file) // "', Line "&
        & // i2c(line) // "." // newline // message)

  end function parsingError_


  !> Dumps a HSD tree in a file.
  subroutine dumpHSD_file(upFrame, myDoc, file, subnode)

    !> Exception frame
    class(TExceptionFrame), intent(inout) :: upFrame

    !> The DOM tree
    type(fnode), pointer :: myDoc

    !> Name of the file
    character(len=*), intent(in) :: file

    !> Whether passed node is an arbitrary node within the tree (or the tree top node otherwise).
    !> Default: .false.
    logical, optional, intent(in) :: subnode

    type(TFileDescr) :: fd
    integer :: iostat

    @:FEXCEPT_INIT_UP_FRAME(upFrame)

    ! Explicitely setting "stream" access to avoid record length issues
    call openFile(fd, file,&
        & options=TOpenOptions(status='replace', action='write', access='stream'), iostat=iostat)
    if (iostat /= 0) then
      @:FEXCEPT_RAISE_ERROR(upFrame, TGeneralError(message="Error in opening file '" // trim(file)&
          & // "' for the HSD output."))
    end if
    call dumpHSD_opened(myDoc, fd%unit, subnode)

  end subroutine dumpHSD_file


  !> Dumps a DOM-tree representing a HSD input in HSD format to an opened file.
  subroutine dumpHSD_opened(myDoc, fd, subnode)

    !> The DOM tree
    type(fnode), pointer :: myDoc

    !> File descriptor for an open file where output should go.
    integer, intent(in) :: fd

    !> Whether passed node is an arbitrary node within the tree (or the tree top node otherwise).
    !> Default: .false.
    logical, optional, intent(in) :: subnode

    type(fnode), pointer :: rootNode
    type(fnode), pointer :: child
    type(string) :: buffer
    logical :: subnode_

    if (present(subnode)) then
      subnode_ = subnode
    else
      subnode_ = .false.
    end if
    if (subnode_) then
      rootNode => myDoc
    else
      rootNode => getFirstChild(myDoc)
    end if
    if (.not. associated(rootNode)) then
      return
    end if
    child => getFirstChild(rootNode)
    do while (associated(child))
      call dumpHSD_recursive(child, 0, fd, .false., buffer)
      child => getNextSibling(child)
    end do

  end subroutine dumpHSD_opened


  !> Recursive workhorse for the dumpHSD routine.
  recursive subroutine dumpHSD_recursive(node, indent, fd, tRightValue, buffer)

    !> Node to dump
    type(fnode),      pointer :: node

    !> Current indentation level
    integer, intent(in) :: indent

    !> File descriptor for an open file where output should go
    integer, intent(in) :: fd

    !> Is current node the right hand side of an assignment?
    logical,          intent(in) :: tRightValue

    !> Buffer for storing temporary strings
    type(string),     intent(inout) :: buffer

    type(fnode), pointer :: child, attr
    logical :: tOpenBlock

    !! Text nodes are printed including trailing newline. No further processing
    if (getNodeType(node) == TEXT_NODE) then
      call getNodeValue(node, buffer)
      write (fd, "(A)", advance="yes") trim2(char(buffer))
      return
    end if

    !! If left value -> indent
    if (.not. tRightValue) then
      write (fd, "(A)", advance="no") repeat(" ", indent)
    end if

    !! Get and print tag name
    attr => getAttributeNode(node, attrName)
    if (associated(attr)) then
      call getNodeValue(attr, buffer)
    else
      call getNodeName(node, buffer)
    end if
    write (fd, "(A)", advance="no") char(buffer)

    !! Get and print modifier
    attr => getAttributeNode(node, attrModifier)
    if (associated(attr)) then
      call getNodeValue(attr, buffer)
      if (len(buffer) > 0) then
        write (fd, "(' ',A,A,A)", advance="no") trim(sModifierOpen), &
            &char(buffer), trim(sModifierClose)
      end if
    end if

    child => getFirstChild(node)
    if (tRightValue) then
      if (associated(child)) then
        !! Children exist -> open block
        write (fd, "(' ',A)", advance="yes") trim(sOpen)
        tOpenBlock = .true.
      else
        !! No children -> Open and close block immediately and return
        write (fd, "(' ',A,A)", advance="yes") trim(sOpen), trim(sClose)
        return
      end if
    else
      !! We are the left hand side of an assignment -> write assignment sign
      write (fd, "(' ',A,' ')", advance="no") trim(sSingleOpen)
      attr => getAttributeNode(node, attrList)
      if (associated(child)) then
        tOpenBlock = .false.
        if (associated(attr) .or. associated(getNextSibling(child))) then
          !! RHS has many children or is signed as block -> open a block
          tOpenBlock = .true.
        elseif (getNodeType(child) == TEXT_NODE) then
          !! RHS's child is text -> open block if it contains several tokens
          call getNodeValue(child, buffer)
          tOpenBlock = (unquotedScan(trim2(char(buffer)), whiteSpaces) /= 0)
        end if
        if (tOpenBlock) then
          write (fd, "(A)", advance="yes") trim(sOpen)
        end if
      else
        !! No child, write an empty block and return
        write (fd, "(A,A)", advance="yes") trim(sOpen), trim(sClose)
        return
      end if
    end if

    !! Process children
    do while (associated(child))
      if (tOpenBlock) then
        call dumpHSD_recursive(child, indent+2, fd, .false., buffer)
      else
        call dumpHSD_recursive(child, indent, fd, .true., buffer)
      end if
      child => getNextSibling(child)
    end do

    !! Dump closing sign
    if (tOpenBlock) then
      write (fd, "(A)", advance="no") repeat(" ", indent)
      write (fd, "(A)", advance="yes") trim(sClose)
    end if

  end subroutine dumpHSD_recursive


  !> Returns the name of a node, if present in pretty printing format.
  subroutine getNodeHSDName(node, name)

    !> Node to investigate.
    type(fnode), pointer :: node

    !> name of the node on return
    type(string), intent(inout) :: name

    call getAttribute(node, attrName, name)
    if (len(name) == 0) then
      call getNodeName(node, name)
    end if

  end subroutine getNodeHSDName


  !> Returns the path of a node, if possible in pretty printing format.
  subroutine getHSDPath(node, path, excludeRoot)

    !> Node to investigate
    type(fnode), pointer :: node

    !> String containing the path on return
    type(string), intent(inout) :: path

    !> If root node should be excluded
    logical, intent(in), optional :: excludeRoot

    type(fnode), pointer :: parent
    type(string) :: buffer
    logical :: inclRoot

    if (present(excludeRoot)) then
      inclRoot = .not. excludeRoot
    else
      inclRoot = .true.
    end if

    call getNodeHSDName(node, path)
    parent => getParentNode(node)
    if (associated(parent)) then
      call getHSDPath_recursive(parent, path, inclRoot, buffer)
    elseif (.not. inclRoot) then
      path = ""
    end if

  end subroutine getHSDPath


  !> Workhorse for the getHSDPath routine
  recursive subroutine getHSDPath_recursive(node, path, inclRoot, buffer)

    !> Node to look for
    type(fnode), pointer :: node

    !> String containing the path until now
    type(string), intent(inout) :: path

    !> If document root should be included
    logical, intent(in) :: inclRoot

    !> Buffer for strings (to avoid destruction at every call)
    type(string), intent(inout) :: buffer

    type(fnode), pointer :: parent

    parent => getParentNode(node)
    if (associated(parent) .or. inclRoot) then
      call prepend_to_string(path, "/")
      call getNodeHSDName(node, buffer)
      call prepend_to_string(path, buffer)
      if (associated(parent)) then
        call getHSDPath_recursive(parent, path, inclRoot, buffer)
      end if
    end if

  end subroutine getHSDPath_recursive


  !> Destroys the tree (if any) held by the instance.
  subroutine THsdTree_destruct(this)

    !> Instance
    class(THsdTree), intent(inout) :: this

    if (associated(this%document)) then
      call destroyNode(this%document)
      this%document => null()
    end if

  end subroutine THsdTree_destruct


  !> Hands over the ownership of the tree to a plain fnode pointer.
  !!
  !! The instance does not hold any tree afterwards, the caller is responsible for destroying the
  !! returned document.
  !!
  subroutine THsdTree_release(this, document)

    !> Instance
    class(THsdTree), intent(inout) :: this

    !> Document node of the tree (unassociated, if the instance did not hold any tree)
    type(fnode), pointer, intent(out) :: document

    document => this%document
    this%document => null()

  end subroutine THsdTree_release


  !> Prevents copying of instances (which would result in multiple owners of the same tree).
  subroutine THsdTree_assign(lhs, rhs)

    !> Left hand side of the assignment
    class(THsdTree), intent(inout) :: lhs

    !> Right hand side of the assignment
    class(THsdTree), intent(in) :: rhs

    error stop "Internal error: THsdTree instances must not be copied"

  end subroutine THsdTree_assign


  !> Finalizes the instance by destroying the tree stored in it.
  subroutine THsdTree_final_(this)

    !> Instance
    type(THsdTree), intent(inout) :: this

    call this%destruct()

  end subroutine THsdTree_final_

end module dftbp_io_hsdparser
