###############
Parallelization
###############


Environments and process groups
===============================

.. role:: Fortran(code)
   :language: Fortran

The MPI parallelization of DFTB+ is built on a single principle:

**At every point of the code only one communicator is active.**

A routine either works on the ranks of one process group (and may only
communicate within that group), or it does no MPI communication at all. Routines
which work on two levels of the process hierarchy (e.g. a loop over k-points of
a group followed by a global reduction) should also be considered as sequences
of regions, where each region uses exactly one communicator. This helps to keep
collective calls matched on all ranks and makes error propagation along one
communicator possible.

The types and routines described below are in ``src/dftbp/common/``
(``environment.F90``, ``ownedcomm.F90``, ``commbinding.F90``).


Process group hierarchy
-----------------------

The ranks form groups in a hierarchy of *levels*. The first (global) level
contains all ranks DFTB+ runs on. Partitioning a level into ``nGroups`` groups
creates a new level. Each rank knows its position on every level, which are
stored in an array of ``TGroupLevel`` instances with following fields:

* ``nGroups``: nr. of sibling groups the parent level was partitioned into,

* ``myGroup``: index of the own group within the parent (0-based),

* ``groupSize``: nr. of ranks in the own group,

* ``myRank``: rank within the own group (0-based).

In serial builds there is exactly one level with a single rank.


Environment types
-----------------

The following types represent the environment a routine works in:

``TLocalEnv``
  Rank-local environment. It contains full hierarchy information in
  ``groupLevels(:)``, the standard output unit and the global timer. The
  information about the current level (last element of ``groupLevels(:)``) is
  stored additionally in individual field variables (``nGroups``, ``myGroup``,
  ``groupSize``, ``myRank``, ``isGroupLead``, ``isGlobalLead``) for convenient
  access. It contains **no communicator**, so a routine receiving this
  environment is not supposed to communicate via MPI. (Other operations with
  external effects, such as file I/O, are allowed.)

``TGroupEnv`` (extends ``TLocalEnv``)
  Group environment. It owns the communicator of the current level
  (``env%mpi%comm``) and possibly the BLACS grids (``env%blacs``), which are
  only valid on this level.

``TEnvPartition``
  Result of partitioning a ``TGroupEnv``. It contains two environments of the
  new level, which are always created together:

  * ``envPart%group``: connects the ranks of the own group (intra-group
    communicator)

  * ``envPart%cross``: connects the ranks with the same ``myRank`` in all
    groups (transposed layout, inter-group communicator).

Environments are never copied or assigned. They are created via ``intent(out)``
arguments, passed as dummy arguments and moved only via ``move_alloc``.


Creating and releasing environments
-----------------------------------

The first (global) environment is created by

* ``initProgramEnv()`` / ``destructProgramEnv()`` in programs (they also
  initialize / finalize MPI),

* ``initLibraryEnv()`` / ``destructLibraryEnv()`` when DFTB+ is used as a
  library (API, unit tests). MPI is managed by the caller then, and the
  environment works on a duplicate of the passed communicator (default:
  ``MPI_COMM_WORLD``). DFTB+ must never communicate outside of it.

Every other environment is created by partitioning. A program looks like

.. code-block:: Fortran

   program myprog
     use dftbp_common_environment, only : destructProgramEnv, initProgramEnv, TGroupEnv,&
         & TLocalEnv
     implicit none

     type(TGroupEnv) :: env

     call initProgramEnv(env)
     call main_(env)
     call destructProgramEnv(env)

   contains

     subroutine main_(env)
       type(TGroupEnv), intent(in) :: env
       ! All locals live here, so that they are released before destructProgramEnv()
       ...
     end subroutine main_

   end program myprog

Serial programs call ``ensureSerialRun(env)`` after ``initProgramEnv()``
and pass ``env%TLocalEnv`` to ``main_()``.

Partitioning is collective over the communicator of the partitioned
environment. Partitioning a level with 6 ranks and ``nGroups = 2`` would work as
follows:

.. code-block:: Fortran

   call env%partition(2, envPart)

::

   rank in env:              0 1 2 3 4 5

   envPart%group:  myGroup   0 0 0 1 1 1   (contiguous blocks of ranks)
                   myRank    0 1 2 0 1 2

   envPart%cross:  myGroup   0 1 2 0 1 2   (= rank within the group)
                   myRank    0 0 0 1 1 1   (= group index)

Notes:

* ``nGroups`` must divide the number of ranks; every rank is a member of
  exactly one group and one cross group.

* The partitioned ``env`` stays unchanged and valid.

* ``partitionType=partitionTypes%topological`` lets the MPI library place
  the groups (e.g. a group within a node); the default is
  ``partitionTypes%contiguous``.

* The partition is stored by its user (e.g. ``TDftbPlusMain%envPart``), not
  in the partitioned environment.

* The BLACS grids depend on the system size, so they are initialized after
  partitioning in the environment where they are used
  (``envPart%group%initBlacs(...)``).


Choosing the environment argument
---------------------------------

Pass the most restricted environment that is sufficient:

.. list-table::
   :header-rows: 1

   * - Routine ...
     - receives

   * - does not communicate via MPI
     - ``type(TLocalEnv) :: env``

   * - communicates on one level
     - ``type(TGroupEnv) :: env``

   * - works on a level and its partition
     - ``env`` and ``envPart``
     
   * - needs only the group level of the partition (besides ``env``)
     - ``env`` and ``groupEnv`` (or ``crossEnv``)

A ``TGroupEnv`` is passed to a ``TLocalEnv`` formal argument as
``env%TLocalEnv``.

Naming and ordering conventions:

* Environment arguments come first (after ``this`` for type-bound
  procedures).

* The environment a routine is entered on is always called ``env``.

* Environments created by partitioning are called ``groupEnv`` and
  ``crossEnv``, or ``envPart`` if both are needed.

* A routine receiving ``(env, envPart)`` asserts that they belong together:

  .. code-block:: Fortran
     :force:

     @:ASSERT(envPart%isPartitionOf(env))

* A routine receiving ``(env, groupEnv)`` or ``(env, crossEnv)`` asserts
  that the second one was created by partitioning the first one:

  .. code-block:: Fortran
     :force:

     @:ASSERT(groupEnv%isChildOf(env))

Both checks identify the environments uniquely (not by their layout), also if
several partitions or several DFTB+ instances exist within a process.

Inside a routine, a communicator is only taken from the environment of the
current region (``env%mpi%comm``, ``groupEnv%mpi%comm``, ...). Never store
communicators or communicator handles in module variables.


Routines working on two communicator levels
-------------------------------------------

A typical two-level routine (e.g. building the density matrix in
``dftbplus/main.F90``) looks like

.. code-block:: Fortran
   :force:

   subroutine getDensity(env, envPart, ...)
     type(TGroupEnv), intent(inout) :: env
     type(TEnvPartition), intent(in) :: envPart

     @:ASSERT(envPart%isPartitionOf(env))

     ! Group region: only the lower level envPart%group is used
     do iKS = 1, parallelKS%nLocalKS
       call buildDensityBlacs(envPart%group, ...)
     end do

     ! Back on the higher level of env: all ranks of all groups arrive here
     call mpifx_allreduceip(env%mpi%comm, rhoPrim, MPI_SUM)

   end subroutine getDensity

Rules:

* Within a group region only the group (or cross) environment is used. In
  particular, no collective call on ``env%mpi%comm`` may appear inside a loop
  over local k-points / spins, as groups may run a different number of
  iterations.

* Group-level work should be done in routines receiving only the group
  environment. The two-level routine is a driver: it calls them and combines
  their results.

* All ranks of all groups must reach the end of a group region (no ``return`` or
  rank-dependent branching around it). Error handling (exceptions) will
  propagate along one communicator, and the end of a group region is the place
  where errors of the group level are combined at the level of ``env``.


Objects owning communicators
----------------------------

Objects which need a communicator of their own (e.g. a node communicator
created by ``MPI_Comm_split_type``) store it as a ``TOwnedComm``:

.. code-block:: Fortran

   type(TOwnedComm), allocatable :: nodeComm
   type(mpifx_comm) :: parentComm, newComm
   ...
   ! Non-owning copy of the handle (split_type() needs an intent(inout) parent)
   parentComm = env%mpi%comm
   call parentComm%split_type(MPI_COMM_TYPE_SHARED, parentComm%rank, newComm)
   allocate(nodeComm)
   call TOwnedComm_init(nodeComm, newComm)

``TOwnedComm`` frees the communicator in its finalizer and can not be copied
(see ``initNodeComm_()`` in ``dftb/periodic.F90`` for a complete example).

Objects storing a communicator or a resource derived from one (neighbour list
with shared memory windows, ELSI, MBD, PLUMED, libNEGF, ...) are *bound* to the
level they were created on. Calling their collective methods from another
level would communicate with the wrong ranks. Such objects record their level
with a ``TCommBinding`` (MPI builds only) and check it in every collective
method:

.. code-block:: Fortran
   :force:

   ! At initialization
   call this%commBinding%bind(env%mpi%comm)

   ! In each collective method
   @:ASSERT(this%commBinding%isBoundTo(env%mpi%comm))


Collective finalization
-----------------------

Freeing a communicator (``MPI_Comm_free``) or a BLACS grid
(``blacs_gridexit``) is a collective operation. Therefore types holding such
resources (``TGroupEnv``, ``TEnvPartition``, ``TOwnedComm``, ``TBlacsEnv``,
and everything containing them) have *collective finalizers*:

* Instances must be released (deallocated, going out of scope, or
  ``destruct()``) on all ranks of their level together, never inside a
  rank-dependent branch such as :Fortran:`if (env%isGroupLead)`.

* Release in reverse order of creation: a partition before the environment
  it was created from, everything before ``destructProgramEnv()`` /
  ``destructLibraryEnv()`` (and so before ``MPI_Finalize``).

* Use ``destruct()`` if the release point can not be guaranteed to be
  reached by all ranks together through scope exit.


Unit tests with MPI
-------------------

* MPI unit tests are in ``test/src/dftbp/unit/mpi`` (Fortuno MPI). They run
  on several rank counts, so tests must work for any number of ranks
  (e.g. partition into 1 group or into ``groupSize`` groups).

* ``@:CHECK`` is collective in Fortuno MPI. Never call it on a subset of the
  ranks (e.g. only on the lead rank or inside a group-dependent branch), as
  this deadlocks. Compute a logical on every rank and check it on all ranks.

* Each test creating an environment with ``initLibraryEnv()`` must release it
  before it returns, either through scope exit (local variables) or with
  ``destructLibraryEnv()`` (after releasing any partitions).


Checklist
---------

* Does the routine receive the most restricted environment it needs?

* Is ``env`` the first argument and the entry environment?

* Is exactly one communicator used in each region of the routine?

* Does every collective call happen on all ranks of its communicator (no
  collectives inside loops over local k-points / spins on the parent level,
  no collectives in rank-dependent branches)?

* Does an object storing a communicator use ``TOwnedComm`` and bind itself
  with ``TCommBinding``?

* Are objects with collective finalizers released on all ranks together, and
  before the environment they were created from?
