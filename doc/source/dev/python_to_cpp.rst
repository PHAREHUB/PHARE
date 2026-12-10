.. _dev-python-to-cpp:

==========================
From Python script to C++
==========================

.. container:: breadcrumb

   You are here: :doc:`Developer guide </dev/index>` › From Python script to C++

**In one sentence:** the Python input script fills one C++ dictionary of
parameters, the :term:`PHAREDict`; then Python imports the compiled module
that matches the run's main options, and that module builds the C++
simulator from the dictionary.

The picture
-----------

.. flow::

   Input script | ph.Simulation(...), models, diagnostics
   Simulator.setup()
   1 · populateDict() | pyphare.pharein
   typed add_* calls
   PHAREDict | C++ singleton, filled by Python
   2 · cpp_lib(sim) | imports pybindlibs.cpp_<options>
   3 · make_hierarchy() | cpp_etc: SAMRAI hierarchy, reads PHAREDict | /dev/resources_manager
   4 · make_simulator(hier) | Simulator<options>, reads PHAREDict
   then
   initialize(), advance() in a loop | | /dev/one_time_step

Steps 1 to 4 happen in that order inside ``Simulator.setup()``
(:src:`pyphare/pyphare/simulator/simulator.py#L105-L121`).


How it works
------------

#. **The script declares the run.** ``ph.Simulation(...)``, the model, the
   electrons and the diagnostics are plain Python objects. Nothing reaches
   C++ yet.
#. **The parameters go to C++.** ``populateDict()``
   (:src:`pyphare/pyphare/pharein/__init__.py#L75-L91`) walks these objects
   and writes every value into the ``PHAREDict`` under a path such as
   ``simulation/AMR/tag_buffer``. It writes through the small pybind module
   ``dictator`` (:src:`src/initializer/dictator.cpp#L41-L61`), which has one
   function per C++ type (``add_int``, ``add_double``, ``add_string``, ...).
   Initial profiles such as the density are Python functions: they are
   stored as callable objects (``addInitFunction1D/2D/3D``) and called later
   from C++.
#. **Python picks the compiled module.** The main options (dimension,
   interpolation order, and for MHD runs the ghost width the reconstruction
   needs) give a module name
   such as ``pybindlibs.cpp_1_1``
   (``simulator_id`` and ``cpp_lib``,
   :src:`pyphare/pyphare/cpp/__init__.py#L8-L84`). Python imports it.
#. **C++ builds the mesh hierarchy.** ``cpp_etc.make_hierarchy()`` calls
   ``PHARE::make_hierarchy`` (:src:`src/simulator/simulator_runtime.hpp#L51-L63`),
   which reads the dimension and the grid from the dictionary and creates the
   SAMRAI hierarchy.
#. **C++ builds the simulator.** The module's ``make_simulator`` creates
   ``Simulator<options>`` and calls its ``setup`` with the dictionary
   (``makeSimulator``, :src:`src/simulator/simulator.hpp#L629-L635`).
   Every C++ object then reads its own part of the dictionary in its
   constructor (solvers, messengers, diagnostics, ...).


The tricks
----------

One compiled module per combination of options
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

**Problem.** Dimension, interpolation order and the
MHD ghost width are template parameters: they fix the types of almost every C++
object, so the compiler can produce fast loops. They cannot be chosen at run
time.

**Fix.** Each line of :src:`res/sim/all.txt` is one :term:`build
permutation`. At build time, :src:`src/python3/CMakeLists.txt#L9-L115` turns
each line into its own module, compiled from the same source file with the
line as a macro (``PHARE_SIM_STR``). In that module,
``resolve_simulator_options()`` turns the macro into the ``SimOpts`` of the
module (:src:`src/python3/cpp_simulator_options.hpp#L16-L19`). A line is
``dim,interp`` for a hybrid build, ``dim,mhd<g>`` for an MHD build and
``dim,interp,mhd<g>`` when it carries both, where ``g`` is the MHD field ghost
width: 2 for the ``Constant``, ``Linear`` and ``WENO3`` reconstructions, 4 for ``WENOZ``
and ``MP5``.
``reconstruction``, ``limiter``, ``riemann``, ``hall`` and
``refined_particle_nbr`` are not part of the line: they are read at run time.
Python validates the (``reconstruction``, ``limiter``) pair and writes it as one
``ReconstructionScheme`` value under ``simulation/algo/fv_method/reconstruction``;
``ComputeFluxes`` turns it and the Riemann solver into compile-time constants
once per call (``Constexprifier``). A module compiles only the reconstructions
of its ghost width, and refuses any other one with the list of those it has.

A module is built from several source files, one per part that the simulator
only reaches through a virtual interface. ``cpp_simulator.cpp`` holds the
simulator, the models, the multi-physics integrator and the Python bindings of
``Simulator``. Each other file holds the explicit instantiation of one factory
for the options of the module, and is the only file that includes the headers
behind it:

.. list-table::
   :header-rows: 1

   * - Source file (``src/python3``)
     - What it builds
     - Factory, declared without a definition in
   * - ``cpp_hybrid_solver.cpp``, ``cpp_mhd_solver.cpp``
     - ``SolverPPC``, ``SolverMHD`` and their numerics
     - ``simulator/solver_ppc_factory.hpp``, ``simulator/solver_mhd_factory.hpp``
   * - ``cpp_hybrid_messenger.cpp``, ``cpp_mhd_messenger.cpp``,
       ``cpp_mhd_hybrid_messenger.cpp``
     - the messengers, refinement and coarsening operators
     - ``amr/messengers/messenger_maker.hpp``
   * - ``cpp_hybrid_level_setup.cpp``, ``cpp_mhd_level_setup.cpp``
     - the level initializers and the taggers
     - ``amr/level_initializer/level_initializer_maker.hpp``,
       ``amr/tagging/tagger_factory.hpp``
   * - ``cpp_hybrid_diagnostics.cpp``, ``cpp_mhd_diagnostics.cpp``
     - the diagnostics writers (``phareh5``, ``pharevtkhdf``) and the restarts
     - ``diagnostic/diagnostics.hpp``, ``restarts/restarts.hpp``
   * - ``cpp_hybrid_bindings.cpp``
     - the Python access to patch data and the particle splitter
     - ``python3/cpp_simulator.hpp``

A hybrid module compiles the ``hybrid`` files, an MHD module the ``mhd`` files,
a coupled module both plus ``cpp_mhd_hybrid_messenger.cpp``. An edit in, say,
the MHD numerics recompiles only ``cpp_mhd_solver.cpp`` of each module with
MHD, and the files of a module compile in parallel.

Each file instantiates the types shared with the others again, so a full build
takes more CPU time than with one file per module. ``-DunityModules=ON`` compiles
each module as a single translation unit, for builds made once on few cores
(continuous integration, an installation); any edit then recompiles the whole
module. In the continuous integration the GCC and coverage builds set it and the
clang build does not, so both ways of compiling a module are built and tested.

The definition of each factory is in the header of the same name ending in
``_impl.hpp``. Any other C++ code that builds a ``Simulator`` must include
``simulator/simulator_impl.hpp``, which includes them all (the test fixture
``tests/simulator/per_test.hpp`` does). Without it the link fails with an
undefined reference to the factory. A module missing one of its files links
but fails at import, which the test ``py3_import_all_modules`` catches.

**What you see when it is missing.** If the run needs a combination that was
not built, ``cpp_lib`` raises ``ModuleNotFoundError`` with the exact line to
add to ``res/sim/all.txt`` and the list of modules that exist
(:src:`pyphare/pyphare/cpp/__init__.py#L56-L82`). Add the line, rebuild.

The dictionary is a singleton
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

**Problem.** Python fills the parameters before any C++ simulator exists,
and many C++ objects, created at different times, need to read them.

**Fix.** ``PHAREDictHandler::INSTANCE()`` holds one dictionary for the whole
process (:src:`src/initializer/data_provider.hpp#L77-L96`). Python writes
into it; C++ constructors read from it. ``stop()`` deletes it. The Python
``Simulator`` calls it (``clearDict``,
:src:`pyphare/pyphare/pharein/__init__.py#L66-L72`) when it is reset, so a
second simulation in the same Python process does not see stale values.

The stand-alone executable takes another road
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

The ``phare`` executable (:src:`src/phare/phare.cpp`) runs an input script
without the Python ``Simulator``. It starts an embedded Python interpreter
that imports the script and fills the dictionary
(``PythonDataProvider::read``,
:src:`src/initializer/python_data_provider.hpp#L31-L35`), then builds the
hierarchy and finds the simulator with ``makeSimulatorAtRuntime``
(:src:`src/simulator/simulator_runtime.hpp#L19-L32`). That function loops
over a fixed, short list of combinations compiled into the executable,
``phare_exe_default_simulators()``
(:src:`src/simulator/simulator_def.hpp#L94-L105`): 1D, 2D and 3D, orders 1
to 3, the default refined particle number, hybrid only. Use the Python
``Simulator`` for any other combination: for a run outside this list,
``makeSimulatorAtRuntime`` finds no simulator and returns an empty pointer.


Go deeper
---------

* :doc:`/dev/one_time_step`: what ``advance()`` does once the simulator exists.
* :doc:`/dev/resources_manager`: how the hierarchy holds PHARE data.

Related
-------

* :doc:`/dev/big_map`: where these layers sit in the code.
* :doc:`/user_guide/simulation`: the ``Simulation`` block, from the user side.
* :doc:`/dev/working_on_phare`: building PHARE and choosing permutations.
