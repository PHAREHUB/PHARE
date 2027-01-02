.. _dev-diagnostics_restarts:

================================
Diagnostics and restarts inside
================================

.. container:: breadcrumb

   You are here: :doc:`/dev/index` › Diagnostics and restarts. User view:
   :doc:`/user_guide/diagnostics`, :doc:`/user_guide/restarts`.

**In one sentence:** after each step, Python asks C++ to write a
:term:`restart` (one file per :term:`rank`, through :term:`SAMRAI`) and the
:term:`diagnostics` (HDF5 files shared by all ranks) when a requested time is
reached.

When a dump happens
-------------------

.. plot::
   :include-source: False
   :caption: Look at panel 2: in double precision the dump would fire at t = 0.2, one step before the requested 0.3.

   from phare_draw import *
   titles = ["The rule: dump at the step t where t_req − t < dt",
             "Double precision: 0.3 − 0.2 = 0.09999999999999998 < 0.1",
             "Cast to float first: 0.1 < 0.1 is false"]
   fig, axes = strip(3, titles, height=1.5)
   def axis(ax, dump_at, color, note):
       ax.plot([-0.3, 5.3], [0, 0], color=C["grey"], lw=1.2)
       for k in range(6):
           ax.plot([k, k], [-0.12, 0.12], color=C["ink"], lw=1.2)
           text(ax, k, -0.4, f"t = {k/10:.1f}" if k == 0 else f"{k/10:.1f}")
       ax.plot([3], [0.45], marker="v", ms=11, color=C["E"]); text(ax, 3.75, 0.5, "t_req = 0.3", color=C["E"], ha="left")
       mark(ax, "primal", dump_at, 0, color=color, size=14)
       text(ax, dump_at - 0.2, 0.45, note, color=color, bold=True, ha="right")
       ax.plot([-0.3, 5.3], [-0.65, 0.75], alpha=0)
   axis(axes[0], 3, C["ok"], "dump")
   axis(axes[1], 2, C["bad"], "dump, one step early")
   axis(axes[2], 3, C["ok"], "dump")
   finish(fig, axes)

* ``Simulator.initialize`` dumps once, ``Simulator.advance`` after every
  step; restarts first, then diagnostics
  (:src:`pyphare/pyphare/simulator/simulator.py#L130-L166`,
  :src:`pyphare/pyphare/simulator/simulator.py#L234-L242`).
* ``t`` is SAMRAI's: the sum of the steps, so it drifts from ``n × dt`` by
  their rounding (~1e-11 relative after 1e6 steps). Constant ``dt``: every
  step is ``dt`` and the run stops after ``time_step_nbr`` steps, not when
  ``t`` reaches the final time (:src:`src/simulator/simulator.hpp#L79-L88`);
  adaptive ``dt``: the last step is cut to land on the final time exactly
  (:src:`src/simulator/simulator.hpp#L587-L604`).
* Constant ``dt``: requested times are on the step grid; ``t_req`` is due at
  the nearest step end, ``t_req − t < dt / 2``, and the data are labelled
  ``t_req``, not ``t``, which shows the drift: ``0.009000000000000001`` for
  ``0.009`` (``is_due``, :src:`src/core/utilities/timestamps.hpp#L69-L79`;
  :src:`src/diagnostic/diagnostic_manager.hpp#L280-L282`).
* Adaptive ``dt``: ``t_req`` is due when ``t_req − t < dt`` compared in
  float, at the last step end before it, and the data are labelled ``t``;
  a dump is never missed or doubled, panel 2 shows why the float.
* All passed times are consumed at once (``advance_past_due``,
  :src:`src/core/utilities/timestamps.hpp#L82-L98`); restarts use the same rule
  (:src:`src/restarts/restarts_manager.hpp#L144-L161`).
* A diagnostic is computed before it is written, whatever made the write due
  (``DiagnosticsManager::dump``,
  :src:`src/diagnostic/diagnostic_manager.hpp#L260-L287`): the momentum tensors are
  computed only there (:doc:`/dev/output_moments`).

Writing in parallel (``phareh5``)
---------------------------------

.. plot::
   :include-source: False
   :caption: Rank 0 owns patches p0 and p1, rank 1 owns p2. Both create all three datasets, then each writes its own.

   from phare_draw import *
   from matplotlib.patches import Rectangle
   titles = ["Pass 1: every rank creates every dataset", "Pass 2: every rank writes only its own patches"]
   fig, axes = strip(2, titles, height=2.6)
   for ax, own in zip(axes, [False, True]):
       for r, (y, pats) in enumerate([(2.0, ["p0", "p1"]), (0.0, ["p2"])]):
           ax.add_patch(Rectangle((0, y - 0.35), 1.8, 0.7, fc=C["patch"], ec=C["patch_edge"], lw=1.5))
           text(ax, 0.9, y + 0.12, f"rank {r}", bold=True); text(ax, 0.9, y - 0.18, " ".join(pats), fs=11)
       for k, (name, y, owner) in enumerate([("p0", 2.0, 0), ("p1", 1.0, 0), ("p2", 0.0, 1)]):
           ax.add_patch(Rectangle((4.2, y - 0.3), 1.6, 0.6, fc=C["faint"], ec=C["ink"], lw=1.2))
           text(ax, 5.0, y, f"dataset {name}")
           for r, ry in enumerate([2.0, 0.0]):
               if own and r != owner:
                   continue
               arrow(ax, (1.85, ry), (4.15, y), color=C["L1"] if r == 0 else C["L2"], lw=1.6, ms=10)
       text(ax, 5.0, 2.65, "HDF5 file", bold=True)
   finish(fig, axes)

* HDF5 (with MPI) requires every rank to create every dataset, with the
  same arguments.
* Pass 1 gathers each dataset's path and size from all ranks
  (``create_data_set_per_mpi``, :src:`src/hdf5/detail/h5/h5_file.hpp#L139-L159`;
  attributes: :src:`src/hdf5/detail/h5/h5_file.hpp#L199-L253`); pass 2
  walks the patches and writes (:src:`src/diagnostic/detail/h5writer.hpp#L343-L372`).
* The writer is picked by ``format``: ``"phareh5"`` (default) or
  ``"pharevtkhdf"`` (:src:`src/diagnostic/diagnostics.hpp#L57-L63`).
  VTKHDF writes no ``particle``, ``meta``, ``info`` diagnostics, silently in
  a release build (:src:`src/diagnostic/detail/vtkh5_writer.hpp#L70-L87`).

Restarts
--------

.. code-block:: text

   <dir>/00000.30000/restore.000000/nodes.0000002/proc.0000000
         └ time,      └ always 0     └ number    └ rank
           11 chars, 5 decimals        of ranks

* Written by SAMRAI's ``RestartManager``, one file per rank; PHARE adds the
  patch data ids, the serialized simulation and ``t``
  (:src:`src/restarts/detail/h5writer.hpp#L42-L63`).
* Constant ``dt``: the folder is named after the requested time, like the
  diagnostics, so ``restart_time=<requested time>`` finds it; the file keeps
  ``t``, the exact time the restarted run starts from.
* Path built in ``getRestartFileFullPath``
  (:src:`src/amr/wrappers/hierarchy.hpp#L76-L86`); on load, Python and
  SAMRAI open ``nodes.<current number of ranks>``: restart with the same
  number of ranks.
* Load: ``restart_time="auto"`` picks the latest saved time
  (:src:`pyphare/pyphare/pharein/restarts.py#L61-L66`, :src:`pyphare/pyphare/pharein/restarts.py#L84-L95`); only ``cells``,
  ``dl``, ``max_nbr_levels`` are compared with the saved run
  (:src:`pyphare/pyphare/pharein/restarts.py#L189-L209`).
* ``keep_last`` deletes older time folders after a new restart
  (:src:`pyphare/pyphare/pharein/restarts.py#L17-L54`).

The tricks
----------

A rank with no patch still takes part
   **Problem.** A rank skipping an empty level would leave the others waiting in the collective calls.

   **Fix.** Every rank gets an entry, possibly empty, for every level up to the finest of all ranks
   (:src:`src/diagnostic/detail/h5writer.hpp#L328-L332`).

Wall-clock times come from rank 0
   **Problem.** ``elapsed_timestamps`` compared to each node's clock: ranks could disagree.

   **Fix.** ``mpi::unix_timestamp_now`` broadcasts rank 0's clock (:src:`src/mpi/mpi_utils.cpp#L101-L104`).

Open the restart file before the hierarchy exists
   **Problem.** SAMRAI's ``PatchHierarchy`` constructor checks whether the run is a restart.

   **Fix.** ``amr::Hierarchy`` inherits first from ``HierarchyRestarter``, which opens the file
   (:src:`src/amr/wrappers/hierarchy.hpp#L46-L62`, :src:`src/amr/wrappers/hierarchy.hpp#L113`).

Restart files that lack data are refused
   **Problem.** A restart file restores only the patch data it holds; data registered since it
   was written stays unallocated, and the first read of it crashes.

   **Fix.** After loading, every resource the level's model reads from a restart file must be
   allocated on every patch, else the run stops with an error naming the missing data. The
   decision is shared by all ranks
   (``mpi::any``), so none is left waiting for one that stopped (``checkRestartRestoredAllData_``,
   :src:`src/amr/multiphysics_integrator.hpp#L376-L417`). Files written before :issue:`1577`
   (no ion current on the E edges) cannot be loaded. The work arrays of the solver are allocated
   before that check, so the file may lack them: the solver writes them before it reads them
   (``allocateWorkArrays_``).

A restarted run takes the times of the run it continues
   **Problem.** PHARE computed each step end itself (``dt × n``, or a compensated sum) and
   nudged SAMRAI onto it. A restarted run computed ``restored time + dt × k`` instead, or lost
   the compensation: steps differed in the last bit, and PIC noise made the runs part.

   **Fix.** SAMRAI's ``t += dt`` is the only clock. Its whole state is ``t``, which restart files
   already keep exactly, so a restarted run adds the same steps to the same time. The labels the
   PHARE clock kept clean come from the requested times instead (see above).

A restarted run regrids like the run it continues
   **Problem.** With refinement boxes, SAMRAI rebuilds the refined levels at a regrid only if the
   boxes changed, and tells by comparing the tagging method in use with the one of the previous
   regrid. Restart files do not keep that: a restarted run rebuilt the refined levels at its first
   regrid (particles reordered, ghost fields refilled), and parted from the run it continues.

   **Fix.** After a restart the integrator asks SAMRAI for the boxes twice, at another step and at
   the restored step: SAMRAI records the method in use, then finds it unchanged at the restored
   step, which the regrids of the first step after the restart are given
   (:src:`src/amr/wrappers/integrator.hpp#L254-L273`).

Fine-level and emergency dumps
   **Problem.** Normal dumps happen only at level 0 step ends; a crash loses the state that caused it.

   **Fix.** ``fine_dump_lvl_max``: a refined level dumps its diagnostics at its own sub-step ends,
   ignoring write timestamps (:src:`src/amr/multiphysics_integrator.hpp#L610-L626`,
   :src:`src/diagnostic/diagnostic_manager.hpp#L241-L257`). ``allow_emergency_dumps``: some errors
   dump all levels first (:src:`src/simulator/simulator.hpp#L636-L647`), only in builds where errors
   are exceptions (``devMode``, :doc:`/dev/hpc_internals`). Both write one level at a time
   (``dump_level``), when levels may be at different times: they skip the momentum tensors,
   computed only when written (``isLazyFluidQuantity``,
   :src:`src/diagnostic/diagnostic_props.hpp#L60-L65`), and say so once in the log, so these
   files have no data at that time rather than stale data.

.. note:: Known issues

   * 3 or more MPI ranks: two identical runs can differ in the last bit; restarts inherit it:
     `#1526 <https://github.com/PHAREHUB/PHARE/issues/1526>`_ (MPI runs not bitwise).
   * Restarts write redundant data: `#664 <https://github.com/PHAREHUB/PHARE/issues/664>`_
     (restarts write redundant information).

Go deeper
---------

* :doc:`/dev/output_moments` — the momentum tensors, computed only when a diagnostic writes them.
* :doc:`/dev/hpc_internals` — what is collective, errors across ranks.

Related
-------

* :doc:`/user_guide/diagnostics`, :doc:`/user_guide/restarts`
* :doc:`/dev/resources_manager` — patch data ids.
* :doc:`/hpc/running_at_scale` — I/O at scale.
