.. _dev-tagging-regridding:

======================
Tagging and regridding
======================

.. container:: breadcrumb

   You are here: :doc:`/dev/index` › :doc:`/dev/one_time_step` › Tagging and regridding

**In one sentence:** every second step of a level, SAMRAI offers to rebuild the
finer levels (:term:`regridding`); with automatic refinement, PHARE first marks
the cells to refine (:term:`tagging`), removes isolated tags, and by default
accepts the offer only when the tags need it; in every case PHARE fills the new
levels with data.

PHARE writes the **tagger**, the **denoise filter**, the **regrid decision** and
the **fill of the new level**; :term:`SAMRAI` does the rest.

The picture
-----------

.. flow::

   SAMRAI regrid point | every 2nd step of a level
   Regrid or skip | PHARE RegridCadenceGridding, regrid="auto" only
   regridAllFinerLevels
   Tag cells | PHARE applyGradientDetector, Tagger::tag
   Remove isolated tags | PHARE TagFilter, denoise > 0
   buffer, cluster
   SAMRAI boxes | buffer, cluster, load balance | /dev/load_balancing
   initializeLevelData
   Fill the new level | messenger.regrid | /dev/messengers

Who triggers a regrid
---------------------

* ``TimeRefinementIntegrator`` sets the regrid interval from the
  :term:`refinement ratio`: 2 if even (or 1), 3 if a multiple of 3.
* ``tagCellsForRefinement`` calls PHARE's ``applyGradientDetector``: the level's
  tagger runs on every patch, then the denoise filter
  (:src:`src/amr/multiphysics_integrator.hpp#L402-L418`,
  :src:`src/amr/multiphysics_integrator.hpp#L905-L917`).
* Fixed boxes instead: ``refinement/boxes`` selects ``REFINE_BOXES``,
  ``refinement/tagging`` selects ``GRADIENT_DETECTOR``
  (:src:`src/amr/wrappers/integrator.hpp#L250-L321`).
* With tagging and ``regrid="auto"`` (the default), the ``TimeRefinementIntegrator``
  is given a ``RegridCadenceGridding`` that wraps SAMRAI's ``GriddingAlgorithm``
  (:src:`src/amr/wrappers/integrator.hpp#L228-L235`); with ``regrid="always"``
  it gets the ``GriddingAlgorithm`` itself and every offer is taken.

Regrid only when the tags need it
---------------------------------

.. plot::
   :include-source: false
   :alt: Decision of one regrid offer: tag levels k to finest, then for each level j a regrid rooted at j if a tag is outside level j+1, if level j+1 is blocked by the edge of level j, if a level appears or vanishes, or if the excess cells cost more than a regrid; otherwise skip.

   from phare_draw import *

   fig, axs = strip(1, ["one regrid offer from level k, for each level j from k up"], height=3.2, aspect=False)
   a = axs[0]
   w = 5.4
   pos = boxes(a, ["tag levels k..finest\n(tagger + denoise)",
                   "a tag outside L(j+1)?\nor blocked, or a new / empty level",
                   "L(j+1) too big?\nits extra cells cost > one regrid",
                   "skip\nhierarchy unchanged"],
               arrows=[(0, 1), (1, 2, "no"), (2, 3, "no")], w=w, h=1.0, gap=0.6, cols=1)
   for i in (1, 2):
       x, y = pos[i]
       arrow(a, (x + w, y + 0.5), (x + w + 0.9, y + 0.5), color=C["bad"], lw=1.6)
       text(a, x + w + 1.0, y + 0.5, "yes: regrid\nrooted at j", color=C["bad"], ha="left", bold=True)
   a.set_xlim(-0.2, w + 3.0)
   finish(fig, axs)

Each test runs on level j, from the offer's level k up; the first level that needs a
regrid becomes the root, so all finer levels are rebuilt with it.

* ``regridAllFinerLevels`` first probes levels k to finest, then picks the root, then
  calls SAMRAI's ``GriddingAlgorithm`` from that root or returns
  (:src:`src/amr/wrappers/regrid_cadence.hpp#L96-L169`).
* ``probe_`` tags level j into a scratch variable with PHARE's own
  ``applyGradientDetector`` (denoise included) and counts, over all ranks, the tags outside
  level j+1, the tags in level j's nesting zone, and the cells a fresh regrid would cover
  (:src:`src/amr/wrappers/regrid_cadence.hpp#L230-L328`).
* **Edge**: a tag of level j outside level j+1. **Ratchet**: a tag of level j+1 too
  close to level j+1's own edge for level j+2 to cover it, so level j+1 must grow first. A level with no tag left loses
  its finer level; tags on the finest level create a new one, if ``max_nbr_levels`` allows it
  (:src:`src/amr/wrappers/regrid_cadence.hpp#L133-L144`).
* **Cost**: the time spent since the last rebuild on the cells of level j+1 beyond what
  a fresh regrid would give, against the measured time of a regrid rooted at j, × 1.25
  for the work after the call
  (:src:`src/amr/wrappers/regrid_cadence.hpp#L119-L131`,
  :src:`src/amr/wrappers/regrid_cadence.hpp#L150-L160`).
* The time per cell is measured per unit of simulated time, not per step, so the rule
  holds with an adaptive time step; rank 0 broadcasts it so that all ranks decide alike
  (:src:`src/amr/wrappers/regrid_cadence.hpp#L197-L228`).

Removing isolated tags (denoise)
--------------------------------

.. plot::
   :include-source: false
   :alt: Two patches of a 2D level; the filter reads a one-cell ghost layer of tags from the neighbour patch, so a tag at the patch border counts its neighbours across it.

   from phare_draw import *
   from matplotlib.patches import Rectangle

   K = 4
   tags = {(5, 2), (5, 3), (6, 2), (6, 3), (9, 5)}     # a 2x2 group across the border, a lone tag
   def n(c):
       return sum((c[0] + i, c[1] + j) in tags for i in (-1, 0, 1) for j in (-1, 0, 1))

   fig, axs = strip(1, ["patch A (x < 6) | patch B (x >= 6), denoise K = 4"], height=2.2, aspect=True)
   a = axs[0]
   grid(a, (0, 0, 12, 7))
   a.add_patch(Rectangle((0, 0), 6, 7, fill=False, lw=2.5, ec=C["L1"], zorder=4))
   a.add_patch(Rectangle((6, 0), 6, 7, fill=False, lw=2.5, ec=C["L2"], zorder=4))
   a.add_patch(Rectangle((6, 0), 1, 7, color=C["ghost"], alpha=0.8, zorder=1))
   for c in tags:
       keep = n(c) >= K
       a.add_patch(Rectangle(c, 1, 1, color=C["ghost_edge"] if keep else C["bad"], alpha=0.9, zorder=3))
       text(a, c[0] + 0.5, c[1] + 0.5, str(n(c)), color="white", fs=11, halo=False)
   text(a, 6.5, 6.5, "ghost\nof A", fs=11)
   a.set_xlim(-0.2, 12.2)
   a.set_ylim(-0.2, 7.2)
   finish(fig, axs)

Each tag shows the number of tagged cells in its 3×3 block. The 2×2 group straddles the
patch border: patch A sees B's tags through its ghost layer (shaded column), so each
cell counts 4 and stays. The lone tag counts 1 and is removed (red).

* ``applyGradientDetector`` runs the tagger on every patch, then ``TagFilter`` with
  the level tagger's ``denoise()`` when it is above 0
  (:src:`src/amr/multiphysics_integrator.hpp#L416-L417`).
* ``TagFilter::operator()`` copies the tags into a scratch variable with one ghost cell,
  fills the ghosts from the other patches of the level with a cached same-level schedule,
  then clears every tag with fewer than K tagged cells in its :math:`3^{dim}` block
  (:src:`src/amr/tagging/tag_filter.hpp#L41-L93`).
* ``Tagger`` carries ``denoise``, read by the factory from ``hybrid_denoise`` /
  ``mhd_denoise``, written by pyphare with per-model defaults
  (:src:`src/amr/tagging/tagger_factory.hpp#L46-L69`,
  :src:`pyphare/pyphare/pharein/tagging.py#L54-L57`).

Buffer and cluster
------------------

.. plot::
   :include-source: false
   :alt: One-dimensional schematic: two groups of tagged cells, grown by one cell, then covered by two boxes.

   from phare_draw import *
   from matplotlib.patches import Rectangle

   n = 40
   tagged = [12, 13, 30]
   buffered = sorted({c + d for c in tagged for d in (-1, 0, 1)})
   boxes_ = [(11, 14), (29, 31)]          # schematic: min and max cell of each box

   fig, axs = strip(3, ["tagged by the tagger", "grown by tag_buffer = 1", "clustered into boxes (schematic)"],
                    height=0.95, aspect=False)
   for a in axs:
       grid(a, (0, 0, n, 1))
       a.set_xlim(8, 34)
       a.set_ylim(-0.1, 1.1)
   for c in tagged:
       axs[0].add_patch(Rectangle((c, 0), 1, 1, color=C["ghost_edge"], alpha=0.9, zorder=3))
   for c in buffered:
       axs[1].add_patch(Rectangle((c, 0), 1, 1, color=C["ghost_edge"], alpha=0.35, zorder=2))
   for c in tagged:
       axs[1].add_patch(Rectangle((c, 0), 1, 1, color=C["ghost_edge"], alpha=0.9, zorder=3))
   for lo, hi in boxes_:
       axs[2].add_patch(Rectangle((lo, 0.08), hi - lo + 1, 0.84, fill=False, lw=2.5, ec=C["ink"], zorder=4))
   finish(fig, axs)

Schematic, not the output of a run: the real boxes depend on the clustering algorithm.

* Tags grow by ``tag_buffer`` cells in every direction (default 1,
  :src:`pyphare/pyphare/pharein/simulation.py#L792`).
* ``"berger"``: Berger-Rigoutsos, boxes at most 10 cells wide; ``"tile"``: SAMRAI's
  tile clustering, the default
  (:src:`src/amr/wrappers/integrator.hpp#L176-L200`,
  :src:`pyphare/pyphare/pharein/simulation.py#L614`).
* Boxes are split between ranks by the ``CascadePartitioner``
  (:src:`src/amr/wrappers/integrator.hpp#L87-L89`, :doc:`/dev/load_balancing`).

The taggers
-----------

* ``Tagger`` is the interface (:src:`src/amr/tagging/tagger.hpp#L11-L31`);
  ``ConcreteTagger::tag`` hands the patch to a ``TaggerStrategy``
  (:src:`src/amr/tagging/concrete_tagger.hpp#L56-L67`).
* ``TaggerFactory`` picks the strategy from ``method``: ``"default"``,
  ``"lohner-per-direction"``, ``"lohner-cross-derivatives"`` or ``"gradient-scale"``
  (:src:`src/amr/tagging/tagger_factory.hpp#L33-L75`). To add a criterion, write a new
  strategy and select it there.
* All four derive from ``PerQuantityTaggerStrategy``: each tagged quantity has its own
  threshold, and a cell is tagged if the indicator of at least one quantity exceeds it
  (:src:`src/amr/tagging/per_quantity_tagger_strategy.hpp#L163-L219`). Without
  ``quantities``, B is tagged with ``tagging_threshold`` (default 0.1,
  :src:`pyphare/pyphare/pharein/simulation.py#L810`,
  :src:`src/amr/tagging/tagging_quantities.hpp#L46-L47`).
* The criteria are defined in :ref:`tagging-for-refinement`; the default one is below.

**Default criterion, 2D and 3D.** :math:`F` a component of the tagged quantity, :math:`d` a
direction, :math:`i` the cell along :math:`d`:

.. math::

   c_d(F) = \frac{|F_{i+2} - F_i|}{1 + |F_{i+1} - F_i|},
   \qquad
   \text{tag} \iff \max_{F,\,d}\, c_d(F) > \text{threshold}

(:src:`src/amr/tagging/default_tagger_strategy.hpp#L91-L106`, max over the components at
:src:`src/amr/tagging/default_tagger_strategy.hpp#L54-L71`).

**Default criterion, 1D.** Each component first averaged over 5 values:

.. math::

   \bar F_i = \tfrac15 \sum_{k=-2}^{2} F_{i+k},
   \qquad
   c(F) = \frac{|\bar F_{i+1} - \bar F_i|}{1 + |\bar F_i|},
   \qquad
   \text{tag} \iff \sqrt{\textstyle\sum_F c(F)^2} > \text{threshold}

(:src:`src/amr/tagging/default_tagger_strategy.hpp#L84-L90`). For B, :math:`B_x` is
constant in 1D and adds nothing.

.. note::

   The 1D stencil reaches 3 cells away (``stencil_reach``,
   :src:`src/amr/tagging/default_tagger_strategy.hpp#L32-L33`): at interpolation order 1
   (2 ghost cells, :doc:`/dev/ghost_cells`) the outer cell layer on each side of a patch
   is not tagged (``margin_``,
   :src:`src/amr/tagging/per_quantity_tagger_strategy.hpp#L146-L153`).

What happens to the new level
-----------------------------

.. plot::
   :include-source: false
   :alt: Schematic: a new fine level takes its data from the old fine level where they overlap, and is refined from the coarser level elsewhere.

   from phare_draw import *
   from matplotlib.patches import Rectangle

   fig, (a, b, c) = strip(3, ["coarser level", "old level", "new level: source of each cell"],
                          height=1.2, aspect=False)
   for ax in (a, b, c):
       ax.set_xlim(-0.5, 20.5)
       ax.set_ylim(-0.1, 1.1)
   for x in range(0, 21, 2):              # coarse cells: twice wider (ratio 2)
       a.plot([x, x], [0, 1], color=C["grey"], lw=0.8)
   a.plot([0, 20], [0, 0], color=C["grey"], lw=0.8)
   a.plot([0, 20], [1, 1], color=C["grey"], lw=0.8)
   b.add_patch(Rectangle((2, 0), 8, 1, fill=False, lw=2.5, ec=C["L1"], zorder=4))
   grid(b, (2, 0, 10, 1), color=C["L1"])
   # new level covers 6..16: overlap with old (6..10) copied, the rest refined
   c.add_patch(Rectangle((6, 0), 4, 1, fc=C["L1"], alpha=0.35, ec="none", zorder=2))
   c.add_patch(Rectangle((10, 0), 6, 1, fc=C["ghost_edge"], alpha=0.35, ec="none", zorder=2))
   grid(c, (6, 0, 16, 1), color=C["light"])
   c.add_patch(Rectangle((6, 0), 10, 1, fill=False, lw=2.5, ec=C["L2"], zorder=4))
   text(c, 8, 0.5, "copy from\nold level", color=C["L1"])
   text(c, 13, 0.5, "refine from\ncoarser level", color=C["ghost_edge"])
   finish(fig, [a, b, c])

Schematic: the blue part is copied from the old level, the orange part refined from the coarser level.

``initializeLevelData`` is called for every level SAMRAI creates or replaces;
``isRegridding`` tells a regrid
(:src:`src/amr/multiphysics_integrator.hpp#L316-L365`).

#. Allocate the data; ``messenger.registerLevel``.
#. ``solver.onRegrid()``: before the fill above level 0, after for level 0; the hybrid solver
   clears its cached boxes and resets the ion updater
   (:src:`src/amr/solvers/solver_ppc.hpp#L115-L119`).
#. ``levelInitializer.initialize``: ``messenger.regrid`` on a regrid (``rebalanceL0_``,
   ``regridRefined_``), else the initial condition on level 0 (``initL0_``) or
   ``messenger.initLevel`` above it (``initRefined_``)
   (:src:`src/amr/level_initializer/hybrid_level_initializer.hpp#L63-L135`).
#. Rebuild what is derived (``finishRefined_``): moments, level ghost contribution, J, "old"
   copies. A level 0 rebalance moves its moments instead of depositing them
   (:src:`src/amr/level_initializer/hybrid_level_initializer.hpp#L137-L199`).
#. Estimate the load (not on a level 0 rebalance)
   (:src:`src/amr/multiphysics_integrator.hpp#L361-L364`).

``HybridHybridMessengerStrategy::regrid``
(:src:`src/amr/messengers/hybrid_hybrid_messenger_strategy.hpp#L254-L296`):

* **B**: one schedule from new, old and coarser level; a NaN check keeps copied faces
  (:src:`src/amr/messengers/hybrid_hybrid_messenger_strategy.hpp#L954-L962`,
  :src:`src/amr/messengers/hybrid_hybrid_messenger_strategy.hpp#L178-L183`).
* **E**, **domain particles**: same rule, see :doc:`/dev/field_refinement`,
  :doc:`/dev/particle_splitting`.
* **Moments**: moved with the level on a level 0 rebalance only
  (:src:`src/amr/messengers/hybrid_hybrid_messenger_strategy.hpp#L267-L271`).
* **Level ghost particles (old)**: ``fillTransient`` from the split of the coarser
  domain particles (above level 0); the "new" ones are refined in the next first step
  (:src:`src/amr/messengers/hybrid_hybrid_messenger_strategy.hpp#L274-L290`).

Load balancing of level 0
-------------------------

``Integrator::_should_rebalance_now``: false unless tagging is on, level 0 is hybrid
and load balancing is active
(:src:`src/amr/wrappers/integrator.hpp#L242-L248`, :doc:`/dev/load_balancing`).

The tricks
----------

The untagged border cells must still be written
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

**Problem.** SAMRAI pre-sets to 1 the tags under the existing finer level; a cell the
criterion skips keeps tag 1, so a refined region never goes away.

**Fix.** Cells in the untagged border layer are set to 0
(:src:`src/amr/tagging/per_quantity_tagger_strategy.hpp#L215-L217`). :pr:`1531`.

Level ghost particles are not regridded
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

**Problem.** Copying them from the old level led to occasional failures of the
SAMRAI MPI module, according to the code comment (issue :issue:`604`).

**Fix.** ``regrid`` uses ``fillTransient`` only
(:src:`src/amr/messengers/hybrid_hybrid_messenger_strategy.hpp#L274-L289`).

Nodes on a ghost box border after a regrid (fixed in SAMRAI)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

**Problem.** SAMRAI used to skip some overlaps of border data, so after a regrid a few
nodes on a ghost box border touching an old-level patch were not copied.

**Fix.** In SAMRAI itself
(`SAMRAI pull request 312 <https://github.com/LLNL/SAMRAI/pull/312>`_, which replaced
`pull request 293 <https://github.com/LLNL/SAMRAI/pull/293>`_). The SAMRAI that PHARE
downloads (``develop`` branch) contains it, so PHARE has no workaround; the comment at
:src:`src/amr/messengers/hybrid_hybrid_messenger_strategy.hpp#L292-L295` is a leftover.

Denoise must not depend on the patch layout
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

**Problem.** Counting neighbours inside each patch only would remove a tag at a patch
border whose neighbours sit in the next patch: the result would change with the load
balance.

**Fix.** The count reads a one-ghost copy of the tags filled by a same-level schedule
(:src:`src/amr/tagging/tag_filter.hpp#L53-L69`). :pr:`1626`.

A second simulation in the same process
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

**Problem.** SAMRAI's ``VariableDatabase`` refuses a name registered twice, so the
scratch variables of the filter and of the wrapper broke the next simulation of a test.

**Fix.** Their destructors remove the variable, as ``LoadBalancerManager`` does
(:src:`src/amr/tagging/tag_filter.hpp#L33-L39`,
:src:`src/amr/wrappers/regrid_cadence.hpp#L74-L77`). :pr:`1626`.

Schedules built once per regrid
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

**Problem.** SAMRAI regrids the finest level first; rebuilding neighbour schedules in
``initializeLevelData`` made finer levels rebuild theirs repeatedly.

**Fix.** ``initializeLevelData`` registers only its own level; cross-level schedules
go through ``onHierarchyChanged``
(:src:`src/amr/multiphysics_integrator.hpp#L369-L398`,
:ref:`dev-messengers-schedules`). :pr:`1419`.

Go deeper
---------

* :doc:`/dev/messengers`
* :doc:`/dev/field_refinement`
* :doc:`/dev/particle_splitting`

Related
-------

* :doc:`/dev/load_balancing`
* :doc:`/dev/ghost_cells`
* :doc:`/dev/one_time_step`
