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
  (:src:`src/amr/multiphysics_integrator.hpp#L473-L490`,
  :src:`src/amr/multiphysics_integrator.hpp#L977-L989`).
* Fixed boxes instead: ``refinement/boxes`` selects ``REFINE_BOXES``,
  ``refinement/tagging`` selects ``GRADIENT_DETECTOR``
  (:src:`src/amr/wrappers/integrator.hpp#L286-L357`).
* With tagging and ``regrid="auto"`` (the default), the ``TimeRefinementIntegrator``
  is given a ``RegridCadenceGridding`` that wraps SAMRAI's ``GriddingAlgorithm``
  (:src:`src/amr/wrappers/integrator.hpp#L236-L243`); with ``regrid="always"``
  it gets the ``GriddingAlgorithm`` itself and every offer is taken. Why and how:
  :ref:`dev-regrid-wrapper`.

.. _dev-regrid-wrapper:

Why PHARE wraps SAMRAI's gridding algorithm
-------------------------------------------

SAMRAI's ``TimeRefinementIntegrator`` advances the levels and, every second step of a
level, makes a :term:`regrid offer`. It never builds a level itself: it calls a
:term:`gridding algorithm`, an object that implements SAMRAI's
``GriddingAlgorithmStrategy`` interface. SAMRAI's own implementation, ``GriddingAlgorithm``,
takes every offer: it tags the cells, buffers and clusters them, and rebuilds every finer
level. Nothing in SAMRAI lets a code refuse an offer. So PHARE hands the integrator its own
object with the same interface, ``RegridCadenceGridding``: it holds SAMRAI's
``GriddingAlgorithm``, decides at each offer whether the tags need a new hierarchy, and
calls it only then.

.. plot::
   :include-source: false
   :alt: Two call chains. With regrid="always", SAMRAI's TimeRefinementIntegrator calls SAMRAI's GriddingAlgorithm at every regrid offer. With regrid="auto", it calls PHARE's RegridCadenceGridding at every offer, which calls the unchanged GriddingAlgorithm only when the tags need a new hierarchy.
   :caption: Look at panel 2: PHARE's object sits between SAMRAI's integrator and SAMRAI's gridding algorithm, and lets an offer through only when the tags need it. The integrator only knows the interface: SAMRAI's GriddingAlgorithm (panel 1) and PHARE's RegridCadenceGridding (panel 2) both implement it.

   from phare_draw import *
   from matplotlib.patches import FancyBboxPatch


   def box(a, x, y, w, h, title, sub="", color=C["grey"], fill=C["faint"]):
       a.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.02,rounding_size=0.15",
                                  fc=fill, ec=color, lw=1.8, zorder=2))
       text(a, x + w / 2, y + h / 2 + (0.17 if sub else 0), title, bold=True, halo=False)
       if sub:
           text(a, x + w / 2, y + h / 2 - 0.22, sub, color=C["grey"], fs=10, halo=False)


   fig, axs = strip(2, ['regrid="always"', 'regrid="auto" (default with tagging)'],
                    height=3.6, aspect=False)
   W, H = 4.0, 0.95
   for a in axs:
       box(a, 0, 3.0, W, H, "TimeRefinementIntegrator", "SAMRAI: steps, offers a regrid")
       a.set_xlim(-0.3, W + 0.3)
       a.set_ylim(-0.3, 4.2)
   a = axs[0]
   box(a, 0, 0, W, H, "GriddingAlgorithm", "SAMRAI: tags, boxes, new levels", color=C["L0"])
   arrow(a, (W / 2, 3.0), (W / 2, H), color=C["ink"], lw=1.8)
   text(a, W / 2 + 0.15, 2.0, "every offer:\nregridAllFinerLevels", ha="left", fs=10)
   a = axs[1]
   box(a, 0, 1.5, W, H, "RegridCadenceGridding", "PHARE: probe, decide", color=C["L1"], fill=C["patch"])
   box(a, 0, 0, W, H * 0.9, "GriddingAlgorithm", "SAMRAI, unchanged", color=C["L0"])
   arrow(a, (W / 2, 3.0), (W / 2, 1.5 + H), color=C["ink"], lw=1.8)
   text(a, W / 2 + 0.15, 2.72, "every offer", ha="left", fs=10)
   arrow(a, (W / 2, 1.5), (W / 2, H * 0.9), color=C["L1"], lw=1.8)
   text(a, W / 2 + 0.15, 1.2, "only if needed", ha="left", fs=10, color=C["L1"], bold=True)
   finish(fig, axs)

* **An interface.** In C++, an interface is a class whose methods are all virtual and
  empty: code that holds a pointer to it can be given any class that implements those
  methods. The integrator holds a ``GriddingAlgorithmStrategy`` pointer and never asks
  which class is behind it.
* **PHARE picks the object** when it builds the integrator: ``RegridCadenceGridding``
  with tagging and ``regrid="auto"``, SAMRAI's ``GriddingAlgorithm`` otherwise
  (:src:`src/amr/wrappers/integrator.hpp#L236-L246`).
* **A decorator.** An object that wraps another one with the same interface, to add one
  behaviour, is called a decorator. Here the added behaviour is "skip the offer"; building
  the levels stays SAMRAI's job, and SAMRAI's code is not changed
  (:src:`src/amr/wrappers/regrid_cadence.hpp#L42-L51`).

The five methods of the interface
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

.. list-table::
   :header-rows: 1
   :widths: 22 22 28 28

   * - Method
     - SAMRAI calls it
     - ``GriddingAlgorithm`` (SAMRAI)
     - ``RegridCadenceGridding`` (PHARE)
   * - ``makeCoarsestLevel``
     - at start, then at each step where PHARE asks to rebalance level 0
     - builds level 0 over the domain, or redistributes it over the ranks
     - forwards (:src:`src/amr/wrappers/regrid_cadence.hpp#L114-L117`)
   * - ``makeFinerLevel``
     - at start, once per new level
     - tags the finest level and builds a level over the tags
     - forwards, then keeps the time it took as a first guess of the cost of a regrid at
       that level (:src:`src/amr/wrappers/regrid_cadence.hpp#L119-L130`)
   * - ``regridAllFinerLevels``
     - at each regrid offer, from level k
     - tags levels k to finest and rebuilds every level finer than k
     - probes the tags, applies the five rules, then forwards from the first level that
       needs a rebuild, or returns (:src:`src/amr/wrappers/regrid_cadence.hpp#L132-L157`)
   * - ``getTagAndInitializeStrategy``
     - when it needs the object that tags and fills the levels
     - returns it
     - forwards (:src:`src/amr/wrappers/regrid_cadence.hpp#L159-L163`)
   * - ``getPatchHierarchy``
     - when it needs the hierarchy
     - returns it
     - forwards (:src:`src/amr/wrappers/regrid_cadence.hpp#L165-L168`)

Only ``regridAllFinerLevels`` decides anything; the four others pass straight through.

One regrid offer, step by step
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

.. plot::
   :include-source: false
   :alt: Sequence of calls for one regrid offer with regrid="auto". The TimeRefinementIntegrator calls RegridCadenceGridding with level k. RegridCadenceGridding calls the MultiPhysicsIntegrator's applyGradientDetector on levels k to finest into scratch tags, counts them and applies rules 1 to 5. Then it either returns (skip) or calls GriddingAlgorithm's regridAllFinerLevels from the root level; the GriddingAlgorithm then tags again and calls initializeLevelData to fill the new levels.
   :caption: Read from top to bottom: each arrow is a call, and the blue ones start from PHARE's wrapper. After counting the tags, the wrapper either returns (dashed grey arrow: the offer is skipped), or hands the offer to SAMRAI, which tags again and builds the levels.

   from phare_draw import *

   fig, axs = strip(1, ["one regrid offer from level k, regrid=\"auto\""], height=4.6, aspect=False)
   a = axs[0]
   cols = {"tri": (0.0, "TimeRefinement-\nIntegrator", C["grey"]),
           "rcg": (3.0, "RegridCadence-\nGridding", C["L1"]),
           "mpi": (6.0, "MultiPhysics-\nIntegrator", C["ion"]),
           "ga": (9.0, "Gridding-\nAlgorithm", C["grey"])}
   top, bottom = 6.6, 0.0
   for x, name, color in cols.values():
       text(a, x, top + 0.45, name, bold=True, color=color)
       a.plot([x, x], [bottom, top], color=color, lw=1.2, ls=(0, (4, 3)), zorder=1)
   X = {k: v[0] for k, v in cols.items()}


   def call(y, src, dst, label, color=C["ink"], ls="-"):
       arrow(a, (X[src], y), (X[dst], y), color=color, lw=1.6, ls=ls)
       text(a, (X[src] + X[dst]) / 2, y + 0.1, label, fs=10, color=color, va="bottom")


   call(5.8, "tri", "rcg", "regridAllFinerLevels(k)")
   call(4.6, "rcg", "mpi", "applyGradientDetector\nlevels k..finest, scratch tags", color=C["L1"])
   text(a, X["rcg"] + 0.15, 3.85, "count the tags,\nrules 1 to 5", ha="left", fs=10, color=C["L1"], bold=True)
   call(3.0, "rcg", "tri", "skip: return", color=C["grey"], ls="--")
   call(2.2, "rcg", "ga", "or regridAllFinerLevels(root)", color=C["L1"])
   call(1.3, "ga", "mpi", "tags again", color=C["grey"])
   call(0.4, "ga", "mpi", "initializeLevelData: fill", color=C["grey"])
   a.set_xlim(-1.3, 10.3)
   a.set_ylim(-0.2, 7.4)
   finish(fig, axs)

1. **The offer.** SAMRAI's integrator calls ``regridAllFinerLevels`` with the level k
   whose step just ended.
2. **The probe.** For each level from k to the finest, the wrapper runs the same
   ``applyGradientDetector`` SAMRAI would run (PHARE's tagger, then the denoise filter),
   but into its own scratch tag variable, so SAMRAI's tag data is not touched, and counts
   the tags (:src:`src/amr/wrappers/regrid_cadence.hpp#L392-L409`,
   :src:`src/amr/wrappers/regrid_cadence.hpp#L457-L463`).
3. **The decision.** The five rules of the next section pick the root: the coarsest
   level whose finer level must be rebuilt.
4. **Skip.** No root: the wrapper returns, and the hierarchy stays as after a normal step.
5. **Regrid.** A root: the wrapper calls SAMRAI's ``regridAllFinerLevels`` from it.
   SAMRAI tags again, buffers, clusters, builds the new levels, and PHARE fills them in
   ``initializeLevelData`` (:ref:`dev-tagging-regridding-new-level`).

Why not something simpler
^^^^^^^^^^^^^^^^^^^^^^^^^

* **A longer regrid interval.** SAMRAI's interval is a fixed number of steps per level.
  Any fixed number is either too slow for a structure that moves, or wasteful for one that
  stays still. The wrapper decides from the tags, at every offer.
* **Returning no tags to skip.** A level whose coarser level has no tag is removed, not
  kept (rule 3 below). There is no tag value that means "keep this level as it is".
* **Changing SAMRAI.** PHARE builds against SAMRAI as it is. The wrapper adds the
  behaviour from outside, and ``regrid="always"`` still runs SAMRAI's object alone.

Regrid only when the tags need it
---------------------------------

.. plot::
   :include-source: false
   :alt: Decision of one regrid offer: tag levels k to finest, then for each level j a regrid rooted at j if a tag is outside level j+1, if a tag of level j+1 sits in its own nesting margin, if a level appears or vanishes, or if the excess cells cost more than a regrid; otherwise skip.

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
  (:src:`src/amr/wrappers/regrid_cadence.hpp#L132-L157`).
* ``probe_`` tags level j into a scratch variable with PHARE's own
  ``applyGradientDetector`` (denoise included) and counts, over all ranks, the tags outside
  level j+1, the tags in level j's nesting zone, and the cells a fresh regrid would cover
  (:src:`src/amr/wrappers/regrid_cadence.hpp#L392-L409`, :src:`src/amr/wrappers/regrid_cadence.hpp#L465-L488`).

The five rules below decide each pair (level j, level j+1). Rules 1 to 4 are counts of
tags: they fire as soon as the tags ask for another hierarchy. Rule 5 is a balance of
measured times: the hierarchy is still valid, but wasteful. In the drawings, a cell is a
level-j cell unless said otherwise; orange tags are covered by the next finer level, red ones
are not.

.. plot::
   :include-source: false
   :context: reset
   :alt: Rule 1, edge. Top: level j with level j+1 drawn over cells 6 to 13; three tags inside it, two tags at cells 16 and 17 outside it, in red. Bottom: after a regrid rooted at j, the new level j+1 covers all five tags.

   from phare_draw import *
   from matplotlib.patches import Rectangle

   def cells(a, lo, hi, name):           # a row of cells of one level, named on the left
       grid(a, (lo, 0, hi, 1))
       text(a, lo - 0.4, 0.5, name, color=C["grey"], ha="right")

   def extent(a, lo, hi, name, color=C["L1"], dashed=False):   # extent of the finer level
       a.add_patch(Rectangle((lo, -0.2), hi - lo, 1.4, fill=False, lw=2.6, ec=color,
                             ls="--" if dashed else "-", zorder=4))
       text(a, (lo + hi) / 2, 1.6, name, color=color)

   def tags(a, xs, covered=True):
       for x in xs:
           a.add_patch(Rectangle((x, 0), 1, 1, color=C["ghost_edge"] if covered else C["bad"],
                                 alpha=0.9, zorder=3))

   def hatch(a, lo, hi, color=C["grey"]):
       a.add_patch(Rectangle((lo, 0), hi - lo, 1, fill=False, hatch="///", ec=color, lw=0, zorder=2))

   def note(a, x, s, color=C["ink"]):
       text(a, x, -0.75, s, color=color)

   def view(axs, lo, hi, top=2.0):
       for a in axs:
           a.set_xlim(lo, hi)
           a.set_ylim(-1.1, top)

   fig, axs = strip(2, ["a tag of level j is outside level j+1",
                        "regrid rooted at j: level j+1 rebuilt around every tag"],
                    height=1.3, aspect=False)
   for a in axs:
       cells(a, 3, 23, "level j")
   extent(axs[0], 6, 14, "level j+1")
   tags(axs[0], [9, 10, 11])
   tags(axs[0], [16, 17], covered=False)
   note(axs[0], 17, "outside level j+1", C["bad"])
   extent(axs[1], 8, 19, "new level j+1")
   tags(axs[1], [9, 10, 11, 16, 17])
   view(axs, -1, 24)
   finish(fig, axs)

**1. Edge: a tag outside level j+1.** These cells need refinement and have none: rebuild at
once. Typical case: a structure moves or grows out of its refined region. ``probe_`` counts
them as ``taggedOutsideFiner`` (:src:`src/amr/wrappers/regrid_cadence.hpp#L502-L508`,
:src:`src/amr/wrappers/regrid_cadence.hpp#L483-L484`).

.. plot::
   :include-source: false
   :context: close-figs
   :alt: Rule 2, ratchet, in level j+1 cells. Top: level j+1 with a hatched margin of 2 cells inside each edge, level j+2 inside it, and a red tag of level j+1 in the right margin. Bottom: after a regrid rooted at j, level j+1 is wider, its margin has moved out, and level j+2 now covers the tag.

   fig, axs = strip(2, ["a tag of level j+1 sits in its own margin (cells of level j+1)",
                        "regrid rooted at j: level j+1 grows, level j+2 covers the tag"],
                    height=1.3, aspect=False)
   for a, (lo, hi) in zip(axs, [(4, 20), (4, 24)]):
       grid(a, (2, 0, 26, 1))
       a.add_patch(Rectangle((lo, -0.2), hi - lo, 1.4, fill=False, lw=2.6, ec=C["L1"], zorder=4))
       text(a, lo + 1.5, 1.6, "level j+1", color=C["L1"])
       hatch(a, lo, lo + 2)
       hatch(a, hi - 2, hi)
       note(a, lo + 1, "margin", C["grey"])
   for a, (lo, hi) in zip(axs, [(8, 15), (8, 21)]):
       a.add_patch(Rectangle((lo, 0.12), hi - lo, 0.76, fill=False, lw=2.2, ec=C["L2"], zorder=5))
       text(a, (lo + hi) / 2, 1.6, "level j+2", color=C["L2"])
   tags(axs[0], [10, 11, 12])
   tags(axs[0], [18], covered=False)
   note(axs[0], 18.5, "tag in the margin", C["bad"])
   tags(axs[1], [10, 11, 12, 18])
   view(axs, 1, 27)
   finish(fig, axs)

**2. Ratchet: a tag of level j+1 in its own margin.** A level must stay ``nesting_buffer``
cells inside its parent, except at the domain boundary. Level j+2 can never enter this
margin of level j+1, however it is rebuilt, so rebuilding from j+1 cannot help: the tag
is counted apart (``taggedNearLevelEdge``) and does not count as an edge tag of level j+1. In a regrid
rooted at j, SAMRAI keeps the tag, builds level j+2 over it, then tags level j under level j+2
plus its nesting buffer, so level j+1 grows around it in the same rebuild
(:src:`src/amr/wrappers/regrid_cadence.hpp#L510-L521`,
:src:`src/amr/wrappers/regrid_cadence.hpp#L253-L259`). Only offers from level j or a
coarser level see this rule: an offer from level j+1 cannot rebuild level j+1, so the tag
waits for the next one from level j.

.. plot::
   :include-source: false
   :context: close-figs
   :alt: Rule 3, no tag left. Top: level j without any tag, level j+1 drawn over it. Bottom: level j+1 drawn dashed and grey, removed.

   fig, axs = strip(2, ["level j has no tag left: level j+1 refines nothing",
                        "regrid rooted at j: no level j+1 is built, finer levels go too"],
                    height=1.3, aspect=False)
   for a in axs:
       cells(a, 3, 23, "level j")
   extent(axs[0], 8, 16, "level j+1")
   extent(axs[1], 8, 16, "removed", color=C["grey"], dashed=True)
   view(axs, -1, 24)
   finish(fig, axs)

**3. No tag left on level j, while level j+1 exists.** With no tag, SAMRAI builds no level
j+1, so it disappears with every finer level. Typical case: the structure has smoothed out
(:src:`src/amr/wrappers/regrid_cadence.hpp#L249`).

.. plot::
   :include-source: false
   :context: close-figs
   :alt: Rule 4, new level. Top: the finest level j with three red tags and no level j+1. Bottom: a new level j+1 drawn over the tags.

   fig, axs = strip(2, ["the finest level j has tags",
                        "regrid rooted at j: a level j+1 is created over them"],
                    height=1.3, aspect=False)
   for a in axs:
       cells(a, 3, 23, "level j")
   tags(axs[0], [11, 12, 13], covered=False)
   note(axs[0], 12, "no level j+1 yet", C["bad"])
   extent(axs[1], 10, 15, "new level j+1")
   tags(axs[1], [11, 12, 13])
   note(axs[1], 12, "if max_nbr_levels allows it")
   view(axs, -1, 24)
   finish(fig, axs)

**4. Tags on the finest level.** Nothing finer covers them: rebuild, and SAMRAI creates level
j+1 over them, unless the hierarchy already has ``max_nbr_levels`` levels
(:src:`src/amr/wrappers/regrid_cadence.hpp#L245-L246`, :src:`src/amr/wrappers/regrid_cadence.hpp#L178-L182`).

.. plot::
   :include-source: false
   :context: close-figs
   :alt: Rule 5, cost. Panel 1: right after a rebuild, 8 tags, 10 needed cells (tags plus tag buffer, light orange), level j+1 of 12 cells, ratio 1.2. Panel 2: later, 3 tags, 5 needed cells, the same level j+1; 6 cells hatched red as excess. Panel 3: the bill rises with simulated time until it reaches the dashed price line, then a regrid sets it back to 0.

   fig, axs = strip(3, ["right after a rebuild: ratio = size / cells needed",
                        "later: tags shrank, all still covered: excess cells",
                        "the bill grows until it reaches the price of a regrid"],
                    height=1.3, aspect=False)
   for a in axs[:2]:
       cells(a, 3, 23, "level j")
       extent(a, 6, 18, "level j+1")
   for a, (t, lo, hi) in zip(axs[:2], [(range(8, 16), 7, 17), (range(10, 13), 9, 14)]):
       a.add_patch(Rectangle((lo, 0), hi - lo, 1, color=C["ghost_edge"], alpha=0.25, zorder=2))
       tags(a, t)
   note(axs[0], 12, "needed: 10 cells (tags + tag_buffer), size 12: ratio 1.2")
   hatch(axs[1], 6, 9, C["bad"])
   hatch(axs[1], 15, 18, C["bad"])
   note(axs[1], 12, "needed 5, so 1.2 x 5 = 6 cells would do: 6 excess", C["bad"])
   view(axs[:2], -1, 24)
   a = axs[2]
   t0, t1, price = 2.0, 16.0, 2.2
   a.annotate("", xy=(23, -0.2), xytext=(1, -0.2),
              arrowprops=dict(arrowstyle="-|>", color=C["grey"], lw=1.4))
   text(a, 23, -0.75, "simulated time", color=C["grey"], ha="right")
   a.plot([1, 23], [price, price], color=C["ink"], lw=1.6, ls="--")
   text(a, 1.5, price + 0.4, "price: one regrid (measured, x 1.25)", ha="left")
   a.plot([t0, t1], [-0.2, price], color=C["bad"], lw=2.6)
   a.plot([t1, t1], [price, -0.2], color=C["bad"], lw=1.4, ls=":")
   a.plot([t1, 22], [-0.2, 0.6], color=C["bad"], lw=2.6)
   text(a, 1, -0.75, "bill: excess cells x time per cell x elapsed time", color=C["bad"], ha="left")
   text(a, t1 + 0.3, price + 0.4, "regrid, bill back to 0", color=C["bad"], bold=True, ha="left")
   view([a], -1, 24, top=3.2)
   finish(fig, axs)

Schematic, not a run: the sizes are chosen for the arithmetic.

**5. Cost: level j+1 is right but too large.** Every tag is still covered, so rules 1 to 4
stay silent, yet level j+1 still has the size its larger tagged region once needed.

* **The ratio.** Right after a rebuild rooted at j, PHARE stores ``finerSize / cellsInTagBuffer``: the size of
  level j+1 (in level-j cells) over the cells within ``tag_buffer`` of a tag, the size a
  fresh regrid gives for those tags. A finer level rebuilt with it gets its ratio at its
  next offer, from new tags
  (:src:`src/amr/wrappers/regrid_cadence.hpp#L192-L208`,
  :src:`src/amr/wrappers/regrid_cadence.hpp#L289-L296`).
* **The bill.** At each offer, excess = ``finerSize − ratio × cellsInTagBuffer`` level-j cells, counted as
  level j+1 cells (× r\ :sup:`dim`) and weighted by level j+1's sub-steps per level-0 step,
  by the measured time per cell and per unit of simulated time, and by the simulated time
  elapsed.
  The sum is signed, so that probe noise cancels, and floored at 0, so that no credit piles
  up (:src:`src/amr/wrappers/regrid_cadence.hpp#L210-L230`).
* **The price.** The measured time of one regrid rooted at j, × 1.25 for the work after the
  call (new schedules, first sub-steps), smoothed over past regrids (0.8 old, 0.2 new); it starts
  from the time the level took to be created, which fades out over the regrids
  (:src:`src/amr/wrappers/regrid_cadence.hpp#L122-L129`,
  :src:`src/amr/wrappers/regrid_cadence.hpp#L90-L95`, :src:`src/amr/wrappers/regrid_cadence.hpp#L269-L275`). Rebuild when the bill reaches the
  price (:src:`src/amr/wrappers/regrid_cadence.hpp#L261-L264`); the bill restarts at 0 (:src:`src/amr/wrappers/regrid_cadence.hpp#L277-L287`).
* **Why not trim at once.** A regrid costs more than a few steps on a slightly too large level.
* **Time, not steps.** The time per cell is measured per unit of simulated time, so the rule
  holds with an adaptive time step; rank 0 broadcasts its timings so that all ranks decide
  alike (:src:`src/amr/wrappers/regrid_cadence.hpp#L344-L390`). Both numbers are measured on
  the machine running, so two identical runs may trim at different steps; rules 1 to 4
  cannot differ that way.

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
  the level tagger's ``minTaggedAround()`` (the user's ``denoise``) when it is above 0
  (:src:`src/amr/multiphysics_integrator.hpp#L487-L489`).
* ``TagFilter::operator()`` copies the tags into a scratch variable with one ghost cell,
  fills the ghosts from the other patches of the level with a cached same-level schedule,
  then clears every tag with fewer than ``minTaggedAround`` tagged cells in its
  :math:`3^{dim}` block (:src:`src/amr/tagging/tag_filter.hpp#L37-L47`,
  :src:`src/amr/tagging/tag_filter.hpp#L60-L125`).
* ``Tagger`` carries it as ``minTaggedAround``, read by the factory from ``hybrid_denoise`` /
  ``mhd_denoise``, written by pyphare with per-model defaults
  (:src:`src/amr/tagging/tagger_factory.hpp#L43-L68`,
  :src:`pyphare/pyphare/pharein/tagging.py#L66-L69`).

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
  (:src:`src/amr/wrappers/integrator.hpp#L172-L207`,
  :src:`pyphare/pyphare/pharein/simulation.py#L614`).
* Boxes are split between ranks by the ``CascadePartitioner``
  (:src:`src/amr/wrappers/integrator.hpp#L95-L97`, :doc:`/dev/load_balancing`).

The taggers
-----------

* ``Tagger`` is the interface (:src:`src/amr/tagging/tagger.hpp#L12-L33`);
  ``ConcreteTagger::tag`` hands the patch to a ``TaggerStrategy``
  (:src:`src/amr/tagging/concrete_tagger.hpp#L56-L67`).
* ``TaggerFactory`` picks the strategy from ``method``: ``"default"``,
  ``"lohner-per-direction"``, ``"lohner-cross-derivatives"`` or ``"gradient-scale"``
  (:src:`src/amr/tagging/tagger_factory.hpp#L33-L74`). To add a criterion, write a new
  strategy and select it there.
* All four derive from ``PerQuantityTaggerStrategy``: each tagged quantity has its own
  threshold, and a cell is tagged if the indicator of at least one quantity exceeds it
  (:src:`src/amr/tagging/per_quantity_tagger_strategy.hpp#L165-L221`). Without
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
   :src:`src/amr/tagging/per_quantity_tagger_strategy.hpp#L148-L155`).

.. _dev-tagging-regridding-new-level:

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
(:src:`src/amr/multiphysics_integrator.hpp#L318-L367`).

#. Allocate the data; ``messenger.registerLevel``.
#. ``solver.onRegrid()``: before the fill above level 0, after for level 0; the hybrid solver
   clears its cached boxes and resets the ion updater
   (:src:`src/amr/solvers/solver_ppc.hpp#L115-L119`).
#. ``levelInitializer.initialize``: ``messenger.regrid`` on a regrid (``rebalanceL0_``,
   ``regridRefined_``), else the initial condition on level 0 (``initL0_``) or
   ``messenger.initLevel`` above it (``initRefined_``)
   (:src:`src/amr/level_initializer/hybrid_level_initializer.hpp#L66-L138`).
#. Rebuild what is derived (``finishRefined_``): moments with the level ghost
   contribution, the moment ghosts beyond the level (refined from the coarser level,
   :doc:`/dev/moments`), J, "old" copies
   (:src:`src/amr/level_initializer/hybrid_level_initializer.hpp#L140-L206`). A level 0
   rebalance moves its moments instead of depositing them
   (:src:`src/amr/level_initializer/hybrid_level_initializer.hpp#L100-L115`).
#. Estimate the load (not on a level 0 rebalance)
   (:src:`src/amr/multiphysics_integrator.hpp#L363-L366`).

``HybridHybridMessengerStrategy::regrid``
(:src:`src/amr/messengers/hybrid_hybrid_messenger_strategy.hpp#L271-L313`), in this order:

* **Coarse ions**: all those under the old level are redrawn from it
  (``IonRedraw::redrawEverywhere``, :ref:`dev-coarsening-ions`). They were hidden and wrong; now the
  new level is split from some of them, and others are alone where the old level is gone. A level
  removed without a replacement does the same in ``beforeLevelRemoval``.
* **B**: one schedule from new, old and coarser level; a NaN check keeps copied faces
  (:src:`src/amr/messengers/hybrid_hybrid_messenger_strategy.hpp#L1045-L1053`,
  :src:`src/amr/messengers/hybrid_hybrid_messenger_strategy.hpp#L185-L190`).
* **E**, **domain particles**: same rule, see :doc:`/dev/field_refinement`,
  :doc:`/dev/particle_splitting`.
* **Moments**: moved with the level on a level 0 rebalance only
  (:src:`src/amr/messengers/hybrid_hybrid_messenger_strategy.hpp#L284-L288`).
* **Level ghost particles (old)**: ``fillTransient`` from the split of the coarser
  domain particles (above level 0); the "new" ones are refined in the next first step
  (:src:`src/amr/messengers/hybrid_hybrid_messenger_strategy.hpp#L291-L307`).

Load balancing of level 0
-------------------------

``Integrator::_should_rebalance_now``: false unless tagging is on, level 0 is hybrid
and load balancing is active
(:src:`src/amr/wrappers/integrator.hpp#L278-L284`, :doc:`/dev/load_balancing`).

The tricks
----------

The untagged border cells must still be written
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

**Problem.** SAMRAI pre-sets to 1 the tags under the existing finer level; a cell the
criterion skips keeps tag 1, so a refined region never goes away.

**Fix.** Cells in the untagged border layer are set to 0
(:src:`src/amr/tagging/per_quantity_tagger_strategy.hpp#L217-L219`). :pr:`1531`.

Level ghost particles are not regridded
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

**Problem.** Copying them from the old level led to occasional failures of the
SAMRAI MPI module, according to the code comment (issue :issue:`604`).

**Fix.** ``regrid`` uses ``fillTransient`` only
(:src:`src/amr/messengers/hybrid_hybrid_messenger_strategy.hpp#L291-L306`).

Nodes on a ghost box border after a regrid (fixed in SAMRAI)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

**Problem.** SAMRAI used to skip some overlaps of border data, so after a regrid a few
nodes on a ghost box border touching an old-level patch were not copied.

**Fix.** In SAMRAI itself
(`SAMRAI pull request 312 <https://github.com/LLNL/SAMRAI/pull/312>`_, which replaced
`pull request 293 <https://github.com/LLNL/SAMRAI/pull/293>`_). The SAMRAI that PHARE
downloads (``develop`` branch) contains it, so PHARE has no workaround; the comment at
:src:`src/amr/messengers/hybrid_hybrid_messenger_strategy.hpp#L309-L312` is a leftover.

Denoise must not depend on the patch layout
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

**Problem.** Counting neighbours inside each patch only would remove a tag at a patch
border whose neighbours sit in the next patch: the result would change with the load
balance.

**Fix.** The count reads a one-ghost copy of the tags filled by a same-level schedule
(:src:`src/amr/tagging/tag_filter.hpp#L60-L91`). :pr:`1626`.

A cached schedule keeps its level alive
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

**Problem.** A SAMRAI schedule holds its level and patches. The filter's cached schedule
kept a rebuilt or removed level, fields and particles included, until the next filter call
on that level number, or to the end of the run; a ``weak_ptr`` key would not free it.

**Fix.** ``resetHierarchyConfiguration`` calls ``TagFilter::onHierarchyChanged``, which drops
the schedules of rebuilt or removed levels
(:src:`src/amr/tagging/tag_filter.hpp#L49-L57`,
:src:`src/amr/multiphysics_integrator.hpp#L467`). :pr:`1626`.

.. note:: Known issue

   Other caches (diagnostics, messengers) keep a removed or rebuilt level alive for a while:
   :issue:`1633`.

A second simulation in the same process
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

**Problem.** SAMRAI's ``VariableDatabase`` refuses a name registered twice, so the
scratch variables of the filter and of the wrapper broke the next simulation of a test.

**Fix.** Both hold it in a ``ScopedCellVariable``, whose destructor removes the name
(:src:`src/amr/utilities/scoped_cell_variable.hpp#L24-L56`). :pr:`1626`.

Schedules built once per regrid
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

**Problem.** SAMRAI regrids the finest level first; rebuilding neighbour schedules in
``initializeLevelData`` made finer levels rebuild theirs repeatedly.

**Fix.** ``initializeLevelData`` registers only its own level; cross-level schedules
go through ``onHierarchyChanged``
(:src:`src/amr/multiphysics_integrator.hpp#L418-L469`,
:ref:`dev-messengers-schedules`). :pr:`1419`.

The wrapper tags once more when it regrids
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

**Problem.** The wrapper must see the tags before it decides, but SAMRAI's
``GriddingAlgorithm`` computes its own tags when it regrids.

**Fix.** The probe tags into a scratch variable of its own and only counts; when the offer
is taken, SAMRAI tags again. A taken offer costs one extra tagging, a skipped offer costs
one tagging and no rebuild
(:src:`src/amr/wrappers/regrid_cadence.hpp#L457-L463`,
:src:`src/amr/wrappers/regrid_cadence.hpp#L603`). :pr:`1626`.

Every rank must take the same decision
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

**Problem.** A regrid is collective: SAMRAI exchanges boxes and load-balances them across
all MPI ranks, so they must all call it together, or the run hangs.
Each rank only sees the tags of its own patches, and measures its own times.

**Fix.** The tag counts are summed over the ranks, and rank 0's timings are broadcast to
all, so every rank computes the same decision
(:src:`src/amr/wrappers/regrid_cadence.hpp#L539-L548`,
:src:`src/amr/wrappers/regrid_cadence.hpp#L382-L390`). :pr:`1626`.

A price for a regrid before the first one
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

**Problem.** Rule 5 compares the time lost on excess cells with the time of one regrid,
which is unknown until a regrid has happened at that level.

**Fix.** ``makeFinerLevel`` keeps the time the level took to be created as the first
price; building a level also loads its particles, so the guess errs towards fewer
regrids (:src:`src/amr/wrappers/regrid_cadence.hpp#L119-L130`). :pr:`1626`.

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
