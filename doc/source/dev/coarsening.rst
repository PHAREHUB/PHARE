.. _dev-coarsening:

==========
Coarsening
==========

.. container:: breadcrumb

   You are here: :doc:`/dev/index` › :doc:`/dev/refluxing` › Coarsening

**Applies to:** hybrid ✓ (E, charge density, charge flux, ions near the fine level's border) | MHD ✓ (only the fine flux sums, inside the reflux; its state is never coarsened)

**In one sentence:** :term:`coarsening` hands some fine quantities, averaged or
copied, to the coarse level underneath when the two meet in time
(:doc:`subcycling`); magnetic field B is never coarsened: it is recomputed
(:doc:`refluxing`).

Why
---

At a meeting time the coarse level should feel the better fine solution.
Which quantities cross, and how, depends on their centering and on the model:
that is this page.


The rules
---------

.. plot::
   :include-source: false
   :alt: Coarsening in 2D: a coarse x-edge gets the average of its two fine x-edges; a coarse node gets the value of the fine node on top of it.

   from phare_draw import *

   fig, (ax,) = strip(1, ["one coarse cell = 2 x 2 fine cells"], phone=True)
   for v in (0, 1, 2):
       ax.plot([v, v], [0, 2], color=C["light"], lw=1)
       ax.plot([0, 2], [v, v], color=C["light"], lw=1)
   ax.plot([0, 2, 2, 0, 0], [0, 0, 2, 2, 0], color=C["ink"], lw=2.5)
   # Ex on x-edges: two fine edges along the coarse edge y = 0
   for x, v in ((0.5, 0.42), (1.5, 0.58)):
       mark(ax, "primal", x, 0, color=C["E"], size=9)
       text(ax, x, -0.28, f"{v:.2f}", color=C["E"])
   mark(ax, "dual", 1.0, 0, color=C["E"], size=13)
   text(ax, 1.0, 0.3, "coarse Ex = 0.50", color=C["E"])
   # a node: coarse node (2, 2) is also a fine node
   mark(ax, "dual", 2, 2, color=C["rho"], size=13)
   mark(ax, "primal", 2, 2, color=C["rho"], size=7)
   text(ax, 1.3, 2.45, "density node:\nfine 1.13 → coarse 1.13", color=C["rho"])
   ax.plot([-0.6, 2.6], [-0.6, 2.85], alpha=0)
   finish(fig, [ax])

Squares: coarse values, dots: fine values. Look at the edge (averaged) and the
corner node (copied).

The same two rules on the running example of :doc:`subcycling`, in 1D (the fine
level is the fine cells 4 to 11, under the coarse cells 2 to 5; the values are
chosen for the drawing):

.. plot::
   :include-source: false
   :alt: One dimension. A coarse node takes the value of the fine node on top of it; a coarse cell value is the average of its two fine cells.

   from phare_draw import *

   fig, (a1, a2) = strip(2, titles=["primal (nodes, Ey): copy",
                                    "dual (cells, Ex): average of the 2 fine cells"], aspect=False, height=2.5)
   fineEy = [0.30, 0.34, 0.38, 0.41, 0.40, 0.37, 0.33, 0.30, 0.28]     # fine nodes 4..12
   fineEx = [0.20, 0.30, 0.50, 0.70, 0.60, 0.40, 0.20, 0.10]           # fine cells 4..11
   for ax in (a1, a2):
       text(ax, 1.75, 1.0, "coarse", ha="right"); text(ax, 1.75, 0.0, "fine", ha="right")
       ax.plot([1.0, 6.5], [-0.6, 1.5], alpha=0)
   for k, v in enumerate(fineEy):
       x = 2 + k / 2
       mark(a1, "primal", x, 0.0, color=C["E"], size=8)
       if k % 2 == 0:
           mark(a1, "dual", x, 1.0, color=C["L0"], size=11)
           arrow(a1, (x, 0.88), (x, 0.12), color=C["grey"], lw=1.2)
           text(a1, x, 1.3, f"{v:.2f}", fs=11)
   for k, v in enumerate(fineEx):
       x = 2 + k / 2 + 0.25
       mark(a2, "primal", x, 0.0, color=C["E"], size=8)
   for c in range(4):
       v = (fineEx[2 * c] + fineEx[2 * c + 1]) / 2
       x = 2.5 + c
       mark(a2, "dual", x, 1.0, color=C["L0"], size=11)
       text(a2, x, 1.3, f"{v:.2f}", fs=11)
       arrow(a2, (x - 0.22, 0.88), (x - 0.25, 0.12), color=C["grey"], lw=1.0)
       arrow(a2, (x + 0.22, 0.88), (x + 0.25, 0.12), color=C["grey"], lw=1.0)
   finish(fig, [a1, a2], align=False)

.. claim C-co-01 C-co-02

.. list-table::
   :header-rows: 1
   :widths: 24 34 20 22

   * - Policy
     - Rule
     - Used for
     - Model
   * - ``ElectricFieldCoarsener``
     - average of the 2 fine edges along the coarse edge; components primal
       everywhere (Ez in 2D; Ey, Ez in 1D) copy the node value
     - model E, and the summed :math:`E_\text{avg}` at reflux
     - hybrid (synchronize, reflux); MHD (reflux, E)
   * - ``MomentsCoarsener``
     - copy of the fine node on the coarse node (primal everywhere)
     - charge density, charge flux
     - hybrid
   * - ``MHDFluxCoarsener``
     - 1D: copy of the fine face; 2D: mean of the 2 fine faces; 3D: mean of the 4
     - the summed fluxes of density, momentum, energy
     - MHD (reflux)

.. claim C-co-01 C-co-02 C-co-03

Rules: :src:`src/amr/data/field/coarsening/electric_field_coarsener.hpp#L46-L145`,
:src:`src/amr/data/field/coarsening/moments_coarsener.hpp#L42-L78`,
:src:`src/amr/data/field/coarsening/mhd_flux_coarsener.hpp#L47-L149`; loop in
``FieldCoarsenOperator`` (:src:`src/amr/data/field/coarsening/field_coarsen_operator.hpp`).
``DefaultFieldCoarsener`` exists but is not registered.


What is coarsened
-----------------

* **Hybrid** (``synchronize``,
  :src:`src/amr/messengers/hybrid_hybrid_messenger_strategy.hpp#L678-L689`;
  :src:`src/amr/messengers/hybrid_hybrid_messenger_strategy.hpp#L1003-L1015`):
  E; the total charge density and charge flux, copied. Then :term:`reflux`
  (:doc:`refluxing`): the time-averaged fine E replaces the coarse
  :math:`E_\text{avg}` and coarse B is recomputed. After the coarsening, the
  patch ghost cells of E, of the charge density and of the charge flux are refilled, the
  charge flux is averaged to the E edges again (``chargeFluxE``, the ion current Ohm reads), and
  the coarse ions near the border of the fine level are redrawn (:ref:`dev-coarsening-ions`).

.. claim C-co-06 C-rx-08

* **MHD**: the state is never coarsened: ``synchronize`` is empty. ``reflux``
  coarsens the time-summed fine fluxes and E, and the coarse level redoes its update
  (:src:`src/amr/messengers/mhd_messenger.hpp#L365-L372`,
  :src:`src/amr/messengers/mhd_messenger.hpp#L608-L620`,
  :src:`src/amr/solvers/solver_mhd.hpp#L347-L359`).


.. _dev-coarsening-ions:

The redraw of the coarse ions
-----------------------------

Why coarse ions are replaced
^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Under a fine level, both levels push their own ions, in fields of different
resolutions, so the coarse ions drift away from the fine ones. Most are
*hidden*: the coarsened E and moments replace what they would give. Those near
the border are not hidden:

* they leave the fine level and become the plasma around it;
* they are split into its level ghost particles
  (:doc:`/dev/level_ghost_particles`), so they also enter it;
* they are deposited on the nodes next to it.

A 1D shock of Mach number 5 kept inside a fine level shows it. This is the plasma
that comes out behind the level, averaged over :math:`t = 10` to 20:

.. list-table::
   :header-rows: 1
   :widths: 50 25 25

   * -
     - density
     - temperature
   * - fine cells everywhere (2 runs)
     - 2.46
     - 2.99
   * - with the redraw (3 runs)
     - 2.45
     - 3.02
   * - without it (3 runs)
     - 2.96
     - 1.86

Without the redraw, this plasma has crossed the coarse shock.

When they are replaced
^^^^^^^^^^^^^^^^^^^^^^

* ``IonRedraw::redrawNearBorder``, at the end of ``postSynchronize``, so at each coarse
  step: those under the fine level and near its border.
* ``IonRedraw::redrawEverywhere``, at the start of ``regrid`` and in
  ``beforeLevelRemoval``: all those under the old fine level. The hidden ones are
  about to be split into a new level, or to be alone where the old one was.

The class is in ``src/amr/messengers/ion_redraw.hpp``. The hybrid messenger owns it.

Which cells
^^^^^^^^^^^

Those from which a coarse ion can act out of the fine level before the next
redraw. The count follows the two passes of the time integration
(:doc:`/numerics/hybrid_time_integration`), in coarse cells:

.. list-table::
   :header-rows: 1
   :widths: 55 15 15 15

   * -
     - order 1
     - order 2
     - order 3
   * - predictor: the ion crosses at most one cell
     - 1
     - 1
     - 1
   * - it is deposited around, as far as its shape function reaches
     - 1
     - 1.5
     - 2
   * - Ohm's law takes the gradient of the pressure
     - 1
     - 1
     - 1
   * - corrector: other ions read this E, as far as their shape function reaches
     - 1
     - 1.5
     - 2
   * - they cross at most one cell
     - 1
     - 1
     - 1
   * - width of the border (``borderWidth``)
     - **5**
     - **6**
     - **7**

A deeper ion stays hidden until it reaches these cells, and is then replaced.
This was checked in 1D by redrawing all the coarse ions instead. After 20 steps, the
fine ions and the coarse ones out of the fine level are the same to rounding errors,
and they are not with a border one cell narrower. After 3000 steps of the shock above,
the fields and moments are still the same in the dumps, which are in single precision.

With three levels or more, the coarse level can itself be the fine level of
another one. The cells where that one takes ions are redrawn too, so that ions
handed down two levels in the same synchronization are right.

The cells are found once per change of the hierarchy, by subtracting SAMRAI
boxes. The boxes of the whole level are used, periodic images included, so the
result does not depend on how the level is cut in patches.

The algorithm
^^^^^^^^^^^^^

``IonRedraw::redraw_`` does, on each level pair:

#. erase the coarse ions in these cells;
#. on the rank that has the fine patch, make the new ones in a temporary coarse
   patch (``ParticlesCoarsenOperator``, called by a SAMRAI ``CoarsenSchedule``);
#. SAMRAI sends them to the coarse patches, on any rank;
   ``ParticleDomainFillPattern`` keeps them out of the ghost cells;
#. where coarse patches overlap, all of them have received the ions: erase those
   of the patches that do not own the cells.

For each coarse cell, the operator takes the :math:`N` ions of its
:math:`2^{dim}` fine cells, and ``ParticleThinner``
(``src/core/data/particles/particle_thinner.hpp``) keeps
:math:`K=\lceil N/n\rceil` of them, where :math:`n` is ``refined_particle_nbr``, the
number of ions a coarse ion is split into. An ion that enters the fine level and
leaves it is one ion again. Keeping one ion in :math:`2^{dim}`, to have as many per
cell as the fine level, would change their number at each round trip when
:math:`n \neq 2^{dim}`: by 6/8 in 3D by default.

#. Sort the ions so that neighbours in the list have close velocities: velocity
   space is cut in :math:`32^3` slots, taken in Morton order.
#. Put them side by side on a line, each as long as its weight. The total length
   is :math:`W`.
#. Lay a comb of :math:`K` teeth on the line, one every :math:`W/K`, shifted by
   one random number. The ions under the teeth are kept, each with the weight
   :math:`W/K`.

.. code-block:: text

   ions    |  a  | b |   c   |  d  |  e  | f |  g  |   h   |
   teeth       ^           ^           ^           ^
   kept        a           c           e           g

This is known as systematic sampling. It gives:

* **an exact mass** in each cell: :math:`K` weights of :math:`W/K`;
* **the other moments right on average** over the shift, because an ion is kept
  with a probability proportional to its weight;
* **little noise**: each region of velocity space keeps its share of the ions, so
  the moments are 1.5 to 7 times less noisy than with an independent pick of each ion;
* **no change of the distribution**: positions and velocities are those of real
  fine ions. Merging ions would cool the plasma, and drawing new ones from a
  Maxwellian would lose beams and anisotropies.

Same ions whatever the patches and the ranks
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

* The random number of a cell is a hash of the time, the population, the level
  and the cell. Nothing is stored for restarts.
* The order of the ions in memory changes with the patches. Ties in the sort are
  resolved with the exact velocities and positions, and weights are
  summed in sorted order.
* The last digits of the velocities change too. The highest velocity of a cell is
  on the edge of the last slot, and is put in it explicitly.

Cost
^^^^

On one core, a hybrid step takes 3 to 4 % more time in 2D (a square of 50 x 50 coarse
cells refined in a domain of 100 x 100, 50 ions per cell), and about 1 % or less in 1D.

Most of it is the sort. A single ``std::sort`` took 55 ns per fine ion. The ions are
now first distributed in 512 buckets, given by the first bits of their place in the
Morton order, then each bucket, which has few ions, is sorted: 30 ns, for the same result.

Redrawing only near the border matters too: redrawing all the coarse ions at each step
cost 5 to 7 % in 1D and 2D shocks, in an earlier version, for the same plasma out of the
fine level.

The moments in the outputs
^^^^^^^^^^^^^^^^^^^^^^^^^^

The new ions are not deposited in the time loop: the moments the solver reads under the
fine level are coarsened from it. A diagnostic that writes the density or the flux of a
population deposits them first (:ref:`dev-output-moments-redrawn`).

What is not conserved
^^^^^^^^^^^^^^^^^^^^^

The number of ions of a coarse level is not constant, even in a periodic domain,
and neither is its total mass, which includes hidden ions. The mass of the plasma
is that of the fine ions where there is a fine level, and of the coarse ions
elsewhere: tests use ``composite_mass`` (``tests/simulator/__init__.py``).


The tricks
----------

B is recomputed, not coarsened
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

**Problem.** The coarse B must take the fine answer and stay the result of a
curl update (that is what keeps div B = 0).

**Fix.** Coarse Faraday is redone with the fine E where the fine level is
(:doc:`refluxing`). A coarse edge is the average of its 2 fine edges (or a copy, for components
primal in every direction), so the flux
through a coarse face changes by the sum of its fine faces' changes. And div B
is unchanged whatever E is, because the divergence of a discrete curl is zero.

Moments copied, ion current averaged again
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

**Problem.** Which fine value should a coarse node get?

**Fix.** The charge density and the charge flux are primal, so every
coarse node is a fine node: their value is copied (asserted in debug builds in
:src:`src/amr/data/field/coarsening/moments_coarsener.hpp#L60-L77`). The
ion current on the E edges is not coarsened: it is averaged from the coarsened flux, so that over
the coarsened density it is a mean of ion velocities (:doc:`/dev/moments`).

Ghosts refilled after coarsening
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

**Problem.** After coarsening, neighbours' ghost copies of the changed cells
are stale. Ohm needs the charge density and the charge flux one node beyond the
box it computes E on, so stale ghosts would enter the coarse E.

**Fix.** ``postSynchronize`` refills the ghosts of E, and the patch ghosts of
the charge density and of the charge flux from the neighbours' domain nodes;
domain nodes are not touched. The charge flux is then averaged to the E edges
(:src:`src/amr/messengers/hybrid_hybrid_messenger_strategy.hpp#L1008-L1011`,
:src:`src/amr/messengers/hybrid_hybrid_messenger_strategy.hpp#L704-L718`).


Coarse ions near the border are redrawn from the fine ones
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

**Problem.** Coarsened fields and moments do not correct the coarse ions
themselves, and those near the border of the fine level leave it.

**Fix.** They are replaced by fine ions: :ref:`dev-coarsening-ions`.


This is the last page of the chain: back to :doc:`subcycling`.

Go deeper
---------

* :doc:`refluxing`: the order of synchronization and refluxing.
* :doc:`subcycling`: when the levels meet.
* :doc:`/dev/messengers`: synchronizers and their schedules.

Related
-------

* :doc:`/dev/field_refinement`: the opposite direction.
* :doc:`/dev/moments`: how the moments are deposited.
* :doc:`/dev/mhd_solver`: the MHD update redone at reflux.
