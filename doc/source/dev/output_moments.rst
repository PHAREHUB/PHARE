.. _dev-output-moments:

================================
Ion moments computed for outputs
================================

.. container:: breadcrumb

   You are here: :doc:`/dev/index` › :doc:`/dev/diagnostics_restarts` › Momentum tensors for outputs

**In one sentence:** the time loop does not compute the momentum tensors, and does not deposit
again the ions redrawn under a finer level: ``HybridLazyMoments`` does both when a diagnostic
writes these moments.

Why: the momentum tensors are six fields per population, each deposited from every particle,
and nothing in the time loop reads them. Computing them at every step would cost time for
nothing. The densities and fluxes are another matter, see :ref:`dev-output-moments-redrawn`.

When they are computed
----------------------

.. plot::
   :include-source: False
   :caption: Five coarse steps. The time loop updates the densities, fluxes, bulk velocity and
      ion current at every step; the momentum tensors are computed only when a diagnostic
      writes them, once per level and time, and never when one level is written alone in the
      middle of a step.

   from phare_draw import *
   fig, (a,) = strip(1, ["who computes what, over five steps"], height=2.6, aspect=False)
   rows = {"time loop": 2, "diagnostic write": 1, "dump_level": 0}
   for name, y in rows.items():
       a.plot([0.6, 5.4], [y, y], color=C["light"], lw=1)
       text(a, 0.5, y, name, ha="right", bold=True)
   for k in range(1, 6):
       mark(a, "primal", k, 2, color=C["rho"], size=9)
       text(a, k, -0.7, f"step {k}", color=C["grey"])
   text(a, 3, 2.4, "n, F, V, J_i: every step", color=C["rho"])
   for k in (2, 4):
       mark(a, "primal", k, 1, color=C["ok"], size=12)
   text(a, 3, 1.4, "momentum tensors: compute, then write", color=C["ok"])
   text(a, 4.5, 0, "✕", color=C["bad"], bold=True, fs=14)
   text(a, 4.5, 0.4, "mid-step: skipped", color=C["bad"])
   a.plot([-1.3, 5.6], [-1.0, 2.7], alpha=0)  # room for the row names
   finish(fig, [a], align=False)

* ``HybridLazyMoments`` is a member of the hybrid model
  (:src:`src/amr/physical_models/hybrid_model.hpp#L62-L63`).
* ``DiagnosticsManager::dump`` runs a diagnostic's ``compute`` whenever it is due to be
  computed or written (:src:`src/diagnostic/diagnostic_manager.hpp#L260-L287`). The H5 fluid
  writer computes the tensors when the quantity is a ``momentum_tensor``
  (``isLazyFluidQuantity``, :src:`src/diagnostic/diagnostic_props.hpp#L60-L65`;
  ``FluidDiagnosticWriter::compute``, :src:`src/diagnostic/detail/types/fluid.hpp#L76-L88`),
  through ``ModelView::fillMomentumTensors``
  (:src:`src/diagnostic/diagnostic_model_view.hpp#L193-L198`).
* Results are kept per level and per ions time: a second request for the same level object
  at the same time does nothing (``HybridLazyMoments::fill``,
  :src:`src/amr/physical_models/hybrid_lazy_moments.hpp#L58-L73`).

How one level is computed
-------------------------

.. flow::

   HybridLazyMoments::fill | nothing to do if this level was done at this time
   then
   each patch, each population | zero M; deposit the domain particles and the level ghost particles Old the patch owns
   then
   border sums | add the neighbours' parts, in place, in one order; schedules built for this fill, then dropped
   then
   total | the total momentum tensor, sum over the populations

* The deposit is ``MomentumTensorInterpolator``, on the same particles and the same nodes as
  the time loop's density deposit
  (:src:`src/amr/physical_models/hybrid_lazy_moments.hpp#L98-L134`).
* Level ghost particles: each patch deposits only those it owns
  (``LevelGhostOwnership``, :doc:`/dev/level_ghost_particles`), from ``levelGhostParticlesOld``,
  which holds the particles at that time when every level is at the same time.
* Border sums: ``BorderSumRefiner`` with ``fillTransient``
  (:src:`src/amr/physical_models/hybrid_lazy_moments.hpp#L136-L141`); same in-place sums as
  the time loop (:doc:`/dev/moments`).
* Total: ``Ions::computeFullMomentumTensor``
  (:src:`src/amr/physical_models/hybrid_lazy_moments.hpp#L143-L148`).

.. _dev-output-moments-redrawn:

Densities and fluxes of redrawn ions
------------------------------------

At the end of a coarse step, the coarse ions near the border of a finer level are replaced
(:ref:`dev-coarsening-ions`), after the time loop has deposited them. The solver does not need
a second deposit: it reads the total charge density and the total charge flux, which are
coarsened from the finer level there.

But a file would then hold the density and flux of the ions before the redraw, next to a
momentum tensor of the ions after it, and the pressure made from them would be wrong at these
nodes. So ``HybridLazyMoments::fillDensitiesAndFluxes`` deposits the ions again when a diagnostic
writes one of these (``isDepositedBeforeRedraw``, in ``src/diagnostic/diagnostic_props.hpp``):

* per population: the density, the charge density and the flux;
* for all the ions: the mass density and the bulk velocity.

The steps are those of the momentum tensors above. The finest level is skipped, since no ion is
redrawn there. The total charge density and charge flux are left as they are, so writing these
diagnostics does not change the solution.

The tricks
----------

Only when all levels are at the same time
   **Problem.** The level ghost particles deposited are ``levelGhostParticlesOld``, which hold
   the particles at the right time only when every level is at the same time.
   **Fix.** ``fill`` reads the ions' time stamp on every hybrid level and every rank, and throws on
   every rank if they differ; the per-level dumps (fine and emergency dumps) skip the momentum
   tensors, and write the densities and fluxes of the time loop (:src:`src/amr/physical_models/hybrid_lazy_moments.hpp#L150-L209`,
   :doc:`/dev/diagnostics_restarts`). The earliest and latest times are reduced over all ranks
   before any decision, a rank with no patch included, so they all take the same one
   (``mpi::min``, :src:`src/amr/physical_models/hybrid_lazy_moments.hpp#L199-L203`).

Every write computes first
   **Problem.** A write due to elapsed wall-clock time, with no compute due, would write
   values the time loop never refreshes.
   **Fix.** ``dump`` computes a diagnostic whenever it writes it
   (:src:`src/diagnostic/diagnostic_manager.hpp#L267-L272`).

Schedules are not kept
   **Problem.** A kept schedule holds its level: after a regrid it would keep the replaced
   level alive, with its particles.
   **Fix.** The border-sum schedules are built for one fill and dropped; the ownership,
   made of boxes only, is rebuilt when the level object changes
   (:src:`src/amr/physical_models/hybrid_lazy_moments.hpp#L212-L244`).

Until computed, they hold old values
   Between outputs, the momentum tensors keep the values of the last computation in release
   builds. Debug builds set them to NaN at each step (``invalidateOutputMoments``,
   :src:`src/core/numerics/moments/moments.hpp#L16-L29`), so code reading them there gets NaN.
   Read them only through a diagnostic.

Go deeper
---------

* :doc:`/dev/moments` — the deposit and the border sums this computation mirrors.
* :doc:`/dev/level_ghost_particles` — which patch deposits each level ghost particle.

Related
-------

* :doc:`/dev/diagnostics_restarts` (up) · :doc:`/user_guide/diagnostics`
