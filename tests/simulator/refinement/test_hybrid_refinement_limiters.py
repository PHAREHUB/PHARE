#
#
import os
import unittest

import h5py
import numpy as np
from ddt import data, ddt

import pyphare.pharein as ph
from pyphare import cpp
from pyphare.pharein.simulation import deserialize
from pyphare.pharesee.hierarchy import hierarchy_from
from pyphare.pharesee.run import Run
from pyphare.simulator.simulator import Simulator
from tests.simulator import SimulatorTest

ph.NO_GUI()

# Slope-limited refinement of B in a 2D hybrid run, 2 levels, fixed refinement box.
#
# In the hybrid model `refinement_limiter` applies to the magnetic field only: the coarse to
# fine refinement of each B component limits its slope along the transverse (dual) directions;
# the normal direction and the divergence-preserving touch-up are those of the unlimited
# refinement. Each rule must therefore
#   - complete, with a refined level, finite B, E and ion density,
#   - leave max|div B| at round-off on every level (same criterion as test_divb_refinement.py),
#   - change the refined B where the coarse B is sharp, and nothing on the coarse level.
#
# The deck is the Harris double sheet of test_divb_refinement.py, Bx = Bx(y), plus one mode of
# a vector potential, so that Bx and By both vary along x and y: with Bx(y) alone the refined
# Bx would not depend on x, and div B would vanish on the fine level whatever the refinement.
# The mode has kx dx = ky dy, which makes its point values exactly divergence-free on the Yee
# grid (the two finite differences of the potential cancel), so max|div B| starts at round-off
# on the coarse level and any error of the limited refinement or of its touch-up shows.
# The sheet half-width is one coarse cell, sharp enough for both rules to depart from the
# unlimited slope: by ~2e-2 on the fine Bx two coarse cells off the sheet centre.

cells = (20, 80)
dl = (0.5, 0.5)  # domain 10 x 40
Lx, Ly = cells[0] * dl[0], cells[1] * dl[1]
L = 0.5  # sheet half-width: one coarse cell
V1, V2 = -1.0, 1.0  # asymptotic Bx outside / between the sheets
K = 0.7  # total pressure, P = (K - B^2/2) > 0
PSI0 = 0.1  # amplitude of the vector-potential mode
KX, KY = 2 * np.pi / Lx, 8 * np.pi / Ly  # one period along x, four along y: KX dx = KY dy
assert np.isclose(KX * dl[0], KY * dl[1])

time_step = 0.002
time_step_nbr = 2
timestamps = np.array([0.0, time_step_nbr * time_step])

# The lower sheet (y = 0.3 Ly, coarse cells 23|24) is fully refined; the box edges sit in the
# flat field, more than the 2 coarse cells "ao5z" reads away from the sheet.
FINE_BOX = [[4, 16], [15, 31]]

# Same gate as test_divb_refinement.py, see there for the measured floors.
ABS_CAP = 1e-13  # fine-level max|divB| must be this small in absolute terms ...
REL_TOL = 10.0  # ... and must not amplify the coarse floor by more than this

# Smallest change of the refined B that counts as "the rule acted" (expected ~2e-2).
MIN_LIMITED_CHANGE = 1e-3


def _S(y, y0, width):
    return 0.5 * (1.0 + np.tanh((y - y0) / width))


def bx_harris(x, y):
    return V1 + (V2 - V1) * (_S(y, 0.3 * Ly, L) - _S(y, 0.7 * Ly, L)) + 0.0 * x


def bx(x, y):
    return bx_harris(x, y) - PSI0 * KY * np.cos(KX * x) * np.sin(KY * (y - 0.3 * Ly))


def by(x, y):
    return PSI0 * KX * np.sin(KX * x) * np.cos(KY * (y - 0.3 * Ly))


def config(diag_dir, limiter):
    sim = ph.Simulation(
        time_step=time_step,
        time_step_nbr=time_step_nbr,
        cells=cells,
        dl=dl,
        refinement="boxes",
        refinement_boxes={"L0": {"B0": FINE_BOX}},
        smallest_patch_size=10,
        largest_patch_size=16,
        nesting_buffer=1,
        interp_order=2,  # "ao5z" is rejected at order 1 (2 field ghost layers)
        refinement_limiter=limiter,
        strict=True,
        diag_options={
            "format": "phareh5",
            "options": {"dir": diag_dir, "mode": "overwrite"},
        },
    )

    def zero(x, y):
        return 0.0 * x

    # Harris pressure balance: P + B^2/2 = K is uniform
    def density(x, y):
        return (
            0.4
            + 1.0 / np.cosh((y - 0.3 * Ly) / L) ** 2
            + 1.0 / np.cosh((y - 0.7 * Ly) / L) ** 2
        )

    def thermal(x, y):
        temperature = (K - 0.5 * (bx(x, y) ** 2 + by(x, y) ** 2)) / density(x, y)
        assert np.all(temperature > 0)
        return np.sqrt(temperature)

    ph.MaxwellianFluidModel(
        bx=bx,
        by=by,
        bz=zero,
        protons={
            "charge": 1,
            "density": density,
            "vbulkx": zero,
            "vbulky": zero,
            "vbulkz": zero,
            "vthx": thermal,
            "vthy": thermal,
            "vthz": thermal,
            "nbr_part_per_cell": 30,
            "init": {"seed": 12},
        },
    )
    ph.ElectronModel(closure="isothermal", Te=0.0)
    for quantity in ["E", "B"]:
        ph.ElectromagDiagnostics(quantity=quantity, write_timestamps=timestamps)
    ph.FluidDiagnostics(quantity="charge_density", write_timestamps=timestamps)
    return sim


def interior(patch_data):
    """The dataset without its ghost layers."""
    values = np.asarray(patch_data.dataset[:])
    return values[
        tuple(
            slice(int(ghosts), size - int(ghosts))
            for size, ghosts in zip(values.shape, patch_data.ghosts_nbr)
        )
    ]


def box_key(patch):
    return tuple(int(i) for i in patch.box.lower), tuple(int(i) for i in patch.box.upper)


def non_finite_dumps(diag_dir, filename):
    """(time, level, patch, dataset) of every dump holding a NaN or inf in a patch interior."""
    hier = hierarchy_from(h5_filename=os.path.join(diag_dir, filename))
    found, checked = [], 0
    for time in timestamps:
        for ilvl, level in hier.levels(time).items():
            for patch in level.patches:
                for name, patch_data in patch.patch_datas.items():
                    checked += 1
                    if not np.isfinite(interior(patch_data)).all():
                        found.append((float(time), ilvl, box_key(patch), name))
    assert checked, f"no dataset in {filename}"
    return found


def initial_B(diag_dir):
    """B at t = 0: {level: {patch box: {component: (with ghosts, interior)}}}."""
    hier = hierarchy_from(h5_filename=os.path.join(diag_dir, "EM_B.h5"))
    return {
        ilvl: {
            box_key(patch): {
                name: (np.asarray(patch_data.dataset[:]), interior(patch_data))
                for name, patch_data in patch.patch_datas.items()
            }
            for patch in level.patches
        }
        for ilvl, level in hier.levels(timestamps[0]).items()
    }


def max_divb_per_level(diag_dir, time):
    # as in test_divb_refinement.py: the divB patch data still spans the ghost band, where
    # the coarse-fine ghost fill is not a domain value -> strip a ghost margin
    run = Run(diag_dir)
    B = run.GetB(time, all_primal=False)
    blvls = B.levels(time)
    bx = blvls[min(blvls)].patches[0].patch_datas["Bx"]
    ng = int(bx.ghosts_nbr[0])
    b_dtype = bx.dataset[:].dtype
    out = {}
    for lvl, level in run.GetDivB(time).levels(time).items():
        m = 0.0
        for patch in level.patches:
            arr = np.abs(patch.patch_datas["value"].dataset[:])
            if all(s > 2 * ng for s in arr.shape):
                arr = arr[tuple(slice(ng, -ng) for _ in arr.shape)]
            if arr.size:
                m = max(m, float(np.nanmax(arr)))
        out[lvl] = m
    return out, b_dtype


def stored_simulation(diag_dir):
    with h5py.File(os.path.join(diag_dir, "EM_B.h5"), "r") as h5:
        return deserialize(h5["py_attrs"].attrs["serialized_simulation"])


def read_results(diag_dir):
    """Everything the tests look at, so that the output directory can be removed."""
    stored = stored_simulation(diag_dir)
    results = {
        "limiter": stored.refinement_limiter,
        "limiter_param": getattr(stored, "refinement_limiter_param", None),
        "non_finite": {
            filename: non_finite_dumps(diag_dir, filename)
            for filename in ["EM_B.h5", "EM_E.h5", "ions_charge_density.h5"]
        },
        "initial_B": initial_B(diag_dir),
        "divb": {},
    }
    for time in timestamps:
        results["divb"][float(time)], results["b_dtype"] = max_divb_per_level(diag_dir, time)
    return results


@ddt
class HybridRefinementLimitersTest(SimulatorTest):
    """B refinement limiters in a hybrid run: one simulation per limiter for the whole file."""

    # limiter -> read_results; {} when there is nothing to check: dry run (setup only, nothing
    # advanced) or a rank that does not read the output
    results = {}

    def tearDown(self):
        super().tearDown()
        # a run that raised leaves its simulation registered: the next case would fail on it
        ph.global_vars.sim = None

    def results_for(self, limiter):
        """Results of the run with `limiter`, running it the first time it is asked for."""
        cache = HybridRefinementLimitersTest.results
        if limiter not in cache:
            diag_dir = f"hybrid_refinement_limiters_{limiter}"
            self.register_diag_dir_for_cleanup(diag_dir)
            sim = config(diag_dir, limiter)
            Simulator(sim).run().reset()
            dry_run = sim.dry_run
            ph.global_vars.sim = None
            if dry_run or cpp.mpi_rank() != 0:
                cache[limiter] = {}
            else:
                cache[limiter] = read_results(diag_dir)
        return cache[limiter]

    @data("mc_gate", "ao5z")
    def test_limited_run_is_finite_and_divergence_free(self, limiter):
        results = self.results_for(limiter)
        if not results:
            return

        self.assertEqual(results["limiter"], limiter)
        self.assertIsNone(results["limiter_param"])

        self.assertIn(1, results["initial_B"], f"{limiter}: no fine level formed")
        for filename, non_finite in results["non_finite"].items():
            self.assertEqual(non_finite, [], f"{limiter}: non-finite values in {filename}")

        # PHARE writes float32 diagnostics unless built with -DPHARE_DIAG_DOUBLES=1, and at
        # float32 the write precision alone puts max|divB| orders above ABS_CAP: div B is then
        # not checked, rather than measuring the dump format.
        b_dtype = results["b_dtype"]
        if np.dtype(b_dtype) != np.float64:
            print(f"div B not checked: B was dumped as {b_dtype}", flush=True)
            return

        for time, per in results["divb"].items():
            coarsest, finest = min(per), max(per)
            self.assertNotEqual(coarsest, finest, f"{limiter} t={time}: no fine level formed")
            fine, coarse = per[finest], per[coarsest]
            print(
                f"divB {limiter} t={time}: fine={fine:.3e} coarse={coarse:.3e}", flush=True
            )
            # absolutely div-free on every level ...
            for lvl, divb in per.items():
                self.assertLess(divb, ABS_CAP, f"divB {limiter} t={time} level {lvl}")
            # ... and no amplification of the floor inherited from the coarse level
            self.assertLessEqual(fine, REL_TOL * coarse, f"divB {limiter} t={time}")

    def test_five_point_limiter_is_rejected_at_interp_order_1(self):
        kwargs = dict(time_step=time_step, time_step_nbr=1, cells=cells, dl=dl)
        with self.assertRaises(ValueError):
            ph.Simulation(interp_order=1, refinement_limiter="ao5z", **kwargs)
        ph.global_vars.sim = None
        sim = ph.Simulation(interp_order=1, refinement_limiter="mc_gate", **kwargs)
        self.assertEqual(sim.refinement_limiter, "mc_gate")
        ph.global_vars.sim = None

    def test_limiter_changes_the_refined_B_only(self):
        unlimited = self.results_for("none")
        if not unlimited:
            return
        self.assertEqual(unlimited["limiter"], "none")
        self.assertIn(1, unlimited["initial_B"], "none: no fine level formed")

        for limiter in ["mc_gate", "ao5z"]:
            limited = self.results_for(limiter)

            # Level 0 at t = 0 is the user's B, whatever the limiter.
            coarse, coarse_ref = limited["initial_B"][0], unlimited["initial_B"][0]
            self.assertEqual(sorted(coarse), sorted(coarse_ref), limiter)
            for box, components in coarse.items():
                for name, (with_ghosts, _) in components.items():
                    self.assertTrue(
                        np.array_equal(with_ghosts, coarse_ref[box][name][0], equal_nan=True),
                        f"{limiter}: level 0 {name} differs from the unlimited run on {box}",
                    )

            # Level 1 at t = 0 is the refined coarse B (level creation, before any step): where
            # the sheet is sharp it must carry the rule's slope, not the unlimited one.
            fine, fine_ref = limited["initial_B"][1], unlimited["initial_B"][1]
            self.assertEqual(sorted(fine), sorted(fine_ref), limiter)
            change = max(
                float(np.max(np.abs(domain - fine_ref[box][name][1])))
                for box, components in fine.items()
                for name, (_, domain) in components.items()
            )
            print(f"{limiter}: max change of the refined B at t=0: {change:.3e}", flush=True)
            self.assertGreater(
                change,
                MIN_LIMITED_CHANGE,
                f"{limiter}: level 1 B at t=0 is the unlimited refinement",
            )


if __name__ == "__main__":
    unittest.main()
