#
#
import os
import unittest

import h5py
import numpy as np
from ddt import data, ddt, unpack

import pyphare.pharein as ph
from pyphare import cpp
from pyphare.pharein.simulation import deserialize
from pyphare.pharesee.run import Run
from pyphare.simulator.simulator import Simulator
from tests.simulator import SimulatorTest

ph.NO_GUI()

# 3-level tagged 2D MHD rotor with the slope-limited refinement, "mc_gate" at second order and
# "weno_ao" at fourth order.
#
# The unlimited refinement takes the rotor's refined levels to negative pressure within a few
# steps; with the slope rule and the total-energy operator the run must complete. It checks
#   - the run completes and the hierarchy reaches 3 levels,
#   - B, rho, rhoV and Etot are finite on every level,
#   - max|div B| is at round-off on every level at the last dump: B starts uniform and the
#     rotor bends it, so every refined level then holds B values that went through the limited
#     refinement at a regrid,
#   - the output file's serialized simulation carries the limiter that was asked for.
# The rejection of invalid limiter settings is checked at simulation construction, without running.

cells = (64, 64)
dl = (1.0 / cells[0], 1.0 / cells[1])
# the fourth-order steps are much slower: long enough for three levels and several regrids
final_time = {2: 0.03, 4: 0.01}


scheme = {
    2: dict(reconstruction="Linear", limiter="VanLeer", mhd_timestepper="TVDRK2"),
    4: dict(reconstruction="WENOZ", limiter="None", mhd_timestepper="SSPRK4_5"),
}


def simulation_kwargs(diag_dir, mhd_order=2, **kwargs):
    return dict(
        smallest_patch_size=8,
        time_step={"mode": "adaptive", "cfl_wave": 0.8},
        final_time=final_time[mhd_order],
        cells=cells,
        dl=dl,
        refinement="tagging",
        tagging={"method": "default", "quantities": {"rho": 0.2}},
        max_mhd_level=3,
        max_nbr_levels=3,
        nesting_buffer=1,
        hyper_resistivity=0.0,
        resistivity=0.0,
        diag_options={
            "format": "phareh5",
            "options": {"dir": diag_dir, "mode": "overwrite"},
            "fine_dump_lvl_max": 10,
        },
        strict=True,
        eta=0.0,
        nu=0.0,
        gamma=5.0 / 3.0,
        riemann="Rusanov",
        mhd_order=mhd_order,
        hall=False,
        model_options=["MHDModel"],
        **scheme[mhd_order],
        **kwargs,
    )


def config(diag_dir, mhd_order, **limiter_kwargs):
    sim = ph.Simulation(**simulation_kwargs(diag_dir, mhd_order, **limiter_kwargs))
    timestamps = np.linspace(0, final_time[mhd_order], 4)

    B0 = 5 / (np.sqrt(4 * np.pi))
    v0, r0, r1 = 2, 0.1, 0.115

    def r(x, y):
        return np.sqrt((x - 0.5) ** 2 + (y - 0.5) ** 2)

    def f(r):
        return (r1 - r) / (r1 - r0)

    def density(x, y):
        r_ = r(x, y)
        return np.where(r_ <= r0, 10.0, np.where(r_ < r1, 1.0 + 9.0 * f(r_), 1.0))

    def vx(x, y):
        r_ = r(x, y)
        return np.where(
            r_ <= r0,
            -v0 * (y - 0.5) / r0,
            np.where(r_ < r1, -f(r_) * v0 * (y - 0.5) / r_, 0.0),
        )

    def vy(x, y):
        r_ = r(x, y)
        return np.where(
            r_ <= r0,
            v0 * (x - 0.5) / r0,
            np.where(r_ < r1, f(r_) * v0 * (x - 0.5) / r_, 0.0),
        )

    ph.MHDModel(
        density=density,
        vx=vx,
        vy=vy,
        vz=lambda x, y: 0.0,
        bx=lambda x, y: B0,
        by=lambda x, y: 0.0,
        bz=lambda x, y: 0.0,
        p=lambda x, y: 1.0,
    )
    ph.ElectromagDiagnostics(quantity="B", write_timestamps=timestamps)
    for quantity in ["rho", "rhoV", "Etot"]:
        ph.MHDDiagnostics(quantity=quantity, write_timestamps=timestamps)
    return sim


def levels_reached(diag_dir):
    """Highest level present in the density dump, over all dumped times."""
    best = -1
    with h5py.File(os.path.join(diag_dir, "mhd_rho.h5"), "r") as h5:
        for t in h5["t"]:
            for level in h5["t"][t]:
                if level.startswith("pl"):
                    best = max(best, int(level[2:]))
    return best + 1


def all_finite(diag_dir, name):
    """No NaN or inf in any dump of the file."""
    found = []
    with h5py.File(os.path.join(diag_dir, name), "r") as h5:
        h5.visititems(
            lambda _, obj: found.append(obj[:])
            if isinstance(obj, h5py.Dataset) and obj.dtype.kind == "f"
            else None
        )
    assert found, f"no float dataset in {name}"
    return all(np.isfinite(a).all() for a in found)


# Measured at the last dump, float64 diagnostics: 9e-14 on level 0, 4e-13 on level 1, 1.4e-12
# on level 2 (|B| ~ 2.7, dx = 1/256). A refined face that breaks the
# divergence shows at O(B/dx) ~ 1e2.
DIVB_CAP = 1e-9


def max_divb_per_level(diag_dir):
    """max|div B| per level at the last dump, ghost layers excluded, and the dtype of B."""
    with h5py.File(os.path.join(diag_dir, "EM_B.h5"), "r") as h5:
        time = max(float(t) for t in h5["t"])
    run = Run(diag_dir)
    levels = run.GetB(time, all_primal=False).levels(time)
    bx = levels[min(levels)].patches[0].patch_datas["Bx"]
    ghosts = int(bx.ghosts_nbr[0])
    out = {}
    for ilvl, level in run.GetDivB(time).levels(time).items():
        out[ilvl] = 0.0
        for patch in level.patches:
            divb = np.abs(patch.patch_datas["value"].dataset[:])
            if all(size > 2 * ghosts for size in divb.shape):
                divb = divb[tuple(slice(ghosts, -ghosts) for _ in divb.shape)]
            if divb.size:
                out[ilvl] = max(out[ilvl], float(np.max(divb)))
    return out, bx.dataset[:].dtype


def stored_simulation(diag_dir):
    with h5py.File(os.path.join(diag_dir, "EM_B.h5"), "r") as h5:
        return deserialize(h5["py_attrs"].attrs["serialized_simulation"])


@ddt
class MHDRefinementLimitersTest(SimulatorTest):
    """3-level tagged rotor with the refinement limiter. Needs the MHD builds of dimension 2 with
    the Rusanov solver, second order Linear with the VanLeer limiter and fourth order WENOZ."""

    def tearDown(self):
        super().tearDown()
        # a run that raised leaves its simulation registered: the next case would fail on it
        ph.global_vars.sim = None

    @data((2, "mc_gate"), (4, "weno_ao"))
    @unpack
    def test_rotor_three_levels(self, mhd_order, limiter):
        diag_dir = f"rotor_limiters_{limiter}"
        self.register_diag_dir_for_cleanup(diag_dir)
        sim = config(diag_dir, mhd_order=mhd_order, refinement_limiter=limiter)
        Simulator(sim).run().reset()
        dry_run = sim.dry_run
        ph.global_vars.sim = None
        # nothing to check: setup only, or a rank that does not read the output
        if dry_run or cpp.mpi_rank() != 0:
            return

        self.assertEqual(levels_reached(diag_dir), 3)

        stored = stored_simulation(diag_dir)
        self.assertEqual(stored.refinement_limiter, limiter)
        self.assertIsNone(getattr(stored, "refinement_limiter_param", None))

        for filename in ["EM_B.h5", "mhd_rho.h5", "mhd_rhoV.h5", "mhd_Etot.h5"]:
            self.assertTrue(all_finite(diag_dir, filename), filename)

        divb, b_dtype = max_divb_per_level(diag_dir)
        self.assertEqual(sorted(divb), [0, 1, 2])
        if np.dtype(b_dtype) == np.float64:  # float32 dumps: the write precision dominates
            for ilvl, value in divb.items():
                print(f"divB {limiter} level {ilvl}: {value:.3e}", flush=True)
                self.assertLess(value, DIVB_CAP, f"divB {limiter} level {ilvl}")

    def test_explicit_parameter_is_accepted(self):
        sim = ph.Simulation(
            **simulation_kwargs(
                "rotor_limiters_param",
                refinement_limiter="mc_gate",
                refinement_limiter_param=0.05,
            )
        )
        self.assertEqual(sim.refinement_limiter, "mc_gate")
        self.assertEqual(sim.refinement_limiter_param, 0.05)
        ph.global_vars.sim = None

    @data(
        {"refinement_limiter": "minmod"},
        {"refinement_limiter": "none", "refinement_limiter_param": 0.05},
        {"refinement_limiter": "mc_gate", "refinement_limiter_param": -0.05},
        {"refinement_limiter": "mc_gate", "refinement_limiter_param": "0.05"},
        {"refinement_limiter": "weno_ao"},
        {"mhd_order": 4, "refinement_limiter": "mc_gate"},
        {
            "mhd_order": 4,
            "refinement_limiter": "weno_ao",
            "refinement_limiter_param": 0.05,
        },
    )
    def test_invalid_limiter_settings_are_rejected(self, limiter_kwargs):
        kwargs = simulation_kwargs("rotor_limiters_invalid", **limiter_kwargs)
        with self.assertRaises(ValueError):
            ph.Simulation(**kwargs)
        ph.global_vars.sim = None


if __name__ == "__main__":
    unittest.main()
