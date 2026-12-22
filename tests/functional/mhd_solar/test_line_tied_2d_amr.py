#!/usr/bin/env python3
"""
A moving line-tied wall under a refined patch, in 2D.

Uniform magnetic field B0 along x, wall at x = 0 moving along y at the speed V, periodic in y.
Nothing depends on y, so the solution is the 1D one whatever the mesh: behind the Alfven front
the plasma moves with the wall and By = -B0 V / vA. A refined patch touches the wall over part
of its length only: the wall is then seen by two levels, and a coarse-fine boundary runs into
it. The run must give the 1D answer on both levels, stay uniform along y, and keep the magnetic
field divergence-free.
"""

import sys
import unittest
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))

import pyphare.pharein as ph
from pyphare.simulator.simulator import Simulator, startMPI

import qsl_diag as qd

ph.NO_GUI()

B0 = 1.0
RHO = 1.0
VA = B0 / np.sqrt(RHO)
CELLS = (100, 40)
DL = (0.01, 0.01)
V_WALL = 1e-3
RAMP = 0.1
T_END = 0.5


def wall_speed(t):
    s = np.clip(t / RAMP, 0.0, 1.0)
    return V_WALL * 0.5 * (1.0 - np.cos(np.pi * s))


def run_case(diag_dir, refined):
    ph.global_vars.sim = None
    kwargs = {}
    if refined:
        # level 1 over x in [0, 0.3], y in [0.1, 0.3]: it touches the wall
        kwargs["refinement_boxes"] = {"L0": {"B0": [(0, 10), (29, 29)]}}
        kwargs["max_mhd_level"] = 2
    else:
        kwargs["max_mhd_level"] = 1
    sim = ph.Simulation(
        time_step=0.2 * DL[0] / (2.0 * VA),
        final_time=T_END,
        cells=CELLS,
        dl=DL,
        hyper_resistivity=0.0,
        resistivity=0.0,
        diag_options={
            "format": "phareh5",
            "options": {"dir": diag_dir, "mode": "overwrite"},
        },
        strict=True,
        eta=0.0,
        nu=0.0,
        gamma=5.0 / 3.0,
        reconstruction="Linear",
        limiter="VanLeer",
        riemann="Rusanov",
        mhd_timestepper="TVDRK2",
        hall=False,
        model_options=["MHDModel"],
        domain_boundaries={
            "xlower": {
                "type": "line-tied",
                "velocity": (0.0, lambda x, y, t: x * 0 + wall_speed(t), 0.0),
            },
            "xupper": {"type": "line-tied"},
        },
        **kwargs,
    )
    ph.MHDModel(density=RHO, vx=0.0, vy=0.0, vz=0.0, bx=B0, by=0.0, bz=0.0, p=1.0)
    ph.ElectromagDiagnostics(quantity="B", write_timestamps=[0.0, T_END])
    for quantity in ["rho", "V", "P"]:
        ph.MHDDiagnostics(quantity=quantity, write_timestamps=[0.0, T_END])
    Simulator(sim).run().reset()
    ph.global_vars.sim = None
    return diag_dir


def behind_the_front(diag_dir, filename, component):
    """Values of a cell-centred or face-centred component at 0.05 < x < 0.3, per level."""
    front = VA * (T_END - RAMP / 2)
    assert front > 0.4
    out = {}
    for lvl, lower, dl, data in qd.patches(f"{diag_dir}/{filename}", T_END):
        a = np.asarray(data[component], dtype=float)
        x = (lower[0] + np.arange(a.shape[0]) + 0.5) * dl[0]
        out.setdefault(lvl, []).append(a[(x > 0.05) & (x < 0.3)].ravel())
    return {lvl: np.concatenate(v) for lvl, v in out.items()}


def max_divergence(diag_dir):
    worst = 0.0
    for _, _, dl, data in qd.patches(f"{diag_dir}/EM_B.h5", T_END):
        bx = np.asarray(data["EM_B_x"], dtype=float)
        by = np.asarray(data["EM_B_y"], dtype=float)
        div = (bx[1:, :] - bx[:-1, :]) / dl[0] + (by[:, 1:] - by[:, :-1]) / dl[1]
        worst = max(worst, float(np.abs(div).max()) * dl[0] / B0)
    return worst


class LineTiedWallUnderARefinedPatch(unittest.TestCase):
    def check(self, diag_dir, levels):
        vy = behind_the_front(diag_dir, "mhd_V.h5", "V_y")
        by = behind_the_front(diag_dir, "EM_B.h5", "EM_B_y")
        self.assertEqual(sorted(vy), levels)
        for lvl in levels:
            print(
                f"L{lvl}: vy in [{vy[lvl].min():.6e}, {vy[lvl].max():.6e}]  By in [{by[lvl].min():.6e}, {by[lvl].max():.6e}]"
            )
            # float32 diagnostics: 1e-7 relative
            np.testing.assert_allclose(vy[lvl], V_WALL, rtol=2e-3)
            np.testing.assert_allclose(by[lvl], -B0 * V_WALL / VA, rtol=2e-3)
        divergence = max_divergence(diag_dir)
        print(f"max |div B| dx / B0 = {divergence:.2e}")
        self.assertLess(divergence, 1e-6)  # float32 diagnostics

    def test_single_level(self):
        self.check(run_case("phare_outputs/line_tied_2d_l0", refined=False), [0])

    def test_refined_patch_on_the_wall(self):
        self.check(run_case("phare_outputs/line_tied_2d_l1", refined=True), [0, 1])


if __name__ == "__main__":
    startMPI()
    unittest.main(verbosity=2)
