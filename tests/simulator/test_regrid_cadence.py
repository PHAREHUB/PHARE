#!/usr/bin/env python3
#
# regrid="auto" regrids only when the tags need it (src/amr/wrappers/regrid_cadence.hpp). On two
# current sheets that don't move, the tags stay inside the refined levels: "auto" keeps the
# hierarchy built at t = 0, and the fields stay those of regrid="always" (every regrid offer
# taken).

import unittest

import numpy as np

import pyphare.pharein as ph
from pyphare.pharesee.run import Run
from pyphare.simulator.simulator import Simulator
from tests.simulator import SimulatorTest

ph.NO_GUI()

cells = 100
dl = 0.2
time_step = 0.001
time_step_nbr = 200
final_time = time_step * time_step_nbr
max_nbr_levels = 3
diag_root = "phare_outputs/regrid_cadence"


def simulation(regrid, diag_dir):
    sim = ph.Simulation(
        time_step=time_step,
        time_step_nbr=time_step_nbr,
        cells=cells,
        dl=dl,
        interp_order=1,
        refinement="tagging",
        max_nbr_levels=max_nbr_levels,
        regrid=regrid,
        diag_options={
            "format": "phareh5",
            "options": {"dir": diag_dir, "mode": "overwrite"},
        },
        hyper_resistivity=0.002,
        resistivity=0.001,
    )
    L = cells * dl
    w = 0.5  # thin enough for level 2 to stay on both sheets

    # two current sheets, periodic
    def by(x):
        return np.tanh((x - 0.25 * L) / w) - np.tanh((x - 0.75 * L) / w) - 1.0

    def density(x):
        return (
            1.0
            + 1.0 / np.cosh((x - 0.25 * L) / w) ** 2
            + 1.0 / np.cosh((x - 0.75 * L) / w) ** 2
        )

    def one(x):
        return 1.0 + 0.0 * x

    def zero(x):
        return 0.0 * x

    def vth(x):
        return np.sqrt(1.0 / density(x))

    ph.MaxwellianFluidModel(
        bx=one,
        by=by,
        bz=zero,
        protons={
            "charge": 1,
            "density": density,
            "vbulkx": zero,
            "vbulky": zero,
            "vbulkz": zero,
            "vthx": vth,
            "vthy": vth,
            "vthz": vth,
            "nbr_part_per_cell": 100,
            "init": {"seed": 1},
        },
    )
    ph.ElectronModel(closure="isothermal", Te=0.0)
    ph.ElectromagDiagnostics(quantity="B", write_timestamps=[0.0, final_time])
    return sim


class RegridCadenceTest(SimulatorTest):
    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        self.simulator = None

    def tearDown(self):
        if self.simulator is not None:
            self.simulator.reset()
        self.simulator = None
        ph.global_vars.sim = None
        super().tearDown()

    def run_with(self, regrid):
        ph.global_vars.sim = None
        diag_dir = f"{diag_root}/{regrid}"
        self.register_diag_dir_for_cleanup(diag_dir)
        self.simulator = Simulator(simulation(regrid, diag_dir))
        self.simulator.run()
        self.simulator.reset()
        self.simulator = None
        run = Run(diag_dir)
        return {t: run.GetB(t) for t in (0.0, final_time)}

    def test_auto_keeps_the_hierarchy_and_the_fields_of_always(self):
        B = {regrid: self.run_with(regrid) for regrid in ("always", "auto")}

        def boxes(b, t):
            return [
                sorted(
                    (p.box.lower[0], p.box.upper[0]) for p in b.level(ilvl, t).patches
                )
                for ilvl in range(b.levelNbr(t))
            ]

        auto = B["auto"]
        self.assertEqual(auto[0.0].levelNbr(0.0), max_nbr_levels)
        self.assertEqual(boxes(auto[final_time], final_time), boxes(auto[0.0], 0.0))

        def level0(b, c):
            patches = sorted(b.level(0, final_time).patches, key=lambda p: p.origin[0])
            # p.box: interior values only, ghosts left out
            return np.concatenate([p.patch_datas[c][p.box] for p in patches])

        for c in ("x", "y", "z"):
            always = level0(B["always"][final_time], c)
            diff = np.abs(level0(auto[final_time], c) - always).max()
            print(f"B{c}: max |auto - always| = {diff:.3e}")
            # measured 6e-3; two seeds of "always" differ by 7e-2 to 9e-2 (particle noise)
            self.assertLess(diff, 2e-2, c)


if __name__ == "__main__":
    unittest.main()
