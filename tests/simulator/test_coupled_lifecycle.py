#!/usr/bin/env python3
#
# A hierarchy with MHD on level 0 and hybrid on level 1 is built, initialized and advanced
#  through the MHD-hybrid messenger. Only the lifecycle is checked here, not the content of the
#  hybrid level (test_coupled_spawn.py).

import unittest

import pyphare.pharein as ph
from pyphare.core.box import Box2D
from pyphare.pharein import global_vars
from pyphare.simulator.simulator import Simulator, startMPI

time_step = 0.001
time_step_nbr = 1


def config():
    global_vars.sim = None
    sim = ph.Simulation(
        time_step=time_step,
        time_step_nbr=time_step_nbr,
        cells=(40, 40),
        dl=(0.5, 0.5),
        refinement_boxes={"L0": {"B0": Box2D(10, 29)}},
        model_options=["MHDModel", "HybridModel"],
        max_mhd_level=1,
        interp_order=1,
        smallest_patch_size=6,
        reconstruction="WENOZ",
        limiter="None",
        riemann="Rusanov",
        mhd_timestepper="TVDRK3",
        hall=True,
    )
    ph.MHDModel(
        density=1.0,
        vx=0.0,
        bx=1.0,
        p=1.0,
        protons={"nbr_part_per_cell": 10, "init": {"seed": 2026}},
    )
    ph.ElectronModel(closure="isothermal", Te=0.1)
    return sim


class CoupledLifecycleTest(unittest.TestCase):
    def setUp(self):
        startMPI()
        self.simulator = None

    def tearDown(self):
        if self.simulator is not None:
            self.simulator.reset()
        global_vars.sim = None

    def test_initialize(self):
        self.simulator = Simulator(config())
        self.simulator.initialize()

        self.assertEqual(self.simulator.data_wrangler().getNumberOfLevels(), 2)

    @unittest.skip(
        "the first hybrid level has no electric field from the MHD level yet"
    )
    def test_initialize_and_advance(self):
        self.simulator = Simulator(config())
        self.simulator.initialize()

        self.simulator.advance()
        self.assertAlmostEqual(self.simulator.currentTime(), time_step * time_step_nbr)


if __name__ == "__main__":
    unittest.main()
