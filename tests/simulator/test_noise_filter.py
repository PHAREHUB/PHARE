#!/usr/bin/env python3
"""
The noise filter (ph.Simulation(noise_filter=True)) in whole runs:

- cold ions (Ti/Te = 0.0125) in a uniform plasma heat much less with it, along and across B
- a run restarted from a checkpoint is bitwise the run that was not interrupted, and cannot switch
  the filter off
- a density jump the filter cannot represent stops the run with an error
- the option is a bool

That the result does not depend on the patches is in test_patch_layout_independence.py, the filter
itself in tests/core/numerics/noise_filter.
"""

import subprocess
import sys
import unittest

import numpy as np
from ddt import data, ddt

import pyphare.pharein as ph
from pyphare.simulator.simulator import Simulator

ph.NO_GUI()

out = "phare_outputs/noise_filter"


def const(value):
    return lambda *xyz: value + np.zeros_like(xyz[0])


def simulation(**kwargs):
    ph.global_vars.sim = None
    options = dict(
        cells=[40],
        dl=[0.2],
        time_step=0.005,
        time_step_nbr=20,
        interp_order=1,
        resistivity=0.0,
        hyper_resistivity=0.0,
    )
    return ph.Simulation(**{**options, **kwargs})


def plasma(density=const(1.0), vth=0.2, Te=0.2, ppc=50):
    ph.MaxwellianFluidModel(
        bx=const(1.0),
        by=const(0.0),
        bz=const(0.0),
        protons={
            "charge": 1,
            "mass": 1,
            "density": density,
            **{f"vbulk{c}": const(0.0) for c in "xyz"},
            **{f"vth{c}": const(vth) for c in "xyz"},
            "nbr_part_per_cell": ppc,
            "init": {"seed": 1337},
        },
    )
    ph.ElectronModel(closure="isothermal", Te=Te)


def ions(sim):
    """weight and velocities of the domain particles of level 0 on this rank"""
    level = sim.data_wrangler().getPatchLevel(0)
    patches = level.getParticles()["protons"]["domain"]
    weight = np.concatenate([np.array(p.data.weight) for p in patches])
    v = np.concatenate([np.array(p.data.v).reshape(-1, 3) for p in patches])
    return weight, v


def thermal_energy(sim):
    weight, v = ions(sim)
    return (weight[:, None] * (v - np.average(v, axis=0, weights=weight)) ** 2).sum(axis=0)


@ddt
class NoiseFilterTest(unittest.TestCase):
    def tearDown(self):
        ph.global_vars.sim = None

    def test_cold_ions_heat_less(self):
        def heating(noise_filter):
            """relative change of the thermal energy along x, y and z after 20 ion times"""
            sim = simulation(
                cells=[24, 24],
                dl=[0.4, 0.4],
                time_step=0.02,
                time_step_nbr=1000,
                noise_filter=noise_filter,
            )
            plasma(vth=0.05)
            simulator = Simulator(sim).initialize()
            initial_energy = thermal_energy(simulator)
            simulator.run()
            change = thermal_energy(simulator) / initial_energy - 1
            simulator.reset()
            return change

        without_filter, with_filter = heating(False), heating(True)
        print("heating along x, y, z:", without_filter, "with the filter:", with_filter)
        self.assertTrue((without_filter > 0.1).all(), "the case does not heat: it tests nothing")
        self.assertTrue((np.abs(with_filter) < 0.03).all())

    def test_a_restarted_run_is_bitwise_the_uninterrupted_one(self):
        restart_step, time_step, time_step_nbr = 10, 0.005, 20
        restart_time = restart_step * time_step

        def final_ions(noise_filter=True, **restart_options):
            sim = simulation(
                time_step=time_step,
                time_step_nbr=None,
                final_time=time_step * time_step_nbr,
                refinement_boxes={"L0": {"B0": [[10], [19]]}},
                noise_filter=noise_filter,
                restart_options=dict(dir=f"{out}/restart", mode="overwrite", **restart_options),
            )
            plasma()
            simulator = Simulator(sim).run()
            weight, v = ions(simulator)
            simulator.reset()
            return weight, v

        uninterrupted = final_ions(timestamps=[restart_time])
        restarted = final_ions(restart_time=restart_time)
        for expected, actual in zip(uninterrupted, restarted):
            np.testing.assert_array_equal(actual, expected)

        with self.assertRaises(ValueError) as refusal:
            final_ions(noise_filter=False, restart_time=restart_time)
        self.assertIn("Restart simulation is incompatible", str(refusal.exception.__cause__))

    @data(1, 2, 3)
    def test_a_density_jump_the_filter_cannot_represent_stops_the_run(self, interp_order):
        # in its own process, which an error aborts
        run = subprocess.run(
            [sys.executable, __file__, "density_jump", str(interp_order)],
            capture_output=True,
            text=True,
        )
        self.assertNotEqual(run.returncode, 0)
        self.assertIn("the filtered ion density is not positive", run.stdout + run.stderr)

    @data(1, "yes", None)
    def test_the_option_is_a_bool(self, noise_filter):
        with self.assertRaisesRegex(ValueError, "noise_filter"):
            simulation(noise_filter=noise_filter)


def run_density_jump(interp_order):
    def density(x):
        return np.where((x > 2) & (x < 6), 1.0, 1e-3)

    sim = simulation(interp_order=interp_order, noise_filter=True)
    plasma(density=density)
    Simulator(sim, log_to_file=False).initialize()


if __name__ == "__main__":
    if len(sys.argv) == 3 and sys.argv[1] == "density_jump":
        run_density_jump(int(sys.argv[2]))
    else:
        unittest.main()
