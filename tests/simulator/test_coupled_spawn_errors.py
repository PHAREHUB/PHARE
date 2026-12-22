#!/usr/bin/env python3
#
# Particles of the first hybrid level cannot be made from an MHD cell with no mass or with less
# pressure than the electrons carry: the run stops, naming the level, the cell and the time.
# Each deck runs in its own process, a failed initialization leaves the hierarchy unusable.

import subprocess
import sys
import unittest

deck = """
import numpy as np
from pyphare.simulator.simulator import Simulator, startMPI
from tests.simulator import coupled_utils as cu
startMPI()
Simulator(cu.config(ppc=4, {kwargs})).initialize()
"""


def run(kwargs):
    return subprocess.run(
        [sys.executable, "-c", deck.format(kwargs=kwargs)],
        capture_output=True,
        text=True,
        check=False,
    )


class CoupledSpawnErrorsTest(unittest.TestCase):
    def assertSpawnError(self, kwargs, message):
        result = run(kwargs)
        self.assertNotEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertIn("MHD-hybrid particle spawn: level 1, cell", result.stderr)
        self.assertIn(message, result.stderr)

    def test_negative_density(self):
        # rho < 0 in a band of the refined region
        self.assertSpawnError(
            "rho=lambda x, y: np.where(np.abs(x - 8) < 0.6, -0.5, 1.0)",
            "mass density rho =",
        )

    def test_pressure_below_electron_pressure(self):
        # P = 0.05 < Pe = n Te = 0.1
        self.assertSpawnError(
            "rho=lambda x, y: 1.0 + 0 * x, p=lambda x, y: 0.05 + 0 * x",
            "ion pressure Pi = P - Pe =",
        )


if __name__ == "__main__":
    unittest.main()
