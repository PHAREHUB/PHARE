#!/usr/bin/env python3
#
# The E of a run with MHD on level 0 and hybrid on level 1: level 0 holds, in the hybrid form,
# the hybrid Ohm's law on its state (Hall MHD here), E = -(V - J/ne) x B - Te grad(ln ne), which
# level 1 refines its E from. Checked against the formula written out here on the edges of every
# patch of level 0, and E of level 1 finite on its ghost box after initialization and one step.

import unittest

import numpy as np

from pyphare.pharein import global_vars
from pyphare.simulator.simulator import Simulator, startMPI

from tests.simulator import coupled_utils as cu

E_centerings = {
    "x": ("dual", "primal"),
    "y": ("primal", "dual"),
    "z": ("primal", "primal"),
}


def mirror_E(dw, when):
    """per patch of level 0, the mirror E components at the start or end of the last step"""
    st = dw.getCouplingMirrorE(0)
    comps = {c: cu.by_suffix({k: v for k, v in st.items() if k.startswith(when)}, "_" + c) for c in "xyz"}
    return [
        {c: cu.PatchArray(comps[c][ip], E_centerings[c]) for c in "xyz"}
        for ip in range(len(comps["x"]))
    ]


def formula(patch, pops, dx, dy):
    """E on the domain edges of a level 0 patch, from its MHD state, as {c: {(i, j): value}}"""
    mbar = sum(p["fraction"] * p["mass"] for p in pops.values())
    qbar = sum(p["fraction"] * p["charge"] for p in pops.values())
    rho, B = patch["rho"], {c: patch["B" + c] for c in "xyz"}

    def node(i, j):
        cells = [(i - 1, j - 1), (i, j - 1), (i - 1, j), (i, j)]
        r = sum(rho.at(*c) for c in cells)
        V = np.array([sum(patch["rhoV" + k].at(*c) for c in cells) for k in "xyz"]) / r
        ne = qbar / mbar * r / 4
        jx = lambda a, b: (B["z"].at(a, b) - B["z"].at(a, b - 1)) / dy  # noqa: E731
        jy = lambda a, b: -(B["z"].at(a, b) - B["z"].at(a - 1, b)) / dx  # noqa: E731
        J = np.array(
            [
                0.5 * (jx(i - 1, j) + jx(i, j)),
                0.5 * (jy(i, j - 1) + jy(i, j)),
                (B["y"].at(i, j) - B["y"].at(i - 1, j)) / dx
                - (B["x"].at(i, j) - B["x"].at(i, j - 1)) / dy,
            ]
        )
        return ne, V - J / ne

    lo, up = rho.lower, rho.upper
    E = {c: {} for c in "xyz"}
    for i in range(lo[0], up[0] + 2):
        for j in range(lo[1], up[1] + 2):
            ne, ve = node(i, j)
            if i <= up[0]:  # Ex at (cell i, node j)
                ne1, ve1 = node(i + 1, j)
                v = 0.5 * (ve + ve1)
                bz = 0.5 * (B["z"].at(i, j - 1) + B["z"].at(i, j))
                E["x"][i, j] = -v[1] * bz + v[2] * B["y"].at(i, j) - cu.Te * (
                    np.log(ne1) - np.log(ne)
                ) / dx
            if j <= up[1]:  # Ey at (node i, cell j)
                ne1, ve1 = node(i, j + 1)
                v = 0.5 * (ve + ve1)
                bz = 0.5 * (B["z"].at(i - 1, j) + B["z"].at(i, j))
                E["y"][i, j] = -v[2] * B["x"].at(i, j) + v[0] * bz - cu.Te * (
                    np.log(ne1) - np.log(ne)
                ) / dy
            bx = 0.5 * (B["x"].at(i, j - 1) + B["x"].at(i, j))
            by = 0.5 * (B["y"].at(i - 1, j) + B["y"].at(i, j))
            E["z"][i, j] = -ve[0] * by + ve[1] * bx
    return E


class CoupledElectricTest(unittest.TestCase):
    def setUp(self):
        startMPI()
        self.simulator = None

    def tearDown(self):
        if self.simulator is not None:
            self.simulator.reset()
        global_vars.sim = None

    def check_mirror(self, dw, when):
        pops = cu.populations(50)
        states = cu.mhd_state(dw, 0)
        mirrors = mirror_E(dw, when)
        self.assertEqual(len(states), len(mirrors))
        maxdiff, maxval = 0.0, 0.0
        for state, mirror in zip(states, mirrors):
            expected = formula(state, pops, *cu.dl)
            for c in "xyz":
                for (i, j), value in expected[c].items():
                    got = mirror[c].at(i, j)
                    maxdiff = max(maxdiff, abs(got - value))
                    maxval = max(maxval, abs(value))
        self.assertGreater(maxval, 0.05)
        self.assertLess(maxdiff, 1e-12)
        return maxdiff

    def check_level1_finite(self, dw):
        pl = dw.getPatchLevel(1)
        for getter in (pl.getEx, pl.getEy, pl.getEz):
            for pd in getter():
                self.assertTrue(np.all(np.isfinite(np.asarray(pd.data))))

    def test_mirror_is_the_ohm_law_of_the_mhd_state(self):
        self.simulator = Simulator(cu.config(ppc=50, time_step_nbr=1))
        self.simulator.initialize()
        dw = self.simulator.data_wrangler()
        # at initialization, the mirror is evaluated on the state the level is made from
        print("init: max |mirror - formula| =", self.check_mirror(dw, "end"))
        self.check_level1_finite(dw)

        self.simulator.advance()
        dw = self.simulator.data_wrangler()
        # after a step, the end-of-step mirror is the formula on the state level 0 holds now
        print("step: max |mirror - formula| =", self.check_mirror(dw, "end"))
        self.check_level1_finite(dw)


if __name__ == "__main__":
    unittest.main()
