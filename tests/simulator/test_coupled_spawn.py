#!/usr/bin/env python3
#
# The first hybrid level of a run with MHD on level 0 gets its B and its particles from the MHD
# state refined onto it: B copied, particles made in each cell from rho, rhoV, Etot and B.

import unittest

import numpy as np

from pyphare.core.box import Box2D
from pyphare.simulator.simulator import Simulator, startMPI
from tests.simulator import coupled_utils as cu


class CoupledSpawnTest(unittest.TestCase):
    def setUp(self):
        startMPI()
        self.simulator = None

    def tearDown(self):
        if self.simulator is not None:
            self.simulator.reset()
        self.simulator = None

    def initialized(self, **kwargs):
        self.simulator = Simulator(cu.config(**kwargs))
        self.simulator.initialize()
        return self.simulator.data_wrangler()

    def test_B_is_the_refined_MHD_B(self):
        """hybrid B on level 1 (ghosts included) is the B an MHD level 1 gets, and div free"""
        dw = self.initialized()
        hybrid = cu.hybrid_B(dw, 1)
        shadow = cu.mhd_state(dw, 1)
        self.simulator.reset()

        mhd_dw = self.initialized(coupled=False)
        mhd_only = cu.mhd_state(mhd_dw, 1)

        self.assertEqual(len(hybrid), len(mhd_only))
        for hyb, sha, ref in zip(hybrid, shadow, mhd_only):
            for c in "xyz":
                h = hyb[c]
                for i in h.amr_range(0):
                    for j in h.amr_range(1):
                        self.assertEqual(h.at(i, j), sha["B" + c].at(i, j))
                        self.assertAlmostEqual(
                            h.at(i, j), ref["B" + c].at(i, j), delta=1e-12
                        )
            # div B on every cell of the hybrid ghost box
            bx, by = hyb["x"], hyb["y"]
            div = [
                (bx.at(i + 1, j) - bx.at(i, j)) / (cu.dl[0] / 2)
                + (by.at(i, j + 1) - by.at(i, j)) / (cu.dl[1] / 2)
                for i in bx.amr_range(0)[:-1]
                for j in bx.amr_range(1)
            ]
            self.assertLess(np.max(np.abs(div)), 1e-11)

    def test_particles_carry_the_MHD_state(self):
        """per cell: exact number and mass densities; bulk velocity and ion pressure within the
        noise of the particle count"""
        ppc = 100
        dw = self.initialized(ppc=ppc)
        pops = cu.populations(ppc)
        shadow = cu.mhd_state(dw, 1)
        particles = dw.getPatchLevel(1).getParticles()
        masses = {name: pop["mass"] for name, pop in pops.items()}

        by_pop = {
            name: cu.particles_by_cell(particles[name]["domain"]) for name in pops
        }
        zV, zP = [], []
        for patch, pd in zip(shadow, particles["protons"]["domain"]):
            lower, upper = np.asarray(pd.lower), np.asarray(pd.upper)
            for i in range(lower[0], upper[0] + 1):
                for j in range(lower[1], upper[1] + 1):
                    n, V, Pi, rho = cu.cell_state(patch, i, j, pops)
                    T = Pi / n
                    mass_density, pressure, variance = 0.0, 0.0, 0.0
                    for name, pop in pops.items():
                        w, v, _ = by_pop[name][(i, j)]
                        N = pop["nbr_part_per_cell"]
                        self.assertEqual(len(w), N)
                        n_s = w.sum()
                        self.assertAlmostEqual(
                            n_s / (pop["fraction"] * n), 1.0, delta=1e-12
                        )
                        mass_density += masses[name] * n_s
                        vth = np.sqrt(T / masses[name])
                        zV += list((v.mean(axis=0) - V) / (vth / np.sqrt(N)))
                        pressure += masses[name] * (w @ ((v - V) ** 2).sum(axis=1)) / 3
                        variance += (pop["fraction"] * n * T) ** 2 * (2 / 3) / N
                    self.assertAlmostEqual(mass_density / rho, 1.0, delta=1e-12)
                    zP.append((pressure - Pi) / np.sqrt(variance))

        for z in (np.array(zV), np.array(zP)):
            self.assertLess(abs(z.mean()), 5 / np.sqrt(z.size))
            self.assertAlmostEqual(z.std(), 1.0, delta=0.1)

    def test_level_ghost_particles(self):
        """level ghost particles in exactly the ring of level ghost cells (periodic domain, one
        patch), each cell with the particles of the shadow state there"""
        ppc = 20
        dw = self.initialized(ppc=ppc)
        pops = cu.populations(ppc)
        shadow = cu.mhd_state(dw, 1)
        particles = dw.getPatchLevel(1).getParticles()
        self.assertEqual(len(shadow), 1)

        pd = particles["protons"]["domain"][0]
        lower, upper = np.asarray(pd.lower), np.asarray(pd.upper)
        ring = {
            (i, j)
            for i in range(lower[0] - 1, upper[0] + 2)
            for j in range(lower[1] - 1, upper[1] + 2)
        } - {
            (i, j)
            for i in range(lower[0], upper[0] + 1)
            for j in range(lower[1], upper[1] + 1)
        }
        for name, pop in pops.items():
            cells = cu.particles_by_cell(particles[name]["levelGhost"])
            self.assertEqual(set(cells), ring)
            for (i, j), (w, _, delta) in cells.items():
                n, _, _, _ = cu.cell_state(shadow[0], i, j, pops)
                self.assertEqual(len(w), ppc)
                np.testing.assert_allclose(w, pop["fraction"] * n / ppc, rtol=1e-12)
                self.assertTrue(np.all((delta >= 0) & (delta < 1)))

    def test_shared_cells_hold_the_same_particles(self):
        """two patches holding the same level ghost cell hold the same particles there"""
        boxes = {"B0": Box2D(8, 15), "B1": Box2D(16, 23)}
        dw = self.initialized(ppc=20, boxes=boxes)
        particles = dw.getPatchLevel(1).getParticles()
        shared = 0
        for name in cu.populations(20):
            per_patch = [
                cu.particles_by_cell([pd]) for pd in particles[name]["levelGhost"]
            ]
            self.assertGreaterEqual(len(per_patch), 2)
            for a in range(len(per_patch)):
                for b in range(a + 1, len(per_patch)):
                    for cell in set(per_patch[a]) & set(per_patch[b]):
                        shared += 1
                        np.testing.assert_array_equal(
                            cu.sorted_particles(*per_patch[a][cell]),
                            cu.sorted_particles(*per_patch[b][cell]),
                        )
        self.assertGreater(shared, 0)


if __name__ == "__main__":
    unittest.main()
