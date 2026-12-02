#!/usr/bin/env python3
#
# MHD on level 0, hybrid on levels 1 and 2. The fills of level 2 reach level 0 where level 1 does
# not cover them (SAMRAI's recursive coarse interpolation, level 2 one level 1 cell inside
# level 1's border). Checked for each interpolation order built:
# - level 2 in several layouts is made and advanced two coarse steps, its fields and moments
#   finite;
# - its level ghost particles are as many and as heavy, layer by layer, as those of the same
#   level 2 deep inside level 1, whose particles all come from level 1's domain;
# - after the coarse steps, in which level 2 synchronized onto level 1 and level 1 onto level 0,
#   the fields of level 1 and the state of level 0 are finite on their ghost boxes, and the
#   mirror of level 0 is the hybrid Ohm's law of the state level 0 holds.

import unittest

import numpy as np

import pyphare.pharein as ph
from pyphare.core.box import Box, Box2D
from pyphare.cpp import built_simulator_ids
from pyphare.pharein import global_vars
from pyphare.simulator.simulator import Simulator, startMPI
from tests.simulator import coupled_utils as cu
from tests.simulator.test_coupled_electric import formula, mirror_E

refinement_ratio = 2
particle_ghosts = {1: 1, 2: 2, 3: 2}  # hybrid_options.hpp


def built(interp):
    ids = built_simulator_ids() or []
    return f"2_{interp}_4_WENOZ_None_Rusanov_true" in ids


interps = [i for i in (1, 2, 3) if built(i)]

# level 1 is [16, 47]^2 (level 0 box [8, 23]); level 2 boxes in level 1 index
layouts = {
    "min_nesting": {"B0": Box((17, 17), (40, 40))},
    "inside": {"B0": Box((24, 24), (39, 39))},
    "abutting": {"B0": Box((17, 17), (30, 30)), "B1": Box((31, 17), (46, 30))},
}


def bump(x, y, x0, y0, amplitude=0.6, radius=2.0):
    """compact in a periodic domain"""
    dx = (x - x0 + cu.domain[0] / 2) % cu.domain[0] - cu.domain[0] / 2
    dy = (y - y0 + cu.domain[1] / 2) % cu.domain[1] - cu.domain[1] / 2
    r2 = (dx**2 + dy**2) / radius**2
    return amplitude * np.where(r2 < 1, (1 - r2) ** 3, 0.0)


def periodic_wrap(interp):
    """levels 1 and 2 tagged on a bump of Bz at the corner of the periodic domain"""
    global_vars.sim = None
    sim = ph.Simulation(
        time_step=0.001,
        time_step_nbr=2,
        cells=cu.cells,
        dl=cu.dl,
        refinement="tagging",
        max_nbr_levels=3,
        max_mhd_level=1,
        tagging_threshold=0.1,
        model_options=["MHDModel", "HybridModel"],
        interp_order=interp,
        smallest_patch_size=6,
        reconstruction="WENOZ",
        limiter="None",
        riemann="Rusanov",
        mhd_timestepper="TVDRK3",
        hall=True,
    )
    ph.MHDModel(
        density=cu.density,
        vx=cu.vx,
        vy=cu.vy,
        vz=cu.vz,
        bx=lambda x, y: 1.0 + 0 * x,
        by=lambda x, y: 0.0 * x,
        bz=lambda x, y: bump(x, y, 0.0, 0.0),
        p=cu.pressure,
        **cu.populations(20),
    )
    ph.ElectronModel(closure="isothermal", Te=cu.Te)
    return sim


def hybrid_only(level0_box, level1_boxes, interp, ppc):
    """the same state and levels, hybrid everywhere (pure hybrid, for comparison)"""
    global_vars.sim = None
    sim = ph.Simulation(
        time_step=0.001,
        time_step_nbr=1,
        cells=cu.cells,
        dl=cu.dl,
        refinement_boxes={"L0": {"B0": level0_box}, "L1": level1_boxes},
        interp_order=interp,
        smallest_patch_size=6,
    )
    pops = cu.populations(ppc)
    mbar = sum(p["fraction"] * p["mass"] for p in pops.values())
    species = {}

    def number_density(fraction):
        def n(x, y):
            return fraction * cu.density(x, y) / mbar

        return n

    def vth(x, y):
        return np.sqrt(0.5 * cu.pressure(x, y) / (cu.density(x, y) / mbar))

    for name, pop in pops.items():
        n = number_density(pop["fraction"])
        species[name] = {
            "mass": pop["mass"],
            "charge": pop["charge"],
            "density": n,
            "vbulkx": cu.vx,
            "vbulky": cu.vy,
            "vbulkz": cu.vz,
            "vthx": vth,
            "vthy": vth,
            "vthz": vth,
            "nbr_part_per_cell": ppc,
            "init": pop["init"],
        }
    ph.MaxwellianFluidModel(bx=cu.bx, by=cu.by, bz=cu.bz, **species)
    ph.ElectronModel(closure="isothermal", Te=cu.Te)
    return sim


def finite(test, pds, ghosts):
    """every value of the patch datas finite: ghosts included, or on the domain nodes of a
    primal field"""
    for pd in pds:
        if ghosts:
            data = np.asarray(pd.data)
        else:
            g = int(pd.nGhosts)
            data = cu.PatchArray(pd, ("primal", "primal")).data[g:-g, g:-g]
        test.assertTrue(np.all(np.isfinite(data)))


def level_boxes(dw, ilvl):
    pds = dw.getPatchLevel(ilvl).getBz()
    return [(np.asarray(pd.lower), np.asarray(pd.upper)) for pd in pds]


def ring_layers(dw, ilvl, pop, width):
    """per distance d (1..width) to the level's patches, the particle count and summed weight of
    each level ghost cell of the level (a cell held by several patches counted once)"""
    boxes = level_boxes(dw, ilvl)
    pds = dw.getPatchLevel(ilvl).getParticles()[pop]["levelGhost"]
    cells = {}
    for pd in pds:
        for cell, (w, _, _) in cu.particles_by_cell([pd]).items():
            cells.setdefault(cell, (len(w), w.sum()))

    def distance(cell):
        c = np.asarray(cell)
        return min(
            int(np.max(np.maximum(lo - c, 0) + np.maximum(c - up, 0))) for lo, up in boxes
        )

    layers = {d: ([], []) for d in range(1, width + 1)}
    for cell, (count, weight) in cells.items():
        d = distance(cell)
        if d in layers:
            layers[d][0].append(count)
            layers[d][1].append(weight)
    return {d: (np.array(c), np.array(w)) for d, (c, w) in layers.items()}


class CoupledThreeLevelsTest(unittest.TestCase):
    def setUp(self):
        startMPI()
        self.simulator = None

    def tearDown(self):
        if self.simulator is not None:
            self.simulator.reset()
        self.simulator = None

    def initialized(self, sim):
        if self.simulator is not None:
            self.simulator.reset()
        self.simulator = Simulator(sim)
        self.simulator.initialize()
        return self.simulator.data_wrangler()

    def advance_and_check(self, sim):
        dw = self.initialized(sim)
        self.assertEqual(dw.getNumberOfLevels(), 3)
        self.simulator.advance()
        self.simulator.advance()
        pl = dw.getPatchLevel(2)
        for get in (pl.getBx, pl.getBy, pl.getBz, pl.getEx, pl.getEy, pl.getEz):
            finite(self, get(), ghosts=True)
        finite(self, pl.getDensity(), ghosts=False)
        for pop in cu.populations(20):
            for get in (pl.getFx, pl.getFy, pl.getFz):
                finite(self, get(pop), ghosts=False)

        pl1 = dw.getPatchLevel(1)
        for get in (pl1.getBx, pl1.getBy, pl1.getBz, pl1.getEx, pl1.getEy, pl1.getEz):
            finite(self, get(), ghosts=True)
        for patch in cu.mhd_state(dw, 0):
            for q in patch.values():
                self.assertTrue(np.all(np.isfinite(q.data)))
        self.check_mirror(dw)
        return dw

    def check_mirror(self, dw):
        """the end-of-step mirror of level 0 is the formula on the state level 0 holds"""
        pops = cu.populations(20)
        sim = self.simulator.simulation
        states, mirrors = cu.mhd_state(dw, 0), mirror_E(dw, "end")
        self.assertEqual(len(states), len(mirrors))
        maxdiff = 0.0
        for state, mirror in zip(states, mirrors):
            ohm = (sim.resistivity, sim.hyper_resistivity)
            for c, values in formula(state, pops, *cu.dl, *ohm).items():
                for (i, j), value in values.items():
                    maxdiff = max(maxdiff, abs(mirror[c].at(i, j) - value))
        self.assertLess(maxdiff, 1e-12)

    def test_layouts_advance(self):
        """two coarse steps, level 2 fields and moments finite, every layout and order built"""
        print("interpolation orders built:", interps)
        self.assertGreater(len(interps), 0)
        for interp in interps:
            for name, l1_boxes in layouts.items():
                with self.subTest(interp=interp, layout=name):
                    self.advance_and_check(
                        cu.config(
                            ppc=20,
                            level1_boxes=l1_boxes,
                            interp_order=interp,
                            time_step_nbr=2,
                        )
                    )
            with self.subTest(interp=interp, layout="periodic_wrap"):
                dw = self.advance_and_check(periodic_wrap(interp))
                # level 2 is cut by the periodic boundary: patches on both sides of it
                n = np.asarray(cu.cells) * refinement_ratio**2
                boxes = level_boxes(dw, 2)
                self.assertTrue(any(lo[0] == 0 for lo, _ in boxes))
                self.assertTrue(any(up[0] == n[0] - 1 for _, up in boxes))

    def ring(self, sim, pop, width):
        return ring_layers(self.initialized(sim), 2, pop, width)

    def test_level_ghost_ring_is_full(self):
        """level 2 one level 1 cell inside level 1 vs the same level 2 deep inside level 1:
        per ring layer, the same mean particle count and summed weight per cell (z < 5)"""
        ppc = 50
        l2 = {"B0": Box((17, 17), (40, 40))}  # level 1 index
        # deep: level 1 [8, 55]^2, level 2 nine level 1 cells inside it
        deep_l0 = Box2D(4, 27)
        deep_l2 = {"B0": Box((17, 17), (40, 40))}
        for interp in interps:
            width = particle_ghosts[interp]
            for pop in cu.populations(ppc):
                with self.subTest(interp=interp, pop=pop):
                    near = self.ring(
                        cu.config(ppc=ppc, level1_boxes=l2, interp_order=interp), pop, width
                    )
                    deep = self.ring(
                        cu.config(
                            ppc=ppc,
                            boxes={"B0": deep_l0},
                            level1_boxes=deep_l2,
                            interp_order=interp,
                        ),
                        pop,
                        width,
                    )
                    for d in range(1, width + 1):
                        (cn, wn), (cd, wd) = near[d], deep[d]
                        self.assertEqual(len(cn), len(cd))
                        self.assertGreater(len(cn), 0)
                        for what, a, b in (("count", cn, cd), ("weight", wn, wd)):
                            se = np.sqrt(a.var() / a.size + b.var() / b.size)
                            z = (a.mean() - b.mean()) / se
                            print(
                                f"interp {interp} {pop} layer {d} {what}: "
                                f"near {a.mean():.4f} deep {b.mean():.4f} z {z:+.2f}"
                            )
                            self.assertLess(abs(z), 5)

    def test_pure_hybrid_level_ghost_ring(self):
        """for comparison only (issue 1619): the same layouts, hybrid everywhere; prints"""
        ppc = 50
        hybrid_ids = built_simulator_ids() or []
        for interp in (1, 2, 3):
            if f"2_{interp}_4" not in hybrid_ids:
                continue
            width = particle_ghosts[interp]
            l2 = {"B0": Box((17, 17), (40, 40))}
            near = self.ring(hybrid_only(Box2D(8, 23), l2, interp, ppc), "protons", width)
            deep = self.ring(hybrid_only(Box2D(4, 27), l2, interp, ppc), "protons", width)
            for d in range(1, width + 1):
                print(
                    f"pure hybrid interp {interp} protons layer {d}: count near "
                    f"{near[d][0].mean():.2f} deep {deep[d][0].mean():.2f}, weight near "
                    f"{near[d][1].mean():.4f} deep {deep[d][1].mean():.4f}"
                )


if __name__ == "__main__":
    unittest.main()
