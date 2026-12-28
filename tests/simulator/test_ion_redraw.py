#!/usr/bin/env python3
"""
Under a finer level, the coarse ions that act on the rest of the coarse level are redrawn from the
fine ones (src/amr/messengers/ion_redraw.hpp). A coarse cell is right if each of its ions has the
velocity of a fine ion of that cell, and if they weigh as much as the fine ions together.

- at the end of each coarse step, the coarse cells near the border of the finer level are right,
  in 1D, 2D and 3D, for every interpolation order, and with three levels;
- when tagging changes or removes the finer level, all the coarse cells it covered are redrawn;
- the moments in the outputs are those of the redrawn ions, except the total charge density and
  charge flux, which the solver takes from the finer level.
"""

import itertools
import math
import unittest
from collections import defaultdict

import numpy as np
from ddt import data, ddt, unpack

import pyphare.pharein as ph
from pyphare.core.box import Box, Box1D, Box2D, Box3D
from pyphare.pharesee.hierarchy import hierarchy_from
from pyphare.simulator.simulator import Simulator
from tests.simulator import SimulatorTest

ph.NO_GUI()

border_width = {1: 5, 2: 6, 3: 7}  # by interpolation order, IonRedraw::borderWidth
cells = {1: 80, 2: 40, 3: 24}
ppc = {1: 50, 2: 20, 3: 10}
box_type = {1: Box1D, 2: Box2D, 3: Box3D}


def const(value):
    return lambda *xyz: value + np.zeros_like(xyz[0])


class Ions:
    """velocities and weights of the ions of a level, by cell"""

    def __init__(self, patches):
        """patches: iCell, v and weight of each, in this order"""
        self.velocities = defaultdict(set)
        self.weights = defaultdict(list)
        for iCell, v, weight in patches:
            for cell, velocity, w in zip(
                map(tuple, iCell.tolist()), map(tuple, v.tolist()), weight.tolist()
            ):
                self.velocities[cell].add(velocity)
                self.weights[cell].append(w)


class DumpedIons:
    def __init__(self, sim):
        import h5py

        diag_dir = sim.diag_options["options"]["dir"]
        self.h5 = h5py.File(f"{diag_dir}/ions_pop_protons_domain.h5")
        self.times = {float(time): time for time in self.h5["t"]}

    def patches(self, time, ilvl):
        key = min(self.times, key=lambda t: abs(t - time))
        assert abs(key - time) < 1e-9, f"no dump at {time}"
        return list(self.h5["t"][self.times[key]].get(f"pl{ilvl}", {}).values())

    def ions(self, time, ilvl):
        ndim = len(self.patches(time, ilvl)[0].attrs["nbrCells"])
        return Ions(
            (
                p["iCell"][:].reshape(-1, ndim),
                p["v"][:].reshape(-1, 3),
                p["weight"][:].ravel(),
            )
            for p in self.patches(time, ilvl)
        )

    def boxes(self, time, ilvl):
        return [
            Box(p.attrs["lower"], np.add(p.attrs["lower"], p.attrs["nbrCells"]) - 1)
            for p in self.patches(time, ilvl)
        ]


def covered_cells(fine_boxes):
    """the cells of the coarse level that are under the fine boxes"""
    return {
        cell
        for box in fine_boxes
        for cell in itertools.product(
            *(range(lo // 2, up // 2 + 1) for lo, up in zip(box.lower, box.upper))
        )
    }


def near_border(covered, width):
    """those with a cell that is not covered at `width` cells or less, in any direction"""
    cells_ = np.array(sorted(covered))
    lower, ndim = cells_.min(axis=0), cells_.shape[1]
    mask = np.zeros(cells_.max(axis=0) - lower + 1, dtype=bool)
    mask[tuple((cells_ - lower).T)] = True
    around = np.lib.stride_tricks.sliding_window_view(np.pad(mask, width), [2 * width + 1] * ndim)
    hidden = around.all(axis=tuple(range(ndim, 2 * ndim)))
    return covered - set(map(tuple, (np.argwhere(hidden) + lower).tolist()))


def node_values(hierarchy, ilvl, time):
    """{component: values on the nodes of a 1D level, which must agree between patches}"""
    values = defaultdict(dict)
    for patch in hierarchy.level(ilvl, time).patches:
        first, last = patch.box.lower[0], patch.box.upper[0] + 1
        for name, patch_data in patch.patch_datas.items():
            ghosts = int(patch_data.ghosts_nbr[0])
            on_nodes = np.asarray(patch_data.dataset[:])[ghosts : ghosts + last - first + 1]
            for node, value in zip(range(first, last + 1), on_nodes):
                assert abs(values[name].setdefault(node, value) - value) < 1e-12, (name, node)
    return {
        name: np.array([by_node[node] for node in sorted(by_node)])
        for name, by_node in values.items()
    }


def deposit(patches, nbr_cells):
    """density, flux and momentum tensor of ions of mass 1 on the nodes of a periodic 1D level, at
    interpolation order 1"""

    def on_nodes(quantity):
        nodes = np.zeros(nbr_cells + 1)
        for patch in patches:
            iCell, delta = patch["iCell"][:].ravel(), patch["delta"][:].ravel()
            weight = patch["weight"][:].ravel() * quantity(patch["v"][:].reshape(-1, 3))
            np.add.at(nodes, iCell, weight * (1 - delta))
            np.add.at(nodes, iCell + 1, weight * delta)
        nodes[[0, -1]] = nodes[0] + nodes[-1]
        return nodes

    density = on_nodes(lambda v: 1.0)
    flux = [on_nodes(lambda v, i=i: v[:, i]) for i in range(3)]
    tensor = [
        on_nodes(lambda v, i=i, j=j: v[:, i] * v[:, j])
        for i, j in itertools.combinations_with_replacement(range(3), 2)
    ]
    return density, flux, tensor


@ddt
class IonRedrawTest(SimulatorTest):
    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        self.simulator = None

    def tearDown(self):
        if self.simulator is not None:
            self.simulator.reset()
        self.simulator = None
        ph.global_vars.sim = None
        super().tearDown()

    def simulate(self, ndim, interp, plasma, steps, time_step, moments=(), **kwargs):
        sim = self.simulation(
            cells=[cells[ndim]] * ndim,
            dl=[0.2] * ndim,
            time_step=time_step,
            time_step_nbr=steps,
            interp_order=interp,
            resistivity=0.0,
            hyper_resistivity=0.001,
            diag_options={
                "format": "phareh5",
                "options": {"dir": "phare_outputs/ion_redraw", "mode": "overwrite"},
            },
            **kwargs,
        )
        fields = {b: plasma.get(b, const(0.0)) for b in ("bx", "by", "bz")}
        bulk = {v: plasma.get(v, const(0.0)) for v in ("vbulkx", "vbulky", "vbulkz")}
        ph.MaxwellianFluidModel(
            **fields,
            protons={
                "charge": 1,
                "density": const(1.0),
                **bulk,
                "vthx": const(0.3),
                "vthy": const(0.3),
                "vthz": const(0.3),
                "nbr_part_per_cell": ppc[ndim],
                "init": {"seed": 1},
            },
        )
        ph.ElectronModel(closure="isothermal", Te=0.0)
        ph.ParticleDiagnostics(
            quantity="domain",
            write_timestamps=np.arange(steps + 1) * time_step,
            population_name="protons",
        )
        for quantity, population in moments:
            ph.FluidDiagnostics(
                quantity=quantity,
                write_timestamps=np.arange(steps + 1) * time_step,
                population_name=population,
            )
        self.simulator = Simulator(sim).initialize()

    def check_right(self, where, coarse, fine, coarse_cells):
        ndim = len(next(iter(coarse_cells)))
        children = list(itertools.product((0, 1), repeat=ndim))
        for cell in coarse_cells:
            fine_cells = [tuple(2 * c + i for c, i in zip(cell, child)) for child in children]
            velocities = set().union(*(fine.velocities[c] for c in fine_cells))
            weight = sum(sum(fine.weights[c]) for c in fine_cells) / 2**ndim
            self.assertGreater(len(coarse.velocities[cell]), 0, f"{where} {cell} is empty")
            unknown = coarse.velocities[cell] - velocities
            self.assertEqual(len(unknown), 0, f"{where} {cell}: ions that are not fine ones")
            self.assertLess(abs(sum(coarse.weights[cell]) / weight - 1), 1e-12, f"{where} {cell}")
            # one for as many fine ions as a coarse ion is split into
            nbr_fine = sum(len(fine.weights[c]) for c in fine_cells)
            nbr_split = self.simulator.simulation.refined_particle_nbr
            self.assertEqual(len(coarse.weights[cell]), math.ceil(nbr_fine / nbr_split))

    @data(*itertools.product((1, 2), (1, 2, 3)), (3, 1))
    @unpack
    def test_near_the_border(self, ndim, interp):
        print(f"{self._testMethodName}: {ndim}D interp {interp}")
        steps, time_step = 3, 0.001
        margin = cells[ndim] // 5
        box = box_type[ndim]
        level1 = box(margin, cells[ndim] - margin - 1)
        # close to the border of level 1: the ions it gives to level 0 are under level 2
        level2 = box(2 * margin + 4, 2 * (cells[ndim] - margin) - 5)
        nbr_levels = 2 if ndim == 3 else 3
        boxes = {"L0": {"B0": level1}, "L1": {"B0": level2}}
        self.simulate(
            ndim,
            interp,
            {"bz": const(1.0), "vbulkx": const(1.0)},
            steps,
            time_step,
            refinement_boxes={f"L{i}": boxes[f"L{i}"] for i in range(nbr_levels - 1)},
        )
        self.simulator.run()
        self.simulator.reset()

        dumps = DumpedIons(self.simulator.simulation)
        for step, ilvl in itertools.product(range(1, steps + 1), range(nbr_levels - 1)):
            time = step * time_step
            covered = covered_cells(dumps.boxes(time, ilvl + 1))
            redrawn = near_border(covered, border_width[interp])
            self.assertLess(len(redrawn), len(covered))
            self.check_right(
                f"step {step} level {ilvl}",
                dumps.ions(time, ilvl),
                dumps.ions(time, ilvl + 1),
                redrawn,
            )

    def test_written_moments(self):
        steps, time_step = 3, 0.01
        of_protons = ("density", "charge_density", "flux", "momentum_tensor")
        of_all_ions = ("charge_density", "mass_density", "bulkVelocity", "charge_flux")
        self.simulate(
            1,
            1,
            {"bz": const(1.0), "vbulkx": const(1.0)},
            steps,
            time_step,
            moments=[(quantity, "protons") for quantity in of_protons]
            + [(quantity, None) for quantity in of_all_ions + ("momentum_tensor",)],
            refinement_boxes={"L0": {"B0": Box1D(20, 59)}},
        )
        self.simulator.run()
        self.simulator.reset()

        diag_dir = self.simulator.simulation.diag_options["options"]["dir"]
        particles = DumpedIons(self.simulator.simulation)

        def written(quantity, time, ilvl=0):
            file = f"{diag_dir}/ions_{quantity}.h5"
            hierarchy = hierarchy_from(h5_filename=file, times=time)
            return list(node_values(hierarchy, ilvl, time).values())

        for time in np.arange(steps + 1) * time_step:
            density, flux, tensor = deposit(particles.patches(time, 0), cells[1])
            for quantity, expected in {
                "pop_protons_density": [density],
                "pop_protons_charge_density": [density],
                "pop_protons_flux": flux,
                "pop_protons_momentum_tensor": tensor,
                "mass_density": [density],
                "bulkVelocity": [f / density for f in flux],
                "momentum_tensor": tensor,
            }.items():
                np.testing.assert_allclose(
                    written(quantity, time), expected, atol=1e-6, err_msg=f"{quantity} at {time}"
                )

            if time > 0:  # copied from the fine nodes at the same places
                for quantity in ("charge_density", "charge_flux"):
                    levels = (written(quantity, time, ilvl) for ilvl in (0, 1))
                    for coarse, fine in zip(*levels):
                        np.testing.assert_array_equal(coarse[20:61], fine[::2], quantity)

    def test_overlapping_coarse_patches(self):
        """SAMRAI may give the same cells to two patches of a level, only one holds their ions
        (test_patch_overlap.py). Here this happens on level 2, under level 3"""

        def bx(x, y):  # bumps placed for this
            return 1.0 + sum(
                np.exp(-((x - x0) ** 2 + (y - y0) ** 2) / width**2)
                for x0, y0, width in [(3.9, 3.7, 0.4), (4.0, 4.8, 0.5)]
            )

        steps, time_step, interp = 2, 0.0005, 2
        self.simulate(
            2,
            interp,
            {"bx": bx},
            steps,
            time_step,
            refinement="tagging",
            max_nbr_levels=4,
            tagging_threshold=0.1,
            nesting_buffer=1,
        )
        self.simulator.run()
        self.simulator.reset()

        dumps = DumpedIons(self.simulator.simulation)
        time = steps * time_step
        covered = covered_cells(dumps.boxes(time, 3))
        redrawn = near_border(covered, border_width[interp])
        held_twice = [
            cell
            for box, other in itertools.combinations(dumps.boxes(time, 2), 2)
            if (overlap := box * other) is not None
            for cell in itertools.product(*map(range, overlap.lower, np.add(overlap.upper, 1)))
            if cell in redrawn
        ]
        self.assertGreater(len(held_twice), 0)
        self.check_right("overlap", dumps.ions(time, 2), dumps.ions(time, 3), redrawn)

    def test_when_level_1_shrinks_then_is_removed(self):
        """Level 1 is on a pulse, which splits in two waves under the tagging threshold"""

        def pulse(x):
            return 1.5 * np.exp(-(((x - 8) / 1.2) ** 2))

        steps, time_step, interp = 50, 0.01, 1
        self.simulate(
            1,
            interp,
            {"bx": const(1.0), "by": pulse},
            steps,
            time_step,
            refinement="tagging",
            max_nbr_levels=2,
            tagging_threshold=0.1,
            regrid="always",
        )
        self.simulator.run()
        self.simulator.reset()

        dumps = DumpedIons(self.simulator.simulation)
        covered = [covered_cells(dumps.boxes(step * time_step, 1)) for step in range(steps + 1)]
        shrinks = [s for s in range(1, steps + 1) if set() < covered[s] < covered[s - 1]]
        removals = [s for s in range(1, steps + 1) if covered[s - 1] and not covered[s]]
        self.assertGreater(len(shrinks), 0)
        self.assertEqual(len(removals), 1)

        # the new level 1 holds the same ions as the old one in the cells they share
        for step in shrinks:
            time, still = step * time_step, covered[step]
            self.assertGreater(len(still - near_border(still, border_width[interp])), 0)
            self.check_right(f"shrink {step}", dumps.ions(time, 0), dumps.ions(time, 1), still)

        # no fine ion is left to compare to, but a redraw gives the same weight to all the ions of a
        # cell, which mix with those of the next cells afterwards
        weights = dumps.ions(removals[0] * time_step, 0).weights
        for cell in covered[removals[0] - 1]:
            self.assertGreater(len(weights[cell]), 0, cell)
            self.assertLess(np.ptp(weights[cell]) / weights[cell][0], 1e-12, cell)


if __name__ == "__main__":
    unittest.main()
