#!/usr/bin/env python3
"""
Ohm's law reads the ion charge density and E-node flux one node beyond the patch. On a refined
level the level ghost particles cannot complete the nodes beyond the level, so the ghosts of the
density and of the charge flux on the moment nodes are refined from the coarser level, in space and
time, and the flux is then averaged to the E nodes (#1577).

Check: the fine ghost node that coincides with a coarse node outside the level must hold exactly
the coarse density there. At the end of a coarse step the last fill uses the coarse data at the
new time, and refining onto a node that coincides with a coarse node is a copy. Coarse nodes
outside the finer level are not changed by the synchronisation, so the equality is exact.
Without the refinement this node holds a partial deposit of level ghost particles.

The first ghost node, the one Ohm reads, sits between two coarse nodes, one of which is on the
level border and is overwritten by the synchronisation after the fill: it is checked loosely
against the average of its two coarse neighbours.

The same exact check holds for the charge flux on the moment nodes, with a drift along y so that the
flux is not only noise.

The level border nodes of the E-node flux are completed by the level ghost particles, like the
density: there the flux over the density must be the drift velocity (about half of it if the level
ghost deposit of the E-node flux were missing), and the density must be the initial profile (about
half of it if the level ghost particles were not deposited at all).

The E-node flux is the population flux on the moment nodes averaged to the E nodes: on the level
border the population flux too must give the drift velocity over the population density.

At the edge of a very tenuous plasma that crosses the border of the level, the E-node flux over the
density, on the nodes of B where Ohm divides them, is a mean of ion velocities: both are sums over the
same moment nodes with the same positive weights. So it is never faster than the fastest ion, however
small the density. (With the E-node flux itself refined, as E is, it takes other coarse nodes than the
density, some with negative weights, and the ratio has no bound: here up to 240 times the fastest ion.)

After a synchronisation, the E-node flux is still the average of the charge flux, on both levels.
"""

import unittest

import numpy as np
from ddt import data, ddt

import pyphare.pharein as ph
from pyphare import cpp
from pyphare.core.box import Box1D
from pyphare.simulator.simulator import Simulator
from tests.simulator import SimulatorTest

ph.NO_GUI()

refined = (10, 25)  # level 0 cells -> level 1 primal nodes 20..52
ratio = 2
cells, dl = 40, 0.4
tenuous = 1e-4  # density between the slabs


def density(x):
    return 1.0 + 0.3 * np.sin(2 * np.pi * x / 16.0)


def config(interp, vy=0.0):
    ph.global_vars.sim = None
    sim = ph.Simulation(
        time_step=0.005,
        time_step_nbr=2,
        cells=cells,
        dl=dl,
        interp_order=interp,
        refinement_boxes={"L0": {"B0": Box1D(*refined)}},
        hyper_resistivity=0.001,
        strict=True,
    )

    def constant(value):
        return lambda x: value + 0.0 * x

    ph.MaxwellianFluidModel(
        bx=constant(1.0),
        by=constant(0.0),
        bz=constant(0.0),
        protons={
            "charge": 1,
            "density": density,
            "vbulkx": constant(0.5),
            "vbulky": constant(vy),
            "vbulkz": constant(0.0),
            "vthx": constant(0.1),
            "vthy": constant(0.1),
            "vthz": constant(0.1),
            "nbr_part_per_cell": 50,
            "init": {"seed": 1},
        },
    )
    ph.ElectronModel(closure="isothermal", Te=0.1)
    return sim


def node_values(patches):
    """AMR primal node index -> list of the values every patch holds there, ghosts included"""
    values = {}
    for patch in patches:
        g = patch.nGhosts
        data = np.asarray(patch.data)
        first = int(patch.lower[0]) - g
        for k, v in enumerate(data):
            values.setdefault(first + k, []).append(float(v))
    return values


def slabs_crossing_the_border(ndim, interp):
    """Two slabs of cold ions along x (along the diagonal in 2D) in a very tenuous plasma, all
    drifting at the same velocity: the front of the first comes into the refined level, the back of
    the second leaves what surrounds it. No field and cold electrons: the ions go straight.
    """
    ph.global_vars.sim = None
    sim = ph.Simulation(
        time_step=0.005,
        time_step_nbr=60,
        cells=(cells,) * ndim,
        dl=(dl,) * ndim,
        interp_order=interp,
        refinement_boxes={"L0": {"B0": ((refined[0],) * ndim, (refined[1],) * ndim)}},
        hyper_resistivity=0.001,
        strict=True,
    )

    def slabs(*x):
        along = sum(x) % (cells * dl)
        first, second = (along > 1) & (along < 3.6), (along > 8) & (along < 10)
        return np.where(first | second, 1.0, tenuous)

    def constant(value):
        return lambda *x: value + 0.0 * x[0]

    drift = [2.0 if d < ndim else 0.0 for d in range(3)]
    ph.MaxwellianFluidModel(
        **{f"b{c}": constant(0.0) for c in "xyz"},
        protons={
            "charge": 1,
            "density": slabs,
            **{f"vbulk{c}": constant(v) for c, v in zip("xyz", drift)},
            **{f"vth{c}": constant(0.1) for c in "xyz"},
            "nbr_part_per_cell": 20,
            "init": {"seed": 1},
        },
    )
    ph.ElectronModel(closure="isothermal", Te=0.0)
    return sim


primal = "ppp"
E_centering = {"x": "dpp", "y": "pdp", "z": "ppd"}
B_centering = {"x": "pdd", "y": "dpd", "z": "ddp"}


def ghost_box_array(patch, centering):
    patch_cells = np.asarray(patch.upper) - np.asarray(patch.lower) + 1
    shape = [n + 2 * patch.nGhosts + (c == "p") for n, c in zip(patch_cells, centering)]
    return np.reshape(patch.data, shape)


def average(values, source, destination):
    """2-point average along the directions where the centerings differ, a copy along the others.
    Dual index i lies between primal i and i + 1."""
    for axis, (src, dst) in enumerate(zip(source, destination)):
        if src == dst:
            continue
        values = np.moveaxis(values, axis, 0)
        means = 0.5 * (values[1:] + values[:-1])
        if dst == "p":
            # the first and last primal nodes have a dual one on one side only
            unknown = np.full((1, *means.shape[1:]), np.nan)
            means = np.concatenate([unknown, means, unknown])
        values = np.moveaxis(means, 0, axis)
    return values


def nodes_ohm_reads(patch, centering):
    """E is computed on the nodes of the patch, its border included: from the nodes of B it lies
    on, or half a cell away from"""
    patch_cells = np.asarray(patch.upper) - np.asarray(patch.lower) + 1
    g = patch.nGhosts
    return tuple(
        slice(g - 1, g + n + 1) if c == "d" else slice(g, g + n + 1)
        for n, c in zip(patch_cells, centering)
    )


@ddt
class LevelGhostMomentsTest(SimulatorTest):
    def setUp(self):
        super().setUp()
        if cpp.mpi_size() > 1:
            self.skipTest("compares nodes and ions that several ranks would share")

    def tearDown(self):
        if hasattr(self, "simulator"):
            self.simulator.reset()
        super().tearDown()

    @data(1, 2, 3)
    def test_density_beyond_the_level_is_the_coarse_density(self, interp):
        self.simulator = Simulator(config(interp)).initialize()
        for _ in range(2):
            self.simulator.advance()

        wrangler = self.simulator.data_wrangler()
        coarse = node_values(wrangler.getPatchLevel(0).getDensity())
        fine = node_values(wrangler.getPatchLevel(1).getDensity())

        # second ghost node beyond each edge of level 1, on coarse nodes outside level 1
        lower_edge, upper_edge = refined[0] * ratio, (refined[1] + 1) * ratio
        for fine_node in (lower_edge - 2, upper_edge + 2):
            coarse_node = fine_node // ratio
            self.assertIn(fine_node, fine)
            expected = coarse[coarse_node][0]
            for value in fine[fine_node]:
                self.assertEqual(
                    value, expected, f"fine node {fine_node} interp {interp}"
                )

        # first ghost node beyond each edge, the one Ohm reads, between two coarse nodes
        # (with the fill: within 0.02 here; without it: off by 0.06 to 0.65)
        for fine_node in (lower_edge - 1, upper_edge + 1):
            left = fine_node // ratio
            expected = 0.5 * (coarse[left][0] + coarse[left + 1][0])
            for value in fine[fine_node]:
                self.assertLess(
                    abs(value - expected),
                    0.04,
                    f"fine node {fine_node} interp {interp}",
                )

    @data(1, 2, 3)
    def test_charge_flux_beyond_the_level_is_the_coarse_flux(self, interp):
        self.simulator = Simulator(config(interp, vy=0.3)).initialize()
        for _ in range(2):
            self.simulator.advance()

        wrangler = self.simulator.data_wrangler()
        coarse = node_values(wrangler.getPatchLevel(0).getChargeFlux("y"))
        fine = node_values(wrangler.getPatchLevel(1).getChargeFlux("y"))

        lower_edge, upper_edge = refined[0] * ratio, (refined[1] + 1) * ratio
        for fine_node in (lower_edge - 2, upper_edge + 2):
            coarse_node = fine_node // ratio
            self.assertIn(fine_node, fine)
            expected = coarse[coarse_node][0]
            self.assertGreater(abs(expected), 0.1)  # the drift, not noise
            for value in fine[fine_node]:
                self.assertEqual(
                    value, expected, f"fine node {fine_node} interp {interp}"
                )

    @data(1, 2, 3)
    def test_E_node_flux_on_the_level_border_is_complete(self, interp):
        vy = 0.3
        self.simulator = Simulator(config(interp, vy=vy)).initialize()
        for _ in range(2):
            self.simulator.advance()

        level = self.simulator.data_wrangler().getPatchLevel(1)
        fluxE = node_values(level.getChargeFluxE("y"))
        n_level = node_values(level.getDensity())

        # measured: 0.28 to 0.30
        lower_edge, upper_edge = refined[0] * ratio, (refined[1] + 1) * ratio
        for node in (lower_edge, lower_edge + 1, upper_edge - 1, upper_edge):
            for f, n in zip(fluxE[node], n_level[node]):
                self.assertLess(abs(f / n - vy), 0.05, f"node {node} interp {interp}")

        # the ratio above cannot see a level ghost deposit missing from both: the density on the
        # border node alone (at order 1 the next node gets no level ghost contribution) against the
        # initial profile, 50 particles per cell (without the deposit: about 0.5)
        for node in (lower_edge, upper_edge):
            n0 = density(node * dl / ratio)
            for n in n_level[node]:
                self.assertLess(abs(n / n0 - 1), 0.25, f"node {node} interp {interp}")

    @data(1, 2, 3)
    def test_population_flux_on_the_level_border_is_complete(self, interp):
        vy = 0.3
        self.simulator = Simulator(config(interp, vy=vy)).initialize()
        for _ in range(2):
            self.simulator.advance()

        level = self.simulator.data_wrangler().getPatchLevel(1)
        flux = node_values(level.getFy("protons"))
        n_level = node_values(level.getPopDensities()["protons"])

        # without the level ghost deposit of the flux: about vy / 2
        lower_edge, upper_edge = refined[0] * ratio, (refined[1] + 1) * ratio
        for node in (lower_edge, upper_edge):
            for f, n in zip(flux[node], n_level[node]):
                self.assertLess(abs(f / n - vy), 0.05, f"node {node} interp {interp}")

    @data((1, 1), (1, 2), (1, 3), (2, 1))
    def test_ion_velocity_beyond_the_level_is_a_mean_of_ion_velocities(self, case):
        ndim, interp = case
        self.simulator = Simulator(slabs_crossing_the_border(ndim, interp))
        self.simulator.initialize()
        tenuous_nodes = 0
        for _ in range(60):
            self.simulator.advance()
            tenuous_nodes += self.check_ion_velocity_where_ohm_reads_it(ndim)
        self.assertGreater(tenuous_nodes, 0)  # where the ratio is a severe test

    def check_ion_velocity_where_ohm_reads_it(self, ndim):
        """Returns the number of tenuous nodes checked"""
        wrangler = self.simulator.data_wrangler()
        levels = [wrangler.getPatchLevel(ilvl) for ilvl in (0, 1)]
        ions = [
            p
            for level in levels
            for p in level.getParticles("protons")["protons"]["domain"]
        ]
        speeds = np.concatenate([np.abs(np.reshape(p.data.v, (-1, 3))) for p in ions])
        fastest = dict(zip("xyz", speeds.max(axis=0)))

        tenuous_nodes = 0
        n_patches = levels[1].getDensity()
        for v in "xyz":
            for n_patch, flux_patch in zip(n_patches, levels[1].getChargeFluxE(v)):
                self.assertEqual(list(n_patch.lower), list(flux_patch.lower))
                n = ghost_box_array(n_patch, primal[:ndim])
                ion_current = ghost_box_array(flux_patch, E_centering[v][:ndim])
                for b in "xyz":
                    if b == v:
                        continue  # not in v x B
                    on_B = B_centering[b][:ndim]
                    read = nodes_ohm_reads(n_patch, on_B)
                    n_on_B = average(n, primal[:ndim], on_B)[read]
                    current_on_B = average(ion_current, E_centering[v][:ndim], on_B)[
                        read
                    ]
                    fastest_current = fastest[v] * n_on_B
                    # the margin is round-off
                    np.testing.assert_array_less(
                        np.abs(current_on_B),
                        fastest_current * (1 + 1e-9) + 1e-15,
                        f"v{v} on the nodes of B{b}, fastest ion {fastest[v]}",
                    )
                    tenuous_nodes += (n_on_B < 100 * tenuous).sum()
        return tenuous_nodes

    @data((1, 1), (2, 1))
    def test_ion_current_is_the_averaged_charge_flux_after_a_synchronisation(
        self, case
    ):
        """On the nodes Ohm reads at the start of the next step. Under the refined level the coarse
        flux has just been replaced by the fine one"""
        ndim, interp = case
        self.simulator = Simulator(slabs_crossing_the_border(ndim, interp))
        self.simulator.initialize()
        for _ in range(10):
            self.simulator.advance()

        wrangler = self.simulator.data_wrangler()
        for level in (wrangler.getPatchLevel(ilvl) for ilvl in (0, 1)):
            for v in "xyz":
                on_E = E_centering[v][:ndim]
                for flux, current in zip(
                    level.getChargeFlux(v), level.getChargeFluxE(v)
                ):
                    self.assertEqual(list(flux.lower), list(current.lower))
                    read = nodes_ohm_reads(flux, on_E)
                    expected = average(
                        ghost_box_array(flux, primal[:ndim]), primal[:ndim], on_E
                    )[read]
                    np.testing.assert_allclose(
                        ghost_box_array(current, on_E)[read],
                        expected,
                        rtol=0,
                        atol=1e-14 * np.abs(expected).max(),
                    )


if __name__ == "__main__":
    unittest.main()
