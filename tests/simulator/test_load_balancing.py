#!/usr/bin/env python3

# basically a harris run

import unittest

import numpy as np
from ddt import data, ddt, unpack

import pyphare.pharein as ph
from pyphare import cpp
from pyphare.pharesee.hierarchy.hierarchy_utils import hierarchy_compare
from pyphare.pharesee.particles import single_patch_per_level_per_pop_from
from pyphare.simulator.simulator import Simulator, startMPI
from tests.simulator import SimulatorTest

ph.NO_GUI()


ndim = 2
interp = 1
time_step_nbr = 3
time_step = 0.001
cells = (100, 100)
dl = (0.2, 0.2)
diag_outputs = "phare_outputs/load_balancing_2d"
timestamps = [x * time_step for x in range(time_step_nbr + 1)]


def config(sim, loadbalancing=None):
    if loadbalancing is None:
        loadbalancing = {}

    def density(x, y):
        L = sim.simulation_domain()[1]
        return (
            0.2
            + 1.0 / np.cosh((y - L * 0.3) / 0.5) ** 2
            + 1.0 / np.cosh((y - L * 0.7) / 0.5) ** 2
        )

    def densityHigh(x, y):
        rho = y.copy()
        rho[:] = 1
        return rho

    def densityLow(x, y):
        assert cells == (100, 100)  # next lines are dependent
        rho = y.copy()
        rho[:] = 0.1
        rho[np.where(np.isclose(y, 10, atol=0.1))] = 0
        return rho

    def S(y, y0, l):
        return 0.5 * (1.0 + np.tanh((y - y0) / l))

    def by(x, y):
        Lx = sim.simulation_domain()[0]
        Ly = sim.simulation_domain()[1]
        w1 = 0.2
        w2 = 1.0
        x0 = x - 0.5 * Lx
        y1 = y - 0.3 * Ly
        y2 = y - 0.7 * Ly
        w3 = np.exp(-(x0 * x0 + y1 * y1) / (w2 * w2))
        w4 = np.exp(-(x0 * x0 + y2 * y2) / (w2 * w2))
        w5 = 2.0 * w1 / w2
        return (w5 * x0 * w3) + (-w5 * x0 * w4)

    def bx(x, y):
        Lx = sim.simulation_domain()[0]
        Ly = sim.simulation_domain()[1]
        w1 = 0.2
        w2 = 1.0
        x0 = x - 0.5 * Lx
        y1 = y - 0.3 * Ly
        y2 = y - 0.7 * Ly
        w3 = np.exp(-(x0 * x0 + y1 * y1) / (w2 * w2))
        w4 = np.exp(-(x0 * x0 + y2 * y2) / (w2 * w2))
        w5 = 2.0 * w1 / w2
        v1 = -1
        v2 = 1.0
        return (
            v1
            + (v2 - v1) * (S(y, Ly * 0.3, 0.5) - S(y, Ly * 0.7, 0.5))
            + (-w5 * y1 * w3)
            + (+w5 * y2 * w4)
        )

    def bz(x, y):
        return 0.0

    def b2(x, y):
        return bx(x, y) ** 2 + by(x, y) ** 2 + bz(x, y) ** 2

    def T(x, y):
        K = 1
        temp = 1.0 / density(x, y) * (K - b2(x, y) * 0.5)
        assert np.all(temp > 0)
        return temp

    def vxyz(x, y):
        return 0.0

    def vthxyz(x, y):
        return np.sqrt(T(x, y))

    vHigh = {
        "vbulkx": vxyz,
        "vbulky": vxyz,
        "vbulkz": vxyz,
        "vthx": vthxyz,
        "vthy": vthxyz,
        "vthz": vthxyz,
        "nbr_part_per_cell": 90,
    }

    vLow = {
        "vbulkx": vxyz,
        "vbulky": vxyz,
        "vbulkz": vxyz,
        "vthx": vthxyz,
        "vthy": vthxyz,
        "vthz": vthxyz,
        "nbr_part_per_cell": 120,
    }

    ph.MaxwellianFluidModel(
        bx=bx,
        by=by,
        bz=bz,
        brotons={"charge": 1, "density": densityHigh, **vHigh, "init": {"seed": 12334}},
        protons={"charge": 1, "density": densityLow, **vLow, "init": {"seed": 43210}},
    )
    ph.ElectronModel(closure="isothermal", Te=0.0)

    final_time = sim.time_stepper.final_time
    for pop in ["brotons", "protons"]:
        ph.ParticleDiagnostics(
            quantity="domain",
            write_timestamps=[t for t in timestamps if t <= final_time],
            population_name=pop,
        )

    if loadbalancing:
        ph.LoadBalancer(**loadbalancing)
    return sim


def drifting_load_config(sim):
    """y-modulated density drifting along y, so the level 0 load moves between rebalances"""

    def density(x, y):
        Ly = sim.simulation_domain()[1]
        return (
            0.4
            + 1.0 / np.cosh((y - Ly * 0.3) / 0.5) ** 2
            + 1.0 / np.cosh((y - Ly * 0.7) / 0.5) ** 2
        ) * (1.0 + 0.8 * np.sin(2 * np.pi * y / Ly))

    def S(y, y0, l):
        return 0.5 * (1.0 + np.tanh((y - y0) / l))

    def bx(x, y):
        Ly = sim.simulation_domain()[1]
        return -1 + 2 * (S(y, Ly * 0.3, 0.5) - S(y, Ly * 0.7, 0.5))

    def zero(x, y):
        return 0.0

    def vdrift(x, y):
        return 40.0 + 0.0 * x

    def vth(x, y):
        return np.sqrt(0.3)

    ph.MaxwellianFluidModel(
        bx=bx,
        by=zero,
        bz=zero,
        protons={
            "charge": 1,
            "density": density,
            "vbulkx": zero,
            "vbulky": vdrift,
            "vbulkz": zero,
            "vthx": vth,
            "vthy": vth,
            "vthz": vth,
            "nbr_part_per_cell": 44,
            "init": {"seed": 12345},
        },
    )
    ph.ElectronModel(closure="isothermal", Te=0.0)
    ph.ElectromagDiagnostics(
        quantity="B", write_timestamps=[0.0, sim.time_stepper.final_time]
    )
    ph.LoadBalancer(mode="nppc", tol=0.05, on_init=True, every=3)
    return sim


def get_time(path, time=0, pop="protons", datahier=None):
    time = f"{time:.10f}"
    from pyphare.pharesee.hierarchy import hierarchy_from

    return hierarchy_from(
        h5_filename=path + f"/ions_pop_{pop}_domain.h5", times=time, hier=datahier
    )


def get_particles(diag_dir, time=0):
    hier = get_time(diag_dir, time)
    hier = get_time(diag_dir, time, "brotons", hier)
    return hier


def level_arrays(diag_dir, qty, time):
    """{(level, component): (lower, values, covered)}: each level's domain nodes of qty ("B",
    "E") at time, from all its patches, on the level's bounding box from its lower corner,
    covered where a patch is: comparable whatever the patches. A component's centering and
    ghost width come from its datasets' shapes"""
    import h5py

    out = {}
    with h5py.File(f"{diag_dir}/EM_{qty}.h5", "r") as f:
        levels = f["t"][f"{time:.10f}"]
        for level in sorted(k for k in levels if k.startswith("pl")):
            patches = list(levels[level].values())
            lower = np.min([p.attrs["lower"] for p in patches], axis=0)
            upper = np.max([p.attrs["upper"] for p in patches], axis=0)
            for c in "xyz":
                key = f"EM_{qty}_{c}"
                values = covered = None
                for p in patches:
                    data = p[key][()]
                    cells = p.attrs["upper"] - p.attrs["lower"] + 1
                    primal = (np.array(data.shape) - cells) % 2
                    ghosts = (np.array(data.shape) - cells - primal) // 2
                    if values is None:
                        values = np.zeros(upper - lower + 1 + primal)
                        covered = np.zeros(values.shape, dtype=bool)
                    src = tuple(
                        slice(g, g + n + q) for g, n, q in zip(ghosts, cells, primal)
                    )
                    at = tuple(
                        slice(lo - l0, lo - l0 + n + q)
                        for lo, l0, n, q in zip(p.attrs["lower"], lower, cells, primal)
                    )
                    values[at] = data[src]
                    covered[at] = True
                out[(level, c)] = (tuple(lower), values, covered)
    return out


def time_info(diag_dir, time=0):
    hier = get_particles(diag_dir, time)

    per_rank = {f"p{rank}": 0 for rank in range(cpp.mpi_size())}

    def _parse_rank(patch_id):
        return patch_id.split("#")[0]

    for lvl in hier.levels().values():
        for patch in lvl:
            for pd in patch.patch_datas.values():
                per_rank[_parse_rank(patch.id)] += pd.size()

    return per_rank


@ddt
class LoadBalancingTest(SimulatorTest):
    def tearDown(self):
        super().tearDown()
        ph.global_vars.sim = None

    def run_sim(self, dic=None):
        if dic is None:
            dic = {}
        ph.global_vars.sim = None
        sim = self.simulation(
            time_step_nbr=time_step_nbr,
            time_step=time_step,
            cells=cells,
            dl=dl,
            refinement="tagging",
            max_nbr_levels=2,
            hyper_resistivity=0.001,
            resistivity=0.001,
            diag_options={
                "format": "phareh5",
                "options": {"dir": diag_outputs, "mode": "overwrite"},
            },
        )

        Simulator(config(sim, dic)).run()
        return sim.diag_options["options"]["dir"]

    @data(dict(auto=True, every=1))
    @unpack
    def test_raises(self, **lbkwargs):
        if cpp.mpi_size() == 1:  # doesn't make sense
            return

        with self.assertRaises(RuntimeError):
            self.run_sim(dict(mode="nppc", tol=0.01, **lbkwargs))
            # does not get here

    def test_three_levels_level0_rebalance(self):
        # a rebalance that moves the level 0 partition under levels 1 and 2
        if cpp.mpi_size() == 1:  # doesn't make sense
            return

        sim = self.simulation(
            time_step_nbr=4,
            time_step=0.005,
            cells=(40, 40),
            dl=(0.4, 0.4),
            refinement="tagging",
            max_nbr_levels=3,
            nesting_buffer=1,
            tag_buffer="1",
            largest_patch_size=(8, 8),
            hyper_resistivity=0.002,
            resistivity=0.001,
            diag_options={
                "format": "phareh5",
                "options": {"dir": diag_outputs, "mode": "overwrite"},
            },
        )
        Simulator(drifting_load_config(sim)).run()

    def test_mhd_regrid_keeps_patches_of_unchanged_region(self):
        # the cells of an MHD level weigh the same: regridding a refined region that does not
        # move must not cut its patches into smaller ones
        if cpp.mpi_size() == 1:  # doesn't make sense
            return

        import h5py

        n, dl = 64, 0.2
        L = n * dl
        steps = 4
        sim = self.simulation(
            time_step_nbr=steps,
            time_step=0.005,
            cells=(n, n),
            dl=(dl, dl),
            refinement="tagging",
            regrid="always",
            max_nbr_levels=2,
            max_mhd_level=2,
            nesting_buffer=1,
            tag_buffer=2,
            clustering="tile",
            eta=0.0,
            nu=0.0,
            gamma=5.0 / 3.0,
            reconstruction="Linear",
            limiter="VanLeer",
            riemann="Rusanov",
            mhd_timestepper="TVDRK2",
            hall=False,
            model_options=["MHDModel"],
            diag_options={
                "format": "phareh5",
                "options": {"dir": f"{diag_outputs}/mhd_patches", "mode": "overwrite"},
            },
        )

        def constant(value):
            return lambda x, y: value + 0.0 * x

        ph.MHDModel(  # a current sheet at rest, across the domain
            density=constant(1.0),
            vx=constant(0.0),
            vy=constant(0.0),
            vz=constant(0.0),
            bx=lambda x, y: np.tanh((y - L / 2) / 0.5),
            by=lambda x, y: 0.1 * np.sin(2 * np.pi * x / L),
            bz=constant(0.0),
            p=lambda x, y: 1.5 - 0.5 * np.tanh((y - L / 2) / 0.5) ** 2,
        )
        ph.ElectromagDiagnostics(
            quantity="B", write_timestamps=0.005 * np.arange(steps + 1)
        )
        Simulator(sim).run().reset()

        # every rank compares (reads only): no rank waits on another
        with h5py.File(f"{sim.diag_options['options']['dir']}/EM_B.h5", "r") as f:
            boxes = [
                sorted(
                    (*map(int, p.attrs["lower"]), *map(int, p.attrs["upper"]))
                    for p in f["t"][time]["pl1"].values()
                )
                for time in sorted(f["t"], key=float)
            ]
        self.assertEqual(len(boxes), steps + 1)
        for after_regrids in boxes[1:]:
            self.assertEqual(after_regrids, boxes[0])

    def test_rebalance_does_not_change_results(self):
        # imbalanced on init and not rebalanced then: rebalanced after the first step in one run,
        # never in the other. A rebalance moves data: it may change the order of some sums at
        # patch borders (round off), not the results
        if cpp.mpi_size() == 1:  # doesn't make sense
            return

        steps = 2

        def run(diag_dir, every):
            ph.global_vars.sim = None
            sim = self.simulation(
                time_step_nbr=steps,
                time_step=time_step,
                cells=cells,
                dl=dl,
                refinement="tagging",
                max_nbr_levels=2,
                hyper_resistivity=0.001,
                resistivity=0.001,
                diag_options={
                    "format": "phareh5",
                    "options": {"dir": diag_dir, "mode": "overwrite"},
                },
            )
            config(sim, dict(mode="nppc", tol=0.05, on_init=False, every=every))
            for qty in ["E", "B"]:
                ph.ElectromagDiagnostics(
                    quantity=qty, write_timestamps=[steps * time_step]
                )
            Simulator(sim).run().reset()
            # the test's own directory, see simulation()
            return sim.diag_options["options"]["dir"]

        rebalanced = run(f"{diag_outputs}/rebalanced", every=1)
        not_rebalanced = run(f"{diag_outputs}/not_rebalanced", every=0)

        # every rank compares (reads only): no rank waits on another
        for qty in ["B", "E"]:
            a = level_arrays(rebalanced, qty, steps * time_step)
            b = level_arrays(not_rebalanced, qty, steps * time_step)
            self.assertEqual(a.keys(), b.keys())
            scale = max(np.max(np.abs(v[covered])) for _, v, covered in a.values())
            for key in a:
                (lower_a, va, ca), (lower_b, vb, cb) = a[key], b[key]
                self.assertEqual(lower_a, lower_b, key)  # the same place
                self.assertEqual(va.shape, vb.shape, key)
                self.assertTrue(np.array_equal(ca, cb), key)  # the same nodes covered
                self.assertTrue(np.all(np.isfinite(va[ca])), key)
                self.assertTrue(np.all(np.isfinite(vb[cb])), key)
                diff = np.max(np.abs(va[ca] - vb[cb])) / scale
                print(f"{qty} {key}: max relative difference {diff:.2e}")
                self.assertLess(diff, 1e-10, f"{qty} {key}")

    @unittest.skip("should change with moments")
    @data(
        dict(auto=True),  # tolerance checks
        dict(on_init=True, every=0),  # on init only
        dict(on_init=True, every=1),
        dict(on_init=False, auto=True, next_rebalance=1),
        dict(on_init=False, every=1),
    )
    @unpack
    def test_has_balanced(self, **lbkwargs):
        if cpp.mpi_size() == 1:  # doesn't make sense
            return

        diag_dir = self.run_sim(dict(mode="nppc", tol=0.01, **lbkwargs))

        if cpp.mpi_rank() == 0:
            t0_sdev = np.std(list(time_info(diag_dir).values()))
            tend_sdev = np.std(list(time_info(diag_dir, timestamps[-1]).values()))
            self.assertLess(tend_sdev, t0_sdev * 0.15)  # empirical

    @unittest.skip("should change with moments")
    def test_has_not_balanced_as_defaults(self):
        if cpp.mpi_size() == 1:  # doesn't make sense
            return

        diag_dir = self.run_sim()

        if cpp.mpi_rank() == 0:
            t0_sdev = np.std(list(time_info(diag_dir).values()))
            tend_sdev = np.std(list(time_info(diag_dir, timestamps[-1]).values()))
            self.assertGreater(tend_sdev, t0_sdev * 0.1)  # empirical

    @unittest.skip("should change with moments")
    def test_compare_is_and_is_not_balanced(self):
        if cpp.mpi_size() == 1:  # doesn't make sense
            return

        check_time = 0.001

        not_hier = get_particles(
            self.run_sim(),
            check_time,
        )
        is_hier = get_particles(
            self.run_sim(dict(auto=True, mode="nppc", tol=0.05)),
            check_time,
        )

        if cpp.mpi_rank() == 0:
            not_hier = single_patch_per_level_per_pop_from(not_hier)
            is_hier = single_patch_per_level_per_pop_from(is_hier)
            self.assertTrue(hierarchy_compare(not_hier, is_hier))


if __name__ == "__main__":
    startMPI()
    unittest.main()
