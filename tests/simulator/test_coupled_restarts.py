#!/usr/bin/env python3
#
# Restart of a run with MHD on level 0 and hybrid on the levels above: a run restarted from a
# restart file goes on as the run that did not stop, bit for bit. Three runs:
# - `whole`, from 0 to the final time, which writes no restart;
# - `first`, from 0 to the restart time, where it writes a restart and ends;
# - `second`, restarted from it, to the final time.
# Every dataset of every diagnostic file (fields with their ghosts, particles, tags) of `first`
# and of `second` is compared byte for byte with `whole`, at every coarse step, the restart time
# included for both. Runs on one rank or several (mpirun), the same number for all runs.
#
# Two things are as in a run with one model:
# - The tags are those of the last regrid and are not in a restart file: a restarted run has
#   none to write until its first regrid.
# - Writing a restart sorts the particles of each cell in the cell map of their patch
#   (ParticlesData::putToRestart), and the order in which the particles of a level are refined
#   into the level ghost particles of the next one follows that map. With a second hybrid
#   level, a run that wrote a restart therefore differs afterwards, by the rounding of the sums
#   of the moments at the border of that level, from a run that wrote none: there the restarted
#   run is compared with the run that wrote the restart and went on, of which it is the exact
#   continuation.

import os
import unittest
from pathlib import Path

import h5py
import numpy as np

import pyphare.pharein as ph
from pyphare import cpp
from pyphare.core.box import Box
from pyphare.pharein import global_vars
from pyphare.simulator.simulator import Simulator, startMPI
from tests.simulator import coupled_utils as cu

time_step = 0.001  # coupled_utils.config
out_root = "phare_outputs/coupled_restarts"

files_of_mhd = ["mhd_rho", "mhd_rhoV", "mhd_Etot"]
files_of_hybrid = [
    "EM_E",
    "ions_charge_density",
    "ions_bulkVelocity",
    "ions_pop_protons_density",
    "ions_pop_protons_flux",
    "ions_pop_protons_domain",
    "ions_pop_heavy_domain",
    "ions_pop_protons_levelGhost",
]
files_of_both = ["EM_B", "tags"]


def diagnostics(timestamps):
    when = {"write_timestamps": timestamps, "flush_every": 1}
    for quantity in ("B", "E"):
        ph.ElectromagDiagnostics(quantity=quantity, **when)
    for quantity in ("rho", "rhoV", "Etot"):
        ph.MHDDiagnostics(quantity=quantity, **when)
    for quantity in ("charge_density", "bulkVelocity"):
        ph.FluidDiagnostics(quantity=quantity, **when)
    for quantity in ("density", "flux"):
        ph.FluidDiagnostics(quantity=quantity, population_name="protons", **when)
    ph.ParticleDiagnostics(quantity="domain", population_name="protons", **when)
    ph.ParticleDiagnostics(quantity="domain", population_name="heavy", **when)
    ph.ParticleDiagnostics(quantity="levelGhost", population_name="protons", **when)
    ph.MetaDiagnostics(quantity="tags", **when)


def bump(x, y):
    """of radius 2 at the centre of the domain"""
    r2 = ((x - cu.domain[0] / 2) ** 2 + (y - cu.domain[1] / 2) ** 2) / 2.0**2
    return 0.6 * np.where(r2 < 1, (1 - r2) ** 3, 0.0)


def boxes_deck(**kwargs):
    """levels on refinement boxes (coupled_utils.config)"""
    return cu.config(ppc=10, **kwargs)


def tagging_deck(seed=2026, **kwargs):
    """level 1 tagged on a bump of Bz, regridded as the run goes"""
    global_vars.sim = None
    sim = ph.Simulation(
        time_step=time_step,
        cells=cu.cells,
        dl=cu.dl,
        refinement="tagging",
        max_nbr_levels=2,
        max_mhd_level=1,
        tagging_threshold=0.1,
        model_options=["MHDModel", "HybridModel"],
        interp_order=1,
        smallest_patch_size=6,
        reconstruction="WENOZ",
        limiter="None",
        riemann="Rusanov",
        mhd_timestepper="TVDRK3",
        hall=True,
        **kwargs,
    )
    ph.MHDModel(
        density=cu.density,
        vx=cu.vx,
        vy=cu.vy,
        vz=cu.vz,
        bx=lambda x, y: 1.0 + 0 * x,
        by=lambda x, y: 0.0 * x,
        bz=bump,
        p=cu.pressure,
        **cu.populations(10, seed),
    )
    ph.ElectronModel(closure="isothermal", Te=cu.Te)
    return sim


def datasets(group, prefix=""):
    for key, item in group.items():
        if isinstance(item, h5py.Dataset):
            yield prefix + key, item[()]
        else:
            yield from datasets(item, prefix + key + "/")


def time_key(time):
    return f"{time:.10f}"


class CoupledRestartTest(unittest.TestCase):
    def setUp(self):
        startMPI()

    def tearDown(self):
        global_vars.sim = None

    def run_leg(self, deck, name, leg, start, stop, restart_options, **kwargs):
        """the steps `start` to `stop` of a run; returns its diagnostics directory"""
        path = os.path.join(out_root, name, leg)
        sim = deck(
            final_time=time_step * stop,
            diag_options={"format": "phareh5", "options": {"dir": path, "mode": "overwrite"}},
            **({"restart_options": dict(restart_options)} if restart_options else {}),
            **kwargs,
        )
        self.assertEqual(sim.start_time() != 0, start != 0)
        diagnostics(time_step * np.arange(start, stop + 1))
        Simulator(sim).run().reset()
        global_vars.sim = None
        return path

    def assertSameFiles(self, expected, path, steps, nbr_levels, tags_from=None):
        """the files of `path` hold, at each of `steps`, the bytes of those of `expected`;
        but no tags before the step `tags_from`, if given"""
        if cpp.mpi_rank() > 0:
            return 0
        files = sorted(p.stem for p in Path(expected).glob("*.h5"))
        self.assertEqual(files, sorted(files_of_mhd + files_of_hybrid + files_of_both))
        self.assertEqual(sorted(p.stem for p in Path(path).glob("*.h5")), files)

        compared = 0
        for file in files:
            levels = (
                {0}
                if file in files_of_mhd
                else set(range(1, nbr_levels))
                if file in files_of_hybrid
                else set(range(nbr_levels))
            )
            with (
                h5py.File(f"{expected}/{file}.h5") as h0,
                h5py.File(f"{path}/{file}.h5") as h1,
            ):
                for step in steps:
                    key = time_key(time_step * step)
                    self.assertIn(key, h0["t"], file)
                    self.assertIn(key, h1["t"], file)
                    d0, d1 = dict(datasets(h0["t"][key])), dict(datasets(h1["t"][key]))
                    if file == "tags" and tags_from is not None:
                        if step < tags_from:
                            self.assertEqual(len(d1), 0, f"tags t={key}")
                            continue
                        self.assertGreater(len(d1), 0, f"tags t={key}")
                    self.assertEqual(set(d0), set(d1), f"{file} t={key}")
                    found = {int(p.split("/")[0][2:]) for p in d0}
                    if file == "tags":  # no tags on the finest level, none with boxes
                        self.assertTrue(found <= levels, file)
                    else:
                        self.assertEqual(found, levels, file)
                    for dataset, data0 in d0.items():
                        data1 = d1[dataset]
                        self.assertTrue(
                            data0.shape == data1.shape and data0.tobytes() == data1.tobytes(),
                            f"{file} t={key} {dataset} differs: {self.difference(data0, data1)}",
                        )
                        compared += 1
        self.assertGreater(compared, 0)
        return compared

    @staticmethod
    def difference(data0, data1):
        if data0.shape != data1.shape:
            return f"shapes {data0.shape} and {data1.shape}"
        if data0.dtype.kind != "f":
            return f"{np.count_nonzero(data0 != data1)} of {data0.size} values"
        delta = np.abs(data0.astype(float) - data1.astype(float))
        return (
            f"{np.count_nonzero(data0 != data1)} of {data0.size} values, max "
            f"{np.nanmax(delta):.3e} (values up to {np.nanmax(np.abs(data0)):.3e})"
        )

    def check(
        self, deck, name, nbr_levels, nbr_steps=6, restart_step=3, tags_from=None,
        whole_writes_the_restart=False, **kwargs,
    ):
        restarts = os.path.join(out_root, name, "restarts")
        restart_time = time_step * restart_step
        write = {"dir": restarts, "mode": "overwrite", "timestamps": [restart_time]}
        read = {"dir": restarts, "mode": "overwrite", "restart_time": restart_time}

        if whole_writes_the_restart:
            whole = self.run_leg(deck, name, "whole", 0, nbr_steps, write, **kwargs)
        else:
            whole = self.run_leg(deck, name, "whole", 0, nbr_steps, None, **kwargs)
            first = self.run_leg(deck, name, "first", 0, restart_step, write, **kwargs)
            # writing a restart, or stopping there, changes nothing of the steps before it
            self.assertSameFiles(whole, first, range(restart_step + 1), nbr_levels)

        second = self.run_leg(deck, name, "second", restart_step, nbr_steps, read, **kwargs)
        # the restarted run holds at its start what the file was written from, ghosts
        # included, and goes on as the run that did not stop
        compared = self.assertSameFiles(
            whole, second, range(restart_step, nbr_steps + 1), nbr_levels, tags_from
        )
        if cpp.mpi_rank() == 0:
            print(f"{name}: {compared} datasets of the restarted run compared, all the same")

    def test_two_levels(self):
        for flux in ("crossings", "crossings_mass", "moments"):
            with self.subTest(coupled_boundary_flux=flux):
                self.check(boxes_deck, f"two_levels_{flux}", 2, coupled_boundary_flux=flux)

    def test_three_levels(self):
        """a second hybrid level: against the run that wrote the restart and went on (see
        the top of the file)"""
        self.check(
            boxes_deck, "three_levels", 3, whole_writes_the_restart=True,
            level1_boxes={"B0": Box((24, 24), (39, 39))},
        )

    def test_tagging(self):
        """Level 1 is regridded every second step of level 0: with a restart after four
        steps of eight, twice before the restart (the second time just before it is
        written) and twice after. The tags tell: the restarted run has none until the
        regrid of its second step."""
        self.check(tagging_deck, "tagging", 2, nbr_steps=8, restart_step=4, tags_from=6)

    def test_population_without_seed(self):
        """Without a seed the particles made at the border of the hybrid level, at every
        step, come from a base drawn at random when the run starts: the restart file keeps
        it, and the restarted run goes on with the same particles. The run that goes on
        after writing the restart is the reference: another run from 0 would draw another
        base."""
        self.check(boxes_deck, "without_seed", 2, whole_writes_the_restart=True, seed=None)


if __name__ == "__main__":
    unittest.main()
