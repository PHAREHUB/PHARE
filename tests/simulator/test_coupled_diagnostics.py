#!/usr/bin/env python3
#
# phareh5 diagnostics of a run with MHD on level 0 and hybrid on the levels above: each model
# writes its quantities on its own levels, B and the tags on every level of one file.
# Checked for two and three levels, at several times:
# - the levels each file holds;
# - the shape of every dataset against its patch box, centering and ghost width;
# - at the last time, the values against the state the simulator holds;
# - what pharesee reads: B on every level, the MHD and ion quantities on their levels, and the
#   density and velocity of the two models as one hierarchy.
# The vtkhdf format is refused.

import os
import subprocess
import sys
import unittest

import h5py
import numpy as np

import pyphare.pharein as ph
from pyphare.core.box import Box
from pyphare.core.gridlayout import hybridFieldGhostNbr, mhdGhostNbrFromReconstruction
from pyphare.pharein import global_vars
from pyphare.pharesee.hierarchy.hierarchy_utils import merge_disjoint_levels
from pyphare.pharesee.run import Run
from pyphare.simulator.simulator import Simulator, startMPI
from tests.simulator import coupled_utils as cu

interp_order = 1
time_step = 0.001  # coupled_utils.config
time_step_nbr = 3
timestamps = time_step * np.arange(time_step_nbr + 1)
out_root = "phare_outputs/coupled_diagnostics"

hybrid_ghosts = hybridFieldGhostNbr(interp_order)
# the MHD layout of a run with both models is as wide as the hybrid one (mhd_options.hpp)
mhd_ghosts = max(mhdGhostNbrFromReconstruction("wenoz"), hybrid_ghosts)

mhd_files = ["mhd_rho", "mhd_V", "mhd_P", "mhd_rhoV", "mhd_Etot"]
hybrid_field_files = [
    "EM_E",
    "ions_charge_density",
    "ions_mass_density",
    "ions_bulkVelocity",
    "ions_momentum_tensor",
    "ions_pop_protons_density",
    "ions_pop_protons_flux",
]
hybrid_files = hybrid_field_files + ["ions_pop_protons_domain", "particle_count"]
shared_files = ["EM_B", "tags"]

primal, dual = "primal", "dual"
vector_centerings = {
    "EM_B": {"x": (primal, dual), "y": (dual, primal), "z": (dual, dual)},
    "EM_E": {"x": (dual, primal), "y": (primal, dual), "z": (primal, primal)},
}


def centering(file, dataset):
    if file in vector_centerings:
        return vector_centerings[file][dataset[-1]]
    if file.startswith("mhd_"):
        return (dual, dual)
    assert file.startswith("ions_"), file
    return (primal, primal)


def time_key(time):
    return f"{time:.10f}"


def diag_dir(name):
    return os.path.join(out_root, name)


def config(name, level1_boxes=None, flush_every=1, diag_options=None, **kwargs):
    sim = cu.config(
        ppc=10,
        time_step_nbr=time_step_nbr,
        level1_boxes=level1_boxes,
        interp_order=interp_order,
        diag_options={
            "format": "phareh5",
            "options": {"dir": diag_dir(name), "mode": "overwrite", **(diag_options or {})},
        },
        **kwargs,
    )
    when = {"write_timestamps": timestamps, "flush_every": flush_every}
    for quantity in ("B", "E"):
        ph.ElectromagDiagnostics(quantity=quantity, **when)
    for quantity in ("rho", "V", "P", "rhoV", "Etot"):
        ph.MHDDiagnostics(quantity=quantity, **when)
    for quantity in ("charge_density", "mass_density", "bulkVelocity", "momentum_tensor"):
        ph.FluidDiagnostics(quantity=quantity, **when)
    for quantity in ("density", "flux"):
        ph.FluidDiagnostics(quantity=quantity, population_name="protons", **when)
    ph.ParticleDiagnostics(quantity="domain", population_name="protons", **when)
    ph.MetaDiagnostics(quantity="tags", **when)
    ph.InfoDiagnostics(quantity="particle_count", **when)
    return sim


def levels_of(h5_time_group):
    """the levels of a time of a file that hold patches"""
    return {int(name[2:]) for name, level in h5_time_group.items() if len(level)}


def patch_of(h5_level, lower):
    """the patch of a level of a file whose box starts at the cell `lower`"""
    found = [p for p in h5_level.values() if tuple(p.attrs["lower"]) == tuple(lower)]
    assert len(found) == 1, (h5_level.name, lower)
    return found[0]


class CoupledDiagnosticsTest(unittest.TestCase):
    def setUp(self):
        startMPI()
        self.simulator = None

    def tearDown(self):
        if self.simulator is not None:
            self.simulator.reset()
        global_vars.sim = None

    def run_and_keep(self, name, **kwargs):
        """the files of a finished run, the simulator kept for its state at the last time"""
        self.simulator = Simulator(config(name, **kwargs))
        self.simulator.initialize()
        while not self.simulator.cpp_sim.finished():
            self.simulator.advance()
        self.simulator.cpp_sim.flush_diagnostics()  # closes what flush_every left open
        return diag_dir(name), self.simulator.data_wrangler()

    def open(self, path, file):
        full = os.path.join(path, file + ".h5")
        self.assertTrue(os.path.isfile(full), full)
        return h5py.File(full, "r")

    def assertLevels(self, path, nbr_levels):
        mhd_levels = {0}
        hybrid_levels = set(range(1, nbr_levels))
        expected = {
            **{file: mhd_levels for file in mhd_files},
            **{file: hybrid_levels for file in hybrid_files},
            **{file: mhd_levels | hybrid_levels for file in shared_files},
        }
        self.assertEqual(
            sorted(f[:-3] for f in os.listdir(path) if f.endswith(".h5")), sorted(expected)
        )
        for file, levels in expected.items():
            with self.open(path, file) as h5:
                self.assertEqual(sorted(h5["t"]), [time_key(t) for t in timestamps], file)
                for time in h5["t"]:
                    self.assertEqual(levels_of(h5["t"][time]), levels, (file, time))

    def assertShapes(self, path):
        """every field dataset has the nodes of its box, centering and ghost width"""
        for file in mhd_files + hybrid_field_files + ["EM_B"]:
            with self.open(path, file) as h5:
                for time in h5["t"]:
                    for level_name, level in h5["t"][time].items():
                        ghosts = mhd_ghosts if level_name == "pl0" else hybrid_ghosts
                        for patch in level.values():
                            self.assertGreater(len(patch), 0, patch.name)
                            cells = patch.attrs["upper"] - patch.attrs["lower"] + 1
                            for name, dataset in patch.items():
                                where = (file, patch.name, name)
                                self.assertEqual(dataset.attrs["ghosts"], ghosts, where)
                                shape = tuple(
                                    int(n) + (c == primal) + 2 * ghosts
                                    for n, c in zip(cells, centering(file, name))
                                )
                                self.assertEqual(dataset.shape, shape, where)

    def assertSame(self, h5, level, name, array):
        """the dataset `name` of the patch of `array`, ghosts included, at the last time"""
        patch = patch_of(h5["t"][time_key(timestamps[-1])][f"pl{level}"], array.lower)
        stored = patch[name][:]
        np.testing.assert_array_equal(
            stored, array.data.astype(stored.dtype), err_msg=f"{h5.filename} pl{level} {name}"
        )

    def assertMHDValues(self, path, dw):
        state = cu.mhd_state(dw, 0)
        with (
            self.open(path, "mhd_rho") as rho,
            self.open(path, "mhd_rhoV") as rhoV,
            self.open(path, "mhd_Etot") as Etot,
            self.open(path, "mhd_V") as V,
            self.open(path, "EM_B") as B,
        ):
            for patch in state:
                self.assertSame(rho, 0, "rho", patch["rho"])
                self.assertSame(Etot, 0, "Etot", patch["Etot"])
                for c in "xyz":
                    self.assertSame(rhoV, 0, "rhoV_" + c, patch["rhoV" + c])
                    self.assertSame(B, 0, "EM_B_" + c, patch["B" + c])

                    # V = rhoV / rho in the cells of the patch
                    g = patch["rho"].ghosts
                    inner = (slice(g, -g),) * 2
                    stored = patch_of(
                        V["t"][time_key(timestamps[-1])]["pl0"], patch["rho"].lower
                    )["V_" + c][:]
                    np.testing.assert_allclose(
                        stored[inner],
                        (patch["rhoV" + c].data / patch["rho"].data)[inner].astype(stored.dtype),
                        rtol=1e-6 if stored.dtype == np.float32 else 1e-13,
                        atol=0,
                    )

    def assertHybridValues(self, path, dw, level):
        pl = dw.getPatchLevel(level)
        fields = {
            "EM_B": {"EM_B_" + c: (get(), vector_centerings["EM_B"][c])
                     for c, get in zip("xyz", (pl.getBx, pl.getBy, pl.getBz))},
            "EM_E": {"EM_E_" + c: (get(), vector_centerings["EM_E"][c])
                     for c, get in zip("xyz", (pl.getEx, pl.getEy, pl.getEz))},
        }
        with self.open(path, "ions_charge_density") as h5:
            (name,) = next(iter(h5["t"][time_key(timestamps[-1])][f"pl{level}"].values()))
        fields["ions_charge_density"] = {name: (pl.getDensity(), (primal, primal))}
        for file, datasets in fields.items():
            with self.open(path, file) as h5:
                for name, (patch_datas, cen) in datasets.items():
                    self.assertGreater(len(patch_datas), 0)
                    for patch_data in patch_datas:
                        self.assertSame(h5, level, name, cu.PatchArray(patch_data, cen))

    def assertParticles(self, path, dw, nbr_levels):
        """the protons of the hybrid levels, patch by patch"""
        with self.open(path, "ions_pop_protons_domain") as h5:
            for level in range(1, nbr_levels):
                h5_level = h5["t"][time_key(timestamps[-1])][f"pl{level}"]
                held = dw.getPatchLevel(level).getParticles("protons")["protons"]["domain"]
                self.assertLessEqual(len(held), len(h5_level))  # the patches of this rank
                for patch_data in held:
                    stored = patch_of(h5_level, patch_data.lower)
                    self.assertGreater(len(stored["weight"]), 0)
                    np.testing.assert_array_equal(
                        stored["weight"][:].reshape(-1), np.asarray(patch_data.data.weight)
                    )
                    np.testing.assert_array_equal(
                        stored["iCell"][:].reshape(-1), np.asarray(patch_data.data.iCell).reshape(-1)
                    )

    def assertPharesee(self, path, nbr_levels):
        time = timestamps[-1]
        all_levels = list(range(nbr_levels))
        hybrid_levels = all_levels[1:]

        # B of the two models as one field: the new reader and master's give the same nodes
        B = Run(path).GetB(time)
        master = Run(path, legacy=True).GetB(time)
        self.assertEqual(sorted(B.levels(time)), all_levels)
        self.assertEqual(sorted(master.levels(time)), all_levels)
        for ilvl in all_levels:
            ghosts = mhd_ghosts if ilvl == 0 else hybrid_ghosts
            nodes = (slice(ghosts, -ghosts),) * 2
            patches = {tuple(p.box.lower): p for p in master.levels(time)[ilvl].patches}
            self.assertEqual(len(B.levels(time)[ilvl].patches), len(patches))
            for patch in B.levels(time)[ilvl].patches:
                for c in "xyz":
                    there = patches[tuple(patch.box.lower)].patch_datas[c].dataset[:][nodes]
                    self.assertTrue(np.isfinite(there).all())
                    np.testing.assert_allclose(
                        patch.patch_datas[c].dataset[:][nodes], there, rtol=0, atol=1e-15
                    )

        for reader in (Run(path), Run(path, legacy=True)):
            # B: the two models in one file
            B = reader.GetB(time, all_primal=False)
            self.assertEqual(sorted(B.levels(time)), all_levels)
            for ilvl, level in B.levels(time).items():
                ghosts = mhd_ghosts if ilvl == 0 else hybrid_ghosts
                for patch in level.patches:
                    for c in "xyz":
                        pd = patch.patch_datas["B" + c]
                        self.assertEqual(list(pd.ghosts_nbr), [ghosts] * 2)
                        self.assertEqual(
                            pd.centerings, list(vector_centerings["EM_B"][c]), (ilvl, c)
                        )

            # the quantities of one model, on its levels
            self.assertEqual(sorted(reader.GetMHDrho(time, all_primal=False).levels(time)), [0])
            self.assertEqual(sorted(reader.GetMHDV(time, all_primal=False).levels(time)), [0])
            self.assertEqual(sorted(reader.GetMHDP(time, all_primal=False).levels(time)), [0])
            self.assertEqual(sorted(reader.GetNi(time).levels(time)), hybrid_levels)
            self.assertEqual(sorted(reader.GetMassDensity(time).levels(time)), hybrid_levels)
            self.assertEqual(sorted(reader.GetVi(time).levels(time)), hybrid_levels)
            self.assertEqual(sorted(reader.GetE(time, all_primal=False).levels(time)), hybrid_levels)

            # the two models as one hierarchy, on the nodes of the patches
            density = reader.GetCoupledDensity(time)
            velocity = reader.GetCoupledV(time)
            self.assertEqual(sorted(density.levels(time)), all_levels)
            self.assertEqual(sorted(velocity.levels(time)), all_levels)
            for hier, names in ((density, ["value"]), (velocity, ["x", "y", "z"])):
                for level in hier.levels(time).values():
                    self.assertGreater(len(level.patches), 0)
                    for patch in level.patches:
                        self.assertEqual(sorted(patch.patch_datas), names)
                        for pd in patch.patch_datas.values():
                            self.assertEqual(pd.centerings, [primal] * 2)
                            self.assertEqual(
                                pd.dataset.shape, tuple(int(n) + 1 for n in patch.box.shape)
                            )
                            self.assertTrue(np.isfinite(pd.dataset[:]).all())

        # the composite density is the file's: the mean of the MHD cells around each node on
        # level 0, the ion mass density on the hybrid levels
        density = Run(path, legacy=True).GetCoupledDensity(time)
        with self.open(path, "mhd_rho") as mhd, self.open(path, "ions_mass_density") as ions:
            for ilvl, level in density.levels(time).items():
                h5 = mhd if ilvl == 0 else ions
                ghosts = mhd_ghosts if ilvl == 0 else hybrid_ghosts
                for patch in level.patches:
                    stored = patch_of(h5["t"][time_key(time)][f"pl{ilvl}"], patch.box.lower)
                    self.assertEqual(len(stored), 1)
                    raw = next(iter(stored.values()))[:].astype(float)
                    g = ghosts
                    if ilvl == 0:
                        cells = raw[g - 1 : -(g - 1), g - 1 : -(g - 1)]
                        expected = 0.25 * (
                            cells[:-1, :-1] + cells[1:, :-1] + cells[:-1, 1:] + cells[1:, 1:]
                        )
                    else:
                        expected = raw[g:-g, g:-g]
                    np.testing.assert_allclose(
                        patch.patch_datas["value"].dataset[:], expected, rtol=1e-6, atol=0
                    )

    def check(self, name, nbr_levels, **kwargs):
        path, dw = self.run_and_keep(name, **kwargs)
        self.assertEqual(dw.getNumberOfLevels(), nbr_levels)
        self.assertLevels(path, nbr_levels)
        self.assertShapes(path)
        self.assertMHDValues(path, dw)
        for level in range(1, nbr_levels):
            self.assertHybridValues(path, dw, level)
        self.assertParticles(path, dw, nbr_levels)
        self.assertPharesee(path, nbr_levels)

    def test_two_levels(self):
        self.check("two_levels", 2)

    def test_three_levels(self):
        self.check("three_levels", 3, level1_boxes={"B0": Box((24, 24), (39, 39))})

    def test_files_left_open_between_dumps(self):
        """flush_every=0: each manager keeps its files open from one dump to the next, but for
        those the two models write to, which HDF5 would not open twice"""
        self.check("files_left_open", 2, flush_every=0)

    def test_restarted_output_directory(self):
        """a second run in the same directory replaces the files of the first"""
        self.check("rewritten", 2)
        self.simulator.reset()
        self.simulator = None
        self.check("rewritten", 2)

    def test_dumps_of_one_level(self):
        """fine_dump_lvl_max: the levels above 0 are also written at the times of their own
        steps, each by the manager of its model, the other one having nothing there"""
        path, _ = self.run_and_keep("one_level", diag_options={"fine_dump_lvl_max": 1})
        regular = [time_key(t) for t in timestamps]
        times = {}
        for file in mhd_files + hybrid_files + shared_files:
            with self.open(path, file) as h5:
                times[file] = sorted(h5["t"])
                for time in h5["t"]:
                    if time not in regular:
                        self.assertEqual(levels_of(h5["t"][time]), {1}, (file, time))
        for file in mhd_files:
            self.assertEqual(times[file], regular, file)
        between = sorted(set(times["EM_B"]) - set(regular))
        self.assertGreater(len(between), 0)
        for file in hybrid_files + shared_files:
            self.assertEqual(times[file], sorted(regular + between), file)

        # the regular times are untouched, and a time with the hybrid level only is read
        self.assertShapes(path)
        B = Run(path).GetB(float(between[0]), all_primal=False)
        self.assertEqual(sorted(B.levels(float(between[0]))), [1])

    def test_hybrid_level_dumped_first(self):
        """B is asked from the third time on, and level 1 also at the times of its own steps:
        the first dump of EM_B.h5 in the run is one of level 1 alone, by the hybrid manager.
        It replaces the file a previous run left there, and the later dumps of both managers
        add to it."""
        name = "hybrid_first"
        self.check(name, 2)  # leaves EM_B.h5 with both levels at every time
        self.simulator.reset()
        self.simulator = None

        sim = cu.config(
            ppc=10,
            time_step_nbr=time_step_nbr,
            interp_order=interp_order,
            diag_options={
                "format": "phareh5",
                "options": {"dir": diag_dir(name), "mode": "overwrite", "fine_dump_lvl_max": 1},
            },
        )
        asked = timestamps[2:]
        ph.ElectromagDiagnostics(quantity="B", write_timestamps=asked, flush_every=1)
        ph.MetaDiagnostics(quantity="tags", write_timestamps=asked, flush_every=1)
        self.simulator = Simulator(sim)
        self.simulator.initialize()
        while not self.simulator.cpp_sim.finished():
            self.simulator.advance()
        self.simulator.cpp_sim.flush_diagnostics()

        regular = [time_key(t) for t in asked]
        for file in shared_files:
            with self.open(diag_dir(name), file) as h5:
                times = sorted(h5["t"])
                # the steps of level 1 inside the first two coarse steps are kept, and nothing
                # of the previous run, which had written at the times of the coarse steps
                self.assertGreaterEqual(len([t for t in times if t < regular[0]]), 2, file)
                for stale in timestamps[:2]:
                    self.assertNotIn(time_key(stale), times, file)
                for time in times:
                    levels = {0, 1} if time in regular else {1}
                    self.assertEqual(levels_of(h5["t"][time]), levels, (file, time))
                self.assertTrue(set(regular) <= set(times), file)

    def test_merge_disjoint_levels(self):
        path, _ = self.run_and_keep("merge", level1_boxes={"B0": Box((24, 24), (39, 39))})
        reader = Run(path, legacy=True)
        time = timestamps[-1]
        mhd = reader.GetMHDrho(time, all_primal=False)
        ions = reader.GetMassDensity(time)

        with self.assertRaisesRegex(ValueError, "quantities"):
            merge_disjoint_levels(mhd, ions)  # mhdRho and rho
        with self.assertRaisesRegex(ValueError, "level"):
            merge_disjoint_levels(ions, ions)
        with self.assertRaisesRegex(ValueError, "times"):
            merge_disjoint_levels(ions, reader.GetMassDensity(timestamps[0]))

        both = merge_disjoint_levels(reader.GetB(time, all_primal=False))
        self.assertEqual(sorted(both.levels(time)), [0, 1, 2])


deck = """
from pyphare.simulator.simulator import Simulator, startMPI
from tests.simulator import coupled_utils as cu
startMPI()
sim = cu.config(ppc=4, diag_options={"format": "phareh5", "options": {"dir": "DIR"}})
import pyphare.pharein as ph
ph.ElectromagDiagnostics(quantity="B", write_timestamps=[0.0])
sim.diag_options["format"] = "pharevtkhdf"  # past the check of the deck
Simulator(sim).initialize()
"""


class CoupledVtkhdfRefusedTest(unittest.TestCase):
    def tearDown(self):
        global_vars.sim = None

    def test_deck(self):
        with self.assertRaisesRegex(ValueError, "phareh5 diagnostics only"):
            cu.config(diag_options={"format": "pharevtkhdf", "options": {"dir": out_root}})

    def test_simulator(self):
        # in its own process: a failed setup leaves the hierarchy unusable
        result = subprocess.run(
            [sys.executable, "-c", deck.replace("DIR", diag_dir("vtkhdf"))],
            capture_output=True,
            text=True,
            check=False,
        )
        self.assertNotEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertIn("a run with both models writes phareh5 diagnostics only", result.stderr)


if __name__ == "__main__":
    unittest.main()
