"""
MHD-only (no hybrid model) python API.

interp_order and refined_particle_nbr are hybrid-only keys: a run without a hybrid model
omits them, and post-processing of such a run must not need them either.
"""

import unittest

import numpy as np

import pyphare.pharein as ph
from pyphare.core.box import Box
from pyphare.core.gridlayout import MHDGridLayoutFor
from pyphare.cpp import permutation_line, simulator_id
from pyphare.pharesee.hierarchy.hierarchy import PatchHierarchy
from pyphare.pharesee.hierarchy.hierarchy_utils import single_patch_for_LO
from pyphare.pharesee.hierarchy.patch import Patch
from pyphare.pharesee.hierarchy.patchdata import FieldData
from pyphare.pharesee.hierarchy.patchlevel import PatchLevel
from pyphare.simulator.simulator import Simulator
from tests.simulator import SimulatorTest

ph.NO_GUI()

cells = 20
dl = 0.1
reconstruction = "linear"


def mhd_simulation(**kwargs):
    ph.global_vars.sim = None
    return ph.Simulation(
        time_step=0.001,
        time_step_nbr=1,
        cells=cells,
        dl=dl,
        model_options=["MHDModel"],
        reconstruction=reconstruction.capitalize(),
        limiter="VanLeer",
        riemann="Rusanov",
        mhd_timestepper="TVDRK2",
        **kwargs,
    )


def field_data(box, name):
    layout = MHDGridLayoutFor(
        box, [box.lower[0] * dl], [dl], reconstruction=reconstruction
    )
    pd = FieldData(
        layout, name, None, centering=["primal"], ghosts_nbr=layout.ghosts_nbr
    )
    pd.dataset = np.arange(pd.size[0], dtype=float) + box.lower[0]
    return pd


def mhd_hierarchy(sim):
    """two level-0 patches tiling the domain, as an MHD run's hierarchy would be"""
    boxes = [Box([0], [cells // 2 - 1]), Box([cells // 2], [cells - 1])]
    patches = [
        Patch({"rho": field_data(box, "rho")}, f"0#{i}") for i, box in enumerate(boxes)
    ]
    hier = PatchHierarchy({0.0: {0: PatchLevel(0, patches)}}, Box([0], [cells - 1]))
    hier._sim = sim
    return hier


class MHDOnlyAPITest(unittest.TestCase):
    def test_no_hybrid_keys_needed(self):
        sim = mhd_simulation()
        self.assertEqual(sim.interp_order, 0)  # internal, C++-facing value
        self.assertEqual(sim.refined_particle_nbr, 0)

    def test_explicit_interp_order_0_is_invalid(self):
        with self.assertRaises(ValueError):
            mhd_simulation(interp_order=0)

    def test_refined_particle_nbr_is_invalid(self):
        for nbr in (0, 2):
            with self.assertRaises(ValueError):
                mhd_simulation(refined_particle_nbr=nbr)

    def test_poynting_flux_from_ct_defaults_to_false(self):
        self.assertIs(mhd_simulation().poynting_flux_from_ct, False)

    def test_poynting_flux_from_ct_true_is_kept(self):
        sim = mhd_simulation(poynting_flux_from_ct=True)
        self.assertIs(sim.poynting_flux_from_ct, True)

    def test_poynting_flux_from_ct_must_be_bool(self):
        for value in (1, "true", np.True_):
            with self.assertRaises(ValueError):
                mhd_simulation(poynting_flux_from_ct=value)

    def test_poynting_flux_from_ct_rejects_hlld(self):
        ph.global_vars.sim = None
        with self.assertRaises(ValueError):
            ph.Simulation(
                time_step=0.001,
                time_step_nbr=1,
                cells=cells,
                dl=dl,
                model_options=["MHDModel"],
                reconstruction="Constant",
                limiter="None",
                riemann="HLLD",
                mhd_timestepper="TVDRK2",
                poynting_flux_from_ct=True,
            )

    def test_single_patch_for_LO(self):
        """regression: this used to build a GridLayout with no ghosts_nbr, which an
        MHD-only run cannot derive from its (absent) interp_order"""
        hier = mhd_hierarchy(mhd_simulation())
        merged = single_patch_for_LO(hier)

        patches = merged.level(0).patches
        self.assertEqual(len(patches), 1)
        for patch in hier.level(0).patches:
            np.testing.assert_array_equal(
                patches[0].patch_datas["rho"][patch.box],
                patch.patch_datas["rho"][patch.box],
            )


class MHDOnlyThroughTestHelperTest(SimulatorTest):
    """The same contract as MHDOnlyAPITest, but for a deck built through
    SimulatorTest.simulation() rather than ph.Simulation() directly -- that is
    the path every tests/simulator deck takes."""

    def mhd_simulation(self, **kwargs):
        return self.simulation(
            time_step=0.001,
            time_step_nbr=1,
            cells=cells,
            dl=dl,
            model_options=["MHDModel"],
            reconstruction=reconstruction.capitalize(),
            limiter="VanLeer",
            riemann="Rusanov",
            mhd_timestepper="TVDRK2",
            diag_options={
                "format": "phareh5",
                "options": {"dir": "phare_outputs/mhd_only_api", "mode": "overwrite"},
            },
            **kwargs,
        )

    def test_helper_injects_no_hybrid_keys(self):
        """regression: the helper defaulted interp_order to 1 and forwarded it
        unconditionally, overriding pharein's derivation from model_options. An
        MHD-only deck then asked for the coupled hybrid+MHD pybind module, which
        no res/sim MHD-only line builds."""
        sim = self.mhd_simulation()
        self.assertEqual(sim.interp_order, 0)  # internal, C++-facing value
        self.assertEqual(sim.refined_particle_nbr, 0)
        self.assertEqual(simulator_id(sim), "1_Linear_VanLeer_Rusanov")

    def test_hall_is_not_in_the_permutation_line(self):
        self.assertEqual(
            permutation_line(self.mhd_simulation(hall=True)),
            permutation_line(self.mhd_simulation(hall=False)),
        )
        self.assertEqual(
            permutation_line(self.mhd_simulation()), "1,Linear,VanLeer,Rusanov"
        )

    def test_hyper_resistivity_without_hall_is_rejected(self):
        sim = self.mhd_simulation(hall=False, nu=0.02, hyper_mode="constant")

        def one(x):
            return 1.0 + 0.0 * x

        def zero(x):
            return 0.0 * x

        ph.MHDModel(
            density=one, vx=zero, vy=zero, vz=zero, bx=one, by=zero, bz=zero, p=one
        )
        simulator = Simulator(sim)
        with self.assertRaises(Exception) as ctx:
            simulator.initialize()
        messages = []
        e = ctx.exception
        while e is not None:
            messages.append(str(e))
            e = e.__cause__ or e.__context__
        self.assertTrue(any("requires the Hall term" in m for m in messages), messages)
        simulator.reset()
        del simulator


class PoyntingFluxFromCTRunTest(SimulatorTest):
    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        self.simulator = None

    def tearDown(self):
        if self.simulator is not None:
            self.simulator.reset()
        self.simulator = None
        ph.global_vars.sim = None
        super().tearDown()

    def deck(self, ndim, time_step_nbr=1, **kwargs):
        defaults = dict(
            reconstruction="Linear",
            limiter="VanLeer",
            riemann="Rusanov",
        )
        defaults.update(kwargs)
        sim = self.simulation(
            time_step=0.001,
            time_step_nbr=time_step_nbr,
            cells=(cells,) * ndim,
            dl=(dl,) * ndim,
            model_options=["MHDModel"],
            mhd_timestepper="TVDRK2",
            diag_options={
                "format": "phareh5",
                "options": {"dir": "phare_outputs/poynting_ct", "mode": "overwrite"},
            },
            **defaults,
        )
        L = cells * dl

        def wave(*xyz):
            return 0.1 * np.sin(2 * np.pi * xyz[0] / L) + 0.0 * sum(xyz)

        def const(value):
            return lambda *xyz: value + 0.0 * xyz[0]

        ph.MHDModel(
            density=const(1.0),
            vx=wave,
            vy=wave,
            vz=const(0.0),
            bx=const(1.0),
            by=wave,
            bz=const(0.5),
            p=const(1.0),
        )
        return sim

    def advance_to_end(self, sim, time_step_nbr=1):
        from pyphare.simulator.simulator import Simulator

        self.simulator = Simulator(sim)
        self.simulator.run()
        self.assertAlmostEqual(self.simulator.currentTime(), 0.001 * time_step_nbr)
        self.simulator.reset()
        self.simulator = None

    def test_ct_poynting_runs(self):
        self.advance_to_end(self.deck(1, poynting_flux_from_ct=True))

    def test_ct_poynting_hall_dissipative_runs(self):
        for poynting_flux_from_ct in (False, True):
            sim = self.deck(
                2,
                time_step_nbr=2,
                reconstruction="WENOZ",
                limiter="None",
                hall=True,
                eta=1e-3,
                nu=1e-4,
                poynting_flux_from_ct=poynting_flux_from_ct,
            )
            self.advance_to_end(sim, time_step_nbr=2)

    def test_hlld_ct_rejected_by_cpp(self):
        from pyphare.simulator.simulator import Simulator

        sim = self.deck(1, reconstruction="Constant", limiter="None", riemann="HLLD")
        sim.poynting_flux_from_ct = True
        self.simulator = Simulator(sim)
        with self.assertRaises(ValueError) as raised:
            self.simulator.initialize()
        self.assertIn("poynting_flux_from_ct", str(raised.exception.__cause__))


if __name__ == "__main__":
    unittest.main()
