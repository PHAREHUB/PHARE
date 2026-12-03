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
from pyphare.pharesee.hierarchy import hierarchy_from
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
schemes_1d = [
    ("Constant", "None"),
    ("Linear", "VanLeer"),
    ("Linear", "MinMod"),
    ("WENO3", "None"),
    ("WENOZ", "None"),
    ("MP5", "None"),
]


def mhd_width(reconstruction):
    return 4 if reconstruction in ("WENOZ", "MP5") else 2


def mhd_simulation(**kwargs):
    ph.global_vars.sim = None
    return ph.Simulation(
        time_step=0.001,
        time_step_nbr=1,
        cells=cells,
        dl=dl,
        model_options=["MHDModel"],
        reconstruction=kwargs.pop("reconstruction", reconstruction.capitalize()),
        limiter=kwargs.pop("limiter", "VanLeer"),
        riemann=kwargs.pop("riemann", "Rusanov"),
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

    def test_permutation_line(self):
        self.assertEqual(permutation_line(mhd_simulation()), "1,mhd2")
        self.assertEqual(permutation_line(mhd_simulation(riemann="hll")), "1,mhd2")
        for reconstruction, limiter in schemes_1d:
            width = mhd_width(reconstruction)
            self.assertEqual(
                permutation_line(
                    mhd_simulation(reconstruction=reconstruction, limiter=limiter)
                ),
                f"1,mhd{width}",
            )

        ph.global_vars.sim = None
        coupled = ph.Simulation(
            time_step=0.001,
            time_step_nbr=1,
            cells=(cells, cells),
            dl=(dl, dl),
            interp_order=1,
            model_options=["MHDModel"],
            reconstruction="WENOZ",
            limiter="None",
            riemann="Rusanov",
            mhd_timestepper="TVDRK2",
        )
        self.assertEqual(permutation_line(coupled), "2,1,mhd4")
        self.assertEqual(simulator_id(coupled), "2_1_mhd4")

    def test_scheme_names_are_case_insensitive(self):
        for reconstruction, limiter, canonical in [
            ("linear", "vanleer", ("Linear", "VanLeer")),
            ("LINEAR", "MINMOD", ("Linear", "MinMod")),
            ("constant", "NONE", ("Constant", "None")),
            ("Weno3", "none", ("WENO3", "None")),
            ("wenoz", "None", ("WENOZ", "None")),
            ("mp5", "none", ("MP5", "None")),
        ]:
            sim = mhd_simulation(reconstruction=reconstruction, limiter=limiter)
            self.assertEqual((sim.reconstruction, sim.limiter), canonical)
        self.assertEqual(
            permutation_line(mhd_simulation(reconstruction="constant", limiter="none")),
            "1,mhd2",
        )

    def test_invalid_pairs_raise(self):
        for reconstruction, limiter in [
            ("Linear", "None"),
            ("WENOZ", "VanLeer"),
            ("WENO7", "None"),
        ]:
            with self.subTest(reconstruction=reconstruction, limiter=limiter):
                with self.assertRaisesRegex(
                    ValueError, "invalid .reconstruction, limiter"
                ):
                    mhd_simulation(reconstruction=reconstruction, limiter=limiter)

    def test_riemann_names_are_case_insensitive(self):
        for riemann, canonical in [
            ("rusanov", "Rusanov"),
            ("Rusanov", "Rusanov"),
            ("HLL", "HLL"),
            ("hlld", "HLLD"),
        ]:
            self.assertEqual(mhd_simulation(riemann=riemann).riemann, canonical)

    def test_invalid_riemann_raises(self):
        with self.assertRaises(ValueError):
            mhd_simulation(riemann="Roe")

        ph.global_vars.sim = None
        with self.assertRaisesRegex(ValueError, "riemann is required"):
            ph.Simulation(
                time_step=0.001,
                time_step_nbr=1,
                cells=cells,
                dl=dl,
                model_options=["MHDModel"],
                reconstruction="Linear",
                limiter="VanLeer",
                mhd_timestepper="TVDRK2",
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
        self.assertEqual(simulator_id(sim), "1_mhd2")

    def test_hall_is_not_in_the_permutation_line(self):
        self.assertEqual(
            permutation_line(self.mhd_simulation(hall=True)),
            permutation_line(self.mhd_simulation(hall=False)),
        )
        self.assertEqual(permutation_line(self.mhd_simulation()), "1,mhd2")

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

    def test_every_scheme_and_solver_runs(self):
        time_step, time_step_nbr = 0.001, 5
        timestamps = time_step * np.arange(time_step_nbr + 1)
        quantities = ["rho", "V", "P", "rhoV", "Etot"]

        def density(x):
            return np.where(x < 0.5, 1.0, 0.125)

        def by(x):
            return np.where(x < 0.5, 1.0, -1.0)

        def pressure(x):
            return np.where(x < 0.5, 1.0, 0.1)

        def bx(x):
            return 0.75 + 0.0 * x

        def zero(x):
            return 0.0 * x

        final_rho = {}
        for reconstruction, limiter in schemes_1d:
            for riemann in ["Rusanov", "HLL", "HLLD"]:
                with self.subTest(
                    reconstruction=reconstruction, limiter=limiter, riemann=riemann
                ):
                    diag_dir = f"phare_outputs/mhd_only_api/{reconstruction}_{limiter}_{riemann}"
                    sim = self.simulation(
                        time_step=time_step,
                        time_step_nbr=time_step_nbr,
                        cells=32,
                        dl=1.0 / 32,
                        model_options=["MHDModel"],
                        reconstruction=reconstruction,
                        limiter=limiter,
                        riemann=riemann,
                        mhd_timestepper="TVDRK2",
                        hall=False,
                        domain_boundaries={
                            "xlower": {"type": "open"},
                            "xupper": {"type": "open"},
                        },
                        diag_options={
                            "format": "phareh5",
                            "options": {"dir": diag_dir, "mode": "overwrite"},
                        },
                    )
                    ph.MHDModel(
                        density=density,
                        vx=zero,
                        vy=zero,
                        vz=zero,
                        bx=bx,
                        by=by,
                        bz=zero,
                        p=pressure,
                    )
                    ph.ElectromagDiagnostics(quantity="B", write_timestamps=timestamps)
                    for quantity in quantities:
                        ph.MHDDiagnostics(
                            quantity=quantity, write_timestamps=timestamps
                        )

                    simulator = Simulator(sim)
                    simulator.run().reset()
                    del simulator

                    out = sim.diag_options["options"]["dir"]
                    files = ["EM_B.h5"] + [f"mhd_{q}.h5" for q in quantities]
                    for h5 in files:
                        hier = hierarchy_from(h5_filename=f"{out}/{h5}")
                        final_time = hier.times()[-1]
                        self.assertAlmostEqual(float(final_time), timestamps[-1])
                        patches = sorted(
                            hier.level(0, final_time).patches,
                            key=lambda p: p.box.lower[0],
                        )
                        interiors = []
                        for patch in patches:
                            for name, pd in patch.patch_datas.items():
                                ng = pd.ghosts_nbr[0]
                                self.assertEqual(
                                    ng,
                                    mhd_width(reconstruction),
                                    f"{h5} {name} ghost width",
                                )
                                interior = pd.dataset[ng:-ng]
                                interiors.append(interior)
                                self.assertTrue(
                                    np.all(np.isfinite(interior)),
                                    f"{h5} {name} not finite at t={final_time}",
                                )
                        if h5 == "mhd_rho.h5":
                            final_rho[(reconstruction, limiter, riemann)] = (
                                np.concatenate(interiors)
                            )

        for reconstruction, limiter in schemes_1d:
            rusanov = final_rho[(reconstruction, limiter, "Rusanov")]
            for riemann in ["HLL", "HLLD"]:
                self.assertFalse(
                    np.array_equal(
                        rusanov, final_rho[(reconstruction, limiter, riemann)]
                    ),
                    f"{reconstruction} {limiter}: {riemann} gives the same rho as Rusanov",
                )


if __name__ == "__main__":
    unittest.main()
