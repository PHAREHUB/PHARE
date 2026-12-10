import unittest

import numpy as np

import pyphare.pharein as ph
from pyphare.pharesee.hierarchy import hierarchy_from
from pyphare.simulator.simulator import Simulator
from tests.simulator import SimulatorTest
from tests.simulator.test_mhd_only_api import mhd_width, schemes_1d

ph.NO_GUI()


class MHDEverySchemeRunsTest(SimulatorTest):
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
