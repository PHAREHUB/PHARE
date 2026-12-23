import os

import numpy as np

import pyphare.pharein as ph
from pyphare.core import phare_utilities as phut
from pyphare.pharesee.hierarchy import hierarchy_from
from pyphare.simulator.simulator import Simulator
from tests.diagnostic import all_timestamps
from tests.simulator.test_initialization import InitializationTest


class MHDInitializationTest(InitializationTest):
    def getHierarchy(
        self,
        ndim,
        _interp_order,
        qty,
        refinement_boxes=None,
        density=None,
        time_step_nbr=1,
        time_step=0.001,
        smallest_patch_size=None,
        largest_patch_size=10,
        cells=120,
        dl=0.1,
        hall=False,
        extra_diag_options=None,
        timestamps=None,
        diag_outputs="",
        max_mhd_level=1,
        **kwargs,
    ):
        # the shared hybrid+MHD base passes this positionally: an MHD-only run
        # has no interp order, so it is accepted and deliberately unused --
        # forwarding it would override pharein's derivation from model_options
        # and select the coupled hybrid+MHD module.
        if refinement_boxes is None:
            refinement_boxes = {}
        if smallest_patch_size is None:
            from pyphare.pharein.simulation import check_patch_size

            _, smallest_patch_size = check_patch_size(
                ndim, interp_order=None, cells=cells
            )

        # ----------------------------------------------------------------------
        # simulation setup and running
        # ----------------------------------------------------------------------
        base_diag_dir = "phare_outputs/init_mhd"
        base_diag_dir = (
            os.path.join(base_diag_dir, diag_outputs) if diag_outputs else base_diag_dir
        )
        extra_diag_options = extra_diag_options or dict()
        extra_diag_options["dir"] = base_diag_dir
        extra_diag_options["mode"] = "overwrite"
        sim = self.simulation(
            smallest_patch_size=smallest_patch_size,
            largest_patch_size=largest_patch_size,
            time_step_nbr=time_step_nbr,
            time_step=time_step,
            cells=phut.np_array_ify(cells, ndim),
            dl=phut.np_array_ify(dl, ndim),
            refinement_boxes=refinement_boxes,
            diag_options={"format": "phareh5", "options": extra_diag_options},
            strict=True,
            nesting_buffer=1,
            hyper_mode="spatial",
            eta=0.0,
            nu=0.0,
            gamma=5.0 / 3.0,
            reconstruction="Linear",
            limiter="VanLeer",
            riemann="Rusanov",
            mhd_timestepper="TVDRK2",
            hall=hall,
            model_options=["MHDModel"],
            max_mhd_level=max_mhd_level,
        )
        diag_outputs = sim.diag_options["options"]["dir"]
        L = sim.simulation_domain()

        def _density(*xyz):
            hL = np.array(sim.simulation_domain()) / 2
            return 0.3 + np.exp(
                sum([-((xyz[i] - hL[i]) ** 2) for i in range(len(xyz))])
            )

        def bx(*xyz):
            return 1.0

        def by(*xyz):
            return np.asarray(
                [0.1 * np.cos(2 * np.pi * xyz[i] / L[i]) for i in range(len(xyz))]
            ).prod(axis=0)

        def bz(*xyz):
            return np.asarray(
                [0.1 * np.cos(2 * np.pi * xyz[i] / L[i]) for i in range(len(xyz))]
            ).prod(axis=0)

        def vx(*xyz):
            return np.asarray(
                [0.1 * np.cos(2 * np.pi * xyz[i] / L[i]) for i in range(len(xyz))]
            ).prod(axis=0)

        def vy(*xyz):
            return np.asarray(
                [0.1 * np.cos(2 * np.pi * xyz[i] / L[i]) for i in range(len(xyz))]
            ).prod(axis=0)

        def vz(*xyz):
            return np.asarray(
                [0.1 * np.cos(2 * np.pi * xyz[i] / L[i]) for i in range(len(xyz))]
            ).prod(axis=0)

        def p(*xyz):
            return 1.0

        ph.MHDModel(
            density=density or _density, vx=vx, vy=vy, vz=vz, bx=bx, by=by, bz=bz, p=p
        )

        if timestamps is None:
            timestamps = all_timestamps(ph.global_vars.sim)

        ph.ElectromagDiagnostics(quantity="B", write_timestamps=timestamps)

        for quantity in ["rho", "V", "P"]:
            ph.MHDDiagnostics(quantity=quantity, write_timestamps=timestamps)

        Simulator(sim).initialize().reset()

        eb_hier = None
        if qty in ["b", "eb", "fields"]:
            eb_hier = hierarchy_from(
                h5_filename=diag_outputs + "/EM_B.h5", hier=eb_hier
            )
        if qty in ["e", "b", "eb"]:
            return eb_hier

        if qty == "mhd":
            mhd_hier = None
            for quantity in ["rho", "V", "P"]:
                mhd_hier = hierarchy_from(
                    h5_filename=diag_outputs + f"/mhd_{quantity}.h5", hier=mhd_hier
                )
            return mhd_hier

        if qty == "moments" or qty == "fields":
            mom_hier = hierarchy_from(
                h5_filename=diag_outputs + "/ions_charge_density.h5", hier=eb_hier
            )
            mom_hier = hierarchy_from(
                h5_filename=diag_outputs + "/ions_bulkVelocity.h5", hier=mom_hier
            )
            return mom_hier

    def _test_primitives_are_as_provided_by_user(self, dim, **kwargs):
        """rho, V and P dumped at t=0 are the user's profiles at the cell centres.

        The init samples rho, rho*V, B and Etot (composed from the user's profiles) at their
        own nodes, so rho and V = (rho*V)/rho come back to round-off. P is computed from Etot
        with B projected from its faces to the cell centre, a second-order average: P differs
        from the user's p by (gamma - 1)/2 * (|B|^2 - |B projected|^2), which is the tolerance.
        """
        hier = self.getHierarchy(
            dim,
            None,
            qty="mhd",
            diag_outputs=f"test_primitives/{dim}/{self.ddt_test_id()}",
            **kwargs,
        )

        sim = ph.global_vars.sim
        model = sim.model.model_dict
        dl = np.asarray(sim.dl)

        def projected_b2(*xyz):
            # each component along its primal direction (if that direction is resolved) is the
            # mean of its two faces around the cell centre
            b2 = 0.0
            for d, component in enumerate(["bx", "by", "bz"]):
                b = model[component]
                if d < dim:
                    lo, hi = list(xyz), list(xyz)
                    lo[d] = xyz[d] - 0.5 * dl[d]
                    hi[d] = xyz[d] + 0.5 * dl[d]
                    b2 = b2 + (0.5 * (b(*lo) + b(*hi))) ** 2
                else:
                    b2 = b2 + b(*xyz) ** 2
            return b2

        def exact_b2(*xyz):
            return sum(model[c](*xyz) ** 2 for c in ["bx", "by", "bz"])

        def on(pd, fn):
            interior = tuple(slice(g, -g) if g else slice(None) for g in pd.ghosts_nbr)
            mesh = [m[interior] for m in pd.meshgrid()]
            xyz = [m.flatten() for m in mesh]
            expected = np.broadcast_to(fn(*xyz), xyz[0].shape).reshape(mesh[0].shape)
            return pd.dataset[:][interior], expected

        projection_error = 0.0
        max_p_error = 0.0
        for patch in hier.level(0).patches:
            pds = patch.patch_datas
            computed, expected = on(pds["mhdRho"], model["density"])
            phut.assert_fp_any_all_close(computed, expected, atol=1e-14)
            for c in ["x", "y", "z"]:
                computed, expected = on(pds[f"mhdV{c}"], model[f"v{c}"])
                phut.assert_fp_any_all_close(computed, expected, atol=1e-14)

            computed, expected = on(pds["mhdP"], model["p"])
            _, b2 = on(pds["mhdP"], exact_b2)
            _, b2_projected = on(pds["mhdP"], projected_b2)
            projection_error = max(
                projection_error,
                np.max(0.5 * (sim.gamma - 1.0) * np.abs(b2 - b2_projected)),
            )
            max_p_error = max(max_p_error, np.max(np.abs(computed - expected)))
            p_atol = phut.any_fp_tol(computed, expected, atol=1e-13)["atol"]

        self.assertLessEqual(max_p_error, projection_error + p_atol)
