import unittest

import numpy as np
from ddt import data, ddt, unpack

import pyphare.pharein as ph
from pyphare.core import box as boxm
from pyphare.core.box import nDBox
from pyphare.pharesee.hierarchy import hierarchy_from
from tests.simulator.initialize.test_init_mhd import MHDInitializationTest
from tests.simulator.test_initialization import _curl_of_edge_sampled, _domain

ph.NO_GUI()

cells = 30
dl = 0.1
nbr_levels = 3


def refinement_boxes(ndim):
    return {"L0": {"B0": nDBox(ndim, 8, 21)}, "L1": {"B0": nDBox(ndim, 22, 37)}}


def density_fn(ndim):
    k = 2 * np.pi / (cells * dl)
    trig = (np.cos, np.sin, np.cos)

    def density(*xyz):
        return 1.0 + 0.5 * np.prod([trig[i](k * xyz[i]) for i in range(ndim)], axis=0)

    return density


def covered_cells(box, finer_patches):
    grown = boxm.grow(box, [1] * box.ndim)
    covered = np.zeros(grown.shape, dtype=bool)
    for patch in finer_patches:
        overlap = boxm.coarsen(patch.box, 2) * grown
        if overlap is not None:
            boxm.DataSelector(covered)[boxm.amr_to_local(overlap, grown)] = True
    return covered


def uncovered(covered, shape):
    mask = covered
    for d, n in enumerate(shape):
        if n == covered.shape[d] - 1:
            mask = np.take(mask, range(n), axis=d) | np.take(
                mask, range(1, n + 1), axis=d
            )
        else:
            mask = np.take(mask, range(1, n + 1), axis=d)
    return ~mask


@ddt
class MHDLevelInitTest(MHDInitializationTest):
    def _assert_uncovered_close(self, pd, expected, covered, atol, label):
        actual = _domain(pd).astype(np.float64)
        expected = _domain(pd, np.zeros(pd.dataset.shape) + expected)
        keep = uncovered(covered, actual.shape)
        err = np.max(np.abs(actual - expected)[keep], initial=0.0)
        print(f"{label} max err {err:.3e} (atol {atol:.3e})")
        self.assertLess(err, atol, label)

    @data((1, False), (2, False), (2, True), (3, False), (3, True))
    @unpack
    def test_levels_hold_initial_condition(self, ndim, vecpot):
        print(f"\n{self._testMethodName} {ndim}d vecpot={vecpot}")
        b_hier = self.getHierarchy(
            ndim,
            None,
            qty="b",
            refinement_boxes=refinement_boxes(ndim),
            density=density_fn(ndim),
            cells=cells,
            dl=dl,
            max_mhd_level=nbr_levels,
            vecpot=vecpot,
            mhd_quantities=("rho", "rhoV", "Etot"),
            diag_outputs=f"mhd_level_init/{ndim}/{self.ddt_test_id()}",
        )
        sim = ph.global_vars.sim
        model = sim.model
        diag_dir = sim.diag_options["options"]["dir"]
        rho_hier = hierarchy_from(h5_filename=diag_dir + "/mhd_rho.h5")

        rho_levels = rho_hier.levels()
        b_levels = b_hier.levels()
        self.assertEqual(sorted(rho_levels.keys()), list(range(nbr_levels)))

        density = model.model_dict["density"]
        for ilvl, level in rho_levels.items():
            finer = rho_levels[ilvl + 1].patches if ilvl + 1 in rho_levels else []
            for ip, patch in enumerate(level.patches):
                covered = covered_cells(patch.box, finer)
                (pd,) = patch.patch_datas.values()
                eps = np.finfo(pd.dataset.dtype).eps
                expected = density(*pd.meshgrid())
                atol = max(1e-14, 4 * eps * np.max(np.abs(expected)))
                self._assert_uncovered_close(
                    pd, expected, covered, atol, f"L{ilvl} p{ip} rho"
                )

        for ilvl, level in b_levels.items():
            finer = b_levels[ilvl + 1].patches if ilvl + 1 in b_levels else []
            m = 2 ** (sim.max_nbr_levels - 1 - ilvl)
            for ip, patch in enumerate(level.patches):
                covered = covered_cells(patch.box, finer)
                if vecpot:
                    expected = self._vecpot_B(patch, model, m)
                else:
                    expected = {
                        f"B{c}": model.model_dict[f"b{c}"](
                            *patch.patch_datas[f"B{c}"].meshgrid()
                        )
                        for c in "xyz"
                    }
                for name, values in expected.items():
                    pd = patch.patch_datas[name]
                    eps = np.finfo(pd.dataset.dtype).eps
                    b_max = np.max(np.abs(values))
                    atol = max(1e-14, 4 * eps * b_max)
                    if vecpot:
                        a_max = self._a_max(patch, model)
                        atol = max(atol, 1e-13 * a_max / min(pd.dl))
                    self._assert_uncovered_close(
                        pd, values, covered, atol, f"L{ilvl} p{ip} {name}"
                    )

    def _vecpot_B(self, patch, model, m):
        curl = _curl_of_edge_sampled(patch, model.model_dict["vector_potential"], m)
        direct = model.model_dict["direct_b"]
        if "z" in direct:
            curl["Bz"] = direct["z"](*patch.patch_datas["Bz"].meshgrid())
        return curl

    def _a_max(self, patch, model):
        mesh = patch.patch_datas["Bx"].meshgrid()
        return max(
            np.max(np.abs(fn(*mesh)))
            for fn in model.model_dict["vector_potential"].values()
        )


if __name__ == "__main__":
    unittest.main()
