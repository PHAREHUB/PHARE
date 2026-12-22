import unittest

import numpy as np
from ddt import data, ddt, unpack

import pyphare.pharein as ph
from pyphare.core import box as boxm
from pyphare.core.box import nDBox
from pyphare.pharesee.geometry import hierarchy_overlaps
from pyphare.pharesee.hierarchy import hierarchy_from
from tests.simulator.initialize.test_init_mhd import MHDInitializationTest
from tests.simulator.test_initialization import (
    _curl_of_edge_sampled,
    _divB_domain,
    _domain,
    vector_potential_init,
)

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


magnetic_cases = (
    (1, "b"),
    (2, "b"),
    (2, "a"),
    (2, "a_bz"),
    (3, "b"),
    (3, "a"),
)
vecpot_cases = ((2, "a"), (2, "a_bz"), (3, "a"))


def magnetic_init(ndim, mode):
    if mode == "b":
        return None
    L = [cells * dl] * ndim
    if mode == "a_bz" or ndim == 3:
        return vector_potential_init(ndim, L)
    k = 2 * np.pi / np.asarray(L)

    def ax(x, y):
        return 0.05 * np.cos(k[0] * x) * np.sin(k[1] * y)

    def ay(x, y):
        return 0.05 * np.sin(2 * k[0] * x) * np.cos(k[1] * y)

    return dict(ax=ax, ay=ay, az=vector_potential_init(ndim, L)["az"])


tagged_on_rho = {
    "refinement": "tagging",
    "max_nbr_levels": nbr_levels,
    "tagging": {"method": "default", "quantities": {"rho": 0.4}},
}


def bump(u, sharpness):
    return np.exp(sharpness * (np.cos(2 * np.pi * u / (cells * dl)) - 1))


def curl_components(mode):
    return {"b": (), "a": ("Bx", "By", "Bz"), "a_bz": ("Bx", "By")}[mode]


def level_array(level, name, ndim, ilvl, n=cells):
    centerings = level.patches[0].patch_datas[name].centerings
    shape = [n * 2**ilvl + (c == "primal") for c in centerings]
    out = np.full(shape, np.nan)
    for patch in level.patches:
        values = _domain(patch.patch_datas[name]).astype(np.float64)
        lower = patch.box.lower
        out[tuple(slice(lower[d], lower[d] + values.shape[d]) for d in range(ndim))] = (
            values
        )
    return out, centerings


def mean_of_finer(fine, centerings):
    out = fine
    for d, centering in enumerate(centerings):
        if centering == "primal":
            out = np.take(out, range(0, out.shape[d], 2), axis=d)
        else:
            n = out.shape[d] // 2
            out = 0.5 * (
                np.take(out, range(0, 2 * n, 2), axis=d)
                + np.take(out, range(1, 2 * n, 2), axis=d)
            )
    return out


def cell_average(values, centerings):
    for d, centering in enumerate(centerings):
        if centering == "primal":
            n = values.shape[d] - 1
            values = 0.5 * (
                np.take(values, range(n), axis=d)
                + np.take(values, range(1, n + 1), axis=d)
            )
    return values


def conservative_pressure(hiers, ndim, ilvl, gamma, n=cells):
    def array(qty, name):
        return level_array(hiers[qty].level(ilvl), name, ndim, ilvl, n)

    rho, _ = array("rho", "mhdRho")
    etot, _ = array("Etot", "mhdEtot")
    kinetic = sum(array("rhoV", f"mhdRhoV{c}")[0] ** 2 for c in "xyz") / (2 * rho)
    magnetic = sum(0.5 * cell_average(*array("B", f"B{c}")) ** 2 for c in "xyz")
    return (gamma - 1) * (etot - kinetic - magnetic), np.nanmax(np.abs(etot))


def covered_by_finer(hier, ilvl, shape):
    covered = np.zeros(shape, dtype=bool)
    if ilvl + 1 in hier.levels():
        for patch in hier.level(ilvl + 1).patches:
            box = boxm.coarsen(patch.box, 2)
            covered[
                tuple(slice(lo, up + 1) for lo, up in zip(box.lower, box.upper))
            ] = True
    return covered


def cell_centres(ndim, ilvl):
    h = dl / 2**ilvl
    x = (np.arange(cells * 2**ilvl) + 0.5) * h
    return np.meshgrid(*([x] * ndim), indexing="ij")


def pressure_fn(ndim):
    k = 2 * np.pi / (cells * dl)

    def pressure(*xyz):
        return 1.0 + 0.3 * np.prod([np.sin(k * x + 0.5) for x in xyz], axis=0)

    return pressure


def curved_magnetic():
    k = 2 * np.pi / (cells * dl)

    def wave(offset, phase):
        def component(*xyz):
            return offset + 0.8 * np.prod([np.cos(k * x + phase) for x in xyz], axis=0)

        return component

    return dict(bx=wave(1.0, 0.0), by=wave(0.0, 1.0), bz=wave(0.5, 2.0))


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
            m = 2 ** (min(sim.max_mhd_level, sim.max_nbr_levels) - 1 - ilvl)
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

    def _run(self, ndim, magnetic, density=None, **kwargs):
        if "simulation_kwargs" not in kwargs:
            kwargs["refinement_boxes"] = refinement_boxes(ndim)
        b_hier = self.getHierarchy(
            ndim,
            None,
            qty="b",
            density=density or density_fn(ndim),
            cells=cells,
            dl=dl,
            max_mhd_level=nbr_levels,
            magnetic=magnetic,
            mhd_quantities=("rho", "rhoV", "Etot", "P"),
            diag_outputs=f"mhd_level_init/{ndim}/{self.ddt_test_id()}",
            **kwargs,
        )
        diag_dir = ph.global_vars.sim.diag_options["options"]["dir"]
        hiers = {"B": b_hier}
        for qty in ("rho", "rhoV", "Etot"):
            hiers[qty] = hierarchy_from(h5_filename=f"{diag_dir}/mhd_{qty}.h5")
        for hier in hiers.values():
            self.assertEqual(sorted(hier.levels().keys()), list(range(nbr_levels)))
        return hiers

    def _assert_mean(self, coarse, expected, rtol, scale, dtype, label):
        keep = np.isfinite(expected)
        self.assertTrue(np.any(keep), label)
        self.assertTrue(np.all(np.isfinite(coarse[keep])), label)
        scale = scale if scale is not None else np.max(np.abs(expected[keep]))
        atol = max(rtol, 4 * np.finfo(dtype).eps) * scale
        err = np.max(np.abs(coarse - expected)[keep])
        print(f"{label} coarse - mean of fine {err:.3e} ({atol:.3e})")
        self.assertLessEqual(err, atol, label)
        return keep

    def _assert_coarse_is_mean_of_fine(self, hiers, ndim, curl_names=()):
        compared = {}
        for qty, hier in hiers.items():
            if qty == "Etot":
                continue
            levels = hier.levels()
            for ilvl in range(nbr_levels - 1):
                for name in levels[ilvl].patches[0].patch_datas:
                    coarse, centerings = level_array(levels[ilvl], name, ndim, ilvl)
                    fine, _ = level_array(levels[ilvl + 1], name, ndim, ilvl + 1)
                    dtype = levels[ilvl].patches[0].patch_datas[name].dataset.dtype
                    rtol = 1e-12 if name in curl_names else 1e-13
                    compared[(ilvl, name)] = self._assert_mean(
                        coarse,
                        mean_of_finer(fine, centerings),
                        rtol,
                        None,
                        dtype,
                        f"L{ilvl} {name}",
                    )
        gamma = ph.global_vars.sim.gamma
        dtype = hiers["Etot"].level(0).patches[0].patch_datas["mhdEtot"].dataset.dtype
        for ilvl in range(nbr_levels - 1):
            coarse, scale = conservative_pressure(hiers, ndim, ilvl, gamma)
            fine, fine_scale = conservative_pressure(hiers, ndim, ilvl + 1, gamma)
            compared[(ilvl, "P")] = self._assert_mean(
                coarse,
                mean_of_finer(fine, ["dual"] * ndim),
                1e-13,
                max(scale, fine_scale),
                dtype,
                f"L{ilvl} P from Etot",
            )
        return compared

    def _assert_positive_pressure(self):
        diag_dir = ph.global_vars.sim.diag_options["options"]["dir"]
        levels = hierarchy_from(h5_filename=f"{diag_dir}/mhd_P.h5").levels()
        self.assertEqual(sorted(levels.keys()), list(range(nbr_levels)))
        for ilvl, level in levels.items():
            p_min = min(
                np.min(_domain(pd))
                for p in level.patches
                for pd in p.patch_datas.values()
            )
            print(f"L{ilvl} min P {p_min:.6e}")
            self.assertGreater(p_min, 0.0, f"L{ilvl}")

    def _assert_divB_round_off(self, b_hier, ndim):
        for ilvl, level in b_hier.levels().items():
            dtype = level.patches[0].patch_datas["Bx"].dataset.dtype
            for ip, patch in enumerate(level.patches):
                pds = [patch.patch_datas[f"B{c}"] for c in "xyz"]
                b_max = max(np.max(np.abs(_domain(pd))) for pd in pds)
                divB = np.max(np.abs(_divB_domain(patch))) * min(pds[0].dl)
                tol = max(1e-12, 4 * np.finfo(dtype).eps) * b_max
                print(f"L{ilvl} p{ip} max|divB| dx {divB:.3e} ({tol:.3e})")
                self.assertLessEqual(divB, tol, f"L{ilvl} p{ip}")

    def _assert_shared_faces_agree(self, b_hier, non_periodic=()):
        overlaps = hierarchy_overlaps(b_hier, 0)
        self.assertEqual(sorted(overlaps), list(range(nbr_levels)))
        for ilvl, level_overlaps in overlaps.items():
            for overlap in level_overlaps:
                box, offsets = overlap["box"], overlap["offset"]
                if any(o[d] for o in offsets for d in non_periodic):
                    continue
                values = [
                    boxm.select(
                        pd.dataset, boxm.amr_to_local(box, boxm.shift(pd.ghost_box, o))
                    )
                    for pd, o in zip(overlap["pdatas"], offsets)
                ]
                np.testing.assert_array_equal(*values, err_msg=f"L{ilvl} on {box}")

    @data(*magnetic_cases)
    @unpack
    def test_coarse_is_mean_of_fine(self, ndim, mode):
        print(f"\n{self._testMethodName} {ndim}d {mode}")
        hiers = self._run(ndim, magnetic_init(ndim, mode))
        self._assert_coarse_is_mean_of_fine(hiers, ndim, curl_components(mode))
        self._assert_positive_pressure()

    @data(*vecpot_cases)
    @unpack
    def test_divB_round_off_every_level(self, ndim, mode):
        print(f"\n{self._testMethodName} {ndim}d {mode}")
        self._assert_divB_round_off(
            self._run(ndim, magnetic_init(ndim, mode))["B"], ndim
        )

    @data(*magnetic_cases)
    @unpack
    def test_shared_faces_agree(self, ndim, mode):
        print(f"\n{self._testMethodName} {ndim}d {mode}")
        self._assert_shared_faces_agree(self._run(ndim, magnetic_init(ndim, mode))["B"])

    @data(2, 3)
    def test_pressure_is_prescribed_on_uncovered_cells(self, ndim):
        print(f"\n{self._testMethodName} {ndim}d")
        pressure = pressure_fn(ndim)
        hiers = self._run(ndim, curved_magnetic(), pressure=pressure)
        gamma = ph.global_vars.sim.gamma
        dtype = hiers["Etot"].level(0).patches[0].patch_datas["mhdEtot"].dataset.dtype
        for ilvl in range(nbr_levels):
            p_c, scale = conservative_pressure(hiers, ndim, ilvl, gamma)
            keep = np.isfinite(p_c) & ~covered_by_finer(hiers["rho"], ilvl, p_c.shape)
            self.assertTrue(np.any(keep), f"L{ilvl}")
            expected = pressure(*cell_centres(ndim, ilvl))
            atol = max(1e-12, 4 * np.finfo(dtype).eps) * scale
            err = np.max(np.abs(p_c - expected)[keep])
            print(f"L{ilvl} uncovered P from Etot - p {err:.3e} ({atol:.3e})")
            self.assertLessEqual(err, atol, f"L{ilvl}")

    def test_low_beta_curved_field(self):
        print(f"\n{self._testMethodName}")
        n, h, beta, p0 = 32, 0.1, 1e-3, 1.0
        centre = (-0.5, 1.6)
        lower, upper = (2, 8), (17, 23)

        def dipole(x, y):
            dx, dy = x - centre[0], y - centre[1]
            r2 = dx * dx + dy * dy
            r5 = r2 * r2 * np.sqrt(r2)
            return 3 * dx * dy / r5, (3 * dy * dy - r2) / r5

        fine = [
            (np.arange(2 * lo, 2 * up + 2) + 0.5) * h / 2
            for lo, up in zip(lower, upper)
        ]
        b2_max = np.max(sum(b**2 for b in dipole(*np.meshgrid(*fine, indexing="ij"))))
        moment = np.sqrt(2 * p0 / beta / b2_max)

        b_hier = self.getHierarchy(
            2,
            None,
            qty="b",
            refinement_boxes={"L0": {"B0": boxm.Box(lower, upper)}},
            density=lambda x, y: 1.0 + 0 * x,
            pressure=lambda x, y: p0 + 0 * x,
            magnetic=dict(
                bx=lambda x, y: moment * dipole(x, y)[0],
                by=lambda x, y: moment * dipole(x, y)[1],
                bz=lambda x, y: 0 * x,
            ),
            cells=n,
            dl=h,
            time_step=1e-8,
            largest_patch_size=16,
            max_mhd_level=2,
            mhd_quantities=("rho", "rhoV", "Etot"),
            diag_outputs=f"mhd_level_init/2/{self._testMethodName}",
            simulation_kwargs={
                "domain_boundaries": {
                    side: {"type": "open"}
                    for side in ("xlower", "xupper", "ylower", "yupper")
                }
            },
        )
        diag_dir = ph.global_vars.sim.diag_options["options"]["dir"]
        hiers = {"B": b_hier}
        for qty in ("rho", "rhoV", "Etot"):
            hiers[qty] = hierarchy_from(h5_filename=f"{diag_dir}/mhd_{qty}.h5")
        self.assertEqual(sorted(b_hier.levels().keys()), [0, 1])

        gamma = ph.global_vars.sim.gamma
        p_c = [conservative_pressure(hiers, 2, ilvl, gamma, n)[0] for ilvl in (0, 1)]
        for ilvl, p in enumerate(p_c):
            print(f"L{ilvl} min P from Etot {np.nanmin(p):.6e}")
            self.assertGreater(np.nanmin(p), 0.0, f"L{ilvl}")
        covered = covered_by_finer(hiers["rho"], 0, p_c[0].shape)
        mean_fine = mean_of_finer(p_c[1], ["dual", "dual"])
        ratio = np.min((p_c[0] / mean_fine)[covered])
        self.assertGreater(ratio, 0.99)

    def test_periodic_non_periodic_A(self):
        print(f"\n{self._testMethodName}")
        k = 2 * np.pi / (cells * dl)

        def az(x, y):
            return 0.5 * y + 0.1 * np.cos(k * x) * np.cos(k * y)

        def density(x, y):
            return density_fn(2)(x, y) + 2 * bump(x - cells * dl / 2, 2) * bump(y, 8)

        hiers = self._run(2, dict(az=az), density, simulation_kwargs=tagged_on_rho)
        upper = 2 * cells - 1
        self.assertTrue(
            any(p.box.upper[1] == upper for p in hiers["B"].level(1).patches)
        )
        self._assert_divB_round_off(hiers["B"], 2)
        compared = self._assert_coarse_is_mean_of_fine(hiers, 2, ("Bx", "By", "Bz"))
        self.assertTrue(np.any(compared[(0, "By")][:, -1]))
        self._assert_shared_faces_agree(hiers["B"])

    def test_level_touching_open_boundary(self):
        print(f"\n{self._testMethodName}")

        def density(x, y):
            return density_fn(2)(x, y) + 2 * bump(y - cells * dl / 2, 2) * bump(
                x - cells * dl, 8
            )

        open_x = {"xlower": {"type": "open"}, "xupper": {"type": "open"}}
        hiers = self._run(
            2,
            None,
            density,
            simulation_kwargs=tagged_on_rho | {"domain_boundaries": open_x},
        )
        upper = 2 * cells - 1
        self.assertTrue(
            any(p.box.upper[0] == upper for p in hiers["B"].level(1).patches)
        )
        for qty in ("rho", "B"):
            for ilvl, level in hiers[qty].levels().items():
                for ip, patch in enumerate(level.patches):
                    for name, pd in patch.patch_datas.items():
                        self.assertTrue(
                            np.all(np.isfinite(pd.dataset[:])),
                            f"L{ilvl} p{ip} {name}",
                        )
        compared = self._assert_coarse_is_mean_of_fine(hiers, 2)
        self.assertTrue(np.any(compared[(0, "Bx")][-1, :]))
        self._assert_shared_faces_agree(hiers["B"], non_periodic=(0,))

    def _vecpot_B(self, patch, model, m):
        curl = _curl_of_edge_sampled(
            patch,
            model.model_dict["vector_potential"],
            m,
            model.model_dict["vector_potential_given"],
        )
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
