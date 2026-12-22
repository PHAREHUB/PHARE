"""Unit tests of ``pharesee.amr.recipes`` (derived quantities served by Run), on synthetic data.

Analytic fields on random valid AMR layouts (``testing.make_amr``) behind an in-memory
backend that counts reads (``testing.FakeBackend``): no file, no build needed.
"""

import os
import unittest
from types import SimpleNamespace

import numpy as np

from pyphare.pharesee.amr import recipes
from pyphare.pharesee.amr.field import AMRField, ScalarField, VectorField
from pyphare.pharesee.amr.geometry import GeometryCache
from pyphare.pharesee.amr.ops.deriv import one_sided_mask
from pyphare_tests.test_pharesee.amr.testing import FakeBackend, fill, make_amr

os.environ.setdefault("PHARESEE_CACHE", "0")


def _backend(dim, funcs, names, nlevels=3, seed=4, periodic=True, **kw):
    hier = make_amr(dim, nlevels, seed, periodic=periodic, **kw)
    return FakeBackend(fill(hier, funcs, names=names))


def _vector_backend(dim, fx, fy, fz, **kw):
    return _backend(dim, {"x": fx, "y": fy, "z": fz}, None, **kw)


class Opener:
    """The ``opener`` Run gives to recipes, over fake backends; records every call."""

    def __init__(self, backends):
        self.backends = backends
        self.calls = []
        self.cache = GeometryCache()

    def __call__(self, stem, times, extent, **kw):
        self.calls.append((stem, times, extent, dict(kw)))
        kw.pop("derived", None)  # fake backends compute nothing
        kw.pop("names", None)
        return AMRField.from_backend(self.backends[stem], times=times, extent=extent,
                                     cache=self.cache, **kw)


def _nodes(field):
    """{(level, lower, upper): {component: patch array}} of a single-time field."""
    out = {}
    snap = field.snapshot()
    for ld in snap.levels:
        g = ld.geom
        for slot in range(g.npatch):
            key = (g.level, tuple(g.lower[slot]), tuple(g.upper[slot]))
            out[key] = {n: np.array(g.view(ld.buffer(n), slot)) for n in ld.names}
    return out


class CurrentRecipeTest(unittest.TestCase):
    def test_curl_of_linear_field_is_exact_and_labelled(self):
        # B = (0, a x, -b y): J = curl B = (-b, 0, a) at every node, including patch faces
        a, b = 1.5, 0.25
        be = _vector_backend(2, lambda x, y: 0 * x, lambda x, y: a * x, lambda x, y: -b * y,
                             periodic=False)
        op = Opener({"EM_B": be})
        J = recipes.evaluate(recipes.RECIPES["J"], op, 0.0, None, be.meta().dl0,
                             {"EM_B": "vtkhdf"})
        self.assertIsInstance(J, VectorField)
        self.assertEqual((J.quantity, J.stencil), ("J", "node"))
        for comps in _nodes(J).values():
            np.testing.assert_allclose(comps["x"], -b, rtol=1e-12, atol=1e-12)
            np.testing.assert_allclose(comps["y"], 0.0, atol=1e-12)
            np.testing.assert_allclose(comps["z"], a, rtol=1e-12)


class DivergenceRecipeTest(unittest.TestCase):
    def test_divergence_of_linear_field(self):
        # div (2x, 3y, z) in 2D = 5 everywhere (z does not vary along a missing axis)
        be = _vector_backend(2, lambda x, y: 2 * x, lambda x, y: 3 * y, lambda x, y: x,
                             periodic=False)
        d = recipes.evaluate(recipes.RECIPES["divB"], Opener({"EM_B": be}), 0.0, None,
                             be.meta().dl0, {"EM_B": "vtkhdf"}, mask_faces=False)
        self.assertIsInstance(d, ScalarField)
        self.assertEqual((d.quantity, d.stencil), ("divB", "node"))
        for comps in _nodes(d).values():
            np.testing.assert_allclose(comps["value"], 5.0, rtol=1e-12)

    def test_mask_faces_default_is_true_on_both_formats(self):
        """One-sided nodes are NaN by default on both formats: a vtkhdf file cannot give
        divB there, and the ghost cells of an h5 file hold large divB at coarse-fine faces."""
        be = _vector_backend(2, lambda x, y: 2 * x, lambda x, y: 3 * y, lambda x, y: x,
                             periodic=False, nlevels=2)
        d = recipes.evaluate(recipes.RECIPES["divB"], Opener({"EM_B": be}), 0.0, None,
                             be.meta().dl0, {"EM_B": "vtkhdf"})
        masked = 0
        for ld in d.snapshot().levels:
            mask = one_sided_mask(ld.geom)
            v = ld.buffer("value")
            np.testing.assert_array_equal(np.isnan(v), mask)
            np.testing.assert_allclose(v[~mask], 5.0, rtol=1e-12)
            masked += int(mask.sum())
        self.assertGreater(masked, 0)
        # what the reductions do on the masked field (documented in Run.GetDivB)
        self.assertTrue(np.isnan(d.mean()))
        self.assertAlmostEqual(float(d.max()), 5.0, places=10)  # min/max ignore the masked nodes
        self.assertAlmostEqual(float(d.min()), 5.0, places=10)
        self.assertAlmostEqual(float(d.global_max("value")), 5.0, places=10)
        op = Opener({"EM_B": _backend(2, lambda x, y: x + y, None)})
        dh = recipes.evaluate(recipes.RECIPES["divB"], op, 0.0, None, be.meta().dl0,
                              {"EM_B": "h5"})
        self.assertEqual(op.calls[0][3]["derived"], "divB_yee")  # h5: Yee values
        self.assertEqual((dh.quantity, dh.stencil), ("divB", "node"))  # Yee divB at nodes


class PressureRecipeTest(unittest.TestCase):
    def _sim(self, Te):
        return lambda: SimpleNamespace(electrons=SimpleNamespace(
            closure=SimpleNamespace(Te=Te)))

    def test_pe_is_ni_times_te(self):
        be = _backend(2, lambda x, y: 1 + x * y, None)
        Pe = recipes.evaluate(recipes.RECIPES["Pe"], Opener({"ions_charge_density": be}),
                              0.0, None, be.meta().dl0, {"ions_charge_density": "h5"},
                              self._sim(0.12))
        self.assertEqual(Pe.quantity, "Pe")
        src = _nodes(AMRField.from_backend(be))
        for key, comps in _nodes(Pe).items():
            np.testing.assert_array_equal(comps["value"], src[key]["value"] * 0.12)


def _mean(a, xn, yn):
    """Trapezoid mean of ``a`` over the rectangle spanned by ``xn, yn`` (the gauge)."""
    from scipy.integrate import trapezoid

    return trapezoid(trapezoid(a, yn, axis=1), xn) / ((xn[-1] - xn[0]) * (yn[-1] - yn[0]))


def _zero_mean(a, xn, yn):
    return a - _mean(a, xn, yn)


def _periodic_grid(lx=6.0, ly=4.0, nx=96, ny=64):
    xn, yn = np.linspace(0, lx, nx + 1), np.linspace(0, ly, ny + 1)
    return xn, yn, *np.meshgrid(xn, yn, indexing="ij")


def _modes(X, Y, lx, ly, b0x=0.0, b0y=0.0):
    """(Az, Bx, By): two periodic modes + the mean field (b0x, b0y), Bx = dAz/dy,
    By = -dAz/dx."""
    kx, ky = 2 * np.pi / lx, 2 * np.pi / ly
    az = (np.sin(kx * X) * np.cos(2 * ky * Y) + 0.5 * np.cos(3 * kx * X + ky * Y)
          + b0x * Y - b0y * X)
    bx = (-2 * ky * np.sin(kx * X) * np.sin(2 * ky * Y) - 0.5 * ky * np.sin(3 * kx * X + ky * Y)
          + b0x)
    by = -(kx * np.cos(kx * X) * np.cos(2 * ky * Y) - 1.5 * kx * np.sin(3 * kx * X + ky * Y)) + b0y
    return az, bx, by


def _curl_free(X, Y, lx, ly, a=0.2):
    """grad(phi), phi periodic: adds divB = lap(phi) != 0 and no curl."""
    kx, ky = 2 * np.pi / lx, 2 * np.pi / ly
    return (-a * kx * np.sin(kx * X) * np.sin(ky * Y), a * ky * np.cos(kx * X) * np.cos(ky * Y))


class VectorPotentialZTest(unittest.TestCase):
    """``vector_potential_z`` on plain numpy grids (no AMR)."""

    def test_fft_is_exact_on_periodic_modes_with_mean_field(self):
        xn, yn, X, Y = _periodic_grid()
        for b0 in ((0.0, 0.0), (0.3, -0.2)):
            az, bx, by = _modes(X, Y, 6.0, 4.0, *b0)
            for method in ("FFT", "fft", "Fft"):
                Az = recipes.vector_potential_z(bx, by, xn, yn, method)
                np.testing.assert_allclose(Az, _zero_mean(az, xn, yn), atol=1e-12)

    def test_fft_drops_the_curl_free_part_trapezoid_does_not(self):
        xn, yn, X, Y = _periodic_grid()
        az, bx, by = _modes(X, Y, 6.0, 4.0, 0.3, -0.2)
        gx, gy = _curl_free(X, Y, 6.0, 4.0)
        ref = _zero_mean(az, xn, yn)
        fft = recipes.vector_potential_z(bx + gx, by + gy, xn, yn, "FFT")
        trap = recipes.vector_potential_z(bx + gx, by + gy, xn, yn, "trapezoid")
        np.testing.assert_allclose(fft, ref, atol=1e-12)
        self.assertGreater(np.abs(trap - ref).max(), 0.1)

    def test_trapezoid_is_masters_integration_with_zero_mean(self):
        from scipy.integrate import cumulative_trapezoid

        xn, yn, X, Y = _periodic_grid(nx=40, ny=30)
        _, bx, by = _modes(X, Y, 6.0, 4.0, 0.3, -0.2)
        master = (cumulative_trapezoid(bx, yn, axis=1, initial=0)
                  - cumulative_trapezoid(by[:, 0], xn, initial=0)[:, None])
        for method in ("trapezoid", "Trapezoid", "TRAPEZOID"):
            Az = recipes.vector_potential_z(bx, by, xn, yn, method)
            np.testing.assert_allclose(Az, _zero_mean(master, xn, yn), atol=1e-12)

    def test_zero_mean_gauge_and_periodic_ends(self):
        xn, yn, X, Y = _periodic_grid()
        _, bx, by = _modes(X, Y, 6.0, 4.0)
        for method in ("FFT", "trapezoid"):
            Az = recipes.vector_potential_z(bx, by, xn, yn, method)
            self.assertEqual(Az.shape, (xn.size, yn.size))
            self.assertEqual(Az.dtype, np.float64)
            self.assertLess(abs(_mean(Az, xn, yn)), 1e-13)
        # no mean field: the FFT Az is periodic, the last node equal to the first one (up to
        # the rounding of the computed mean field, ~1e-17)
        Az = recipes.vector_potential_z(bx, by, xn, yn, "FFT")
        np.testing.assert_allclose(Az[-1, :], Az[0, :], rtol=0, atol=1e-14)
        np.testing.assert_allclose(Az[:, -1], Az[:, 0], rtol=0, atol=1e-14)

    def test_errors(self):
        xn, yn, X, Y = _periodic_grid(nx=16, ny=8)
        _, bx, by = _modes(X, Y, 6.0, 4.0)
        for bad in ("spline", "", None, 3):
            with self.assertRaisesRegex(ValueError, "can only be one of"):
                recipes.vector_potential_z(bx, by, xn, yn, bad)
        with self.assertRaisesRegex(ValueError, "shape"):
            recipes.vector_potential_z(bx[:-1], by[:-1], xn, yn)
        xs = xn.copy()
        xs[3] += 0.01
        with self.assertRaisesRegex(ValueError, "uniform"):
            recipes.vector_potential_z(bx, by, xs, yn, "FFT")
        recipes.vector_potential_z(bx, by, xs, yn, "trapezoid")  # any grid

    def test_method_names_and_periodicity(self):
        self.assertEqual(recipes.VECTOR_POTENTIAL_METHODS, ("trapezoid", "FFT"))
        self.assertEqual(recipes.vector_potential_method("fft"), "FFT")
        self.assertEqual(recipes.vector_potential_method("Trapezoid"), "trapezoid")
        check = recipes.check_vector_potential_periodicity
        self.assertEqual(check("fft", [True, True]), "FFT")
        self.assertEqual(check("trapezoid", [False, False]), "trapezoid")
        self.assertEqual(check("FFT", np.array([1, 1])), "FFT")
        for per in ([True, False], [False, True], [False, False]):
            with self.assertRaisesRegex(ValueError, "periodic in every direction"):
                check("FFT", per)


class VectorPotentialZOfFieldTest(unittest.TestCase):
    def test_az_of_uniform_by_and_linear_bx(self):
        # Az = -int_0^x By(x', 0) dx' + int_0^y Bx dy' = -c x + y^2 / 2  (trapezoids exact),
        # minus its mean
        c = 0.7
        be = _vector_backend(2, lambda x, y: y, lambda x, y: c + 0 * x, lambda x, y: 0 * x,
                             nlevels=3, seed=2)
        B = AMRField.from_backend(be)
        Az, (xn, yn) = recipes.vector_potential_z_of_field(B)
        X, Y = np.meshgrid(xn, yn, indexing="ij")
        np.testing.assert_allclose(Az, _zero_mean(-c * X + Y**2 / 2, xn, yn), atol=1e-12)
        # the finest level's grid (3 levels, ratio 2), as master's merged finest data
        np.testing.assert_allclose(np.diff(xn), be.meta().dl0[0] / 4)
        self.assertEqual(max(lvl for (_, lvl, _) in be.requests), 2)

    def test_az_on_given_grid_interpolates_linearly(self):
        be = _vector_backend(2, lambda x, y: y, lambda x, y: 0.5 + 0 * x, lambda x, y: 0 * x)
        B = AMRField.from_backend(be)
        xn = np.linspace(0, 9.0, 31)
        yn = np.linspace(0, 7.5, 17)
        Az, (gx, _) = recipes.vector_potential_z_of_field(B, interp="bilinear", xn=xn, yn=yn)
        X, Y = np.meshgrid(xn, yn, indexing="ij")
        np.testing.assert_array_equal(gx, xn)
        np.testing.assert_allclose(Az, _zero_mean(-0.5 * X + Y**2 / 2, xn, yn), atol=1e-12)

    def test_az_needs_2d(self):
        be = _vector_backend(1, lambda x: x, lambda x: x, lambda x: x)
        with self.assertRaisesRegex(ValueError, "2D"):
            recipes.vector_potential_z_of_field(AMRField.from_backend(be))

    def _periodic_modes_field(self, nlevels=3, seed=2):
        """B of ``_modes`` (mean field 0.3, -0.2) on a periodic AMR layout, its domain."""
        hier = make_amr(2, nlevels, seed, periodic=True)
        lx, ly = (float(v) for v in np.asarray(hier.domain))

        def comp(i):
            return lambda x, y: _modes(x, y, lx, ly, 0.3, -0.2)[i]

        be = FakeBackend(fill(hier, {"x": comp(1), "y": comp(2), "z": lambda x, y: 0 * x}))
        return AMRField.from_backend(be), lx, ly

    def test_fft_on_amr_field(self):
        """FFT on the finest node grid: exact up to finest()'s fill of the nodes no finest
        patch holds (cubic, from coarser levels). Measured: 9.6e-4 x max|Az| (trapezoid:
        7.0e-3)."""
        B, lx, ly = self._periodic_modes_field()
        Az, (xn, yn) = recipes.vector_potential_z_of_field(B, method="fft")
        X, Y = np.meshgrid(xn, yn, indexing="ij")
        ref = _zero_mean(_modes(X, Y, lx, ly, 0.3, -0.2)[0], xn, yn)
        err = np.abs(Az - ref).max() / np.abs(ref).max()
        self.assertLess(err, 4e-3)
        self.assertLess(abs(_mean(Az, xn, yn)), 1e-12)
        trap, _ = recipes.vector_potential_z_of_field(B, method="trapezoid")
        self.assertLess(err, np.abs(trap - ref).max() / np.abs(ref).max())

    def test_fft_on_given_grid_interpolates_az(self):
        """Given xn, yn (a sub-region here): Az is solved on the whole finest grid, then
        interpolated; it is the whole-domain Az at those points, gauge included."""
        B, lx, ly = self._periodic_modes_field()
        full, (gx, gy) = recipes.vector_potential_z_of_field(B, method="FFT")
        xn, yn = gx[5:40:3], gy[7:30:2]  # finest nodes: nothing to interpolate
        for interp in ("nearest", "bilinear"):
            Az, (ox, oy) = recipes.vector_potential_z_of_field(B, interp=interp, xn=xn, yn=yn,
                                                               method="FFT")
            np.testing.assert_array_equal(ox, xn)
            np.testing.assert_array_equal(oy, yn)
            np.testing.assert_allclose(Az, full[5:40:3, 7:30:2], atol=1e-12)
        # between nodes: linear interpolation of Az, close to the analytic Az (measured
        # 9.3e-4 x max|Az|)
        xm, ym = 0.5 * (gx[5:40:3] + gx[6:41:3]), 0.5 * (gy[7:30:2] + gy[8:31:2])
        Az, _ = recipes.vector_potential_z_of_field(B, interp="bilinear", xn=xm, yn=ym,
                                                    method="FFT")
        X, Y = np.meshgrid(xm, ym, indexing="ij")
        X0, Y0 = np.meshgrid(gx, gy, indexing="ij")
        offset = _mean(_modes(X0, Y0, lx, ly, 0.3, -0.2)[0], gx, gy)
        ref = _modes(X, Y, lx, ly, 0.3, -0.2)[0] - offset
        self.assertLess(np.abs(Az - ref).max() / np.abs(ref).max(), 4e-3)

    def test_fft_needs_a_periodic_field(self):
        for periodic in (False, (True, False), (False, True)):
            be = _vector_backend(2, lambda x, y: y, lambda x, y: 0.5 + 0 * x,
                                 lambda x, y: 0 * x, periodic=periodic)
            B = AMRField.from_backend(be)
            for method in ("FFT", "fft"):
                with self.assertRaisesRegex(ValueError, "periodic in every direction"):
                    recipes.vector_potential_z_of_field(B, method=method)
            recipes.vector_potential_z_of_field(B, method="trapezoid")  # any boundary

    def test_unknown_method(self):
        be = _vector_backend(2, lambda x, y: y, lambda x, y: 0.5 + 0 * x, lambda x, y: 0 * x)
        with self.assertRaisesRegex(ValueError, "can only be one of"):
            recipes.vector_potential_z_of_field(AMRField.from_backend(be), method="spline")


class RegistryTest(unittest.TestCase):
    def test_registry_names_inputs_and_halos(self):
        R = recipes.RECIPES
        self.assertEqual(set(R), {"J", "J_yee", "divB", "Pe", "Az"})
        self.assertEqual((R["J"].inputs, R["J"].halo), (("EM_B",), 1))
        self.assertEqual((R["divB"].inputs, R["divB"].halo), (("EM_B",), 1))
        self.assertEqual(R["J_yee"].halo, 0)
        self.assertEqual(R["Pe"].inputs, ("ions_charge_density",))

    def test_multi_time_curl_keeps_caller_order(self):
        hier = make_amr(2, 2, 3, periodic=False)  # t*y is not periodic
        data = {t: fill(hier, {"x": lambda x, y, t=t: t * y, "y": lambda x, y: 0 * x,
                               "z": lambda x, y: 0 * x}, time=t) for t in (0.0, 1.0, 2.0)}
        be = FakeBackend(data)
        J = recipes.evaluate(recipes.RECIPES["J"], Opener({"EM_B": be}), [2.0, 0.0], None,
                             be.meta().dl0, {"EM_B": "vtkhdf"})
        np.testing.assert_array_equal(J.times(), [2.0, 0.0])
        # Jz = -dBx/dy = -t
        for t in (2.0, 0.0):
            for ld in J.snapshot(t).levels:
                np.testing.assert_allclose(ld.buffer("z"), -t, atol=1e-12)


if __name__ == "__main__":
    unittest.main()
