"""Derived quantities served by ``Run`` on the new reader.

A ``Recipe`` says which files a derived quantity needs, how to compute it, and how far
around a requested box its stencil reaches:

    Recipe(name, inputs, kernel, halo)

name    the quantity name given to the result ("J", "divB", "Pe", ...)
inputs  file stems read ("EM_B", "ions_charge_density")
kernel  ``kernel(ctx, **options) -> result``; ``ctx`` (a ``RecipeContext``) opens the inputs
        lazily on the read box at the requested times
halo    nodes of every level the stencil needs beyond a node: with ``box=``, the read box
        is the user's box grown by ``halo * dl_0`` (level-0 mesh size) on every side, so
        that every level gets at least ``halo`` nodes of margin; the result's extent is
        then set back to the user's box. Nodes strictly inside the user's box get the
        same values as without ``box=``.

The registry ``RECIPES`` holds: ``J`` (node stencil, ``curl`` of node B), ``J_yee`` (h5
only: master's Yee stencil moved to nodes; the h5 default of ``GetJ``), ``divB`` (node
formula; on h5 the Yee divB averaged to nodes, equal to the node formula away from
coarse-fine faces; served by ``GetDivB(stencil="node")``, while ``stencil="yee"``, the 2D h5
default, is master's per-cell divB), ``Pe`` (Ni * Te, h5 only), ``Az`` (z component
of the vector potential, 2D, on the finest level's grid).

Derived quantities are computed when the getter is called (eager, in memory): pass ``box=``
to compute them on a region only. Their inputs are opened through ``Run``, which reuses a
whole-domain input field the caller still holds (e.g. ``GetJ`` after ``GetB(t).load()`` reads
nothing).
"""

from __future__ import annotations

import math
from collections.abc import Callable
from dataclasses import dataclass

import numpy as np

from .boxes import PhysBox
from .store import LevelData, Snapshot

VECTOR_NAMES = ("x", "y", "z")


@dataclass(frozen=True)
class Recipe:
    """A derived quantity (see the module docstring for the fields)."""

    name: str
    inputs: tuple
    kernel: Callable
    halo: int
    doc: str = ""


class RecipeContext:
    """What a recipe kernel may use.

    opener    : callable ``opener(stem, times, extent, **kw) -> AMRField`` (lazy, no field
                bytes read); ``kw`` are ``AMRField.from_backend`` keywords (derived, names,
                dtype, quantity, stencil)
    times     : the time(s) asked for (number or list of numbers)
    read_box  : PhysBox the inputs are opened on (the user's box widened), or None
    formats   : ``{stem: "h5" | "vtkhdf"}`` of the input files
    sim       : callable returning the simulation object, or None when the files have none
    """

    def __init__(self, opener, times, read_box, formats, sim=None):
        self.opener = opener
        self.times = times
        self.read_box = read_box
        self.formats = dict(formats)
        self._sim = sim

    def field(self, stem, **kw):
        """Input ``stem`` opened lazily at ``self.times`` on ``self.read_box``."""
        return self.opener(stem, self.times, self.read_box, **kw)

    def format(self, stem):
        """"h5" or "vtkhdf": the format of the input file ``stem``."""
        return self.formats[stem]

    def sim(self):
        """The simulation object of the run (ValueError when the files do not have one)."""
        if self._sim is None:
            raise ValueError("the files of this run carry no simulation parameters")
        return self._sim()


# --------------------------------------------------------------------------- helpers


def widen(box, halo, dl0):
    """``box`` (PhysBox) grown by ``halo * dl0[a]`` on both sides of every bounded axis.

    Unbounded sides stay unbounded; the result may stick out of the domain (selection
    clips it). None stays None.
    """
    if box is None or halo == 0:
        return box
    lo = tuple(v - halo * float(d) if math.isfinite(v) else v for v, d in zip(box.lo, dl0))
    hi = tuple(v + halo * float(d) if math.isfinite(v) else v for v, d in zip(box.hi, dl0))
    return PhysBox(lo, hi)


def relabel(field, quantity, stencil=None, extent=False):
    """Same data with another quantity name / stencil, and optionally another extent.

    extent : False keeps the extent; a PhysBox or None replaces it (shares every buffer).
    """
    snaps = field.snapshots()
    if extent is not False:
        snaps = [Snapshot(s.hier.with_extent(extent), s.levels) for s in snaps]
    kw = dict(quantity=quantity)
    if stencil is not None:
        kw["stencil"] = stencil
    return field._like(snaps, **kw)


def _per_time(field, func):
    """``[func(snapshot) for every time]``."""
    return [func(s) for s in field.snapshots()]


# the patches selected by the widened box are kept in the result (only the extent
# is set back to the user's box): they hold valid values and integrals/finest/plot follow the
# extent. Periodic wrap is not widened across the domain edge (PhysBox clips): nodes of a box
# touching x=0 on a periodic axis may use one-sided derivatives there.
def evaluate(recipe, opener, times, box, dl0, formats, sim=None, **options):
    """Run ``recipe`` at ``times`` on ``box`` (PhysBox or None) and return its result.

    The inputs are opened on ``widen(box, recipe.halo, dl0)``; a field result gets the
    user's ``box`` back as its extent. Raises what the kernel raises.
    """
    read_box = widen(box, recipe.halo, dl0)
    ctx = RecipeContext(opener, times, read_box, formats, sim)
    out = recipe.kernel(ctx, **options)
    if box is not None and hasattr(out, "snapshots"):
        out = relabel(out, out.quantity, extent=box)
    return out


# --------------------------------------------------------------------------- kernels


def _current_node(ctx):
    from .ops import deriv

    B = ctx.field("EM_B")
    return B._like(_per_time(B, deriv.curl), quantity="J", stencil="node")


def _current_yee(ctx):
    if ctx.format("EM_B") != "h5":
        raise ValueError(
            "GetJ(stencil='yee') needs the Yee-centred B of a phareh5 file (EM_B.h5); a "
            "vtkhdf file holds node values only: use stencil='node' (the default)"
        )
    return ctx.field("EM_B", derived="J_yee", names=VECTOR_NAMES, quantity="J",
                     stencil="yee")


def _mask_one_sided(field):
    """In-memory copy of a scalar field with NaN where a one-sided derivative was used."""
    from .ops.deriv import one_sided_mask

    snaps = []
    for s in field.snapshots():
        levels = []
        for ld in s.levels:
            v = np.array(ld.buffer("value"), dtype=ld.dtype, copy=True)
            v[one_sided_mask(ld.geom)] = np.nan
            levels.append(LevelData.from_arrays(ld.geom, ld.time, {"value": v}))
        snaps.append(Snapshot(s.hier, tuple(levels)))
    return field._like(snaps)


def _divergence(ctx, mask_faces=None):
    from .ops import deriv

    # mask_faces defaults to True on both formats: a node file has nothing across a
    # coarse-fine face (one-sided derivatives, truncation error: 76-119x the interior value
    # on the sample runs), and the ghost cells of an h5 file hold large divB there
    if mask_faces is None:
        mask_faces = True
    if ctx.format("EM_B") == "h5":
        # PHARE's Yee divB averaged to nodes: the node formula wherever it has same-level
        # neighbours (test_io_phareh5), so labelled "node" like the vtkhdf result
        div = ctx.field("EM_B", derived="divB_yee", names=("value",), quantity="divB",
                        stencil="node")
        return _mask_one_sided(div) if mask_faces else div
    B = ctx.field("EM_B")
    snaps = _per_time(B, lambda s: deriv.div(s, mask_faces=mask_faces))
    return B._like(snaps, quantity="divB", stencil="node")


def electron_temperature(sim):
    """``Te`` of an isothermal closure, read as master does (run.py:167)."""
    return sim.electrons.closure.Te


def _electron_pressure(ctx):
    if ctx.format("ions_charge_density") != "h5":
        raise ValueError(
            "GetPe needs the electron temperature, which is stored in the simulation "
            "parameters of phareh5 files; a vtkhdf file has no simulation parameters. Compute "
            "it yourself: run.GetNi(t) * Te"
        )
    from .ops import arith

    Te = electron_temperature(ctx.sim())
    Ni = ctx.field("ions_charge_density")

    def pe(ni):  # float64 product, rounded once to the file's dtype (Ni * Te rounds Te first)
        return (ni.astype(np.float64) * Te).astype(ni.dtype)

    return Ni._like(_per_time(Ni, lambda s: arith.apply(pe, [s], "Pe")), quantity="Pe")


VECTOR_POTENTIAL_METHODS = ("trapezoid", "FFT")


def vector_potential_method(method):
    """The name of ``method`` as in ``VECTOR_POTENTIAL_METHODS``, whatever its case given by
    the user ("fft" -> "FFT"); ValueError for another method."""
    names = {m.lower(): m for m in VECTOR_POTENTIAL_METHODS}
    if not isinstance(method, str) or method.lower() not in names:
        raise ValueError(f"method={method!r}: the vector potential method can only be one of "
                         f"{VECTOR_POTENTIAL_METHODS} (any case)")
    return names[method.lower()]


def check_vector_potential_periodicity(method, periodic):
    """The name of ``method`` (``vector_potential_method``); ValueError if it is "FFT" and
    the run is not periodic in every direction.

    method   : one of ``VECTOR_POTENTIAL_METHODS``, any case (ValueError otherwise)
    periodic : periodicity flag of every direction of the run
    """
    method = vector_potential_method(method)
    periodic = [bool(p) for p in np.asarray(periodic).ravel()]
    if method == "FFT" and not all(periodic):
        raise ValueError(f"method='FFT' needs a run periodic in every direction, this one "
                         f"has periodicities {periodic}; use method='trapezoid'")
    return method


def _domain_mean(a, xn, yn):
    """Mean of ``a`` over the rectangle spanned by ``xn, yn`` (trapezoid rule)."""
    from scipy.integrate import trapezoid

    area = (xn[-1] - xn[0]) * (yn[-1] - yn[0])
    return trapezoid(trapezoid(a, yn, axis=1), xn) / area


def _uniform_step(v, name):
    d = np.diff(v)
    if v.size < 3 or not np.allclose(d, d[0], rtol=1e-8, atol=0.0) or d[0] <= 0:
        raise ValueError(f"method='FFT' needs a uniform increasing {name} grid of at least 3 "
                         "nodes spanning one period")
    return d[0]


def _vector_potential_z_trapezoid(bx, by, xn, yn):
    from scipy.integrate import cumulative_trapezoid

    az = cumulative_trapezoid(bx, yn, axis=1, initial=0)
    az += -cumulative_trapezoid(by[:, 0], xn, initial=0)[:, np.newaxis]
    return az


def _vector_potential_z_FFT(bx, by, xn, yn):
    _uniform_step(xn, "x")
    _uniform_step(yn, "y")
    nx, ny = xn.size - 1, yn.size - 1  # the last node of each direction is the first one
    lx, ly = xn[-1] - xn[0], yn[-1] - yn[0]
    bxp, byp = bx[:nx, :ny], by[:nx, :ny]
    mbx, mby = bxp.mean(), byp.mean()

    bxh = np.fft.rfft2(bxp - mbx)
    byh = np.fft.rfft2(byp - mby)
    kx = 2 * np.pi * np.fft.fftfreq(nx, lx / nx)[:, np.newaxis]
    ky = 2 * np.pi * np.fft.rfftfreq(ny, ly / ny)[np.newaxis, :]
    k2 = kx**2 + ky**2
    k2[0, 0] = 1.0
    # lap Az = dBx/dy - dBy/dx
    azh = 1j * (kx * byh - ky * bxh) / k2
    azh[0, 0] = 0.0
    # the Nyquist modes have no derivative a real field can hold
    if nx % 2 == 0:
        azh[nx // 2, :] = 0.0
    if ny % 2 == 0:
        azh[:, ny // 2] = 0.0
    az = np.fft.irfft2(azh, s=(nx, ny))
    az = np.pad(az, ((0, 1), (0, 1)), mode="wrap")

    # mean field: Bx = <Bx>, By = <By> from a linear (non periodic) Az, zero mean
    x, y = xn - xn[0], yn - yn[0]
    az += mbx * (y[np.newaxis, :] - ly / 2) - mby * (x[:, np.newaxis] - lx / 2)
    return az


def vector_potential_z(bx, by, xn, yn, method="trapezoid"):
    """Z component ``Az`` of the vector potential of a 2D field: ``Bx = dAz/dy``,
    ``By = -dAz/dx``, in the gauge of zero mean ``<Az> = 0`` over the grid.

    bx, by : (xn.size, yn.size) node values, ``bx[i, j]`` at ``(xn[i], yn[j])``
    xn, yn : 1D node coordinates
    method : any case of the names below.
             "trapezoid" (default) -- ``-int_0^x By(x', y0) dx' + int_0^y Bx(x, y') dy'``
             (cumulative trapezoids), any grid; the result depends on the path when the
             discrete divB is not null.
             "FFT" -- solution of ``lap Az = dBx/dy - dBy/dx`` by Fourier transforms; xn, yn
             must be the uniform nodes of one whole period, both ends included (the last
             node is the first one), as ``0, dl, ..., L``. The mean field ``<Bx>, <By>``
             gives the non-periodic part ``<Bx> y - <By> x`` of Az. Does not check that the
             run is periodic: see ``check_vector_potential_periodicity``.
    Returns Az (float64, the shape of bx); ``<Az>`` is the trapezoid mean over the grid.
    """
    method = vector_potential_method(method)
    # C order: the sums (gauge) do not depend on the memory layout of the input, so the
    # same values give the same Az to the last bit
    bx, by = (np.ascontiguousarray(b, dtype=np.float64) for b in (bx, by))
    xn, yn = np.asarray(xn, dtype=np.float64), np.asarray(yn, dtype=np.float64)
    if bx.shape != (xn.size, yn.size) or by.shape != bx.shape:
        raise ValueError(f"bx {bx.shape} and by {by.shape} must have the shape "
                         f"{(xn.size, yn.size)} of the (xn, yn) grid")
    if method == "FFT":
        az = _vector_potential_z_FFT(bx, by, xn, yn)
    else:
        az = _vector_potential_z_trapezoid(bx, by, xn, yn)
    return az - _domain_mean(az, xn, yn)


def vector_potential_z_of_field(B, interp="nearest", xn=None, yn=None, Xn=None, Yn=None,
                                time=None, method="trapezoid"):
    """Z component ``Az`` of the vector potential of a 2D B field (``vector_potential_z``).

    B      : VectorField (one time, or ``time=``), painted on the node grid of its finest
             level (``finest()``), as master's merged finest data
    xn, yn : 1D node coordinates of the output grid. None -> the finest level's nodes
             ``0, dl, ..., L``, as master. Given -> see ``method``; the points are
             ``Xn, Yn`` (default ``meshgrid(xn, yn, indexing="ij")``).
    interp : "nearest", or "linear"/"bilinear" (master's name). It only applies to given
             ``xn, yn``: the default grid IS the finest node grid, nothing is interpolated
             (nodes no level holds come from ``finest()``'s cubic fill), so every interp
             gives the same Az there.
    method : "trapezoid" (default): B is interpolated on the given grid, then integrated
             there. "FFT": Az is solved on the finest node grid, then interpolated on the
             given grid; ValueError unless B is periodic in both directions.
    Returns ``(Az, (xn, yn))`` with ``Az[i, j]`` at ``(xn[i], yn[j])``, float64, of zero
    mean over the grid Az is solved on.
    Raises ValueError for a field that is not 2D, another interp or another method.
    """
    if B.ndim != 2:
        raise ValueError(f"the vector potential Az needs a 2D field, this one is {B.ndim}D")
    if interp not in ("nearest", "linear", "bilinear"):
        raise ValueError(f"interp={interp!r}: interp can only be 'nearest' or 'bilinear' "
                         "('linear' is accepted too)")
    method = check_vector_potential_periodicity(method, B.periodic)
    g = B.finest(time=time, names=("x", "y"))
    bx, by = (np.asarray(g[c], dtype=np.float64) for c in ("x", "y"))
    gx, gy = np.asarray(g.x, dtype=np.float64), np.asarray(g.y, dtype=np.float64)
    if xn is None or yn is None:
        return vector_potential_z(bx, by, gx, gy, method), (gx, gy)

    from scipy.interpolate import RegularGridInterpolator

    xn, yn = np.asarray(xn, dtype=np.float64), np.asarray(yn, dtype=np.float64)
    if Xn is None or Yn is None:
        Xn, Yn = np.meshgrid(xn, yn, indexing="ij")
    how = "nearest" if interp == "nearest" else "linear"
    pts = np.stack([np.asarray(Xn).ravel(), np.asarray(Yn).ravel()], axis=-1)

    def at(v):
        f = RegularGridInterpolator((gx, gy), v, method=how, bounds_error=False,
                                    fill_value=None)
        return f(pts).reshape(np.shape(Xn))

    if method == "FFT":
        return at(vector_potential_z(bx, by, gx, gy, method)), (xn, yn)
    return vector_potential_z(at(bx), at(by), xn, yn, method), (xn, yn)


def _vector_potential_z_kernel(ctx, interp="nearest", xn=None, yn=None, Xn=None, Yn=None,
                 method="trapezoid"):
    return vector_potential_z_of_field(ctx.field("EM_B"), interp, xn, yn, Xn, Yn, method=method)


RECIPES = {
    r.name: r
    for r in (
        Recipe("J", ("EM_B",), _current_node, halo=1,
               doc="curl of node B: PHARE's Yee J with a (1,2,1)/4 smoothing per derivative; "
                   "its peak is 7-50 % below the Yee J on under-resolved sheets"),
        Recipe("J_yee", ("EM_B",), _current_yee, halo=0,
               doc="master's Yee J per patch (ghosts), averaged to nodes; phareh5 only"),
        Recipe("divB", ("EM_B",), _divergence, halo=1,
               doc="sum of centred derivatives (h5: Yee divB averaged to nodes, the same "
                   "away from coarse-fine faces); vtkhdf: NaN at one-sided nodes by default"),
        Recipe("Pe", ("ions_charge_density",), _electron_pressure, halo=0,
               doc="Ni * Te (isothermal closure); phareh5 only"),
        Recipe("Az", ("EM_B",), _vector_potential_z_kernel, halo=0,
               doc="z component of the vector potential, <Az> = 0, on the finest level's "
                   "grid, 2D"),
    )
}


__all__ = ["RECIPES", "VECTOR_POTENTIAL_METHODS", "Recipe", "RecipeContext",
           "check_vector_potential_periodicity", "evaluate", "relabel", "vector_potential_method",
           "vector_potential_z", "vector_potential_z_of_field", "widen"]
