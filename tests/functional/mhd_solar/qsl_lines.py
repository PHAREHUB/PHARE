#!/usr/bin/env python3
"""
Field lines of a QSL run: where does a field line leaving the plate come back to it?

The field is B0 + B1. B0, the four-source field, is evaluated exactly; B1 is read from the
run, brought to cell centres on a uniform grid at the resolution of one AMR level (finer
patches averaged, coarser ones repeated), and interpolated linearly.

A footpoint mapping computed at two times tells reconnection apart from ideal motion: a field
line with both feet on parts of the plate that do not move keeps them, whatever happens above,
as long as the evolution is ideal. If the far foot of the line leaving a fixed point changes,
the line has reconnected ("slipped").

    python3 qsl_lines.py <diag_dir> <t1> <t2> [out.png]
"""

import sys
from pathlib import Path

import numpy as np
from scipy.ndimage import map_coordinates

sys.path.insert(0, str(Path(__file__).resolve().parent))

import qsl_diag as qd
import qsl_field as qf


class B1Grid:
    """B1 at cell centres on a uniform grid covering the whole box, spacing dl0 / 2**level."""

    def __init__(self, diag_dir, time, level=1):
        fname = str(Path(diag_dir) / "EM_B1.h5")
        self.dl = None
        pieces = []
        for lvl, lower, dl, data in qd.patches(fname, time):
            b = {name[-1]: np.asarray(a, dtype=np.float32) for name, a in data.items()}
            cx = 0.5 * (b["x"][1:] + b["x"][:-1])
            cy = 0.5 * (b["y"][:, 1:] + b["y"][:, :-1])
            cz = 0.5 * (b["z"][:, :, 1:] + b["z"][:, :, :-1])
            pieces.append((lvl, lower, dl, np.stack([cx, cy, cz])))
            if lvl == 0:
                self.dl0 = dl
        self.level = level
        self.dl = self.dl0 / 2**level
        n0 = np.round((qf.BOX_UPPER - qf.BOX_LOWER) / self.dl0).astype(int)
        self.shape = tuple(n0 * 2**level)
        self.b1 = np.zeros((3,) + self.shape, dtype=np.float32)
        for lvl, lower, dl, c in sorted(pieces, key=lambda p: p[0]):
            if lvl <= level:
                r = 2 ** (level - lvl)
                fine = (
                    c.repeat(r, axis=1).repeat(r, axis=2).repeat(r, axis=3)
                    if r > 1
                    else c
                )
                lo = lower * r
            else:
                r = 2 ** (lvl - level)
                n = np.array(c.shape[1:]) // r
                fine = (
                    c[:, : n[0] * r, : n[1] * r, : n[2] * r]
                    .reshape(3, n[0], r, n[1], r, n[2], r)
                    .mean(axis=(2, 4, 6))
                )
                lo = lower // r
            sl = tuple(slice(lo[d], lo[d] + fine.shape[d + 1]) for d in range(3))
            self.b1[(slice(None),) + sl] = fine

    def __call__(self, x, y, z):
        """B1 at points given in the paper's coordinates."""
        idx = [
            (np.asarray(c) - qf.BOX_LOWER[d]) / self.dl[d] - 0.5
            for d, c in enumerate((x, y, z))
        ]
        return np.array(
            [
                map_coordinates(self.b1[c], idx, order=1, mode="nearest")
                for c in range(3)
            ]
        )


def field(points, b1, sources):
    b = qf.point_b(points[0], points[1], points[2], sources)
    return b + b1(points[0], points[1], points[2])


def trace_to_plate(xy, b1, sources, ds=2e-3, max_length=6.0):
    """
    From points (x, y) of the plate, follow the field line into the box (along B where Bz > 0
    there, against it otherwise) until it comes back to the plate.

    Returns the landing points (N, 2), NaN for the lines that leave the box or do not come back
    within max_length, and the lengths.
    """
    xy = np.asarray(xy, dtype=float)
    n = len(xy)
    p = np.array([xy[:, 0], xy[:, 1], np.full(n, 1e-6)])
    sign = np.sign(field(p, b1, sources)[2])
    sign[sign == 0] = 1.0

    def direction(q):
        b = field(q, b1, sources)
        return sign * b / np.maximum(np.sqrt((b**2).sum(axis=0)), 1e-300)

    landing = np.full((n, 2), np.nan)
    length = np.zeros(n)
    alive = np.ones(n, dtype=bool)
    for _ in range(int(max_length / ds)):
        if not alive.any():
            break
        k1 = direction(p)
        k2 = direction(p + 0.5 * ds * k1)
        k3 = direction(p + 0.5 * ds * k2)
        k4 = direction(p + ds * k3)
        new = p + ds * (k1 + 2 * k2 + 2 * k3 + k4) / 6.0

        landed = alive & (new[2] <= 0.0)
        if landed.any():
            f = p[2, landed] / (p[2, landed] - new[2, landed])
            landing[landed, 0] = p[0, landed] + f * (new[0, landed] - p[0, landed])
            landing[landed, 1] = p[1, landed] + f * (new[1, landed] - p[1, landed])
        outside = alive & (
            (new[0] < qf.BOX_LOWER[0])
            | (new[0] > qf.BOX_UPPER[0])
            | (new[1] < qf.BOX_LOWER[1])
            | (new[1] > qf.BOX_UPPER[1])
            | (new[2] > qf.BOX_UPPER[2])
        )
        length[alive] += ds
        alive &= ~(landed | outside)
        p = np.where(alive, new, p)
    return landing, length


def squashing_factor(landing, shape, step, bz_start, bz_end):
    """Q of a footpoint mapping given on a regular grid of start points (finite differences)."""
    X = landing[:, 0].reshape(shape)
    Y = landing[:, 1].reshape(shape)
    a = np.gradient(X, step, axis=0)
    b = np.gradient(X, step, axis=1)
    c = np.gradient(Y, step, axis=0)
    d = np.gradient(Y, step, axis=1)
    ratio = np.abs(bz_start.reshape(shape) / bz_end.reshape(shape))
    return (a * a + b * b + c * c + d * d) / ratio


def footpoint_map(diag_dir, time, x, y, level=1, sources=None, ds=2e-3):
    sources = sources or qf.SOURCES[150]
    b1 = B1Grid(diag_dir, time, level)
    X, Y = np.meshgrid(x, y, indexing="ij")
    start = np.column_stack([X.ravel(), Y.ravel()])
    landing, length = trace_to_plate(start, b1, sources, ds=ds)
    return X, Y, landing, length


def main(diag_dir, t1, t2, out=None, level=1):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    sources = qf.SOURCES[150]
    # start points: a patch of the outer negative polarity crossed by the QSL footprint, far
    # from the twisted polarity: the plate does not move there
    step = 2.5e-3
    x = np.arange(-0.5, -0.30 + step / 2, step)
    y = np.arange(-0.15, 0.15 + step / 2, step)
    maps = {}
    for t in (t1, t2):
        X, Y, landing, length = footpoint_map(diag_dir, t, x, y, level, sources)
        maps[t] = (landing, length)
        print(
            f"t = {t}: {np.isfinite(landing[:, 0]).mean() * 100:.0f} % of the lines come back to the plate"
        )

    l1, l2 = maps[t1][0], maps[t2][0]
    slip = np.sqrt(((l2 - l1) ** 2).sum(axis=1)).reshape(X.shape)

    # the far foot must itself be on a part of the plate that does not move, or its motion is
    # the ideal one imposed by the plate
    twist = qf.Twist(sources)
    ux, uy = twist.velocity(l1[:, 0], l1[:, 1])
    still = (
        np.hypot(ux, uy)
        < 1e-3
        * np.nanmax(
            np.hypot(
                *twist.velocity(
                    *np.meshgrid(
                        np.linspace(-0.2, 0.05, 251),
                        np.linspace(-0.1, 0.2, 301),
                        indexing="ij",
                    )
                )
            )
        )
    ).reshape(X.shape)
    ok = np.isfinite(slip)
    print(
        f"lines landing on a still part of the plate: {(still & ok).mean() * 100:.0f} %"
    )
    if (still & ok).any():
        s = slip[still & ok]
        print(
            f"displacement of their far foot between t = {t1} and t = {t2}: "
            f"median {np.median(s):.2e}, 99th percentile {np.percentile(s, 99):.2e}, max {s.max():.2e}"
        )

    fig, axes = plt.subplots(1, 3, figsize=(17, 5.5))
    ext = [x[0], x[-1], y[0], y[-1]]
    for ax, t in zip(axes[:2], (t1, t2)):
        l = maps[t][0]
        im = ax.imshow(
            l[:, 0].reshape(X.shape).T,
            origin="lower",
            extent=ext,
            cmap="turbo",
            vmin=-0.2,
            vmax=0.55,
            aspect="equal",
        )
        ax.set_title(f"x of the far foot, t = {t}")
        ax.set_xlabel("x of the start point")
        ax.set_ylabel("y of the start point")
        fig.colorbar(im, ax=ax, shrink=0.8)
    shown = np.where(still, slip, np.nan)
    im = axes[2].imshow(
        shown.T, origin="lower", extent=ext, cmap="magma", aspect="equal"
    )
    axes[2].set_title(
        f"displacement of the far foot between t = {t1} and {t2}\n(lines with both feet on still parts of the plate)"
    )
    axes[2].set_xlabel("x of the start point")
    fig.colorbar(im, ax=axes[2], shrink=0.8)
    fig.tight_layout()
    out = out or str(Path(diag_dir) / f"slip_{t1:g}_{t2:g}.png")
    fig.savefig(out, dpi=110)
    print("written", out)


if __name__ == "__main__":
    main(
        sys.argv[1],
        float(sys.argv[2]),
        float(sys.argv[3]),
        sys.argv[4] if len(sys.argv) > 4 else None,
    )
