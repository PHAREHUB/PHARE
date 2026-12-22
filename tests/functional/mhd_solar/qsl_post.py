#!/usr/bin/env python3
"""
Post-processing of the QSL runs: current density on the AMR hierarchy, cuts, time series.

    python3 qsl_post.py <diag_dir> [time|last] [qmap.npz]

writes PNG files in <diag_dir>: the current density on the plate and in a vertical plane, with
the outline of the refined patches, and the history of its maximum.

The current is that of B1 = B - B0: the external field B0 is current-free.
"""

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))

import qsl_diag as qd
import qsl_field as qf


def current_density(bx, by, bz, dl):
    """
    |J| at cell centres from the face-centred field of one patch: Yee curl on the edges inside
    the patch, each component then averaged over the (up to four) edges around a cell.
    bx is (nx+1, ny, nz), by (nx, ny+1, nz), bz (nx, ny, nz+1).
    """
    dx, dy, dz = dl
    nx, ny, nz = bx.shape[0] - 1, bx.shape[1], bx.shape[2]

    def to_cells(edges, axes):
        # edges: nodes along the two `axes`, cells along the third; NaN on the patch border
        out = np.zeros((nx, ny, nz))
        cnt = np.zeros((nx, ny, nz))
        a, b = axes
        for sa in (0, 1):
            for sb in (0, 1):
                sl = [slice(None)] * 3
                sl[a] = slice(sa, sa + (nx, ny, nz)[a])
                sl[b] = slice(sb, sb + (nx, ny, nz)[b])
                e = edges[tuple(sl)]
                ok = np.isfinite(e)
                out += np.where(ok, e, 0.0)
                cnt += ok
        return out / np.maximum(cnt, 1)

    jx = np.full((nx, ny + 1, nz + 1), np.nan)
    jx[:, 1:-1, 1:-1] = (bz[:, 1:, 1:-1] - bz[:, :-1, 1:-1]) / dy - (
        by[:, 1:-1, 1:] - by[:, 1:-1, :-1]
    ) / dz
    jy = np.full((nx + 1, ny, nz + 1), np.nan)
    jy[1:-1, :, 1:-1] = (bx[1:-1, :, 1:] - bx[1:-1, :, :-1]) / dz - (
        bz[1:, :, 1:-1] - bz[:-1, :, 1:-1]
    ) / dx
    jz = np.full((nx + 1, ny + 1, nz), np.nan)
    jz[1:-1, 1:-1, :] = (by[1:, 1:-1, :] - by[:-1, 1:-1, :]) / dx - (
        bx[1:-1, 1:, :] - bx[1:-1, :-1, :]
    ) / dy

    jxc, jyc, jzc = to_cells(jx, (1, 2)), to_cells(jy, (0, 2)), to_cells(jz, (0, 1))
    return np.sqrt(jxc**2 + jyc**2 + jzc**2)


def current_patches(diag_dir, time):
    """[(level, lower cell index, cell width, |J| at cell centres)] for each patch."""
    out = []
    fname = str(Path(diag_dir) / "EM_B1.h5")
    for lvl, lower, dl, data in qd.patches(fname, time):
        b = {name[-1]: np.asarray(a, dtype=float) for name, a in data.items()}
        out.append((lvl, lower, dl, current_density(b["x"], b["y"], b["z"], dl)))
    return out


def max_current(diag_dir, time):
    return max(float(np.nanmax(j)) for _, _, _, j in current_patches(diag_dir, time))


def _cut(patches, axis, position):
    """Pieces of the plane `axis` = position (PHARE coordinates): (level, extent, 2D array)."""
    pieces = []
    for lvl, lower, dl, j in patches:
        lo = lower[axis] * dl[axis]
        n = j.shape[axis]
        if not (lo <= position < lo + n * dl[axis]):
            continue
        i = min(int((position - lo) / dl[axis]), n - 1)
        others = [d for d in range(3) if d != axis]
        extent = []
        for d in others:
            extent += [
                lower[d] * dl[d] + qf.BOX_LOWER[d],
                (lower[d] + j.shape[d]) * dl[d] + qf.BOX_LOWER[d],
            ]
        pieces.append((lvl, extent, np.take(j, i, axis=axis)))
    return sorted(pieces, key=lambda p: p[0])


def plot_cut(patches, axis, position, filename, title, vmax=None, qmap=None):
    """
    qmap: optional (x, y, Q) of the squashing factor on the plate, paper coordinates. Its
    contours log10 Q = 2 and 3 are drawn over a cut at constant z: the footprint of the QSL.
    """
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    pieces = _cut(patches, axis, position)
    vmax = vmax or max(float(np.nanmax(a)) for _, _, a in pieces)
    fig, ax = plt.subplots(figsize=(11, 6))
    im = None
    for lvl, extent, a in pieces:
        im = ax.imshow(
            a.T,
            origin="lower",
            extent=extent,
            vmin=0,
            vmax=vmax,
            cmap="magma",
            aspect="equal",
            interpolation="nearest",
        )
        if lvl > 0:
            x0, x1, y0, y1 = extent
            ax.plot(
                [x0, x1, x1, x0, x0],
                [y0, y0, y1, y1, y0],
                color=("c", "w", "lime")[min(lvl, 3) - 1],
                lw=0.7,
            )
    if qmap is not None and axis == 2:
        qx, qy, q = qmap
        ax.contour(
            qx,
            qy,
            np.log10(q).T,
            levels=[2, 3],
            colors=["#4cc9f0", "#ffffff"],
            linewidths=0.6,
        )
    extents = np.array([e for _, e, _ in pieces])
    ax.set_xlim(extents[:, 0].min(), extents[:, 1].max())
    ax.set_ylim(extents[:, 2].min(), extents[:, 3].max())
    names = [n for d, n in enumerate("xyz") if d != axis]
    ax.set_xlabel(names[0])
    ax.set_ylabel(names[1])
    ax.set_title(title)
    fig.colorbar(im, ax=ax, label="|J|")
    fig.tight_layout()
    fig.savefig(filename, dpi=110)
    plt.close(fig)


def main(diag_dir, time=None, qmap_file=None):
    qmap = None
    if qmap_file:
        d = np.load(qmap_file)
        qmap = (d["x"], d["y"], d["Q"])
    fname = str(Path(diag_dir) / "EM_B1.h5")
    all_times = qd.times(fname)
    time = all_times[-1] if time is None else time
    for t in all_times:
        ps = current_patches(diag_dir, t)
        levels = sorted({p[0] for p in ps})
        print(
            f"t = {t:8.3f}   max|J| = {max(float(np.nanmax(j)) for *_, j in ps):10.4g}   "
            f"levels {levels}   patches {len(ps)}"
        )
    ps = current_patches(diag_dir, time)
    dz = min(p[2][2] for p in ps)
    plot_cut(
        ps,
        2,
        0.5 * dz,
        str(Path(diag_dir) / f"J_plate_t{time:.2f}.png"),
        f"|J| just above the plate, t = {time:.2f}"
        + (" (lines: log10 Q = 2, 3 of the initial field)" if qmap else ""),
        qmap=qmap,
    )
    plot_cut(
        ps,
        1,
        -qf.BOX_LOWER[1] + 0.0,
        str(Path(diag_dir) / f"J_y0_t{time:.2f}.png"),
        f"|J| in the plane y = 0, t = {time:.2f}",
    )
    plot_cut(
        ps,
        0,
        -qf.BOX_LOWER[0] + 0.0,
        str(Path(diag_dir) / f"J_x0_t{time:.2f}.png"),
        f"|J| in the plane x = 0, t = {time:.2f}",
    )


if __name__ == "__main__":
    main(
        sys.argv[1],
        float(sys.argv[2]) if len(sys.argv) > 2 and sys.argv[2] != "last" else None,
        sys.argv[3] if len(sys.argv) > 3 else None,
    )
