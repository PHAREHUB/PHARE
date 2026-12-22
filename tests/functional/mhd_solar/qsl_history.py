#!/usr/bin/env python3
"""
Time history of a QSL run, one line per output:

    python3 qsl_history.py <diag_dir> [angle]

- cells per AMR level;
- largest current density (of B1 = B - B0, the external field B0 being current-free);
- pressure range;
- largest B1 normal to the plate, on the plate: the twist follows the contours of the normal
  field, so this is the error made in keeping the footprints of the field lines in place;
- free magnetic energy, the energy of the field minus that of the four-source field alone,
  over the latter: integral of (B1^2 / 2 + B0 . B1) over the box. It is computed on the root
  level, whose cells hold the average of the finer ones.
"""

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))

import qsl_diag as qd
import qsl_field as qf
import qsl_post as qp


def potential_energy(sources, n=(260, 164, 130)):
    """Energy of the four-source field in the box (5.99 for 150 deg in the paper)."""
    axes = [
        qf.BOX_LOWER[d]
        + (np.arange(n[d]) + 0.5) * (qf.BOX_UPPER[d] - qf.BOX_LOWER[d]) / n[d]
        for d in range(3)
    ]
    b = qf.point_b(*np.meshgrid(*axes, indexing="ij"), sources)
    dv = np.prod((qf.BOX_UPPER - qf.BOX_LOWER) / np.array(n))
    return 0.5 * float((b**2).sum()) * dv


def free_energy(diag_dir, time, sources):
    """
    (integral of B1^2 / 2, integral of B0 . B1) over the box. B0 derives from a potential and
    B1 is divergence-free, so the second integral reduces to the flux of B1 through the walls
    weighted by that potential: it vanishes as long as the normal field on the walls is kept.
    """
    own, cross = 0.0, 0.0
    for lvl, lower, dl, data in qd.patches(
        str(Path(diag_dir) / "EM_B1.h5"), time, level=0
    ):
        b = {name[-1]: np.asarray(a, dtype=float) for name, a in data.items()}
        b1 = np.stack(
            [
                0.5 * (b["x"][1:] + b["x"][:-1]),
                0.5 * (b["y"][:, 1:] + b["y"][:, :-1]),
                0.5 * (b["z"][:, :, 1:] + b["z"][:, :, :-1]),
            ]
        )
        centres = [
            qf.BOX_LOWER[d] + (lower[d] + np.arange(b1.shape[d + 1]) + 0.5) * dl[d]
            for d in range(3)
        ]
        b0 = qf.point_b(*np.meshgrid(*centres, indexing="ij"), sources)
        own += float((0.5 * b1**2).sum()) * np.prod(dl)
        cross += float((b0 * b1).sum()) * np.prod(dl)
    return own, cross


def plate_normal_field(diag_dir, time):
    worst = 0.0
    for lvl, lower, dl, data in qd.patches(str(Path(diag_dir) / "EM_B1.h5"), time):
        if lower[2] == 0:
            worst = max(worst, float(np.abs(data["EM_B1_z"][:, :, 0]).max()))
    return worst


def main(diag_dir, angle=150):
    sources = qf.SOURCES[angle]
    e0 = potential_energy(sources)
    print(f"energy of the four-source field in the box: {e0:.4f}")
    print(
        f"{'t':>7} {'cells per level':>28} {'max|J|':>9} {'P min':>8} {'P max':>8} {'|B1n| plate':>11} "
        f"{'B1^2/2 %':>10} {'B0.B1 %':>10}"
    )
    rows = []
    for t in qd.times(str(Path(diag_dir) / "EM_B1.h5")):
        cells = {}
        pmin, pmax = np.inf, -np.inf
        for lvl, _, _, data in qd.patches(str(Path(diag_dir) / "mhd_P.h5"), t):
            cells[lvl] = cells.get(lvl, 0) + data["P"].size
            pmin, pmax = (
                min(pmin, float(np.nanmin(data["P"]))),
                max(pmax, float(np.nanmax(data["P"]))),
            )
        jmax = qp.max_current(diag_dir, t)
        bn = plate_normal_field(diag_dir, t)
        own, cross = (100.0 * e / e0 for e in free_energy(diag_dir, t, sources))
        rows.append((t, jmax, pmin, pmax, bn, own, cross))
        print(
            f"{t:7.3f} {'/'.join(str(cells[l]) for l in sorted(cells)):>28} {jmax:9.3f} {pmin:8.4f} {pmax:8.4f} {bn:11.3e} "
            f"{own:10.4f} {cross:10.4f}"
        )
    np.savetxt(
        str(Path(diag_dir) / "history.txt"),
        np.array(rows),
        header="t max|J| Pmin Pmax max|B1n|plate B1^2/2_percent B0.B1_percent (of the four-source field energy)",
    )


if __name__ == "__main__":
    main(sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else 150)
