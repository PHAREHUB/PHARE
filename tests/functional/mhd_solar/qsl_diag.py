"""
Reading PHARE h5 diagnostics patch by patch, without the ghost layers.

pharesee brings every quantity to the nodes and needs ghost values that are not written beyond
the walls of a non-periodic box, so the checks of the solar runs read the files directly.
"""

import h5py
import numpy as np


def times(filename):
    with h5py.File(filename, "r") as f:
        return sorted(float(t) for t in f["t"].keys())


def _time_group(f, time):
    keys = list(f["t"].keys())
    return f["t"][min(keys, key=lambda k: abs(float(k) - time))]


def patches(filename, time, level=None):
    """
    Yields (level number, lower cell index, cell width, {dataset name: array}) for each patch,
    arrays restricted to the patch (ghosts removed). A component that is primal in a direction
    keeps its extra node in that direction.
    """
    with h5py.File(filename, "r") as f:
        dl0 = np.asarray(f.attrs["cell_width"], dtype=float)
        ndim = int(f.attrs["dimension"])
        tg = _time_group(f, time)
        for lvl_name, lvl in tg.items():
            ilvl = int(lvl_name[2:])
            if level is not None and ilvl != level:
                continue
            for patch in lvl.values():
                if "nbrCells" not in patch.attrs:
                    continue
                ncells = np.asarray(patch.attrs["nbrCells"], dtype=int)[:ndim]
                if not np.all(ncells > 0):
                    continue
                data = {}
                for name, ds in patch.items():
                    a = ds[...]
                    sl = []
                    for d in range(ndim):
                        # the layout has the same number of ghosts on both sides, and one more
                        # node than cells where the quantity is primal
                        extra = a.shape[d] - ncells[d]
                        ng = extra // 2
                        primal = extra % 2
                        sl.append(slice(ng, ng + ncells[d] + primal))
                    data[name] = a[tuple(sl)]
                yield (
                    ilvl,
                    np.asarray(patch.attrs["lower"], dtype=int)[:ndim],
                    dl0 / 2**ilvl,
                    data,
                )


def extrema(filename, time, level=None):
    """{dataset name: (min, max)} over all patches."""
    out = {}
    for _, _, _, data in patches(filename, time, level):
        for name, a in data.items():
            lo, hi = float(np.nanmin(a)), float(np.nanmax(a))
            if name in out:
                out[name] = (min(out[name][0], lo), max(out[name][1], hi))
            else:
                out[name] = (lo, hi)
    return out


def count_non_finite(filename, time):
    return sum(
        int(np.count_nonzero(~np.isfinite(a)))
        for _, _, _, data in patches(filename, time)
        for a in data.values()
    )
