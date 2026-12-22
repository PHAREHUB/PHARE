#
# Helpers for the tests of runs with MHD on level 0 and hybrid on level 1: the deck, and the
# patch data of the data wrangler as numpy arrays indexed by AMR index.

import numpy as np

import pyphare.pharein as ph
from pyphare.core.box import Box2D
from pyphare.pharein import global_vars
from pyphare.pharein.maxwellian_fluid_model import PARTICLE_ADIABATIC_INDEX

cells = (32, 32)
dl = (0.5, 0.5)
Te = 0.1
gamma = PARTICLE_ADIABATIC_INDEX
domain = tuple(c * d for c, d in zip(cells, dl))
kx, ky = 2 * np.pi / domain[0], 2 * np.pi / domain[1]


# a smooth state with every quantity varying, B divergence free
def density(x, y):
    return 1.0 + 0.3 * np.sin(kx * x) * np.cos(ky * y)


def vx(x, y):
    return 0.2 * np.cos(ky * y)


def vy(x, y):
    return 0.15 * np.sin(kx * x)


def vz(x, y):
    return 0.1 * np.sin(kx * x + ky * y)


def bx(x, y):
    return 1.0 + 0.2 * np.cos(ky * y)


def by(x, y):
    return 0.3 * np.sin(kx * x)


def bz(x, y):
    return 0.25 * np.cos(kx * x)


def pressure(x, y):
    return 1.0 + 0.25 * np.cos(kx * x) * np.sin(ky * y)


def populations(ppc, seed=2026):
    """two populations of different mass and number fraction, one charge per unit mass each:
    with the Hall term in MHD the ions must carry one charge per unit mass (pharein);
    seed=None leaves them without a seed"""
    return {
        "protons": {
            "mass": 1.0,
            "charge": 1.0,
            "fraction": 0.8,
            "nbr_part_per_cell": ppc,
            "init": {"seed": seed},
        },
        "heavy": {
            "mass": 4.0,
            "charge": 4.0,
            "fraction": 0.2,
            "nbr_part_per_cell": ppc,
            "init": {"seed": None if seed is None else seed + 1},
        },
    }


def config(
    ppc=50,
    boxes=None,
    coupled=True,
    seed=2026,
    rho=density,
    p=pressure,
    time_step_nbr=1,
    level1_boxes=None,
    interp_order=1,
    **kwargs,
):
    """level 1 inside the level 0 boxes `boxes`, level 2 inside the level 1 boxes
    `level1_boxes` if given; MHD on level 0 and hybrid above, or MHD everywhere"""
    global_vars.sim = None
    boxes = boxes if boxes is not None else {"B0": Box2D(8, 23)}
    refinement_boxes = {"L0": boxes}
    if level1_boxes is not None:
        refinement_boxes["L1"] = level1_boxes
    nbr_levels = len(refinement_boxes) + 1
    kwargs["max_mhd_level"] = 1 if coupled else nbr_levels
    if "final_time" in kwargs:  # instead of a number of steps
        time_step_nbr = None
    sim = ph.Simulation(
        time_step=0.001,
        time_step_nbr=time_step_nbr,
        cells=cells,
        dl=dl,
        refinement_boxes=refinement_boxes,
        model_options=["MHDModel", "HybridModel"] if coupled else ["MHDModel"],
        interp_order=interp_order,
        smallest_patch_size=6,
        reconstruction="WENOZ",
        limiter="None",
        riemann="Rusanov",
        mhd_timestepper="TVDRK3",
        hall=True,
        **kwargs,
    )
    pops = populations(ppc, seed) if coupled else {}
    ph.MHDModel(density=rho, vx=vx, vy=vy, vz=vz, bx=bx, by=by, bz=bz, p=p, **pops)
    if coupled:
        ph.ElectronModel(closure="isothermal", Te=Te)
    return sim


def by_suffix(data, suffix):
    """the entry of a name -> patch datas dict whose name ends with suffix"""
    keys = [k for k in data if k.endswith(suffix)]
    assert len(keys) == 1, (suffix, list(data))
    return data[keys[0]]


class PatchArray:
    """a field of one patch, indexed by AMR index: centering is 'primal' or 'dual' per
    direction"""

    def __init__(self, patch_data, centering):
        self.lower = np.asarray(patch_data.lower, dtype=int)
        self.upper = np.asarray(patch_data.upper, dtype=int)
        self.ghosts = int(patch_data.nGhosts)
        self.centering = centering
        shape = [
            u - l + 1 + (1 if c == "primal" else 0) + 2 * self.ghosts
            for l, u, c in zip(self.lower, self.upper, centering)
        ]
        self.data = np.asarray(patch_data.data).reshape(shape)

    def at(self, i, j):
        g = self.ghosts
        return self.data[i - self.lower[0] + g, j - self.lower[1] + g]

    def amr_range(self, d, ghosts=None):
        g = self.ghosts if ghosts is None else ghosts
        up = self.upper[d] + (1 if self.centering[d] == "primal" else 0)
        return range(self.lower[d] - g, up + g + 1)


B_centerings = {
    "x": ("primal", "dual"),
    "y": ("dual", "primal"),
    "z": ("dual", "dual"),
}
cell_centered = ("dual", "dual")


def mhd_state(dw, level):
    """per patch (in the order of the patches), the MHD state as PatchArrays"""
    st = dw.getMHDState(level)

    def name(match):
        return next(k for k in st if match(k))

    names = {
        "rho": (name(lambda k: k.endswith("rho")), cell_centered),
        "Etot": (name(lambda k: k.endswith("Etot")), cell_centered),
    }
    for c in "xyz":
        names["rhoV" + c] = (
            name(lambda k, c=c: "rhoV" in k and k.endswith(c)),
            cell_centered,
        )
        names["B" + c] = (
            name(lambda k, c=c: "rhoV" not in k and k.endswith("_" + c)),
            B_centerings[c],
        )
    npatches = len(st[names["rho"][0]])
    return [
        {q: PatchArray(st[name][ip], cen) for q, (name, cen) in names.items()}
        for ip in range(npatches)
    ]


def hybrid_B(dw, level):
    pl = dw.getPatchLevel(level)
    comps = {"x": pl.getBx(), "y": pl.getBy(), "z": pl.getBz()}
    return [
        {c: PatchArray(comps[c][ip], B_centerings[c]) for c in "xyz"}
        for ip in range(len(comps["x"]))
    ]


def cell_state(patch, i, j, pops):
    """what the spawn makes in cell (i, j) of a patch of the MHD state: n, V, Pi"""
    rho = patch["rho"].at(i, j)
    V = np.array([patch["rhoV" + c].at(i, j) for c in "xyz"]) / rho
    B = np.array(
        [
            0.5 * (patch["Bx"].at(i, j) + patch["Bx"].at(i + 1, j)),
            0.5 * (patch["By"].at(i, j) + patch["By"].at(i, j + 1)),
            patch["Bz"].at(i, j),
        ]
    )
    P = (gamma - 1) * (patch["Etot"].at(i, j) - 0.5 * rho * V @ V - 0.5 * B @ B)
    mbar = sum(pop["fraction"] * pop["mass"] for pop in pops.values())
    n = rho / mbar
    ne = n * sum(pop["fraction"] * pop["charge"] for pop in pops.values())
    return n, V, P - ne * Te, rho


def particles_by_cell(patch_datas):
    """AMR cell -> (weights, velocities, deltas) of the particles of a list of patch datas"""
    cells = {}
    for pd in patch_datas:
        part = pd.data
        icell = np.asarray(part.iCell).reshape(-1, 2)
        w = np.asarray(part.weight)
        v = np.asarray(part.v).reshape(-1, 3)
        delta = np.asarray(part.delta).reshape(-1, 2)
        for k, c in enumerate(map(tuple, icell)):
            cells.setdefault(c, []).append((w[k], v[k], delta[k]))
    return {
        c: (
            np.array([p[0] for p in ps]),
            np.array([p[1] for p in ps]),
            np.array([p[2] for p in ps]),
        )
        for c, ps in cells.items()
    }


def sorted_particles(weights, velocities, deltas):
    """the particles of a cell as rows (w, v, delta), sorted, to compare two holders"""
    rows = np.column_stack([weights, velocities, deltas])
    return rows[np.lexsort(rows.T[::-1])]
