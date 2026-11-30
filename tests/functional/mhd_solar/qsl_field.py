"""
Magnetic field of the quasi-separatrix-layer configuration of
Aulanier, Pariat & Demoulin 2005 (A&A 444, 961): four point sources under the plane z = 0,

    b(r) = sum_i F_i (r - r_i) / |r - r_i|^3

Coordinates here are the paper's (box x in [-0.65, 0.65], y in [-0.41, 0.41], z in [0, 0.65]).
"""

import numpy as np

# (F, (x, y, z)) per source, for the two inner-bipole angles of the paper (Table 1)
SOURCES = {
    150: (
        (1.0, (0.5, 0.0, -0.2)),
        (-1.0, (-0.5, 0.0, -0.2)),
        (0.4, (-0.0866, 0.05, -0.1)),
        (-0.4, (0.0866, -0.05, -0.1)),
    ),
    120: (
        (1.0, (0.5, 0.0, -0.2)),
        (-1.0, (-0.5, 0.0, -0.2)),
        (0.4, (-0.05, 0.0866, -0.1)),
        (-0.4, (0.05, -0.0866, -0.1)),
    ),
}

BOX_LOWER = np.array([-0.65, -0.41, 0.0])
BOX_UPPER = np.array([0.65, 0.41, 0.65])
ALFVEN_SPEED = 0.2  # c0 of the paper: rho = b^2 / c0^2


def point_b(x, y, z, sources):
    """Point values (bx, by, bz)."""
    x, y, z = np.broadcast_arrays(*(np.asarray(a, dtype=float) for a in (x, y, z)))
    b = np.zeros((3,) + x.shape)
    for F, (x0, y0, z0) in sources:
        X, Y, Z = x - x0, y - y0, z - z0
        r3 = (X * X + Y * Y + Z * Z) ** 1.5
        b[0] += F * X / r3
        b[1] += F * Y / r3
        b[2] += F * Z / r3
    return b


def _corner(u, v, w):
    # flux of r/r^3 through the quadrant [0,u]x[0,v] of a plane at distance w > 0
    return np.arctan2(u * v, w * np.sqrt(u * u + v * v + w * w))


def face_average(component, x, y, z, dl, sources):
    """
    Average of b_component over the rectangular cell face normal to `component`,
    centred at (x, y, z), of a mesh of spacing dl. It is exact, so the discrete divergence
    of the three face-centred components vanishes to round-off (Gauss theorem: no source
    inside a cell). Only valid on the mesh of spacing dl, i.e. on the root level.
    """
    x, y, z = np.broadcast_arrays(*(np.asarray(a, dtype=float) for a in (x, y, z)))
    out = np.zeros(x.shape)
    for F, (x0, y0, z0) in sources:
        X, Y, Z = x - x0, y - y0, z - z0
        if component == 0:
            u, v, w, du, dv = Y, Z, X, dl[1], dl[2]
        elif component == 1:
            u, v, w, du, dv = Z, X, Y, dl[2], dl[0]
        else:
            u, v, w, du, dv = X, Y, Z, dl[0], dl[1]
        sign = np.where(w >= 0, 1.0, -1.0)
        wa = np.maximum(np.abs(w), 1e-300)
        flux = (
            _corner(u + du / 2, v + dv / 2, wa)
            - _corner(u - du / 2, v + dv / 2, wa)
            - _corner(u + du / 2, v - dv / 2, wa)
            + _corner(u - du / 2, v - dv / 2, wa)
        )
        out += F * sign * flux / (du * dv)
    return out


def vector_potential(x, y, z, sources):
    """
    A such that curl A = b: each source is a monopole whose singular line (Dirac string)
    runs straight down from the source, so it never enters z >= 0.
        A_i = F_i (-Y, X, 0) / (r (r + Z))
    """
    x, y, z = np.broadcast_arrays(*(np.asarray(a, dtype=float) for a in (x, y, z)))
    a = np.zeros((3,) + x.shape)
    for F, (x0, y0, z0) in sources:
        X, Y, Z = x - x0, y - y0, z - z0
        r = np.sqrt(X * X + Y * Y + Z * Z)
        denom = r * (r + Z)
        a[0] += -F * Y / denom
        a[1] += F * X / denom
    return a


# height of the hyperbolic flux tube on the axis x = y = 0 (where Q is largest), computed by
# tracing the field lines of the analytic field
HFT_HEIGHT = {150: 0.149, 120: 0.169}


def hft_field_strength(angle):
    """|b| at the centre of the hyperbolic flux tube (2.23 for 150 deg, 3.83 for 120 deg)."""
    b = point_b(0.0, 0.0, HFT_HEIGHT[angle], SOURCES[angle])
    return float(np.sqrt((b**2).sum()))
