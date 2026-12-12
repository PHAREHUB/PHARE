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


def bz_and_gradient_on_plate(x, y, sources):
    """b_z, d(b_z)/dx and d(b_z)/dy on the plane z = 0."""
    x, y = np.broadcast_arrays(np.asarray(x, dtype=float), np.asarray(y, dtype=float))
    bz = np.zeros(x.shape)
    dbz_dx = np.zeros(x.shape)
    dbz_dy = np.zeros(x.shape)
    for F, (x0, y0, z0) in sources:
        X, Y, Z = x - x0, y - y0, -z0
        r2 = X * X + Y * Y + Z * Z
        bz += F * Z / r2**1.5
        dbz_dx += -3.0 * F * Z * X / r2**2.5
        dbz_dy += -3.0 * F * Z * Y / r2**2.5
    return bz, dbz_dx, dbz_dy


class Twist:
    """
    The twisting motion of the paper (its Eqs. 14-15), applied to the inner positive polarity:

        u = grad(psi) x z,   psi = psi0 tanh(a1 bz^2) tanh^4(a2 bz^2)

    The flow follows the contours of b_z on the plate, so it does not change b_z there. psi
    depends on b_z^2 only, so the same formula would also twist the other three polarities:
    the negative ones are left out by keeping b_z > 0 (psi and many of its derivatives vanish
    on the inversion line), the outer positive one by a smooth cut in x placed where psi is
    negligible. psi0 is set so that the largest speed is `speed`.

    The motion is switched on by the ramp of the paper, 1/2 tanh[2 (t - 10) / 3] + 1/2.
    """

    A1 = 9e-4
    A2 = 3e-3
    X_CUT = 0.15
    X_CUT_WIDTH = 0.03
    T_RAMP = 10.0
    RAMP_WIDTH = 1.5

    def __init__(self, sources, speed=1.5e-3, t_ramp=None, ramp_width=None):
        self.sources = sources
        self.t_ramp = self.T_RAMP if t_ramp is None else t_ramp
        self.ramp_width = self.RAMP_WIDTH if ramp_width is None else ramp_width
        self.psi0 = 1.0
        x = np.linspace(BOX_LOWER[0], BOX_UPPER[0], 1301)
        y = np.linspace(BOX_LOWER[1], BOX_UPPER[1], 821)
        ux, uy = self.velocity(*np.meshgrid(x, y, indexing="ij"))
        self.psi0 = speed / np.sqrt(ux**2 + uy**2).max()

    def ramp(self, t):
        return 0.5 * np.tanh((t - self.t_ramp) / self.ramp_width) + 0.5

    def velocity(self, x, y):
        """(ux, uy) on the plate at full speed (ramp = 1), paper coordinates."""
        bz, dbz_dx, dbz_dy = bz_and_gradient_on_plate(x, y, self.sources)
        b2 = bz * bz
        t1, t2 = np.tanh(self.A1 * b2), np.tanh(self.A2 * b2)
        dpsi_db = self.psi0 * (
            2.0 * self.A1 * bz * (1.0 - t1 * t1) * t2**4
            + t1 * 4.0 * t2**3 * (1.0 - t2 * t2) * 2.0 * self.A2 * bz
        )
        return self._mask(x, bz) * dpsi_db * dbz_dy, -self._mask(
            x, bz
        ) * dpsi_db * dbz_dx

    def _mask(self, x, bz):
        return (
            np.where(bz > 0, 1.0, 0.0)
            * 0.5
            * (1.0 - np.tanh((x - self.X_CUT) / self.X_CUT_WIDTH))
        )

    def potential(self, x, y):
        """
        Potential of the electric field of the motion at full speed: E = -u x b_z z = -grad(phi).
        With u = grad(psi) x z this is E = b_z grad(psi) = grad(G), G(b) the integral of
        b psi'(b), so phi = -G(b_z).
        """
        if not hasattr(self, "_g_table"):
            b = np.linspace(0.0, 40.0, 40001)
            b2 = b * b
            t1, t2 = np.tanh(self.A1 * b2), np.tanh(self.A2 * b2)
            b_dpsi = b * (
                2.0 * self.A1 * b * (1.0 - t1 * t1) * t2**4
                + t1 * 4.0 * t2**3 * (1.0 - t2 * t2) * 2.0 * self.A2 * b
            )
            g = np.concatenate(
                [[0.0], np.cumsum(0.5 * (b_dpsi[1:] + b_dpsi[:-1]) * np.diff(b))]
            )
            self._g_table = (b, g)
        bz, _, _ = bz_and_gradient_on_plate(x, y, self.sources)
        b, g = self._g_table
        return -self._mask(x, bz) * self.psi0 * np.interp(np.abs(bz), b, g)


# height of the hyperbolic flux tube on the axis x = y = 0 (where Q is largest), computed by
# tracing the field lines of the analytic field
HFT_HEIGHT = {150: 0.149, 120: 0.169}


def hft_field_strength(angle):
    """|b| at the centre of the hyperbolic flux tube (2.23 for 150 deg, 3.83 for 120 deg)."""
    b = point_b(0.0, 0.0, HFT_HEIGHT[angle], SOURCES[angle])
    return float(np.sqrt((b**2).sum()))
