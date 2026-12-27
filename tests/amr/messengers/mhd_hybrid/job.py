#!/usr/bin/env python3
#
# MHD on level 0, hybrid on level 1 placed by tagging on a compact bump of Bz; every other
# quantity smooth, varying below the tagging threshold.

import numpy as np

import pyphare.pharein as ph

cells = (32, 32)
dl = (0.5, 0.5)
L = (cells[0] * dl[0], cells[1] * dl[1])
kx, ky = 2 * np.pi / L[0], 2 * np.pi / L[1]

ph.Simulation(
    time_step=0.001,
    time_step_nbr=1,
    cells=cells,
    dl=dl,
    refinement="tagging",
    max_nbr_levels=2,
    max_mhd_level=1,
    model_options=["MHDModel", "HybridModel"],
    interp_order=1,
    smallest_patch_size=6,
    tagging_threshold=0.1,
    reconstruction="WENOZ",
    limiter="None",
    riemann="Rusanov",
    mhd_timestepper="TVDRK3",
    hall=True,
    # the Ohm's law of the hybrid level, which the E of the MHD level takes too
    resistivity=0.05,
    hyper_resistivity=0.01,
)


# the bump the test also adds elsewhere to grow the hybrid level, see test_mhd_hybrid.cpp
def bump(x, y, x0, y0, amplitude=0.6, radius=1.5):
    r2 = ((x - x0) ** 2 + (y - y0) ** 2) / radius**2
    return amplitude * np.where(r2 < 1, (1 - r2) ** 3, 0.0)


ph.MHDModel(
    density=lambda x, y: 1.0 + 0.05 * np.sin(kx * x) * np.cos(ky * y),
    vx=lambda x, y: 0.1 * np.cos(ky * y),
    vy=lambda x, y: 0.1 * np.sin(kx * x),
    vz=lambda x, y: 0.05 + 0 * x,
    bx=lambda x, y: 1.0 + 0.05 * np.cos(ky * y),
    by=lambda x, y: 0.05 * np.sin(kx * x),
    bz=lambda x, y: bump(x, y, 4.0, 4.0),
    p=lambda x, y: 1.0 + 0.05 * np.cos(kx * x) * np.sin(ky * y),
    protons={
        "mass": 1.0,
        "fraction": 0.8,
        "nbr_part_per_cell": 20,
        "init": {"seed": 2026},
    },
    heavy={
        "mass": 4.0,
        "charge": 4.0,  # with the Hall term in MHD: one charge per unit mass (pharein)
        "fraction": 0.2,
        "nbr_part_per_cell": 20,
        "init": {"seed": 2027},
    },
)
ph.ElectronModel(closure="isothermal", Te=0.1)
