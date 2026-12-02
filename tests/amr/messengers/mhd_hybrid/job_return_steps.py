#!/usr/bin/env python3
#
# MHD on level 0, hybrid on level 1 over two abutting boxes (two patches meeting inside the
# level), a smooth state with every quantity varying and B divergence free on the grid, for the
# steps of test_mhd_hybrid_reflux.cpp.

import numpy as np

import pyphare.pharein as ph
from pyphare.core.box import Box

cells = (32, 32)
dl = (0.5, 0.5)
L = (cells[0] * dl[0], cells[1] * dl[1])
kx, ky = 2 * np.pi / L[0], 2 * np.pi / L[1]

ph.Simulation(
    time_step=0.001,
    time_step_nbr=1,
    cells=cells,
    dl=dl,
    refinement_boxes={"L0": {"B0": Box((8, 8), (15, 23)), "B1": Box((16, 8), (23, 23))}},
    max_mhd_level=1,
    model_options=["MHDModel", "HybridModel"],
    interp_order=1,
    smallest_patch_size=6,
    reconstruction="WENOZ",
    limiter="None",
    riemann="Rusanov",
    mhd_timestepper="TVDRK3",
    hall=True,
)

ph.MHDModel(
    density=lambda x, y: 1.0 + 0.3 * np.sin(kx * x) * np.cos(ky * y),
    vx=lambda x, y: 0.2 * np.cos(ky * y),
    vy=lambda x, y: 0.15 * np.sin(kx * x),
    vz=lambda x, y: 0.1 * np.sin(kx * x + ky * y),
    bx=lambda x, y: 1.0 + 0.2 * np.cos(ky * y),
    by=lambda x, y: 0.3 * np.sin(kx * x),
    bz=lambda x, y: 0.25 * np.cos(kx * x),
    p=lambda x, y: 1.0 + 0.25 * np.cos(kx * x) * np.sin(ky * y),
    protons={
        "mass": 1.0,
        "charge": 1.0,
        "fraction": 0.8,
        "nbr_part_per_cell": 50,
        "init": {"seed": 2026},
    },
    alphas={
        "mass": 4.0,
        "charge": 4.0,  # with the Hall term in MHD: one charge per unit mass (pharein)
        "fraction": 0.2,
        "nbr_part_per_cell": 50,
        "init": {"seed": 2027},
    },
)
ph.ElectronModel(closure="isothermal", Te=0.1)
