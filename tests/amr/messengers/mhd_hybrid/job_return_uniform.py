#!/usr/bin/env python3
#
# MHD on level 0, hybrid on level 1 over a fixed box: a uniform state, every velocity and field
# component nonzero, so that the particles of level 1 are a uniform drifting Maxwellian. Two
# populations of different mass and charge. test_mhd_hybrid_fluxes.cpp repeats these values.

import pyphare.pharein as ph
from pyphare.core.box import Box2D
from pyphare.pharein.maxwellian_fluid_model import PARTICLE_ADIABATIC_INDEX

ph.Simulation(
    time_step=0.001,
    time_step_nbr=1,
    cells=(32, 32),
    dl=(0.5, 0.5),
    refinement_boxes={"L0": {"B0": Box2D(8, 23)}},
    max_mhd_level=1,
    model_options=["MHDModel", "HybridModel"],
    interp_order=1,
    smallest_patch_size=6,
    reconstruction="WENOZ",
    limiter="None",
    riemann="Rusanov",
    mhd_timestepper="TVDRK3",
    gamma=PARTICLE_ADIABATIC_INDEX,
    hall=True,
    coupled_boundary_flux="moments",
)

ph.MHDModel(
    density=lambda x, y: 1.0 + 0 * x,
    vx=lambda x, y: 0.3 + 0 * x,
    vy=lambda x, y: -0.2 + 0 * x,
    vz=lambda x, y: 0.25 + 0 * x,
    bx=lambda x, y: 0.6 + 0 * x,
    by=lambda x, y: 0.4 + 0 * x,
    bz=lambda x, y: -0.5 + 0 * x,
    p=lambda x, y: 1.2 + 0 * x,
    protons={
        "mass": 1.0,
        "charge": 1.0,
        "fraction": 0.8,
        "nbr_part_per_cell": 25,
        "init": {"seed": 2026},
    },
    alphas={
        "mass": 4.0,
        "charge": 4.0,  # with the Hall term in MHD: one charge per unit mass (pharein)
        "fraction": 0.2,
        "nbr_part_per_cell": 25,
        "init": {"seed": 2027},
    },
)
ph.ElectronModel(closure="isothermal", Te=0.2)
