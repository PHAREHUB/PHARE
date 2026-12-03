#!/usr/bin/env python3

import numpy as np

import pyphare.pharein as ph

cells = 40

ph.Simulation(
    time_step=0.001,
    time_step_nbr=10,
    cells=cells,
    dl=0.2,
    refinement_boxes={"L0": {"B0": [(10,), (29,)]}, "L1": {"B0": [(25,), (54,)]}},
    refined_particle_nbr=2,
    smallest_patch_size=6,
    largest_patch_size=20,
    nesting_buffer=1,
)


def density(x):
    return 1.0 + 0.0 * x


def bx(x):
    return 1.0 + 0.0 * x


def by(x):
    return 0.1 * np.sin(2.0 * np.pi * x / (cells * 0.2))


def zero(x):
    return 0.0 * x


def vth(x):
    return 0.3 + 0.0 * x


ph.MaxwellianFluidModel(
    bx=bx,
    by=by,
    bz=zero,
    protons={
        "charge": 1,
        "density": density,
        "vbulkx": zero,
        "vbulky": zero,
        "vbulkz": zero,
        "vthx": vth,
        "vthy": vth,
        "vthz": vth,
        "nbr_part_per_cell": 20,
        "init": {"seed": 1337},
    },
)
ph.ElectronModel(closure="isothermal", Te=0.1)
