import os
import unittest
from datetime import datetime

import numpy as np

import pyphare.pharein as ph
from pyphare.pharein import ElectronModel


def parse_cli_args(pop_from_sys=True):
    import sys

    r = sys.argv[1:].copy()
    if pop_from_sys:  # args can interfere with other things
        sys.argv = [sys.argv[0]]
    return r


# Block accidental dictionary key rewrites
class NoOverwriteDict(dict):
    def __init__(self, dict):
        for k, v in dict.items():
            self[k] = v

    def __setitem__(self, k, v):
        if k in self.keys():
            raise ValueError("Key is already present")
        else:
            return super().__setitem__(k, v)


def basicSimulatorArgs(dim: int, interp: int, **kwargs):
    from pyphare.pharein.simulation import check_patch_size, valid_refined_particle_nbr

    cells = kwargs.get("cells", [20 for i in range(dim)])
    if not isinstance(cells, (list, tuple)):
        cells = [cells] * dim

    _, smallest_patch_size = check_patch_size(dim, interp_order=interp, cells=cells)
    dl = [1.0 / v for v in cells]
    b0 = [[3] * dim, [12] * dim]
    args = {
        "interp_order": interp,
        "smallest_patch_size": smallest_patch_size,
        "largest_patch_size": [20] * dim,
        "time_step_nbr": 1000,
        "final_time": 1.0,
        "cells": cells,
        "dl": dl,
        "refinement_boxes": {"L0": {"B0": b0}},
        "refined_particle_nbr": valid_refined_particle_nbr[dim][interp][0],
        "diag_options": {},
        "nesting_buffer": 1,
        "strict": True,
    }
    for k, v in kwargs.items():
        if k in args:
            args[k] = v

    return args


def composite_mass(particles, time):
    """mass of the plasma, from a hierarchy of domain particles: each cell is counted on the
    finest level that covers it, in units of a level 0 cell at density 1"""
    mass = 0
    nbr_levels = particles.levelNbr(time)
    for ilvl in range(nbr_levels):
        finer = particles.level(ilvl + 1, time).patches if ilvl + 1 < nbr_levels else []
        for patch in particles.level(ilvl, time).patches:
            (patch_data,) = patch.patch_datas.values()
            ions = patch_data.dataset
            iCell = np.asarray(ions.iCells).reshape(ions.size(), -1) * 2
            hidden = np.zeros(ions.size(), dtype=bool)
            for box in (fine_patch.box for fine_patch in finer):
                hidden |= np.all((iCell >= box.lower) & (iCell <= box.upper), axis=1)
            mass += ions.weights[~hidden].sum() / 2 ** (ilvl * iCell.shape[1])
    return mass


def meshify(*xyz):
    if all(isinstance(v, np.ndarray) for v in xyz):
        return xyz
    return np.meshgrid(*xyz, indexing="ij")


def pi_over_max_domain():
    return [np.pi / max_domain for max_domain in ph.global_vars.sim.simulation_domain()]


def fn_periodic(sim, *xyz):
    from pyphare.pharein.global_vars import sim

    L = sim.simulation_domain()
    return np.asarray(
        [0.1 * np.cos(2 * np.pi * v / L[i]) for i, v in enumerate(xyz)]
    ).prod(axis=0)


def periodic_offset(x, L):
    """offset from the domain center, ~ x - L/2 near the center but periodic over L"""
    return L / np.pi * np.sin(np.pi * (x - 0.5 * L) / L)


def density_1d_periodic(sim, x):
    xmax = sim.simulation_domain()[0]
    background_particles = 0.3  # avoids 0 density
    return 1.0 / np.cosh(periodic_offset(x, xmax) ** 2 + background_particles)


def density_2d_periodic(sim, x, y):
    xmax, ymax = sim.simulation_domain()
    background_particles = 0.3  # avoids 0 density
    xx, yy = meshify(x, y)
    return (
        np.exp(-(periodic_offset(xx, xmax) ** 2))
        * np.exp(-(periodic_offset(yy, ymax) ** 2))
        + background_particles
    )


def density_3d_periodic(sim, x, y, z):
    xmax, ymax, zmax = sim.simulation_domain()
    background_particles = 0.3  # avoids 0 density
    xx, yy, zz = meshify(x, y, z)
    r = (
        np.exp(-(periodic_offset(xx, xmax) ** 2))
        * np.exp(-(periodic_offset(yy, ymax) ** 2))
        * np.exp(-(periodic_offset(zz, zmax) ** 2))
        + background_particles
    )
    return r


def defaultPopulationSettings(sim, density_fn, vbulk_fn):
    return {
        "charge": 1,
        "density": lambda *xyz: density_fn(sim, *xyz),
        "vbulkx": lambda *xyz: vbulk_fn(sim, *xyz) + 0.01,
        "vbulky": lambda *xyz: vbulk_fn(sim, *xyz) + 0.02,
        "vbulkz": lambda *xyz: vbulk_fn(sim, *xyz) + 0.03,
        "vthx": lambda *xyz: 1,
        "vthy": lambda *xyz: 1,
        "vthz": lambda *xyz: 1,
    }


def makeBasicModel(extra_pops=None):
    if extra_pops is None:
        extra_pops = {}
    sim = ph.global_vars.sim
    _density_fn_periodic = globals()["density_" + str(sim.ndim) + "d_periodic"]

    pops = {
        "protons": {
            **defaultPopulationSettings(sim, _density_fn_periodic, fn_periodic),
            "nbr_part_per_cell": 100,
            "init": {"seed": 1337},
        },
        "alpha": {
            **defaultPopulationSettings(sim, _density_fn_periodic, fn_periodic),
            "nbr_part_per_cell": 100,
            "init": {"seed": 13337},
        },
    }
    pops.update(extra_pops)
    return ph.MaxwellianFluidModel(
        bx=lambda *xyz: fn_periodic(sim, *xyz) + 0.04,
        by=lambda *xyz: fn_periodic(sim, *xyz) + 0.05,
        bz=lambda *xyz: fn_periodic(sim, *xyz) + 0.06,
        **pops,
    )


def populate_simulation(dim, interp, **input):
    ph.global_vars.sim = None
    simulation = ph.Simulation(**basicSimulatorArgs(dim, interp, **input))
    extra_pops = {}
    if "populations" in input:
        for pop, vals in input["populations"].items():
            extra_pops[pop] = defaultPopulationSettings()
            extra_pops[pop].update(vals)

    model = makeBasicModel(extra_pops)
    if "diags_fn" in input:
        input["diags_fn"](model)

    ElectronModel(closure="isothermal", Te=0.12)

    return simulation


def diff_boxes(slice1, slice2, box, atol=None):
    from pyphare.core.box import Box

    if atol is not None:
        ignore = np.isclose(slice1, slice2, atol=atol, rtol=0)

        def _diff(slice0):
            slice0[ignore] = 0  # set values which are within atol range to 0
            return slice0

        diff = np.abs(_diff(slice1.copy()) - _diff(slice2.copy()))
    else:
        diff = np.abs(slice1 - slice2)

    boxes = []
    if box.ndim == 1:
        x1 = np.where(diff != 0)
        for x in zip(x1):
            x = x + box.lower[0]
            boxes += [Box([x], [x])]
    elif box.ndim == 2:
        x1, y1 = np.where(diff != 0)
        for x, y in zip(x1, y1):
            x = x + box.lower[0]
            y = y + box.lower[1]
            boxes += [Box([x, y], [x, y])]
    elif box.ndim == 3:
        x1, y1, z1 = np.where(diff != 0)
        for x, y, z in zip(x1, y1, z1):
            x = x + box.lower[0]
            y = y + box.lower[1]
            z = z + box.lower[2]
            boxes += [Box([x, y, z], [x, y, z])]
    return boxes


class SimulatorTest(unittest.TestCase):
    test_kwargs = ("rethrow",)

    def tearDown(self):
        self.clean_up_diags_dirs()

    def setUp(self):
        from pyphare.simulator.simulator import startMPI

        startMPI()

    def datetime_now(self):
        return datetime.now()

    def datetime_diff(self, then):
        return (datetime.now() - then).total_seconds()

    def ddt_test_id(self):
        return self._testMethodName.split("_")[-1]

    def pop(kwargs):
        for key in SimulatorTest.test_kwargs:
            if key in kwargs:
                kwargs.pop(key)
        return kwargs

    old_failureException = unittest.TestCase.failureException

    @property  # intercept test failure to not delete diags in case
    def failureException(self):
        self.success = False
        return self.old_failureException

    def register_diag_dir_for_cleanup(self, diag_dir):
        self.diag_dirs += [diag_dir]

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **SimulatorTest.pop(kwargs.copy()))
        self.rethrow_ = True
        for key in SimulatorTest.test_kwargs:
            if key in kwargs:
                super().__setattr__(f"{key}_", kwargs[key])
        self.diag_dirs = []  # cleanup after tests
        self.success = True

    def run(self, result=None):
        self._outcome = result
        super().run(result)

    def unique_diag_dir(self, sim):
        from pyphare import cpp

        return f"{self._testMethodName}/{cpp.mpi_size()}/{cpp.simulator_id(sim)}"

    def simulation(self, **kwargs):
        """
        Override diagnostics and restarts directories to prevent resuse across tests
        This happens because we do not know the C++ simulation identifier (pybind module name)
        Before we populate the python Simulation class

        interp_order is deliberately not defaulted here. pharein derives it from
        model_options -- 1 for a hybrid run, none at all for MHD-only -- and a
        default of 1 forwarded unconditionally overrode that derivation, so every
        MHD-only deck built through this helper asked for the coupled hybrid+MHD
        pybind module instead of the MHD-only one.
        """
        ph.global_vars.sim = None
        sim = ph.Simulation(**kwargs)
        base = sim.diag_options["options"]["dir"]
        test_output = self.unique_diag_dir(sim)
        if base.endswith(test_output):
            return sim  # already applied!
        test_output = f"{base}/{test_output}"
        os.makedirs(test_output, exist_ok=True)
        sim.diag_options["options"]["dir"] = test_output
        self.register_diag_dir_for_cleanup(test_output)
        if sim.restart_options:
            sim.restart_options["dir"] = test_output
        return sim

    def clean_up_diags_dirs(self):
        from pyphare import cpp

        cpp.mpi_barrier()
        if cpp.mpi_rank() == 0 and self.success:
            import os
            import shutil

            for diag_dir in self.diag_dirs:
                if os.path.exists(diag_dir):
                    shutil.rmtree(diag_dir)
        cpp.mpi_barrier()
