#!/usr/bin/env python3

import copy
import os
import unittest

import numpy as np
from ddt import data, ddt

import pyphare.pharein as ph
from pyphare.core.box import Box1D
from pyphare.pharein import ElectromagDiagnostics, ElectronModel
from pyphare.pharesee.hierarchy import hierarchy_from
from pyphare.pharesee.hierarchy.fromh5 import h5_filename_from, h5_time_grp_key
from pyphare.pharesee.hierarchy.hierarchy import format_timestamp
from pyphare.simulator.simulator import Simulator


def setup_model(ppc):
    def density(x):
        return 1.0

    def by(x):
        return 0.0

    def bz(x):
        return 0.0

    def bx(x):
        return 1.0

    def vx(x):
        return 0.0

    def vy(x):
        return 0.0

    def vz(x):
        return 0.0

    def vthx(x):
        return 1.00

    def vthy(x):
        return 1.00

    def vthz(x):
        return 1.00

    vvv = {
        "vbulkx": vx,
        "vbulky": vy,
        "vbulkz": vz,
        "vthx": vthx,
        "vthy": vthy,
        "vthz": vthz,
    }

    model = ph.MaxwellianFluidModel(
        bx=bx,
        by=by,
        bz=bz,
        protons={"charge": 1, "density": density, **vvv, "nbr_part_per_cell": ppc},
    )
    ElectronModel(closure="isothermal", Te=0.12)
    return model


out = "phare_outputs/diagnostic_ts_test/"
simArgs = {
    "smallest_patch_size": 10,
    "largest_patch_size": 10,
    "time_step_nbr": 20,
    "time_step": 0.001,
    "cells": 10,
    "dl": 0.2,
    "diag_options": {"format": "phareh5", "options": {"dir": out, "mode": "overwrite"}},
    "strict": True,
}


@ddt
class DiagnosticsTest(unittest.TestCase):
    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        self.simulator = None

    def setUp(self):
        from pyphare.simulator.simulator import startMPI

        startMPI()

    def tearDown(self):
        if self.simulator is not None:
            self.simulator.reset()
        self.simulator = None

    def ddt_test_id(self):
        return self._testMethodName.split("_")[-1]

    @data("phareh5", "pharevtkhdf")
    def test_dumps_carry_the_requested_time_not_the_time_reached(self, format):
        """The time reached is the sum of the steps: from the 9th step of 0.001 on it is
        0.009000000000000001, not the 0.009 the user asked for. A dump must carry the requested
        time. VTKHDF keeps the full double (PHARE_DIAG_DOUBLES builds), so the drift would show
        at once; phareh5 keeps 10 decimals, which hide it here, so for phareh5 this checks the
        labels reach the file."""
        import h5py  # see doc/conventions.md section 2.1.1

        nbr = simArgs["time_step_nbr"]
        requested = [round(i * 0.001, 3) for i in range(nbr + 1)]  # as typed: 0.009
        diag_out = f"phare_outputs/diagnostic_ts_requested_{format}"
        simInput = copy.deepcopy(simArgs)
        simInput["diag_options"] = {
            "format": format,
            "options": {"dir": diag_out, "mode": "overwrite"},
        }
        ph.global_vars.sim = None
        simulation = ph.Simulation(**simInput)
        setup_model(10)
        ElectromagDiagnostics(quantity="B", write_timestamps=np.array(requested))

        if simulation.dry_run:
            return

        self.simulator = Simulator(simulation).initialize()
        reached = [self.simulator.currentTime()]
        while not self.simulator.cpp_sim.finished():
            self.simulator.advance()
            reached.append(self.simulator.currentTime())
        self.simulator.reset()  # closes the files
        self.simulator = None

        self.assertEqual(len(reached), len(requested))
        # without a drift this test proves nothing
        self.assertNotEqual(reached, requested)

        if format == "pharevtkhdf":
            with h5py.File(f"{diag_out}/EM_B.vtkhdf", "r") as h5_file:
                values = h5_file["VTKHDF/Steps/Values"]
                # float diagnostic builds store float32, which hides the drift: there only the
                # wiring is checked
                np.testing.assert_array_equal(
                    values[:], np.array(requested, dtype=values.dtype)
                )
        else:
            diagInfo = next(iter(simulation.diagnostics.values()))
            with h5py.File(
                os.path.join(diag_out, h5_filename_from(diagInfo)), "r"
            ) as h5_file:
                written = sorted(h5_file[h5_time_grp_key].keys(), key=float)
            self.assertEqual(written, [format_timestamp(t) for t in requested])

    @data(
        ({"L0": {"B0": Box1D(10, 14), "B1": Box1D(15, 19)}}),
    )
    def test_hierarchy_timestamp_cadence(self, refinement_boxes):
        dim = refinement_boxes["L0"]["B0"].ndim

        time_step = 0.001
        # time_step_nbr chosen to force diagnostics dumping double imprecision cadence calculations accuracy testing
        time_step_nbr = 101
        final_time = time_step * time_step_nbr

        for trailing in [0, 1]:  # 1 = skip init dumps
            for i in [2, 3]:
                simInput = simArgs.copy()
                diag_outputs = f"phare_outputs_hierarchy_timestamp_cadence_{dim}_{self.ddt_test_id()}_{i}"
                simInput["diag_options"]["options"]["dir"] = diag_outputs
                simInput["time_step_nbr"] = time_step_nbr

                ph.global_vars.sim = None
                simulation = ph.Simulation(**simInput)
                setup_model(10)

                timestamps = np.arange(0, final_time, time_step * i)[trailing:]
                for quantity in ["B"]:
                    ElectromagDiagnostics(
                        quantity=quantity,
                        write_timestamps=timestamps,
                        flush_every=10000,  # issues seen at t=46.42300 in mpirun -n 2
                    )

                Simulator(simulation).run()

                if simulation.dry_run:
                    return

                for diagInfo in simulation.diagnostics.values():
                    h5_filename = os.path.join(diag_outputs, h5_filename_from(diagInfo))
                    self.assertTrue(os.path.exists(h5_filename))

                    hier = hierarchy_from(h5_filename=h5_filename)

                    time_hier_keys = list(hier.time_hier.keys())
                    self.assertEqual(len(time_hier_keys), len(timestamps))

                    for i, timestamp in enumerate(time_hier_keys):
                        self.assertEqual(format_timestamp(timestamps[i]), timestamp)


if __name__ == "__main__":
    unittest.main()
