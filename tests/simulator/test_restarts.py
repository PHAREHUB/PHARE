import contextlib
import copy
import datetime
import unittest
from datetime import timedelta
from pathlib import Path
from time import sleep

import numpy as np
from ddt import data, ddt, unpack

import pyphare.pharein as ph
from pyphare import cpp
from pyphare.pharesee.hierarchy.fromh5 import get_all_available_quantities_from_h5
from pyphare.pharesee.hierarchy.patchdata import ParticleData
from pyphare.pharesee.run import Run
from pyphare.simulator.simulator import Simulator
from tests.diagnostic import dump_all_diags
from tests.simulator import SimulatorTest


def permute(dic, expected_num_levels):
    # from pyphare.pharein.simulation import supported_dimensions # eventually
    dims = [1]  # supported_dimensions()
    return [
        [dim, interp, dic, expected_num_levels] for dim in dims for interp in [1, 2, 3]
    ]


def setup_model(sim, ppc=100):
    def density(x):
        return 1.0

    def bx(x):
        return 0.0

    def S(x, x0, l):
        return 0.5 * (1 + np.tanh((x - x0) / l))

    def by(x):
        L = sim.simulation_domain()[0]
        v1, v2 = -1, 1.0
        return v1 + (v2 - v1) * (S(x, L * 0.25, 1) - S(x, L * 0.75, 1))

    def bz(x):
        return 0.5

    def b2(x):
        return bx(x) ** 2 + by(x) ** 2 + bz(x) ** 2

    def T(x):
        K = 1
        return 1 / density(x) * (K - b2(x) * 0.5)

    def vx(x):
        return 2.0

    def vy(x):
        return 0.0

    def vz(x):
        return 0.0

    def vxalpha(x):
        return 3.0

    def vthxyz(x):
        return T(x)

    vvv = {
        "vbulkx": vx,
        "vbulky": vy,
        "vbulkz": vz,
        "vthx": vthxyz,
        "vthy": vthxyz,
        "vthz": vthxyz,
    }
    vvvalpha = {
        "vbulkx": vxalpha,
        "vbulky": vy,
        "vbulkz": vz,
        "vthx": vthxyz,
        "vthy": vthxyz,
        "vthz": vthxyz,
    }
    model = ph.MaxwellianFluidModel(
        bx=bx,
        by=by,
        bz=bz,
        protons={
            "mass": 1,
            "charge": 1,
            "density": density,
            **vvv,
            "nbr_part_per_cell": ppc,
            "init": {"seed": 1337},
        },
        alpha={
            "mass": 4.0,
            "charge": 1,
            "density": density,
            **vvvalpha,
            "nbr_part_per_cell": ppc,
            "init": {"seed": 2334},
        },
    )
    ph.ElectronModel(closure="isothermal", Te=0.12)
    return model


timestep = 0.001
out = "phare_outputs/restarts"
simArgs = dict(
    time_step_nbr=5,
    time_step=timestep,
    cells=200,
    dl=0.3,
    diag_options=dict(format="phareh5", options=dict(dir=out, mode="overwrite")),
    restart_options=dict(dir=out, mode="overwrite"),
)


def dup(dic=None):
    if dic is None:
        dic = {}
    args = copy.deepcopy(simArgs)
    args.update(dic)
    return args


mhdArgs = dict(
    model_options=["MHDModel"],
    hyper_mode="spatial",
    eta=0.0,
    nu=0.0,
    gamma=5.0 / 3.0,
    reconstruction="Linear",
    limiter="VanLeer",
    riemann="Rusanov",
    mhd_timestepper="TVDRK2",
)


def setup_mhd_model(sim):
    L = sim.simulation_domain()[0]

    def density(x):
        return 0.3 + np.exp(-((x - L / 2) ** 2))

    def bx(x):
        return 1.0

    def cos(x):
        return 0.1 * np.cos(2 * np.pi * x / L)

    def p(x):
        return 1.0

    ph.MHDModel(density=density, vx=cos, vy=cos, vz=cos, bx=bx, by=cos, bz=cos, p=p)


def dump_mhd_diags(timestamps):
    ph.ElectromagDiagnostics(quantity="B", write_timestamps=timestamps)
    for quantity in ph.MHDDiagnostics.mhd_quantities:
        ph.MHDDiagnostics(quantity=quantity, write_timestamps=timestamps)


@ddt
class RestartsTest(SimulatorTest):
    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        self.simulator = None

    def tearDown(self):
        super().tearDown()
        if self.simulator is not None:
            self.simulator.reset()
        self.simulator = None

    def check_diags(self, diag_dir0, diag_dir1, pops, timestamps, expected_num_levels):
        if cpp.mpi_rank() > 0:
            return

        def count_levels_and_patches(qty):
            n_levels = len(qty.levels())
            n_patches = 0
            for ilvl in qty.levels():
                n_patches += len(qty.level(ilvl).patches)
            return n_levels, n_patches

        self.assertGreater(len(timestamps), 0)
        for time in timestamps:
            checks = 0

            run0 = Run(diag_dir0)

            datahier0 = get_all_available_quantities_from_h5(diag_dir0, time)
            datahier1 = get_all_available_quantities_from_h5(diag_dir1, time)

            self.assertEqual(
                set(datahier0.quantities()),
                set(datahier1.quantities()),
            )

            self.assertEqual(len(datahier0.levels()), len(datahier1.levels()))
            for ilvl in range(len(datahier0.levels())):
                self.assertEqual(
                    len(datahier0.level(ilvl).patches),
                    len(datahier1.level(ilvl).patches),
                )
                for patch0, patch1 in zip(
                    datahier0.level(ilvl).patches, datahier1.level(ilvl).patches
                ):
                    self.assertEqual(patch0.box, patch1.box)

            self.assertGreater(len(datahier0.levels()), 0)

            for ilvl, lvl0 in datahier0.levels().items():
                patch_level1 = datahier1.levels()[ilvl]
                for p_idx, patch0 in enumerate(lvl0):
                    patch1 = patch_level1.patches[p_idx]
                    for pd_key, pd0 in patch0.patch_datas.items():
                        pd1 = patch1.patch_datas[pd_key]
                        self.assertNotEqual(id(pd0), id(pd1))
                        self.assertEqual(type(pd0), type(pd1))
                        if isinstance(pd1, ParticleData):
                            self.assertEqual(
                                pd0.dataset,
                                pd1.dataset,
                                f"particles differ at time {time} level {ilvl} {patch0.box}",
                            )
                        else:
                            np.testing.assert_equal(pd0.dataset[:], pd1.dataset[:])
                        checks += 1

            n_levels, n_patches = count_levels_and_patches(
                run0.GetB(time, all_primal=False)
            )
            self.assertEqual(n_levels, expected_num_levels)
            self.assertGreaterEqual(n_patches, n_levels)  # at least one patch per level

    @data(
        *permute(
            dup(
                dict(
                    max_nbr_levels=3,
                    refinement="tagging",
                )
            ),
            expected_num_levels=3,
        ),
        *permute(dup(dict()), expected_num_levels=2),  # refinement boxes set later
    )
    @unpack
    def test_restarts(self, ndim, interp, simInput, expected_num_levels):
        print(f"test_restarts dim/interp:{ndim}/{interp}")

        simput = copy.deepcopy(simInput)

        for key in ["cells", "dl"]:
            simput[key] = [simput[key]] * ndim

        if "refinement" not in simput:
            b0 = [[10] * ndim, [19] * ndim]
            simput["refinement_boxes"] = {"L0": {"B0": b0}}

        # restarted at step 4, the runs go through regrids (every second coarse step)
        # before they are compared at step 10
        simput["time_step_nbr"] = 10

        # if restart time exists it "loads" from restart file
        #  otherwise just saves restart files based on timestamps
        assert "restart_time" not in simput["restart_options"]

        simput["interp_order"] = interp
        time_step = simput["time_step"]
        time_step_nbr = simput["time_step_nbr"]

        restart_idx = 4
        restart_time = time_step * restart_idx
        timestamps = [restart_time, time_step * time_step_nbr]

        # first simulation
        simput["restart_options"]["timestamps"] = [timestep * 4]

        sim = self.simulation(**simput)
        assert "restart_time" not in sim.restart_options
        model = setup_model(sim)
        dump_all_diags(model.populations, timestamps=np.array(timestamps))
        Simulator(sim).run().reset()
        diag_dir0 = sim.diag_options["options"]["dir"]
        diag_dir1 = diag_dir0 + "_n2"

        # second restarted simulation
        simput["restart_options"]["dir"] = diag_dir0
        simput["restart_options"]["restart_time"] = restart_time
        simput["diag_options"]["options"]["dir"] = diag_dir1

        ph.global_vars.sim = None
        sim = ph.Simulation(**simput)
        assert "restart_time" in sim.restart_options
        model = setup_model(sim)
        dump_all_diags(model.populations, timestamps=np.array(timestamps))
        Simulator(sim).run().reset()
        self.register_diag_dir_for_cleanup(diag_dir1)

        self.check_diags(
            diag_dir0, diag_dir1, model.populations, timestamps, expected_num_levels
        )

    def check_h5_bitwise(self, diag_dir0, diag_dir1, timestamps):
        """every dataset of every diagnostic file, byte for byte, at every timestamp"""
        if cpp.mpi_rank() > 0:
            return

        import h5py

        def datasets(group, prefix=""):
            for key, item in group.items():
                if isinstance(item, h5py.Dataset):
                    yield prefix + key, item[()]
                else:
                    yield from datasets(item, prefix + key + "/")

        files = sorted(p.name for p in Path(diag_dir0).glob("*.h5"))
        self.assertGreater(len(files), 0)
        for name in files:
            with (
                h5py.File(f"{diag_dir0}/{name}") as h0,
                h5py.File(f"{diag_dir1}/{name}") as h1,
            ):
                for time in timestamps:
                    key = f"{time:.10f}"
                    d0, d1 = dict(datasets(h0["t"][key])), dict(datasets(h1["t"][key]))
                    self.assertEqual(set(d0), set(d1), f"{name} t={key}")
                    for path, data0 in d0.items():
                        data1 = d1[path]
                        self.assertTrue(
                            data0.shape == data1.shape
                            and data0.tobytes() == data1.tobytes(),
                            f"{name} t={key} {path} differs",
                        )

    @data(
        ({"L0": {"B0": [[10], [19]]}},),  # 2 levels
        ({"L0": {"B0": [[10], [29]]}, "L1": {"B0": [[26], [45]]}},),  # 3 levels
    )
    @unpack
    def test_restart_is_bitwise_past_regrids(self, refinement_boxes):
        """
        A restart must continue the run it restarts from bit for bit, not only up to the
        first regrid: refinement boxes regrid every second coarse step, and a restarted
        run used to rebuild the refined levels at its first regrids (SAMRAI forgets which
        tagging method it used, it is not in restart files). With 3 levels, level 1 regrids
        level 2 within the first step after the restart. The time is the sum of the steps
        (0.001 nine times is 0.009000000000000001): the restarted run goes on from that sum,
        and both runs end exactly at the final time they are given.
        """
        ndim, time_step, restart_idx, time_step_nbr = 1, 0.001, 9, 21

        simput = dup(dict(final_time=time_step * time_step_nbr, time_step=time_step))
        del simput["time_step_nbr"]
        for key in ["cells", "dl"]:
            simput[key] = [simput[key]] * ndim
        simput["refinement_boxes"] = refinement_boxes
        simput["interp_order"] = 1
        sub = f"{out}/bitwise_past_regrids/{len(refinement_boxes) + 1}_levels"
        simput["restart_options"]["dir"] = sub
        simput["diag_options"]["options"]["dir"] = sub

        restart_time = time_step * restart_idx
        timestamps = time_step * np.arange(restart_idx, time_step_nbr + 1)

        # continuous run, saves a restart at step 9
        simput["restart_options"]["timestamps"] = [restart_time]
        sim = self.simulation(**simput)
        model = setup_model(sim)
        dump_all_diags(model.populations, timestamps=timestamps)
        Simulator(sim).run().reset()
        diag_dir0 = sim.diag_options["options"]["dir"]
        diag_dir1 = diag_dir0 + "_n2"

        # restarted run, from step 9 to the same final time
        simput["restart_options"]["dir"] = diag_dir0
        simput["restart_options"]["restart_time"] = restart_time
        del simput["restart_options"]["timestamps"]
        simput["diag_options"]["options"]["dir"] = diag_dir1
        ph.global_vars.sim = None
        sim = ph.Simulation(**simput)
        model = setup_model(sim)
        dump_all_diags(model.populations, timestamps=timestamps)
        Simulator(sim).run().reset()
        self.register_diag_dir_for_cleanup(diag_dir1)

        self.check_h5_bitwise(diag_dir0, diag_dir1, timestamps)

    @data(
        *permute(
            dup(
                dict(
                    max_nbr_levels=2,
                    refinement="tagging",
                )
            ),
            expected_num_levels=2,
        ),
    )
    @unpack
    def test_restarts_elapsed_time(self, ndim, interp, simInput, expected_num_levels):
        print(f"test_restarts_elapsed_time dim/interp:{ndim}/{interp}")

        simput = copy.deepcopy(simInput)
        simput["time_step_nbr"] = 2  # forcing restart after first advance

        for key in ["cells", "dl"]:
            simput[key] = [simput[key]] * ndim

        if "refinement" not in simput:
            raise RuntimeError("No refinement box version due to regridding!")

        # if restart time exists it "loads" from restart file
        #  otherwise just saves restart files based on timestamps
        assert "restart_time" not in simput["restart_options"]

        simput["interp_order"] = interp
        time_step = simput["time_step"]
        time_step_nbr = simput["time_step_nbr"]
        timestamps = [time_step * time_step_nbr]

        # first simulation

        seconds = 1  # dump on first advance always!
        simput["restart_options"]["elapsed_timestamps"] = [
            datetime.timedelta(seconds=seconds)
        ]

        sim = self.simulation(**simput)
        diag_dir0 = sim.diag_options["options"]["dir"]
        diag_dir1 = f"{diag_dir0}_n2"

        self.assertEqual([seconds], sim.restart_options["elapsed_timestamps"])

        assert "restart_time" not in sim.restart_options
        model = setup_model(sim)
        dump_all_diags(model.populations, timestamps=np.array(timestamps))

        # skip the initial dump so the elapsed_timestamps clock starts at the sleep below,
        # not at whatever initialize() itself costs
        simulator = Simulator(sim).cpp_initialize()

        sleep(5)
        simulator.advance()  # dump() happens automatically; should trigger restart here
        simulator.advance()
        simulator.reset()

        # second restarted simulation
        simput["restart_options"]["dir"] = diag_dir0
        simput["diag_options"]["options"]["dir"] = diag_dir1
        simput["restart_options"]["dir"] = diag_dir0
        simput["restart_options"]["restart_time"] = time_step

        del simput["restart_options"]["elapsed_timestamps"]
        ph.global_vars.sim = None
        sim = ph.Simulation(**simput)  # no output dir override!
        assert "restart_time" in sim.restart_options
        model = setup_model(sim)
        dump_all_diags(model.populations, timestamps=np.array(timestamps))
        Simulator(sim).run().reset()
        self.register_diag_dir_for_cleanup(diag_dir1)

        self.check_diags(
            diag_dir0, diag_dir1, model.populations, timestamps, expected_num_levels
        )

    # excluded data is NaN after a restart (FieldData), so any read of it before it is
    #  written shows in the exact comparison: every timestepper (number of extra states),
    #  resistive terms (dissipative electric field), and a level both receiving and passing on
    #  a flux sum
    @data(
        *[
            dict(timestepper=ts, hall=hall)
            for ts in ["Euler", "TVDRK2", "TVDRK3", "SSPRK4_5"]
            for hall in [False, True]
        ],
        dict(timestepper="TVDRK3", hall=False, eta=0.01),
        dict(timestepper="TVDRK3", hall=True, nu=0.01),
        dict(timestepper="TVDRK2", hall=False, levels=3),
    )
    @unpack
    def test_restarts_mhd(self, timestepper, hall, eta=0.0, nu=0.0, levels=2):
        print(
            f"test_restarts_mhd {timestepper} hall:{hall} eta:{eta} nu:{nu} levels:{levels}"
        )

        ndim = 1
        simput = dup(dict(**mhdArgs, hall=hall, max_mhd_level=levels))
        simput.update(mhd_timestepper=timestepper, eta=eta, nu=nu)
        for key in ["cells", "dl"]:
            simput[key] = [simput[key]] * ndim
        if levels == 3:
            # refinement boxes on 3 levels regrid differently once restarted (#663), tagging
            #  does not. The B perturbation is small, so a low threshold makes every level,
            #  and check_diags fails if one is missing
            simput.update(
                refinement="tagging", max_nbr_levels=levels, tagging_threshold=0.001
            )
        else:
            simput["refinement_boxes"] = {"L0": {"B0": [[10] * ndim, [19] * ndim]}}

        time_step = simput["time_step"]
        restart_time = time_step * 4
        timestamps = np.array([restart_time, time_step * simput["time_step_nbr"]])

        # first simulation, writes a restart at restart_time
        simput["restart_options"]["timestamps"] = [restart_time]
        sim = self.simulation(**simput)
        setup_mhd_model(sim)
        dump_mhd_diags(timestamps)
        Simulator(sim).run().reset()
        diag_dir0 = sim.diag_options["options"]["dir"]
        diag_dir1 = diag_dir0 + "_mhd_n2"

        # second simulation, restarted from the first at restart_time
        simput["restart_options"]["dir"] = diag_dir0
        simput["restart_options"]["restart_time"] = restart_time
        simput["diag_options"]["options"]["dir"] = diag_dir1

        ph.global_vars.sim = None
        sim = ph.Simulation(**simput)
        setup_mhd_model(sim)
        dump_mhd_diags(timestamps)
        Simulator(sim).run().reset()
        self.register_diag_dir_for_cleanup(diag_dir1)

        self.check_diags(
            diag_dir0, diag_dir1, [], timestamps, expected_num_levels=levels
        )

    def test_mode_conserve(self, ndim=1, interp=1, simput=dup(simArgs)):
        print(f"test_mode_conserve dim/interp:{ndim}/{interp}")

        for key in ["cells", "dl"]:
            simput[key] = [simput[key]] * ndim

        # first simulation
        simput["restart_options"]["timestamps"] = [timestep * 4]
        sim = self.simulation(**simput)
        diag_dir0 = sim.diag_options["options"]["dir"]
        self.assertEqual(len(sim.restart_options["timestamps"]), 1)
        self.assertEqual(sim.restart_options["timestamps"][0], 0.004)
        setup_model(sim)
        Simulator(sim).run().reset()

        # second simulation (not restarted)
        simput["restart_options"]["dir"] = diag_dir0
        simput["restart_options"]["mode"] = "conserve"

        sim = self.simulation(**simput)
        diag_dir1 = sim.diag_options["options"]["dir"]
        self.assertEqual(diag_dir0, diag_dir1)
        self.assertEqual(len(sim.restart_options["timestamps"]), 0)

    def test_input_validation_trailing_slash(self):
        if cpp.mpi_size() > 1:
            return  # no need to test in parallel

        simulation_args = dup()
        simulation_args["restart_options"]["dir"] += (
            simulation_args["restart_options"]["dir"] + "//"
        )
        sim = self.simulation(**simulation_args)
        setup_model(sim)
        Simulator(sim).run().reset()

    @data(
        ([timedelta(hours=1), timedelta(hours=2)], True),
        ([timedelta(minutes=60), timedelta(minutes=120)], True),
        # ([timedelta(minutes=60), timedelta(minutes=119)], False),  # see #1433
        ([timedelta(minutes=60), timedelta(minutes=59)], False),
    )
    @unpack
    def test_elapsed_timestamps_are_valid(self, elapsed_timestamps, valid):
        simput = dup(dict())
        simput["restart_options"]["elapsed_timestamps"] = elapsed_timestamps

        try:
            self.simulation(**simput.copy())
            self.assertTrue(valid)
        except RuntimeError:
            self.assertTrue(not valid)

    def test_advanced_restarts_options(self):
        """
        Dim / interp / etc are not relevant here
        Here we do a restart every timestep for 7 advances
         then assert the restart is the last step
         and restart from there for another 3 steps
         and assert the only files remaining are for 8,9 and 10th timestep
         and the next restart time is from the last/10th timestep
        """
        print("test_advanced_restarts_options")

        simput = copy.deepcopy(
            dup(
                dict(
                    cells=10,
                    time_step_nbr=7,
                    max_nbr_levels=1,
                    refinement="tagging",
                )
            )
        )

        time_step = simput["time_step"]
        time_step_nbr = simput["time_step_nbr"]

        timestamps = time_step * np.arange(time_step_nbr + 1)
        simput["restart_options"]["keep_last"] = 3
        simput["restart_options"]["timestamps"] = timestamps
        simput["restart_options"]["restart_time"] = "auto"

        sim = self.simulation(**simput)
        model = setup_model(sim)
        self.assertTrue(model.validated)
        Simulator(sim).run().reset()

        # restarted
        timestamps = time_step * np.arange(7, 11)
        simput["time_step_nbr"] = 3
        simput["restart_options"]["restart_time"] = "auto"
        simput["restart_options"]["timestamps"] = timestamps
        simput["restart_options"]["dir"] = sim.diag_options["options"]["dir"]

        # if not binary equal we have a problem! C++/python float impl diff
        self.assertEqual(0.007, ph.restarts.restart_time(simput["restart_options"]))

        sim = self.simulation(**simput)
        model = setup_model(sim)
        self.assertFalse(model.validated)
        Simulator(sim).run().reset()

        dirs = []
        local_out = sim.diag_options["options"]["dir"]
        for path_object in Path(local_out).iterdir():
            if path_object.is_dir():
                with contextlib.suppress(ValueError):
                    dirs.append(float(path_object.name))

        dirs = sorted(dirs)
        for i, idx in enumerate(range(8, 11)):
            self.assertAlmostEqual(dirs[i], time_step * idx)

        self.assertEqual(0.01, ph.restarts.restart_time(simput["restart_options"]))


if __name__ == "__main__":
    unittest.main()
