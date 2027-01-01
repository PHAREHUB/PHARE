#!/usr/bin/env python3


import numpy as np

import pyphare.pharein as ph
from pyphare import cpp
from pyphare.pharesee.run import Run
from pyphare.simulator.simulator import Simulator, startMPI

ph.NO_GUI()

# behind each piston edge the density dips. Averaged over 1 d_i its lowest value up to t=30, over
# orders 1-3, is 0.45-0.47 before #1610 and 0.40-0.44 after its fix; a discretization error that
# empties it must fail here, not only crash at order 1 (#1610: 0.31 at t=4.25, then E = inf)
LOWEST_DENSITY_OVER_ONE_DI = 0.35


def config(interp_order):
    """Configure the simulation

    This function defines the Simulation object,
    user initialization model and diagnostics.
    """
    sim = ph.Simulation(
        smallest_patch_size=20,
        largest_patch_size=20,
        time_step=0.005,  # number of time steps (not specified if time_step and final_time provided)
        final_time=30,  # simulation final time (not specified if time_step and time_step_nbr provided)
        cells=2500,  # integer or tuple length == dimension
        dl=0.2,  # mesh size of the root level, float or tuple
        # max_nbr_levels=1,          # (default=1) max nbr of levels in the AMR hierarchy
        hyper_resistivity=0.01,
        nesting_buffer=0,
        interp_order=interp_order,
        # refinement_boxes = {"L0":{"B0":[(125,), (750,)]}},
        diag_options={
            "format": "phareh5",
            "options": {"dir": f"shock_{interp_order}", "mode": "overwrite"},
        },
    )

    def density(x):
        L = sim.simulation_domain()[0]
        v1 = 1
        v2 = 1.0
        return v1 + (v2 - v1) * (S(x, L * 0.2, 1) - S(x, L * 0.8, 1))

    def S(x, x0, l):
        return 0.5 * (1 + np.tanh((x - x0) / l))

    def bx(x):
        return 0.0

    def by(x):
        L = sim.simulation_domain()[0]
        v1 = 0.125
        v2 = 4.0
        return v1 + (v2 - v1) * (S(x, L * 0.2, 1) - S(x, L * 0.8, 1))

    def bz(x):
        return 0.0

    def T(x):
        return 0.1

    def vx(x):
        L = sim.simulation_domain()[0]
        v1 = 0.0
        v2 = 0.0
        return v1 + (v2 - v1) * (S(x, L * 0.25, 1) - S(x, L * 0.75, 1))

    def vy(x):
        return 0.0

    def vz(x):
        return 0.0

    def vthx(x):
        return T(x)

    def vthy(x):
        return T(x)

    def vthz(x):
        return T(x)

    vvv = {
        "vbulkx": vx,
        "vbulky": vy,
        "vbulkz": vz,
        "vthx": vthx,
        "vthy": vthy,
        "vthz": vthz,
    }

    ph.MaxwellianFluidModel(
        bx=bx, by=by, bz=bz, protons={"charge": 1, "density": density, **vvv}
    )

    ph.ElectronModel(closure="isothermal", Te=0.12)

    dt = 10 * sim.time_stepper.time_step
    nt = sim.time_stepper.final_time / dt + 1
    timestamps = dt * np.arange(nt)

    for quantity in ["E", "B"]:
        ph.ElectromagDiagnostics(quantity=quantity, write_timestamps=timestamps)

    for quantity in ["charge_density", "bulkVelocity"]:
        ph.FluidDiagnostics(quantity=quantity, write_timestamps=timestamps)

    ph.LoadBalancer(auto=True, mode="nppc", tol=0.05)

    return sim


def lowest_density_over_one_di(run, time):
    """the lowest ion density averaged over 1 d_i (5 nodes at dl = 0.2): the trough depth
    without the node to node particle noise; NaN if any node is not finite"""
    node_index, n = [], []
    for patch in run.GetNi(time).level(0).patches:
        density = patch.patch_datas["value"]
        ghosts = density.ghosts_nbr[0]
        x = density.x[ghosts:-ghosts]
        node_index.append(np.round(x / density.dl[0]).astype(int))
        n.append(density[patch.box])
    n = np.concatenate(n)
    # checked on every patch's copy of a shared node, before all but one are dropped;
    # not raised here: the other ranks are still to run the next orders
    if not np.isfinite(n).all():
        return np.nan
    # patches share their border nodes, whose x can differ by round-off from one patch to the other
    _, first = np.unique(np.concatenate(node_index), return_index=True)
    return np.convolve(n[first], np.ones(5) / 5, mode="valid").min()


def main():
    import glob
    import os
    import shlex
    import subprocess

    import matplotlib.pyplot as plt

    dry_run = False
    lowest_density = {}
    for interp_order in (1, 2, 3):
        sim = config(interp_order)
        Simulator(sim).run()
        dry_run = sim.dry_run

        if not dry_run and cpp.mpi_rank() == 0:
            dt = 10 * sim.time_stepper.time_step
            nt = sim.time_stepper.final_time / dt + 1
            times = dt * np.arange(nt)
            r = Run(f"shock_{interp_order}")
            # np.min keeps a NaN, the builtin min can drop it
            lowest_density[interp_order] = np.min(
                [lowest_density_over_one_di(r, t) for t in times]
            )
            print(
                f"interp order {interp_order}: lowest density over 1 d_i "
                f"{lowest_density[interp_order]:.3f}"
            )
            for it, t in enumerate(times):
                fig, ax = plt.subplots()
                B = r.GetB(t, merged=True)
                title = f"interp order {interp_order} - t = {t:06.3f}"
                x = B["By"][1][0]
                By = B["By"][0]
                ax.plot(x, By(x), color="k")
                ax.set_title(title)
                ax.set_ylim((-0.2, 5))
                ax.set_xlim((0, 250))
                fig.savefig(
                    f"shock_{interp_order}/shock_By_{interp_order}_{it:04d}.png"
                )
                plt.close(fig)
            cmd = shlex.split(
                f"ffmpeg -r 10 -y -pattern_type glob -i 'shock_{interp_order}/shock_By_{interp_order}_*.png' -c:v libx264 -crf 0 shock_interp{interp_order}.mp4"
            )
            try:
                subprocess.call(cmd)
            except FileNotFoundError:
                print("ffmpeg not found, skipping video generation")

        ph.global_vars.sim = None

    if dry_run:
        return

    if (
        cpp.mpi_rank() == 0
    ):  # only rank 0 writes the pngs, others would race to remove them
        for png in glob.glob("shock*/*.png"):
            os.remove(png)

        t = 30
        runs = [Run(f"shock_{i+1}") for i in range(3)]
        fig, ax = plt.subplots()
        colors = ["k", "r", "b"]
        for r, color, interp_order in zip(runs, colors, (1, 2, 3)):
            print(r.path)
            B = r.GetB(t, merged=True)
            x = B["By"][1][0]
            By = B["By"][0]
            ax.plot(x, By(x), color=color, label=f"interp order {interp_order}")
        title = f"interp order {interp_order} - t = {t:06.3f}"
        ax.set_title(title)
        ax.set_ylim((-0.2, 5))
        ax.set_xlim((0, 250))
        ax.legend()
        fig.savefig("shock_By.png")

        emptied = {
            order: n
            for order, n in lowest_density.items()
            if not n >= LOWEST_DENSITY_OVER_ONE_DI  # also true for NaN
        }
        if emptied:
            raise RuntimeError(
                f"density behind the shock below {LOWEST_DENSITY_OVER_ONE_DI} or not finite "
                f"(interp order: lowest density over 1 d_i) {emptied}"
            )


if __name__ == "__main__":
    startMPI()
    main()
