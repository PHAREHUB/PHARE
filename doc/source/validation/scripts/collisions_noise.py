#!/usr/bin/env python3
"""
Field noise and ion temperature of a uniform 1D Maxwellian plasma with collisions, for the
theory page (doc/source/theory/collisions.rst, "Accuracy and cost").

    collisions_noise.py <nu0> <refined 0|1> <out.txt>

One run per seed (1 to 4), each 100 / Omega_p long: 64 cells, 100 particles per cell, beta_i 0.18,
interpolation order 1, collisions every step (none if nu0 = 0); with `refined`, cells 24 to 39
are refined. One row per seed:

    seed  <dB^2>  <dE^2 near x_b>  T_end/T_0 (level 0)  [T_end/T_0 (level 1)]

<dB^2>: transverse magnetic energy on level 0, averaged over space and over t = 50 to 100.
<dE^2 near x_b>: same for the transverse electric field, on the level 0 nodes within 3 cells
of the borders of the refined region (the same nodes without refinement).
"""

import os
import sys

import numpy as np

import pyphare.pharein as ph
from pyphare.pharesee.run import Run
from pyphare.simulator.simulator import Simulator

ph.NO_GUI()

cells, dl, dt = 64, 0.2, 0.005
# NOISE_T shortens the runs, only to smoke-test this script
final_time = float(os.environ.get("NOISE_T", "100"))
vth, Te, ppc = 0.3, 0.1, 100
field_times = np.linspace(final_time / 2, final_time, 51)
refined_box = (24, 39)  # level 0 cells
seeds = (1, 2, 3, 4)


def config(nu0, refined, seed, out):
    sim = ph.Simulation(
        time_step=dt,
        final_time=final_time,
        cells=cells,
        dl=dl,
        interp_order=1,
        refinement_boxes=(
            {"L0": {"B0": [(refined_box[0],), (refined_box[1],)]}} if refined else None
        ),
        hyper_resistivity=0.001,
        collisions={"nu0": nu0, "seed": seed} if nu0 > 0 else None,
        diag_options={
            "format": "phareh5",
            "options": {"dir": out, "mode": "overwrite"},
        },
    )

    def one(x):
        return 1.0 + 0.0 * x

    def zero(x):
        return 0.0 * x

    def thermal(x):
        return vth + 0.0 * x

    ph.MaxwellianFluidModel(
        bx=one,
        by=zero,
        bz=zero,
        protons={
            "charge": 1,
            "density": one,
            "vbulkx": zero,
            "vbulky": zero,
            "vbulkz": zero,
            "vthx": thermal,
            "vthy": thermal,
            "vthz": thermal,
            "nbr_part_per_cell": ppc,
            "init": {"seed": seed},
        },
    )
    ph.ElectronModel(closure="isothermal", Te=Te)
    for quantity in ["B", "E"]:
        ph.ElectromagDiagnostics(quantity=quantity, write_timestamps=field_times)
    ph.ParticleDiagnostics(
        quantity="domain", write_timestamps=[0.0, final_time], population_name="protons"
    )
    return sim


def transverse_energy(hierarchy, time, near_border=False):
    """<y^2 + z^2> over level 0 nodes, all of them or those near the refined region's borders"""
    total, count = 0.0, 0
    for patch in hierarchy.level(0, time).patches:
        for component in ["y", "z"]:
            data = patch.patch_datas[component]
            values = np.asarray(data[patch.box])
            keep = np.ones(values.shape, dtype=bool)
            if near_border:
                ghosts = data.ghosts_nbr[0]
                x = data.x[ghosts : len(data.x) - ghosts]
                assert len(x) == len(values), (len(x), len(values))
                borders = np.array([refined_box[0], refined_box[1] + 1]) * dl
                keep = np.min(abs(x[:, None] - borders[None, :]), axis=1) < 3 * dl
            total += np.sum(values[keep] ** 2)
            count += np.count_nonzero(keep)
    return total / count


def temperature(run, time, level):
    v, w = [], []
    for patch in run.GetParticles(time, "protons").level(level, time).patches:
        particles = patch.patch_datas["protons_domain"].dataset
        v.append(particles.v)
        w.append(particles.weights.reshape(-1))
    v, w = np.concatenate(v), np.concatenate(w)
    mean = np.average(v, axis=0, weights=w)
    return np.average((v - mean) ** 2, axis=0, weights=w).mean()


def one_seed(nu0, refined, seed):
    out = f"run_{seed}"
    Simulator(config(nu0, refined, seed, out)).run().reset()
    ph.global_vars.sim = None
    run = Run(out)
    dB2 = np.mean([transverse_energy(run.GetB(t), t) for t in field_times])
    dE2 = np.mean(
        [transverse_energy(run.GetE(t), t, near_border=True) for t in field_times]
    )
    levels = [0, 1] if refined else [0]
    heating = [
        temperature(run, final_time, lvl) / temperature(run, 0.0, lvl) for lvl in levels
    ]
    return [seed, dB2, dE2, *heating]


def main():
    nu0, refined, out_file = float(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
    rows = [one_seed(nu0, refined, seed) for seed in seeds]
    columns = "seed dB2 dE2_near_border T_ratio_L0" + (" T_ratio_L1" if refined else "")
    with open(out_file, "w") as f:
        f.write(f"# nu0 {nu0} refined {refined}\n# {columns}\n")
        for seed, *values in rows:
            f.write(f"{seed} " + " ".join(f"{v:.6e}" for v in values) + "\n")


if __name__ == "__main__":
    main()
