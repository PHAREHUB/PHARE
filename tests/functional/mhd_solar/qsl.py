#!/usr/bin/env python3
"""
Quasi-separatrix-layer run of Aulanier, Pariat & Demoulin 2005 (A&A 444, 961) with PHARE MHD.

The box is the paper's, shifted so that its lower corner is the origin. Options come from
environment variables so the same script serves the baseline, the tests and the real run:

  QSL_ANGLE        150 (default) or 120
  QSL_BETA         plasma beta at the hyperbolic flux tube (default 0.05)
  QSL_DL           root mesh size (default 0.0125)
  QSL_FINAL_TIME   in Alfven transit times over 0.2, the paper's time unit (default 1)
  QSL_WALLS        boundary type of the six faces (default "reflective")
  QSL_SPLIT        1 (default): the four-source field is the external field B0 and the solver
                   evolves the rest; 0: the solver evolves the whole field
  QSL_RIEMANN      Riemann solver (default HLLD: it keeps a density gradient at rest, which
                   Rusanov and HLL diffuse)
  QSL_DRIVER       "none" (default) or "twist": the twisting motion of the paper on the bottom
                   plate, at QSL_SPEED (default 1.5e-3, 0.75 % of the Alfven speed), switched on
                   around QSL_T_RAMP (default 10) over QSL_RAMP_WIDTH (default 1.5)
  QSL_POTENTIAL    1 (default): the plate electric field of the twist is given through its
                   potential, which keeps bz on the plate exactly; 0: it is built from the
                   velocity and bz
  QSL_LEVELS       number of AMR levels (default 1: no refinement). Refined where the gradient
                   length of B1 is less than cell size / QSL_TAG_THRESHOLD (default 0.15), B1
                   being measured against at least QSL_TAG_REF (default 0.2)
  QSL_ETA          resistivity (default 0)
  QSL_GAMMA        heat capacity ratio (default 5/3)
  QSL_PRESSURE_FLOOR  pressure floor as a fraction of the initial pressure (default 0: none)
  QSL_NDUMPS       number of outputs (default 5)
  QSL_DIAG_ETOT    1: also write the evolved energy Etot1 (default 0)
  QSL_DIR          output directory
  QSL_RESTART_EVERY     write a restart file every this much simulated time (default 0: never)
  QSL_RESTART_WALLCLOCK also write one after this many wall-clock hours (default 0: never), to
                        end a job that will hit its time limit on a restart file
  QSL_RESTART_KEEP      keep only the latest restart files, this many (default 0: keep all)
  QSL_RESTART_DIR       restart directory (default restarts). When restarting is on and it holds
                        a restart file, the run resumes from the latest one and writes its outputs
                        to QSL_DIR_from<time>, so that the outputs already written are left untouched
"""

import os
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))

import pyphare.pharein as ph
from pyphare.pharein import restarts
from pyphare.simulator.simulator import Simulator, startMPI

import qsl_field as qf

ph.NO_GUI()

angle = int(os.environ.get("QSL_ANGLE", 150))
beta_hft = float(os.environ.get("QSL_BETA", 0.05))
dl0 = float(os.environ.get("QSL_DL", 0.0125))
final_time = float(os.environ.get("QSL_FINAL_TIME", 1.0))
walls = os.environ.get("QSL_WALLS", "reflective")
ndumps = int(os.environ.get("QSL_NDUMPS", 5))
diag_dir = os.environ.get("QSL_DIR", f"phare_outputs/qsl_{angle}_beta{beta_hft:g}")
cfl = float(os.environ.get("QSL_CFL", 0.4))
split = (
    os.environ.get("QSL_SPLIT", "1") == "1"
)  # B = B0 (the four sources) + evolved B1
riemann = os.environ.get("QSL_RIEMANN", "HLLD")
driver = os.environ.get("QSL_DRIVER", "none")
speed = float(os.environ.get("QSL_SPEED", 1.5e-3))
t_ramp = float(os.environ.get("QSL_T_RAMP", 10.0))
ramp_width = float(os.environ.get("QSL_RAMP_WIDTH", 1.5))
levels = int(os.environ.get("QSL_LEVELS", 1))
tag_threshold = float(os.environ.get("QSL_TAG_THRESHOLD", 0.15))
tag_ref = float(os.environ.get("QSL_TAG_REF", 0.2))
tag_b_threshold = float(os.environ.get("QSL_TAG_B_THRESHOLD", 0.12))
eta = float(os.environ.get("QSL_ETA", 0.0))
floor_fraction = float(os.environ.get("QSL_PRESSURE_FLOOR", 0.0))
use_potential = os.environ.get("QSL_POTENTIAL", "1") == "1"
restart_every = float(os.environ.get("QSL_RESTART_EVERY", 0.0))
restart_wallclock_hours = float(os.environ.get("QSL_RESTART_WALLCLOCK", 0.0))
restart_keep = int(os.environ.get("QSL_RESTART_KEEP", 0))
restart_dir = os.environ.get("QSL_RESTART_DIR", "restarts")

sources = qf.SOURCES[angle]
gamma = float(os.environ.get("QSL_GAMMA", 5.0 / 3.0))
c0 = qf.ALFVEN_SPEED

extent = qf.BOX_UPPER - qf.BOX_LOWER
cells = tuple(int(round(L / dl0)) for L in extent)
dl = (dl0, dl0, dl0)

b_hft = qf.hft_field_strength(angle)
p0 = 0.5 * beta_hft * b_hft**2


def paper(x, y, z):
    """PHARE coordinates (origin at the lower corner) to the paper's."""
    return x + qf.BOX_LOWER[0], y + qf.BOX_LOWER[1], z + qf.BOX_LOWER[2]


def bx(x, y, z):
    return qf.face_average(0, *paper(x, y, z), dl, sources)


def by(x, y, z):
    return qf.face_average(1, *paper(x, y, z), dl, sources)


def bz(x, y, z):
    return qf.face_average(2, *paper(x, y, z), dl, sources)


def a0x(x, y, z):
    return qf.vector_potential(*paper(x, y, z), sources)[0]


def a0y(x, y, z):
    return qf.vector_potential(*paper(x, y, z), sources)[1]


def density(x, y, z):
    b = qf.point_b(*paper(x, y, z), sources)
    return (b**2).sum(axis=0) / c0**2


def pressure(x, y, z):
    return p0 + 0.0 * x


def boundaries():
    """Six walls of the same type; the bottom one is the driven line-tied plate if asked."""
    faces = {
        f"{d}{side}": {"type": walls} for d in "xyz" for side in ("lower", "upper")
    }
    if driver == "twist":
        twist = qf.Twist(sources, speed=speed, t_ramp=t_ramp, ramp_width=ramp_width)

        def ux(x, y, z, t):
            xp, yp, _ = paper(x, y, z)
            return twist.ramp(t) * twist.velocity(xp, yp)[0]

        def uy(x, y, z, t):
            xp, yp, _ = paper(x, y, z)
            return twist.ramp(t) * twist.velocity(xp, yp)[1]

        faces["zlower"] = {"type": "line-tied", "velocity": (ux, uy, 0.0)}
        if use_potential:
            # the twist follows the contours of bz: its electric field derives from a potential,
            # and giving it keeps bz on the plate to round-off
            def phi(x, y, z, t):
                xp, yp, _ = paper(x, y, z)
                return twist.ramp(t) * twist.potential(xp, yp)

            faces["zlower"]["potential"] = phi
    elif driver != "none":
        raise ValueError(f"unknown QSL_DRIVER {driver}")
    return faces


def refinement():
    """
    A cell is refined where the cell size is not small compared with a gradient length:

    - that of the whole field B: it refines the plate above the sources, where the field and
      the driving motion built on it vary over a few hundredths, from the first step on;
    - that of B1 = B - B0, the part of the field that carries the currents (B0 is current-free):
      it follows the current layers as they form. Where B1 is weaker than `tag_ref` its
      variations are compared with `tag_ref` instead, so that the faint field far from the
      layers is left alone.
    """
    if levels == 1:
        return {}
    return dict(
        refinement="tagging",
        max_nbr_levels=levels,
        tag_buffer=2,
        nesting_buffer=1,
        tagging={
            "method": "gradient-scale",
            "quantities": {
                "B": {"threshold": tag_b_threshold, "ref_magnitude": 1.0},
                "B1": {"threshold": tag_threshold, "ref_magnitude": tag_ref},
            },
        },
    )


def writes_restarts():
    return restart_every > 0 or restart_wallclock_hours > 0


def resume_time():
    """Time of the latest restart file to resume from, None for a fresh start."""
    if not writes_restarts():
        return None
    return restarts.find_latest_time_from_restarts({"dir": restart_dir})


def restart_options(resumed_at):
    if not writes_restarts():
        return None
    options = {"dir": restart_dir, "mode": "overwrite"}
    if restart_every > 0:
        start = resumed_at or 0.0
        times = np.arange(restart_every, final_time + 0.5 * restart_every, restart_every)
        options["timestamps"] = times[(times > start) & (times <= final_time)]
    if restart_wallclock_hours > 0:
        options["elapsed_timestamps"] = [restart_wallclock_hours * 3600.0]
    if restart_keep > 0:
        options["keep_last"] = restart_keep
    if resumed_at is not None:
        options["restart_time"] = resumed_at
    return options


def output_dir(resumed_at):
    """A resumed run writes beside the first outputs, never into them."""
    return diag_dir if resumed_at is None else f"{diag_dir}_from{resumed_at:g}"


def config(resumed_at=None):
    timestamps = np.linspace(0, final_time, ndumps + 1)
    sim = ph.Simulation(
        time_step={"mode": "adaptive", "cfl_wave": cfl},
        final_time=final_time,
        cells=cells,
        dl=dl,
        max_mhd_level=levels,
        **refinement(),
        hyper_resistivity=0.0,
        resistivity=0.0,
        diag_options={
            "format": "phareh5",
            "options": {"dir": output_dir(resumed_at), "mode": "overwrite"},
        },
        restart_options=restart_options(resumed_at),
        strict=True,
        eta=eta,
        nu=0.0,
        gamma=gamma,
        pressure_floor=floor_fraction * p0,
        reconstruction="Linear",
        limiter="VanLeer",
        riemann=riemann,
        mhd_timestepper="TVDRK2",
        hall=False,
        model_options=["MHDModel"],
        domain_boundaries=boundaries(),
    )

    if split:
        # the four-source field is the external field B0: the solver evolves B1 = B - B0 only
        ph.UserDefinedExternalField(a0x=a0x, a0y=a0y)
        ph.MHDModel(
            density=density,
            vx=0.0,
            vy=0.0,
            vz=0.0,
            b1x=0.0,
            b1y=0.0,
            b1z=0.0,
            p=pressure,
        )
    else:
        ph.MHDModel(
            density=density, vx=0.0, vy=0.0, vz=0.0, bx=bx, by=by, bz=bz, p=pressure
        )

    ph.ElectromagDiagnostics(quantity="B", write_timestamps=timestamps)
    if split:
        ph.ElectromagDiagnostics(quantity="B1", write_timestamps=timestamps)
    # Etot1 (QSL_DIAG_ETOT=1) splits a pressure change into energy, kinetic and magnetic parts
    extra = ["Etot1"] if os.environ.get("QSL_DIAG_ETOT", "0") == "1" else []
    for quantity in ["rho", "V", "P"] + extra:
        ph.MHDDiagnostics(quantity=quantity, write_timestamps=timestamps)
    return sim


if __name__ == "__main__":
    startMPI()
    print(
        f"QSL {angle} deg: cells {cells}, dl {dl0}, beta_HFT {beta_hft}, p0 {p0:.4g}, "
        f"|b|_HFT {b_hft:.3f}, walls {walls}, final time {final_time}"
    )
    resumed_at = resume_time()
    if resumed_at is not None:
        print(f"resuming from the restart file at t = {resumed_at:g}, outputs in {output_dir(resumed_at)}")
    Simulator(config(resumed_at)).run().reset()
