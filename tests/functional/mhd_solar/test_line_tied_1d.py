#!/usr/bin/env python3
"""
A line-tied wall in 1D: uniform magnetic field B0 along x, walls at x = 0 and x = L.

The lower wall is set in motion along y at the speed V. It launches a shear Alfven wave: behind
the front, at x < vA t, the plasma moves with the wall and the field line is bent by

    By = -B0 V / vA

The wave then bounces between the two walls (the upper one is at rest) and the field line is
sheared a little more at each passage: on average By = -B0 V t / L.
"""

import os
import unittest

import numpy as np

import pyphare.pharein as ph
from pyphare.pharesee.run import Run
from pyphare.simulator.simulator import Simulator, startMPI

ph.NO_GUI()

B0 = 1.0
RHO = 1.0
VA = B0 / np.sqrt(RHO)
L = 1.0
NX = 200
DX = L / NX
V_WALL = 1e-3
RAMP = 0.1  # the wall reaches V_WALL at t = RAMP


def wall_speed(t):
    s = np.clip(t / RAMP, 0.0, 1.0)
    return V_WALL * 0.5 * (1.0 - np.cos(np.pi * s))


def run_case(diag_dir, final_time, timestamps, pressure=1.0, time_step=None, nx=NX):
    ph.global_vars.sim = None
    sim = ph.Simulation(
        time_step=time_step if time_step else 0.4 * DX / (2.0 * VA),
        final_time=final_time,
        cells=(nx,),
        dl=(L / nx,),
        max_mhd_level=1,
        hyper_resistivity=0.0,
        resistivity=0.0,
        diag_options={
            "format": "phareh5",
            "options": {"dir": diag_dir, "mode": "overwrite"},
        },
        strict=True,
        eta=0.0,
        nu=0.0,
        gamma=5.0 / 3.0,
        reconstruction="Linear",
        limiter="VanLeer",
        riemann="Rusanov",
        mhd_timestepper="TVDRK2",
        hall=False,
        model_options=["MHDModel"],
        domain_boundaries={
            "xlower": {
                "type": "line-tied",
                "velocity": (0.0, lambda x, t: x * 0 + wall_speed(t), 0.0),
            },
            "xupper": {"type": "line-tied"},
        },
    )
    ph.MHDModel(density=RHO, vx=0.0, vy=0.0, vz=0.0, bx=B0, by=0.0, bz=0.0, p=pressure)
    ph.ElectromagDiagnostics(quantity="B", write_timestamps=timestamps)
    for quantity in ["rho", "V", "P"]:
        ph.MHDDiagnostics(quantity=quantity, write_timestamps=timestamps)
    Simulator(sim).run().reset()
    ph.global_vars.sim = None
    return Run(diag_dir)


def profile(hierarchy, component=None):
    """
    x and values strictly inside the domain, level 0, patches concatenated. pharesee gives every
    quantity on the nodes; the two nodes on the walls are left out, since their values would
    need the ghost cells, which are not written.
    """
    xs, vs = [], []
    for patch in hierarchy.level(0).patches:
        key = component if component else next(iter(patch.patch_datas))
        pd = patch.patch_datas[key]
        ng = pd.ghosts_nbr[0]
        xs.append(pd.x[ng:-ng])
        vs.append(np.asarray(pd.dataset[ng:-ng]))
    x, v = np.concatenate(xs), np.concatenate(vs)
    inside = (x > 0.5 * DX) & (x < L - 0.5 * DX)
    order = np.argsort(x[inside])
    return x[inside][order], v[inside][order]


class LineTiedWall1D(unittest.TestCase):
    def test_moving_wall_launches_an_alfven_wave(self):
        t = 0.5
        run = run_case("phare_outputs/line_tied_1d_launch", t, [0.0, t])
        x, vy = profile(run.GetMHDV(t), "y")
        xb, by = profile(run.GetB(t), "y")
        xr, rho = profile(run.GetMHDrho(t))
        xp, p = profile(run.GetMHDP(t))

        front = VA * (t - RAMP / 2)
        behind = x < front - 0.1
        ahead = x > VA * t + 0.05
        print(
            f"vy behind the front: {vy[behind].min():.6e} .. {vy[behind].max():.6e}, wall {V_WALL:.1e}"
        )
        print(
            f"By behind the front: {by[xb < front - 0.1].min():.6e} .. {by[xb < front - 0.1].max():.6e}, "
            f"expected {-B0 * V_WALL / VA:.6e}"
        )
        print(
            f"max |vy| ahead: {np.abs(vy[ahead]).max():.3e}; rho-1: {np.abs(rho - RHO).max():.3e}; "
            f"p-1: {np.abs(p - 1).max():.3e}"
        )

        np.testing.assert_allclose(vy[behind], V_WALL, rtol=1e-3)
        np.testing.assert_allclose(by[xb < front - 0.1], -B0 * V_WALL / VA, rtol=1e-3)
        self.assertLess(np.abs(vy[ahead]).max(), 1e-3 * V_WALL)
        # the wave is transverse: density and pressure only change at second order in V
        self.assertLess(np.abs(rho - RHO).max(), 10 * V_WALL**2)

    def test_moving_wall_is_second_order_in_time(self):
        """
        While the wall accelerates, the same mesh is run with the time step halved twice. The
        scheme is second order in time, so the solution changes four times less at the second
        halving than at the first one. It would only change twice less if the wall velocity
        were taken at the end of the step at every Runge-Kutta stage.
        """
        t = 0.08  # the wall reaches its speed at RAMP = 0.1
        nx = 50
        dt = 0.4 * (L / nx) / (2.0 * VA)
        by = []
        for i, step in enumerate((dt, dt / 2, dt / 4)):
            run = run_case(
                f"phare_outputs/line_tied_1d_dt{i}", t, [0.0, t], time_step=step, nx=nx
            )
            by.append(profile(run.GetB(t), "y")[1])
        first, second = np.abs(by[0] - by[1]).max(), np.abs(by[1] - by[2]).max()
        print(
            f"change of By at the first halving {first:.3e}, at the second {second:.3e}, ratio {first / second:.2f}"
        )
        self.assertGreater(first / second, 3.3)
        self.assertLess(first / second, 4.7)

    def test_field_line_is_sheared_at_the_wall_speed(self):
        times = np.arange(0.0, 10.01, 2.0)
        run = run_case("phare_outputs/line_tied_1d_shear", times[-1], times)
        for t in times[1:]:
            xb, by = profile(run.GetB(t), "y")
            x, vy = profile(run.GetMHDV(t), "y")
            expected = -B0 * V_WALL * (t - RAMP / 2) / L
            print(
                f"t={t:5.2f}  <By> = {by.mean():.6e}  expected {expected:.6e}  "
                f"By range {by.min():.3e}..{by.max():.3e}  <vy>={vy.mean():.3e}"
            )
            # the bounces of the wave ride on the mean shear, with an amplitude B0 V / vA
            np.testing.assert_allclose(by.mean(), expected, atol=0.6 * B0 * V_WALL / VA)
            self.assertLess(np.abs(by - by.mean()).max(), 1.5 * B0 * V_WALL / VA)


if __name__ == "__main__":
    startMPI()
    unittest.main(verbosity=2)
