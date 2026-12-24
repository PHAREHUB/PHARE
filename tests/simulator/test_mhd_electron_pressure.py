"""Isothermal electron pressure (te > 0) in the Hall MHD simulator.

Three measurements, with the cold-electron (te = 0) controls where a wrong
electron energy or pressure term would show:

* **Quiet state (2D).** v = 0, uniform B, density noise uncorrelated from cell to
  cell, P + te*rho uniform: the state is an equilibrium, and the edge field of the
  electron pressure is a discrete gradient, so B must stay uniform. It moves by
  1.4e-6 in 50 steps, unchanged to round-off when the edge field is left out: the
  drift comes from the rest of the scheme.
* **Ion-acoustic wave (1D).** With Pe = te*rho the sound speed is
  c0 = sqrt((gamma*P + te*rho)/rho). A small-amplitude isentropic wave
  (P = P0 (rho/rho0)^gamma) returns to its initial condition after one period
  of the warm speed, converging with resolution (measured orders
  ~[1.98, 2.03]); launched for one period of the cold speed instead, it does
  not (O(amplitude) at every resolution, measured orders ~[-0.03, 0.02]).
  The ions stay adiabatic on the smooth flow, so P/rho^gamma stays uniform,
  converging with resolution (measured orders ~[3.33, 3.21]).
* **Shock (1D, B = 0, open boundaries).** A step whose two states satisfy the
  Rankine-Hugoniot relations of the te > 0 equation of state (closed form,
  same as the sandbox verification/cases/electron_shock.py) travels at the
  shock speed, with the L1 error of the conserved state converging (measured
  orders ~[1.02, 0.94] Rusanov, ~[0.94, 0.97] HLLD). The zero-gradient (open)
  boundaries keep the domain free of the periodic image shock, so the
  shifted Hugoniot step is the exact solution over the whole domain. The same
  jump built from the te = 0 Hugoniot is not a shock of this model: it splits
  into extra waves and the error stops converging (the control, measured
  orders ~[-0.003, 0.03] Rusanov, ~[0.32, 0.12] HLLD).
"""
import glob
import unittest

import numpy as np

import pyphare.pharein as ph
from pyphare.pharesee.hierarchy import hierarchy_from
from pyphare.simulator.simulator import Simulator, startMPI

ph.NO_GUI()

GAMMA = 5.0 / 3.0
TE = 0.6

OUT = "phare_outputs/mhd_electron_pressure"


def level0_data(h5_filename):
    """domain (ghost-free) level-0 arrays per quantity name, patches in x order"""
    hier = hierarchy_from(h5_filename=h5_filename)
    t = hier.times()[-1]
    out = {}
    for patch in hier.level(0, t).patches:
        for name, pd in patch.patch_datas.items():
            out.setdefault(name, []).append((tuple(patch.box.lower), pd[patch.box][:]))
    return {name: sorted(rows, key=lambda r: r[0]) for name, rows in out.items()}


def final_arrays(diag_dir, names):
    """{name: concatenated level-0 array}, 1D patches in x order."""
    out = {}
    for name in names:
        rows = []
        for f in glob.glob(f"{diag_dir}/*.h5"):
            data = level0_data(f)
            if name in data:
                for _, arr in data[name]:
                    rows.append(arr)
        assert rows, (diag_dir, name)
        out[name] = np.concatenate(rows)
    return out


def new_sim(name, cells, dl, nsteps, dt, riemann, reconstruction, limiter, timestepper,
            domain_boundaries=None):
    ph.global_vars.sim = None
    return ph.Simulation(
        model_options=["MHDModel"],
        reconstruction=reconstruction,
        limiter=limiter,
        riemann=riemann,
        mhd_timestepper=timestepper,
        hall=True,
        eta=0.0,
        nu=0.0,
        gamma=GAMMA,
        max_mhd_level=1,
        time_step=dt,
        time_step_nbr=nsteps,
        cells=cells,
        dl=dl,
        Te=TE,
        domain_boundaries=domain_boundaries or {},
        diag_options={
            "format": "phareh5",
            "options": {"dir": f"{OUT}/{name}", "mode": "overwrite"},
        },
    )


def run(sim):
    Simulator(sim).run().reset()
    ph.global_vars.sim = None


class MHDPressureTermSimulatorTest(unittest.TestCase):
    def test_quiet_noisy_density_keeps_b(self):
        N, DL, NSTEPS = 64, 0.1, 50
        DT = 1e-3

        sim = new_sim(
            "quiet", (N, N), (DL, DL), NSTEPS, DT, "Rusanov", "Linear", "VanLeer", "TVDRK3"
        )

        def rho(x, y):
            # hash of the position: noise at the cell scale, the same on every rank
            h = np.sin(12.9898 * x * 37.0 + 78.233 * y * 53.0) * 43758.5453
            return 1.0 + 0.02 * (2.0 * (h - np.floor(h)) - 1.0)

        def bx(x, y):
            return 1.0 + 0.0 * x

        def zero(x, y):
            return 0.0 * x

        # total pressure P + te*rho must be uniform or the ions feel the electron
        # pressure gradient and the state is not stationary
        P0 = 1.0

        def p(x, y):
            return P0 - TE * (rho(x, y) - 1.0)

        ph.MHDModel(density=rho, vx=zero, vy=zero, vz=zero, bx=bx, by=zero, bz=zero, p=p)
        ph.ElectromagDiagnostics(quantity="B", write_timestamps=[NSTEPS * DT])
        run(sim)

        data = level0_data(glob.glob(f"{OUT}/quiet/EM_B.h5")[0])
        drift = 0.0
        for comp in ("Bx", "By", "Bz"):
            for _, arr in data[comp]:
                expected = 1.0 if comp == "Bx" else 0.0
                drift = max(drift, float(np.max(np.abs(arr - expected))))
        print(f"quiet: max |B - B0| = {drift:.3e}", flush=True)
        # measured: 1.4e-6; 1.9e-5 if the edge term is -te * grad(rho) / rho, not a node difference
        self.assertLessEqual(drift, 5e-6)

    def test_ion_acoustic_wave_returns_and_stays_on_the_ion_adiabat(self):
        RHO0, PI0, B0, L = 1.0, 1.0, 1.0, 6.4
        c_warm = float(np.sqrt((GAMMA * PI0 + TE * RHO0) / RHO0))
        c_cold = float(np.sqrt(GAMMA * PI0 / RHO0))

        def run_wave(n, amp, period_speed):
            DL = L / n
            dt = 0.5 * DL / c_warm
            nsteps = int(round(L / (period_speed * dt)))
            sim = new_sim(
                f"wave_{n}_{amp:g}_{period_speed:g}",
                (n,),
                (DL,),
                nsteps,
                dt,
                "Rusanov",
                "Linear",
                "VanLeer",
                "TVDRK3",
            )

            def ic(x):
                w = amp * np.sin(2 * np.pi * x / L)
                return RHO0 * (1.0 + w), c_warm * w, PI0 * (1.0 + w) ** GAMMA

            def rho(x):
                return ic(x)[0]

            def vx(x):
                return ic(x)[1]

            def bx(x):
                return B0 + 0.0 * x

            def p(x):
                return ic(x)[2]

            def zero(x):
                return 0.0 * x

            ph.MHDModel(density=rho, vx=vx, vy=zero, vz=zero, bx=bx, by=zero, bz=zero, p=p)
            for q in ("rho", "rhoV", "Etot", "P"):
                ph.MHDDiagnostics(quantity=q, write_timestamps=[nsteps * dt])
            run(sim)

            x = (np.arange(n) + 0.5) * DL
            r0, v0, p0 = [f(x) for f in (rho, vx, p)]
            # the stored Etot includes the magnetic energy B^2/2
            etot0 = r0 * v0**2 / 2 + p0 / (GAMMA - 1) + TE * r0 * np.log(r0) + B0**2 / 2

            fin = final_arrays(
                f"{OUT}/wave_{n}_{amp:g}_{period_speed:g}",
                ("mhdRho", "mhdRhoVx", "mhdEtot", "mhdP"),
            )
            err = (
                np.abs(fin["mhdRho"] - r0).sum()
                + np.abs(fin["mhdRhoVx"] - r0 * v0).sum()
                + np.abs(fin["mhdEtot"] - etot0).sum()
            ) / (3 * n)
            ratio = fin["mhdP"] / fin["mhdRho"] ** GAMMA
            adiabat = np.max(np.abs(ratio - ratio.mean())) / ratio.mean()
            return err, adiabat

        # one period of the warm speed: the wave returns, error converges
        warm = [run_wave(n, 1e-6, c_warm) for n in (64, 128, 256)]
        orders = [np.log2(a[0] / b[0]) for a, b in zip(warm, warm[1:])]
        print(f"wave warm: L1 {[f'{e[0]:.3e}' for e in warm]} orders {orders}", flush=True)
        # measured orders [1.978, 2.035]
        for order in orders:
            self.assertGreater(order, 1.68, orders)

        # one period of the cold speed: the control does not return
        cold = [run_wave(n, 1e-6, c_cold) for n in (64, 128, 256)]
        cold_orders = [np.log2(a[0] / b[0]) for a, b in zip(cold, cold[1:])]
        print(
            f"wave cold: L1 {[f'{e[0]:.3e}' for e in cold]} orders {cold_orders}",
            flush=True,
        )
        # measured orders [-0.029, 0.016]
        for order in cold_orders:
            self.assertLess(order, 0.5, cold_orders)

        # the ions stay on the isentropic adiabat P/rho^gamma
        ad = [run_wave(n, 1e-2, c_warm) for n in (64, 128, 256)]
        ad_orders = [np.log2(a[1] / b[1]) for a, b in zip(ad, ad[1:])]
        print(
            f"wave adiabat: dev {[f'{e[1]:.3e}' for e in ad]} orders {ad_orders}",
            flush=True,
        )
        # measured orders [3.330, 3.213]
        for order in ad_orders:
            self.assertGreater(order, 2.91, ad_orders)
        self.assertLess(ad[-1][1], 1e-5)

    def test_shock_moves_at_the_hugoniot_speed_and_keeps_its_states(self):
        COMPRESSION, START, TRAVEL, L = 2.0, 0.25, 0.4, 1.0
        rho1, v1, pi1 = 1.0, 0.0, 1.0

        def hugoniot(compression, te):
            """Closed form, from the Rankine-Hugoniot relations (B = 0)."""
            rho2 = compression * rho1
            tau1, tau2 = 1.0 / rho1, 1.0 / rho2
            pi2 = (
                pi1 * tau1 / (GAMMA - 1.0)
                - te * np.log(rho2 / rho1)
                - 0.5 * (pi1 + te * rho1 + te * rho2) * (tau2 - tau1)
            ) / (tau2 / (GAMMA - 1.0) + 0.5 * (tau2 - tau1))
            p1, p2 = pi1 + te * rho1, pi2 + te * rho2
            mass_flux = np.sqrt((p2 - p1) / (tau1 - tau2))
            speed = mass_flux * tau1
            v2 = speed * (1.0 - rho1 / rho2)
            return (rho2, float(v2), float(pi2)), float(speed)

        down_warm, speed_warm = hugoniot(COMPRESSION, TE)
        down_cold, _ = hugoniot(COMPRESSION, 0.0)
        end = START + TRAVEL

        def run_shock(n, riemann, reconstruction, limiter, down):
            DL = L / n
            dt = 0.4 * DL / 3.0
            time = TRAVEL / speed_warm
            nsteps = int(round(time / dt))
            # open (zero-gradient) boundaries: no periodic image of the jump, so the
            # shifted Hugoniot step is the exact solution over the whole domain
            sim = new_sim(
                f"shock_{riemann}_{n}_{down[2]:g}",
                (n,),
                (DL,),
                nsteps,
                dt,
                riemann,
                reconstruction,
                limiter,
                "TVDRK2",
                domain_boundaries={"xlower": {"type": "open"}, "xupper": {"type": "open"}},
            )

            def rho(x):
                return np.where(x < START, down[0], rho1)

            def vx(x):
                return np.where(x < START, down[1], v1)

            def p(x):
                return np.where(x < START, down[2], pi1)

            def zero(x):
                return 0.0 * x

            ph.MHDModel(density=rho, vx=vx, vy=zero, vz=zero, bx=zero, by=zero, bz=zero, p=p)
            for q in ("rho", "rhoV", "Etot"):
                ph.MHDDiagnostics(quantity=q, write_timestamps=[nsteps * dt])
            run(sim)

            x = (np.arange(n) + 0.5) * DL
            r2 = np.where(x < end, down[0], rho1)
            v2 = np.where(x < end, down[1], v1)
            p2 = np.where(x < end, down[2], pi1)
            etot2 = (
                r2 * v2**2 / 2 + p2 / (GAMMA - 1) + TE * r2 * np.log(r2)
            )

            fin = final_arrays(
                f"{OUT}/shock_{riemann}_{n}_{down[2]:g}",
                ("mhdRho", "mhdRhoVx", "mhdEtot"),
            )
            err = (
                np.abs(fin["mhdRho"] - r2).sum()
                + np.abs(fin["mhdRhoVx"] - r2 * v2).sum()
                + np.abs(fin["mhdEtot"] - etot2).sum()
            ) / (3 * n)
            return err

        for riemann, reconstruction, limiter in (
            ("Rusanov", "Linear", "VanLeer"),
            ("HLLD", "Constant", "None"),
        ):
            warm = [
                run_shock(n, riemann, reconstruction, limiter, down_warm)
                for n in (100, 200, 400)
            ]
            orders = [np.log2(a / b) for a, b in zip(warm, warm[1:])]
            print(
                f"shock {riemann} warm: L1 {[f'{e:.3e}' for e in warm]} orders {orders}",
                flush=True,
            )
            # measured orders: Rusanov [1.016, 0.942], HLLD [0.938, 0.968]
            for order in orders:
                self.assertGreater(order, 0.64, (riemann, orders, warm))

            cold = [
                run_shock(n, riemann, reconstruction, limiter, down_cold)
                for n in (100, 200, 400)
            ]
            cold_orders = [np.log2(a / b) for a, b in zip(cold, cold[1:])]
            print(
                f"shock {riemann} cold: L1 {[f'{e:.3e}' for e in cold]} orders {cold_orders}",
                flush=True,
            )
            # measured orders: Rusanov [-0.003, 0.026], HLLD [0.318, 0.122]
            for order in cold_orders:
                self.assertLess(order, 0.5, (riemann, cold_orders, cold))


if __name__ == "__main__":
    startMPI()
    unittest.main()
