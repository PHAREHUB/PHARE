#!/usr/bin/env python3
"""
Friction between the electrons and two ion species of different charges, through the whole solver.
H+ and an ion of charge 2 and mass 2 (same q/m), uniform densities, B along y only:
- the species drift relative to each other along y (parallel to B): a uniform mode, without current
- By = b sin(kx) gives a current Jz = b k cos(kx): it drives the species apart along z, because the
  friction is shared in proportion to q^2 n and the charge density to q n

With the same q/m, E and v x B move both species in the same way: only the friction separates them.
Each mode follows a linear system, F_s = eta q_s^2 n_e^2 / S (Ve - V_s) the force on one ion:

    m_s dV_s/dt = q_s Ez + F_s,   Ez = eta (J + Q),   dJ/dt = - k^2 Ez   (Faraday and Ampere)
"""

import unittest

import numpy as np

import pyphare.pharein as ph
from pyphare.simulator.simulator import Simulator
from tests.simulator import SimulatorTest

ph.NO_GUI()

time_step = 0.005
time_step_nbr = 200
cells, dl = 50, 0.2
eta = 0.5
b = 0.2
k = 2 * np.pi / (cells * dl)
vth = 0.05
ppc = 1000

names = ["protons", "ions2"]
charge = np.array([1.0, 2.0])
mass = np.array([1.0, 2.0])
density = np.array([0.7, 0.2])
drift = np.array([0.2, -0.3])


def config():
    sim = ph.Simulation(
        time_step=time_step,
        time_step_nbr=time_step_nbr,
        cells=cells,
        dl=dl,
        resistivity=eta,
        hyper_resistivity=0.0,
        strict=True,
    )

    def constant(value):
        return lambda x: value + 0.0 * x

    def population(i):
        return {
            "charge": int(charge[i]),
            "mass": mass[i],
            "density": constant(density[i]),
            "vbulkx": constant(0.0),
            "vbulky": constant(drift[i]),
            "vbulkz": constant(0.0),
            "vthx": constant(vth),
            "vthy": constant(vth),
            "vthz": constant(vth),
            "nbr_part_per_cell": ppc,
            "init": {"seed": i + 1},
        }

    ph.MaxwellianFluidModel(
        bx=constant(0.0),
        by=lambda x: b * np.sin(k * x),
        bz=constant(0.0),
        **{name: population(i) for i, name in enumerate(names)},
    )
    ph.ElectronModel(closure="isothermal", Te=0.0)
    return sim


def exact(velocities, current, time, nbr_steps=2000):
    """velocities of the species after `time` (the system above, midpoint steps)"""
    ne = np.sum(charge * density)
    S = np.sum(charge**2 * density)

    def rate(state):
        V, J = state[:2], state[2]
        flux = np.sum(charge * density * V)
        Q = ne / S * np.sum(charge**2 * density * V) - flux
        Ez = eta * (J + Q)
        friction = eta * charge**2 * ne**2 / S * ((flux - J) / ne - V)
        return np.append((charge * Ez + friction) / mass, -(k**2) * Ez)

    state, dt = np.append(velocities, current), time / nbr_steps
    for _ in range(nbr_steps):
        state = state + dt * rate(state + dt / 2 * rate(state))
    return state[:2]


def species_velocities(simulator):
    """of each species: mean Vy, and amplitude of Vz along cos(kx), summed on the particles"""
    level = simulator.data_wrangler().getPatchLevel(0)
    vy, vz = [], []
    for name in names:
        weight = mean_y = mode_z = 0.0
        for patch in level.getParticles(name)[name]["domain"]:
            particles = patch.data
            w = np.asarray(particles.weight)
            v = np.asarray(particles.v).reshape(-1, 3)
            x = (np.asarray(particles.iCell) + np.asarray(particles.delta)) * dl
            weight += w.sum()
            mean_y += np.sum(w * v[:, 1])
            mode_z += 2 * np.sum(w * v[:, 2] * np.cos(k * x))
        vy.append(mean_y / weight)
        vz.append(mode_z / weight)
    return np.array(vy), np.array(vz)


class IonFrictionTest(SimulatorTest):
    def tearDown(self):
        if hasattr(self, "simulator"):
            self.simulator.reset()
        super().tearDown()

    def test_each_species_feels_its_own_friction(self):
        self.simulator = Simulator(config()).initialize()
        vy0, vz0 = species_velocities(self.simulator)
        for _ in range(time_step_nbr):
            self.simulator.advance()
        vy, vz = species_velocities(self.simulator)

        time = time_step * time_step_nbr
        expected_vy, expected_vz = exact(vy0, 0.0, time), exact(vz0, b * k, time)
        print("Vy", vy0, "->", vy, "expected", expected_vy)
        print("Vz", vz0, "->", vz, "expected", expected_vz)
        np.testing.assert_allclose(vy, expected_vy, atol=0.003)
        np.testing.assert_allclose(vz, expected_vz, atol=0.001)


if __name__ == "__main__":
    unittest.main()
