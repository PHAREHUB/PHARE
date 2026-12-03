#!/usr/bin/env python3

import unittest

import numpy as np
from ddt import data, ddt

from pyphare.core.phare_utilities import refinement_ratio
from pyphare.cpp import simulator_id
from pyphare.pharesee.particles import Particles
from tests.simulator import SimulatorTest, populate_simulation


def parent_particles(n):
    rng = np.random.default_rng(12345)
    return Particles(
        icells=rng.integers(4, 12, size=(n, 2)),
        deltas=rng.random((n, 2)),
        v=rng.standard_normal((n, 3)),
        weights=0.5 + rng.random(n),
        dl=np.full((n, 2), 0.1),
    )


@ddt
class SplitRuntimeCountTest(SimulatorTest):
    def test_one_module_serves_every_count(self):
        ids = {
            simulator_id(populate_simulation(2, 1, refined_particle_nbr=count))
            for count in (4, 5, 8, 9)
        }
        self.assertEqual(ids, {"2_1"})

    @data(4, 5, 8, 9)
    def test_split_size_matches_count(self, count):
        n = 7
        sim = populate_simulation(2, 1, refined_particle_nbr=count)
        parents = parent_particles(n)
        children = parents.split(sim)

        self.assertEqual(children.size(), count * n)
        per_parent = children.weights.reshape(n, count).sum(axis=1)
        np.testing.assert_allclose(
            per_parent, parents.weights * refinement_ratio**2, rtol=1e-5
        )

    def test_unknown_count_is_refused_with_the_allowed_list(self):
        sim = populate_simulation(2, 1)
        sim.refined_particle_nbr = 7
        with self.assertRaises(RuntimeError) as ctx:
            parent_particles(3).split(sim)
        message = str(ctx.exception)
        self.assertIn("7", message)
        self.assertIn("4, 5, 8, 9", message)


if __name__ == "__main__":
    unittest.main()
