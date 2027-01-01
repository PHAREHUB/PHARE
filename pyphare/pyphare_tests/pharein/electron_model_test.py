import unittest

import pyphare.pharein as ph


class ElectronModelTest(unittest.TestCase):
    def setUp(self):
        ph.global_vars.sim = None
        ph.Simulation(time_step=0.001, final_time=0.001, cells=20, dl=0.1)

    def tearDown(self):
        ph.global_vars.sim = None

    def test_the_closure_takes_its_temperature(self):
        electrons = ph.ElectronModel(closure="isothermal", Te=0.5)
        self.assertEqual(electrons.closure.Te, 0.5)

    def test_the_temperature_has_a_default(self):
        electrons = ph.ElectronModel(closure="isothermal")
        self.assertEqual(electrons.closure.Te, 0.1)

    def test_a_misspelled_option_is_refused(self):
        with self.assertRaisesRegex(TypeError, "'te'"):
            ph.ElectronModel(closure="isothermal", te=0.5)


if __name__ == "__main__":
    unittest.main()
