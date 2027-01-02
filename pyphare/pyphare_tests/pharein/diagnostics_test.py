import datetime
import unittest

from pyphare import pharein as ph


class DiagnosticsTest(unittest.TestCase):
    def setUp(self):
        ph.global_vars.sim = None
        self.sim = ph.Simulation(time_step=0.1, final_time=1.0, cells=40, dl=0.3)
        ph.MaxwellianFluidModel(protons={"charge": 1})

    def tearDown(self):
        ph.global_vars.sim = None

    def test_wrong_quantity_or_population_stops_the_script(self):
        for diagnostics_class, options, message in (
            (ph.ElectromagDiagnostics, {"quantity": "Bx"}, "not a valid electromag"),
            (ph.FluidDiagnostics, {"quantity": "density"}, "without population name"),
            (
                ph.ParticleDiagnostics,
                {"quantity": "domain", "population_name": "alpha"},
                "population 'alpha' not in simulation",
            ),
        ):
            with (
                self.subTest(diagnostics_class.__name__),
                self.assertRaisesRegex(ValueError, message),
            ):
                diagnostics_class(write_timestamps=[0.0], **options)

    def test_quantity_declared_twice_keeps_the_times_of_both(self):
        ph.ElectromagDiagnostics(
            quantity="B", write_timestamps=[0.0, 0.5], elapsed_timestamps=[60]
        )
        ph.ElectromagDiagnostics(
            quantity="B",
            write_timestamps=[0.5, 1.0],
            elapsed_timestamps=[datetime.timedelta(seconds=30), 60],
        )

        (diagnostics,) = self.sim.diagnostics.values()
        self.assertEqual([0.0, 0.5, 1.0], list(diagnostics.write_timestamps))
        self.assertEqual([30, 60], list(diagnostics.elapsed_timestamps))


if __name__ == "__main__":
    unittest.main()
