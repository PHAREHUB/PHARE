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

    def simulation_with(self, *models):
        ph.global_vars.sim = None
        return ph.Simulation(
            time_step=0.1,
            final_time=1.0,
            cells=40,
            dl=0.3,
            model_options=list(models),
            reconstruction="Linear",
            limiter="VanLeer",
            riemann="Rusanov",
            mhd_timestepper="TVDRK2",
        )

    def test_diagnostics_not_written_by_the_model_raise(self):
        for model, diagnostics_class, quantity in (
            ("MHDModel", ph.InfoDiagnostics, "particle_count"),
            ("MHDModel", ph.FluidDiagnostics, "mass_density"),
            ("HybridModel", ph.MHDDiagnostics, "rho"),
        ):
            self.simulation_with(model)
            with (
                self.subTest(diagnostics_class.__name__),
                self.assertRaisesRegex(ValueError, f"not written .*{model} writes"),
            ):
                diagnostics_class(quantity=quantity, write_timestamps=[0.0])

    def test_run_with_both_models_writes_the_diagnostics_of_each(self):
        sim = self.simulation_with("HybridModel", "MHDModel")
        ph.InfoDiagnostics(quantity="particle_count", write_timestamps=[0.0])
        ph.FluidDiagnostics(quantity="mass_density", write_timestamps=[0.0])
        ph.MHDDiagnostics(quantity="rho", write_timestamps=[0.0])
        ph.MetaDiagnostics(quantity="tags", write_timestamps=[0.0])
        self.assertEqual(4, len(sim.diagnostics))


if __name__ == "__main__":
    unittest.main()
