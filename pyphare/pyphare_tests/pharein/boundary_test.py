import unittest
import warnings

from pyphare.pharein import boundary


class TestBoundaryStructural(unittest.TestCase):
    def test_default_all_periodic(self):
        periodicities, resolved = boundary.resolve_boundaries(2)
        self.assertEqual([True, True], periodicities)
        for loc in ("xlower", "xupper", "ylower", "yupper"):
            self.assertIsInstance(resolved[loc], boundary.NoneBoundary)
            self.assertEqual("none", resolved[loc].type)

    def test_one_given_location_makes_direction_physical(self):
        periodicities, resolved = boundary.resolve_boundaries(
            2,
            domain_boundaries={"xlower": {"type": "open"}, "xupper": {"type": "open"}},
            model_options=["MHDModel"],
        )
        self.assertEqual([False, True], periodicities)
        self.assertIsInstance(resolved["ylower"], boundary.NoneBoundary)

    def test_missing_opposite_location_raises(self):
        for given in ("xlower", "xupper"):
            with self.assertRaises(ValueError):
                boundary.resolve_boundaries(
                    2,
                    domain_boundaries={given: {"type": "open"}},
                    model_options=["MHDModel"],
                )

    def test_none_type_rejected(self):
        with self.assertRaises(ValueError):
            boundary.resolve_boundaries(
                2,
                domain_boundaries={"xlower": {"type": "none"}, "xupper": {"type": "open"}},
                model_options=["MHDModel"],
            )

    def test_missing_type_raises(self):
        with self.assertRaises(KeyError):
            boundary.resolve_boundaries(
                2,
                domain_boundaries={"xlower": {}, "xupper": {"type": "open"}},
                model_options=["MHDModel"],
            )

    def test_physical_only_supported_by_mhd_model(self):
        with self.assertRaises(ValueError):
            boundary.resolve_boundaries(
                2,
                domain_boundaries={"xlower": {"type": "open"}, "xupper": {"type": "open"}},
                model_options=["HybridModel"],
            )

    def test_unknown_location_rejected(self):
        with self.assertRaises(ValueError):
            boundary.resolve_boundaries(
                2,
                domain_boundaries={"not_a_location": {"type": "open"}},
                model_options=["MHDModel"],
            )

    def test_location_beyond_dimension_rejected(self):
        with self.assertRaises(ValueError):
            boundary.resolve_boundaries(
                1,
                domain_boundaries={"ylower": {"type": "open"}, "yupper": {"type": "open"}},
                model_options=["MHDModel"],
            )

    def test_open_and_reflective_resolve(self):
        _, resolved = boundary.resolve_boundaries(
            2,
            domain_boundaries={"xlower": {"type": "open"}, "xupper": {"type": "reflective"}},
            model_options=["MHDModel"],
        )
        self.assertIsInstance(resolved["xlower"], boundary.OpenBoundary)
        self.assertIsInstance(resolved["xupper"], boundary.ReflectiveBoundary)


class TestInflowOutflowData(unittest.TestCase):
    def _resolve(self, **bcs):
        return boundary.resolve_boundaries(
            2,
            domain_boundaries=bcs,
            model_options=["MHDModel"],
        )[1]

    def test_inflow_velocity_scalar_normalized_signed(self):
        resolved = self._resolve(
            xlower={
                "type": "super-magnetofast-inflow",
                "velocity": 2.0,
                "density": 1.0,
                "pressure": 1.0,
                "B": [0.5, 1.0, 0.0],
            },
            xupper={"type": "open"},
        )
        self.assertEqual((2.0, 0.0, 0.0), resolved["xlower"].velocity)

    def _inflow(self, velocity):
        return {
            "type": "super-magnetofast-inflow",
            "velocity": velocity,
            "density": 1.0,
            "pressure": 1.0,
            "B": [0.5, 1.0, 0.0],
        }

    def _resolve_inflow_at(self, location, velocity):
        opposite = location[0] + ("upper" if location.endswith("lower") else "lower")
        return self._resolve(
            **{location: self._inflow(velocity), opposite: {"type": "open"}}
        )

    def test_inflow_velocity_scalar_at_upper_points_inward(self):
        resolved = self._resolve_inflow_at("xupper", 2.0)
        self.assertEqual((-2.0, 0.0, 0.0), resolved["xupper"].velocity)

    def test_inflow_inward_velocity_vector_accepted(self):
        for location, velocity in (
            ("xlower", (2.0, 0.5, 0.0)),
            ("xupper", (-2.0, 0.5, 0.0)),
            ("ylower", (0.5, 2.0, 0.0)),
            ("yupper", (0.5, -2.0, 0.0)),
        ):
            with self.subTest(location=location, velocity=velocity):
                resolved = self._resolve_inflow_at(location, list(velocity))
                self.assertEqual(velocity, resolved[location].velocity)

    def test_inflow_outward_velocity_rejected(self):
        for location, velocity in (
            ("xlower", -2.0),
            ("xupper", -2.0),
            ("xlower", [-2.0, 0.0, 0.0]),
            ("xupper", [2.0, 0.0, 0.0]),
            ("ylower", [0.0, -2.0, 0.0]),
            ("yupper", [0.0, 2.0, 0.0]),
        ):
            with (
                self.subTest(location=location, velocity=velocity),
                self.assertRaises(ValueError),
            ):
                self._resolve_inflow_at(location, velocity)

    def test_inflow_tangential_velocity_rejected(self):
        for velocity in (0.0, [0.0, 2.0, 0.0]):
            with self.subTest(velocity=velocity), self.assertRaises(ValueError):
                self._resolve_inflow_at("xlower", velocity)

    def test_inflow_scalar_B_rejected(self):
        with self.assertRaises((TypeError, ValueError)):
            self._resolve(
                xlower={
                    "type": "super-magnetofast-inflow",
                    "velocity": 2.0,
                    "density": 1.0,
                    "pressure": 1.0,
                    "B": 0.5,
                },
                xupper={"type": "open"},
            )

    def test_inflow_missing_parameter_raises_keyerror(self):
        with self.assertRaises(KeyError):
            self._resolve(
                xlower={
                    "type": "super-magnetofast-inflow",
                    "velocity": 2.0,
                    "density": 1.0,
                    "B": [0.5, 1.0, 0.0],
                },
                xupper={"type": "open"},
            )

    def test_inflow_unknown_parameter_rejected(self):
        with self.assertRaises(ValueError):
            self._resolve(
                xlower={
                    "type": "super-magnetofast-inflow",
                    "velocity": 2.0,
                    "density": 1.0,
                    "pressure": 1.0,
                    "B": [0.5, 1.0, 0.0],
                    "temperature": 1.0,
                },
                xupper={"type": "open"},
            )

    def test_callable_inflow_value_rejected(self):
        with self.assertRaises(ValueError):
            self._resolve(
                xlower={
                    "type": "super-magnetofast-inflow",
                    "velocity": 2.0,
                    "density": 1.0,
                    "pressure": 1.0,
                    "B": [lambda x, y, t: 0.5, 1.0, 0.0],
                },
                xupper={"type": "open"},
            )

    def test_parameter_rejected_on_parameterless_type(self):
        with self.assertRaises(ValueError):
            self._resolve(
                xlower={"type": "open", "density": 1.0},
                xupper={"type": "open"},
            )


class TestInflowSpeed(unittest.TestCase):
    # sound speed 1 and Alfven speed sqrt(3)
    gamma = 5.0 / 3.0
    density, pressure = 1.0, 0.6

    def _warn_if_slow(self, location, velocity, B):
        inflow = boundary.SuperMagnetofastInflowBoundary(
            density=self.density,
            pressure=self.pressure,
            velocity=velocity,
            B=B,
            location=location,
            ndim=2,
        )
        boundary.warn_if_inflow_is_not_superfast({location: inflow}, self.gamma)

    def test_only_an_inflow_slower_than_the_fast_wave_warns(self):
        root3 = 3**0.5
        for location, B, fast_speed in (
            ("xlower", [0.0, root3, 0.0], 2.0),  # across B: sqrt(1 + 3)
            ("xlower", [root3, 0.0, 0.0], root3),  # along B: the Alfven speed
            ("yupper", [root3, 0.0, 0.0], 2.0),  # the normal is the one of the boundary
        ):
            with self.subTest(location=location, B=B):
                with self.assertWarnsRegex(UserWarning, location):
                    self._warn_if_slow(location, 0.99 * fast_speed, B)
                with warnings.catch_warnings():
                    warnings.simplefilter("error")
                    self._warn_if_slow(location, 1.01 * fast_speed, B)

    def test_the_speed_along_the_boundary_does_not_count(self):
        with self.assertWarns(UserWarning):
            self._warn_if_slow("xlower", [1.0, 10.0, 0.0], [0.0, 3**0.5, 0.0])

    def test_open_and_reflective_boundaries_do_not_warn(self):
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            boundary.warn_if_inflow_is_not_superfast(
                {
                    "xlower": boundary.OpenBoundary(),
                    "xupper": boundary.ReflectiveBoundary(),
                },
                self.gamma,
            )


class TestBoundaryTypeEnum(unittest.TestCase):
    def test_every_type_maps_to_a_cpp_enum_member(self):
        from pyphare.cpp import cpp_etc_lib

        members = cpp_etc_lib().BoundaryType.__members__
        for boundary_type in boundary._type_to_class:
            self.assertIn(boundary.boundary_type_enum_member(boundary_type), members)


if __name__ == "__main__":
    unittest.main()
