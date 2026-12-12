import unittest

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


class TestLineTiedWall(unittest.TestCase):
    def _resolve(self, ndim=3, **zlower):
        walls = {"zlower": {"type": "line-tied", **zlower}, "zupper": {"type": "line-tied"}}
        if ndim == 1:
            walls = {k.replace("z", "x"): v for k, v in walls.items()}
        _, resolved = boundary.resolve_boundaries(
            ndim, domain_boundaries=walls, model_options=["MHDModel"]
        )
        return resolved["xlower" if ndim == 1 else "zlower"]

    def test_wall_at_rest_needs_no_parameter(self):
        wall = self._resolve()
        self.assertIsInstance(wall, boundary.LineTiedBoundary)
        self.assertIsNone(wall.velocity)

    def test_numbers_and_functions_become_functions_of_space_and_time(self):
        wall = self._resolve(velocity=(0.5, lambda x, y, z, t: x * t, None))
        ux, uy, uz = wall.velocity
        self.assertEqual(0.5, ux(2.0, 0.0, 0.0, 3.0))
        self.assertEqual(6.0, uy(2.0, 0.0, 0.0, 3.0))
        self.assertEqual(0.0, uz(2.0, 0.0, 0.0, 3.0))

    def test_velocity_normal_to_the_wall_rejected(self):
        with self.assertRaises(ValueError):
            self._resolve(velocity=(0.0, 0.0, 0.1))
        with self.assertRaises(ValueError):
            self._resolve(velocity=(0.0, 0.0, lambda x, y, z, t: x))

    def test_velocity_needs_three_components(self):
        with self.assertRaises(ValueError):
            self._resolve(velocity=(0.1, 0.0))
        with self.assertRaises(TypeError):
            self._resolve(velocity=0.1)

    def test_function_must_take_the_coordinates_and_the_time(self):
        with self.assertRaises(ValueError):
            self._resolve(velocity=(lambda x, y, z: x, 0.0, 0.0))
        with self.assertRaises(TypeError):
            self._resolve(velocity=("fast", 0.0, 0.0))

    def test_1d_wall_moves_along_y_and_z(self):
        wall = self._resolve(ndim=1, velocity=(0.0, lambda x, t: t, 0.0))
        self.assertEqual(2.0, wall.velocity[1](0.0, 2.0))

    def test_unknown_parameter_rejected(self):
        with self.assertRaises(ValueError):
            self._resolve(speed=1.0)

    def test_potential_comes_with_a_velocity(self):
        def phi(x, y, z, t):
            return x * y * t

        wall = self._resolve(velocity=(0.1, 0.0, 0.0), potential=phi)
        self.assertIs(phi, wall.potential)
        with self.assertRaises(ValueError):
            self._resolve(potential=phi)

    def test_potential_only_in_3d(self):
        with self.assertRaises(ValueError):
            self._resolve(ndim=1, velocity=(0.0, 0.1, 0.0), potential=lambda x, t: x)

    def test_functions_with_defaults_or_varargs_are_accepted(self):
        self._resolve(velocity=(lambda *args: args[0], lambda x, y, z, t, k=2.0: x, 0.0))

    def _check_2d(self, uy, periodic_y=False):
        import numpy as np

        walls = {
            "xlower": {"type": "line-tied", "velocity": (0.0, uy, 0.0)},
            "xupper": {"type": "line-tied"},
        }
        if not periodic_y:
            walls.update({"ylower": {"type": "line-tied"}, "yupper": {"type": "line-tied"}})
        periodicities, resolved = boundary.resolve_boundaries(
            2, domain_boundaries=walls, model_options=["MHDModel"]
        )
        boundary.check_line_tied_walls(
            resolved, periodicities, np.array([1.0, 1.0]), [0.01, 0.01], final_time=2.0
        )

    def test_wall_moving_where_it_meets_another_wall_rejected(self):
        with self.assertRaises(ValueError) as error:
            self._check_2d(lambda x, y, t: 0.1 + 0 * y)
        self.assertIn("ylower", str(error.exception))

    def test_wall_at_rest_near_the_other_walls_accepted(self):
        import numpy as np

        def bump(x, y, t):
            return np.where(np.abs(y - 0.5) < 0.25, np.cos(2 * np.pi * (y - 0.5)) ** 2, 0.0) * t

        self._check_2d(bump)

    def test_wall_may_move_along_a_periodic_direction(self):
        self._check_2d(lambda x, y, t: 0.1 + 0 * y, periodic_y=True)

    def test_potential_must_be_a_function_of_space_and_time(self):
        with self.assertRaises(ValueError):
            self._resolve(velocity=(0.1, 0.0, 0.0), potential=1.0)
        with self.assertRaises(ValueError):
            self._resolve(velocity=(0.1, 0.0, 0.0), potential=lambda x, y, z: x)


class TestBoundaryTypeEnum(unittest.TestCase):
    def test_every_type_maps_to_a_cpp_enum_member(self):
        from pyphare.cpp import cpp_etc_lib

        members = cpp_etc_lib().BoundaryType.__members__
        for boundary_type in boundary._type_to_class:
            self.assertIn(boundary.boundary_type_enum_member(boundary_type), members)


if __name__ == "__main__":
    unittest.main()
