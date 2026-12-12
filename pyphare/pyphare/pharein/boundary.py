"""
Boundary-condition resolution and validation for pharein.Simulation.

'domain_boundaries' (the public Simulation constructor option) is a per-location dict:
  {"xlower": {"type": "open"}, "xupper": {"type": "super-magnetofast-inflow", "density": ..., ...}}

Each location dict holds the boundary type and, at the same level, the parameters of that type.

A direction is periodic unless one of its locations appears in 'domain_boundaries', in which case it is
physical and both of its locations must be given.

resolve_boundaries(ndim, **kwargs) is the single entry point used by Simulation's checker()
pipeline; it returns the per-direction periodicity flags, stored as Simulation.periodicities, and
a dict[location] -> Boundary stored as Simulation.domain_boundaries.
"""

import math
import numbers
from abc import ABC
from dataclasses import MISSING, InitVar, dataclass, fields
from inspect import signature

import numpy as np

from ..core import phare_utilities


@dataclass
class Boundary(ABC):
    """Base class holding the serialisation entry point common to every BC type."""

    type = None

    def populate_dict(self, dp, bc_path, ndim):
        dp.add_enum_int(
            f"{bc_path}/type", "BoundaryType", boundary_type_enum_member(self.type)
        )


def boundary_type_enum_member(boundary_type):
    return boundary_type.replace("-", "_")


@dataclass
class NoneBoundary(Boundary):
    type = "none"


@dataclass
class OpenBoundary(Boundary):
    type = "open"


@dataclass
class ReflectiveBoundary(Boundary):
    type = "reflective"


_BOUNDARY_NORMAL_INDEX = {"x": 0, "y": 1, "z": 2}


def _normalize_inflow_scalar(location, key, val, ndim, positive=False):
    """A prescribable inflow scalar: a finite float."""
    if (
        not isinstance(val, numbers.Real)
        or not math.isfinite(val)
        or (positive and not val > 0)
    ):
        raise ValueError(
            f"'{key}' at inflow boundary '{location}' must be a finite "
            f"{'positive ' if positive else ''}scalar, got {val!r}"
        )
    return float(val)


def _normalize_inflow_vector(location, key, vec, ndim):
    """A prescribable inflow 3-vector of finite floats."""
    try:
        comps = list(vec)
    except TypeError:
        raise TypeError(
            f"'{key}' at inflow boundary '{location}' must be a 3-vector of floats, "
            f"got {vec!r}"
        )
    if len(comps) != 3:
        raise ValueError(
            f"'{key}' at inflow boundary '{location}' must be a 3-vector, "
            f"got a {len(comps)}-element sequence"
        )
    return tuple(
        _normalize_inflow_scalar(location, f"{key}[{i}]", c, ndim)
        for i, c in enumerate(comps)
    )


def _normalize_inflow_velocity(location, velocity, ndim):
    """Return velocity as a (vx, vy, vz) tuple of floats.

    A scalar constant is interpreted as the inward-normal speed: it is stored with a
    positive sign for lower boundaries (flow enters in the +direction) and a
    negative sign for upper boundaries (flow enters in the -direction).
    In both forms, the normal component must point into the domain.
    """
    normal_idx = _BOUNDARY_NORMAL_INDEX[location[0]]
    side = location[1:]
    sign = 1.0 if side == "lower" else -1.0
    if isinstance(velocity, numbers.Real):
        v = [0.0, 0.0, 0.0]
        v[normal_idx] = sign * float(velocity)
        v = tuple(v)
    else:
        v = _normalize_inflow_vector(location, "velocity", velocity, ndim)
    if not sign * v[normal_idx] > 0:
        raise ValueError(
            f"'velocity' at inflow boundary '{location}' must point into the domain, i.e. "
            f"have a {'positive' if sign > 0 else 'negative'} {location[0]} component "
            f"(or be a positive scalar), got {velocity!r}"
        )
    return v


@dataclass
class SuperMagnetofastInflowBoundary(Boundary):
    type = "super-magnetofast-inflow"
    density: object
    pressure: object
    velocity: object
    B: object
    location: InitVar[str]
    ndim: InitVar[int]

    def __post_init__(self, location, ndim):
        self.density = _normalize_inflow_scalar(
            location, "density", self.density, ndim, positive=True
        )
        self.pressure = _normalize_inflow_scalar(
            location, "pressure", self.pressure, ndim, positive=True
        )
        self.velocity = _normalize_inflow_velocity(location, self.velocity, ndim)
        self.B = _normalize_inflow_vector(location, "B", self.B, ndim)

    def populate_dict(self, dp, bc_path, ndim):
        super().populate_dict(dp, bc_path, ndim)
        dp.add_double(f"{bc_path}/density", self.density)
        dp.add_double(f"{bc_path}/pressure", self.pressure)
        _add_inflow_vector(dp, bc_path, "velocity", self.velocity)
        _add_inflow_vector(dp, bc_path, "B", self.B)


def _as_space_time_function(component, ndim, location, axis):
    """A wall velocity component as a function f(x[, y[, z]], t): a number becomes a constant."""
    if component is None:
        component = 0.0
    if isinstance(component, numbers.Real):
        value = float(component)
        return lambda *args: args[0] * 0.0 + value
    if not callable(component):
        raise TypeError(
            f"'velocity' component {axis} at line-tied boundary '{location}' must be a number "
            f"or a function of ({', '.join('xyz'[:ndim])}, t), got {component!r}"
        )
    if not _takes(component, ndim + 1):
        raise ValueError(
            f"'velocity' component {axis} at line-tied boundary '{location}' must be callable "
            f"with {ndim + 1} arguments ({', '.join('xyz'[:ndim])}, t)"
        )
    return component


def _takes(function, nargs):
    """Whether function can be called with nargs positional arguments."""
    try:
        signature(function).bind(*([0.0] * nargs))
    except TypeError:
        return False
    except ValueError:  # no signature available (some builtins): let the call decide
        return True
    return True


def check_line_tied_walls(domain_boundaries, periodicities, domain, dl, final_time):
    """
    A moving line-tied wall must be at rest where it meets another wall: there the other wall
    holds the field lines too, and the two would disagree on the electric field of their common
    edge. The velocity is sampled within 4 cells of each such edge, at a few times of the run.
    """
    ndim = len(domain)
    margin = 4
    for location, wall in domain_boundaries.items():
        if not isinstance(wall, LineTiedBoundary) or wall.velocity is None:
            continue
        normal = _BOUNDARY_NORMAL_INDEX[location[0]]
        tangents = [d for d in range(ndim) if d != normal and not periodicities[d]]
        if not tangents:
            continue
        on_wall = 0.0 if location[1:] == "lower" else domain[normal]
        times = np.linspace(0.0, final_time, 5)

        def speed(points, t):
            return np.sqrt(
                sum(
                    np.broadcast_to(np.asarray(u(*points, t), dtype=float), points[0].shape) ** 2
                    for u in wall.velocity
                )
            )

        # the speed scale of the wall: its largest value on a coarse sampling of the whole wall
        axes = [
            np.array([on_wall]) if d == normal else np.linspace(0.0, domain[d], 65)
            for d in range(ndim)
        ]
        whole = [c.ravel() for c in np.meshgrid(*axes, indexing="ij")]
        scale = max(speed(whole, t).max() for t in times)
        if scale == 0.0:
            continue

        for d in tangents:
            for side, edge in (("lower", 0.0), ("upper", domain[d])):
                inward = 1.0 if side == "lower" else -1.0
                axes = [
                    np.array([on_wall])
                    if k == normal
                    else edge + inward * np.arange(margin + 1) * dl[d]
                    if k == d
                    else np.linspace(0.0, domain[k], 65)
                    for k in range(ndim)
                ]
                strip = [c.ravel() for c in np.meshgrid(*axes, indexing="ij")]
                worst = max(speed(strip, t).max() for t in times)
                if worst > 1e-6 * scale:
                    raise ValueError(
                        f"the line-tied wall '{location}' moves where it meets the wall "
                        f"'{'xyz'[d]}{side}' (speed {worst:.3g} within {margin} cells of their "
                        f"common edge, {scale:.3g} at most on the wall): its 'velocity' must "
                        f"vanish there"
                    )


@dataclass
class LineTiedBoundary(Boundary):
    """
    A wall the plasma sticks to and in which the field lines are frozen (the solar surface seen
    from the corona). It is at rest unless a `velocity` is given: three components, each a number
    or a function of space and time, the one normal to the wall being zero.

    A motion that follows the contours of the normal magnetic field B_n leaves it unchanged, and
    its electric field on the wall, -u x B_n n, derives from a potential: E = -grad(potential).
    Giving that `potential`, a function of space and time, next to the velocity keeps B_n on the
    wall to round-off, where the velocity alone lets it drift at the order of the scheme.
    """

    type = "line-tied"
    velocity: object = None
    potential: object = None
    location: InitVar[str] = None
    ndim: InitVar[int] = None

    def __post_init__(self, location, ndim):
        if self.potential is not None:
            if self.velocity is None:
                raise ValueError(
                    f"'potential' at line-tied boundary '{location}' comes with the 'velocity' "
                    f"of the wall: the potential only replaces the electric field deduced from it"
                )
            if ndim != 3:
                # in 1D and 2D part of the electric field of the motion lies along an
                # invariant direction, where a potential has no gradient
                raise ValueError(
                    f"'potential' at line-tied boundary '{location}' is only available in 3D"
                )
            if not callable(self.potential) or not _takes(self.potential, ndim + 1):
                raise ValueError(
                    f"'potential' at line-tied boundary '{location}' must be a function of "
                    f"({', '.join('xyz'[:ndim])}, t)"
                )
        if self.velocity is None:
            return
        try:
            components = list(self.velocity)
        except TypeError:
            raise TypeError(
                f"'velocity' at line-tied boundary '{location}' must have 3 components, "
                f"got {self.velocity!r}"
            )
        if len(components) != 3:
            raise ValueError(
                f"'velocity' at line-tied boundary '{location}' must have 3 components, "
                f"got {len(components)}"
            )
        normal = _BOUNDARY_NORMAL_INDEX[location[0]]
        normal_component = components[normal]
        if not (
            normal_component is None
            or (isinstance(normal_component, numbers.Real) and normal_component == 0)
        ):
            raise ValueError(
                f"'velocity' at line-tied boundary '{location}' must be tangent to the wall: "
                f"its {location[0]} component must be 0 or None, got {components[normal]!r}"
            )
        self.velocity = tuple(
            _as_space_time_function(c, ndim, location, axis)
            for c, axis in zip(components, "xyz")
        )

    def populate_dict(self, dp, bc_path, ndim):
        super().populate_dict(dp, bc_path, ndim)
        if self.velocity is not None:
            for axis, component in zip("xyz", self.velocity):
                dp.add_space_time_function(
                    ndim, f"{bc_path}/velocity/{axis}", component
                )
        if self.potential is not None:
            dp.add_space_time_function(ndim, f"{bc_path}/potential", self.potential)


# ------------------------------------------------------------------------------

# this dict fills itself automatically once a Boundary's subclass
# has been declared with it type attribute
_type_to_class = {
    el.type: el
    for el in globals().values()
    if isinstance(el, type) and issubclass(el, Boundary) and el is not Boundary
}


def resolve_boundaries(ndim, **kwargs):
    all_directions = ["x", "y", "z"][:ndim]
    sides = ("lower", "upper")

    all_boundary_locations = [
        f"{direction}{side}" for side in sides for direction in all_directions
    ]
    raw = kwargs.get("domain_boundaries", {})
    if not isinstance(raw, dict):
        raise TypeError("A dict should be passed to argument 'domain_boundaries'")

    for location in raw:
        if location not in all_boundary_locations:
            raise ValueError(
                f"Wrong boundary name {location}: should belong to {all_boundary_locations}"
            )

    periodicities = []
    for direction in all_directions:
        given = [f"{direction}{side}" in raw for side in sides]
        if any(given) and not all(given):
            missing = [f"{direction}{side}" for side, g in zip(sides, given) if not g]
            raise ValueError(
                f"Direction '{direction}' is physical since one of its boundaries is given in "
                f"'domain_boundaries', but {missing[0]} is missing"
            )
        periodicities.append(not all(given))

    model_options = phare_utilities.listify(kwargs.get("model_options", "HybridModel"))
    if raw and "MHDModel" not in model_options:
        raise ValueError(
            "non-periodic domain boundaries are only supported by the MHDModel; "
            f"got model_options={model_options}"
        )

    user_types = tuple(t for t in _type_to_class if t != "none")
    resolved = {}
    for location in all_boundary_locations:
        if location not in raw:
            resolved[location] = NoneBoundary()
            continue

        bc = raw[location]
        if not isinstance(bc, dict):
            raise TypeError(
                f"A dict should be passed to the boundary {location} for specifying a "
                f"boundary condition"
            )
        if "type" not in bc:
            raise KeyError(
                f"No key 'type' found in the domain_boundaries dict passed to {location}"
            )
        boundary_type = bc["type"]
        if boundary_type not in user_types:
            raise ValueError(
                f"Boundary type {boundary_type} is not valid: it should belong to {user_types}"
            )

        ctor = _type_to_class[boundary_type]
        params = {key: val for key, val in bc.items() if key != "type"}
        expected = [field.name for field in fields(ctor)]

        unexpected = [key for key in params if key not in expected]
        if unexpected:
            raise ValueError(
                f"Boundary type '{boundary_type}' at '{location}' does not take "
                f"{unexpected}; expected keys: {expected}"
            )
        required = [f.name for f in fields(ctor) if f.default is MISSING]
        for key in required:
            if key not in params:
                raise KeyError(
                    f"Boundary type '{boundary_type}' at '{location}' requires '{key}'"
                )

        # some Boundary subclass needs to be passed location and ndim at construct, see
        # SuperMagnetofastInflowBoundary for instance
        if "location" in signature(ctor).parameters:
            resolved[location] = ctor(**params, location=location, ndim=ndim)
        else:
            resolved[location] = ctor(**params)

    return periodicities, resolved


def _add_inflow_vector(dp, bc_path, key, vec):
    """Serialise a prescribed inflow 3-vector, one double per component."""
    for axis, c in zip("xyz", list(vec), strict=True):
        dp.add_double(f"{bc_path}/{key}/{axis}", c)
