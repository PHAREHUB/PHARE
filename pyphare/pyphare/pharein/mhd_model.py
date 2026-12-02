import numbers

import numpy as np

from ..core import phare_utilities
from . import global_vars
from .boundary import SuperMagnetofastInflowBoundary


class MHDModel:
    """
    MHDModel sets up the MHD simulation type: the initial density, velocity,
    magnetic field and pressure profiles of the single MHD fluid.

    Used for an MHD simulation, i.e. one declared with
    ``Simulation(model_options=["MHDModel"], ...)``. For a Hybrid simulation
    (the default), use :class:`~pyphare.pharein.MaxwellianFluidModel` instead.
    A run with MHD on the coarse levels and hybrid on the finer ones
    (``model_options=["MHDModel", "HybridModel"]``, in development) also uses
    this model, with its ion populations (see below).

    **Usage example:**

    .. code-block:: python

        ph.MHDModel(
            density=density,
            vx=vx, vy=vy, vz=vz,
            bx=bx, by=by, bz=bz,
            p=pressure,
        )

    **Parameters**:

        * **density** (*function or number*), default=1, mass density profile.
        * **vx**, **vy**, **vz** (*function or number*), default=(1, 0, 0), velocity profile, per direction.
        * **bx**, **by**, **bz** (*function or number*), default=(1, 0, 0), magnetic field profile, per direction.
        * **p** (*function or number*), default=1, thermal pressure profile.

    Each parameter is a function of the spatial coordinates (one argument per
    dimension: `f(x)`, `f(x, y)` or `f(x, y, z)`), or a plain number for a
    spatially uniform value.

    **Ion populations** (run with both models only, at least one required):

    Every other keyword argument names one ion population of the hybrid levels;
    its value is a dict of that population's parameters. Their particles are
    made from the MHD state, so a population has no profile of its own:

        * **charge** (``float``), default=1, electric charge of one particle.
        * **mass** (``float``), default=1, mass of one particle.
        * **nbr_part_per_cell** (``int``), default=100, number of macro-particles per cell.
        * **fraction** (``float``), share of the ion number density this population
          carries, in (0, 1], the fractions summing to 1. Optional with a single
          population (then 1), required for every population otherwise.
        * **init** (``dict``), optional ``{"seed": <int>}``, as in
          :class:`~pyphare.pharein.MaxwellianFluidModel`.
    """
    def defaulter(self, input, value):
        if input is not None:
            if isinstance(input, numbers.Real):
                value = input
            elif not callable(input):
                raise TypeError(
                    f"model profile must be a number or a function, got {type(input).__name__}"
                )
            else:
                import inspect

                params = list(inspect.signature(input).parameters.values())
                assert len(params)
                param_per_dim = len(params) == self.dim
                has_vargs = params[0].kind == inspect.Parameter.VAR_POSITIONAL
                assert param_per_dim or has_vargs
                return input
        if self.dim == 1:
            return lambda x: value + x * 0
        if self.dim == 2:
            return lambda x, y: value
        if self.dim == 3:
            return lambda x, y, z: value

    def __init__(
        self,
        density=None,
        vx=None,
        vy=None,
        vz=None,
        bx=None,
        by=None,
        bz=None,
        p=None,
        **populations,
    ):
        if global_vars.sim is None:
            raise RuntimeError("A simulation must be declared before a model")

        if global_vars.sim.model is not None:
            raise RuntimeError("A model is already created")

        self.dim = global_vars.sim.ndim

        density = self.defaulter(density, 1.0)
        vx = self.defaulter(vx, 1.0)
        vy = self.defaulter(vy, 0.0)
        vz = self.defaulter(vz, 0.0)
        bx = self.defaulter(bx, 1.0)
        by = self.defaulter(by, 0.0)
        bz = self.defaulter(bz, 0.0)
        p = self.defaulter(p, 1.0)

        self.model_dict = {}

        self.model_dict.update(
            {
                "density": density,
                "vx": vx,
                "vy": vy,
                "vz": vz,
                "bx": bx,
                "by": by,
                "bz": bz,
                "p": p,
            }
        )

        self.populations = list(populations.keys())
        self._add_populations(global_vars.sim, populations)

        self.validate_inflow_normal_b(global_vars.sim)

        global_vars.sim.set_model(self)

    def nbr_populations(self):
        return len(self.populations)

    def _add_populations(self, sim, populations):
        from .simulation import check_coupled_hall, is_coupled

        if not is_coupled(sim.model_options):
            if populations:
                raise ValueError(
                    "Error: MHDModel takes ion populations only in a run with both models, "
                    f"got {list(populations)}"
                )
            return

        if not populations:
            raise ValueError(
                "Error: a run with both models needs at least one ion population in MHDModel"
            )

        declared = [name for name, pop in populations.items() if "fraction" in pop]
        if len(populations) > 1 and len(declared) != len(populations):
            raise ValueError(
                "Error: with several ion populations, each needs a 'fraction', "
                f"missing for {[n for n in populations if n not in declared]}"
            )

        for name, pop in populations.items():
            self.model_dict[name] = self._population(name, **pop)

        total = sum(self.model_dict[name]["fraction"] for name in populations)
        if not np.isclose(total, 1.0, rtol=0, atol=1e-12):
            raise ValueError(
                f"Error: the ion population fractions sum to {total}, not 1"
            )

        check_coupled_hall(sim, [self.model_dict[name] for name in populations])

    def _population(
        self, name, charge=1.0, mass=1.0, nbr_part_per_cell=100, fraction=1.0, init=None
    ):
        if name in self.model_dict:
            raise ValueError(
                f"Error: ion population name {name!r} is already a MHDModel parameter"
            )

        init = init if init is not None else {}
        wrong_keys = phare_utilities.not_in_keywords_list(["seed"], **init)
        if len(wrong_keys) > 0:
            raise ValueError(
                "Model Error: invalid init arguments - " + " ".join(wrong_keys)
            )

        if not isinstance(fraction, numbers.Real) or not 0 < fraction <= 1:
            raise ValueError(
                f"Error: ion population {name!r} fraction must be in (0, 1], got {fraction!r}"
            )

        return {
            "charge": charge,
            "mass": mass,
            "nbrParticlesPerCell": nbr_part_per_cell,
            "fraction": float(fraction),
            "init": {"seed": init.get("seed", None)},
        }

    def validate_inflow_normal_b(self, sim, rtol=1e-6):
        domain = sim.simulation_domain()
        b_functions = [self.model_dict[name] for name in ("bx", "by", "bz")]

        for location, bc in sim.domain_boundaries.items():
            if not isinstance(bc, SuperMagnetofastInflowBoundary):
                continue

            normal = "xyz".index(location[0])
            face = 0.0 if location[1:] == "lower" else domain[normal]
            axes = [
                (
                    np.array([face])
                    if idir == normal
                    else (np.arange(sim.cells[idir]) + 0.5) * sim.dl[idir]
                )
                for idir in range(sim.ndim)
            ]
            coords = [c.ravel() for c in np.meshgrid(*axes, indexing="ij")]
            bn = np.broadcast_to(
                np.asarray(b_functions[normal](*coords), dtype=float), coords[0].shape
            )

            expected = bc.B[normal]
            scale = np.linalg.norm(bc.B) or 1.0
            deviation = np.abs(bn - expected)
            if not np.all(deviation <= rtol * scale):
                raise ValueError(
                    f"the initial {'xyz'[normal]} magnetic field on the inflow boundary "
                    f"'{location}' must equal the boundary value B[{normal}]={expected}, since "
                    f"the normal magnetic field stays at its initial value on an inflow face; "
                    f"max deviation {np.max(deviation)}"
                )
