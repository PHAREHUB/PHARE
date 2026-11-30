import os
import subprocess
import sys

from .diagnostics import (
    ElectromagDiagnostics,
    FluidDiagnostics,
    InfoDiagnostics,
    MetaDiagnostics,
    MHDDiagnostics,
    ParticleDiagnostics,
)
from .electron_model import ElectronModel
from .external_field import (
    DipoleExternalField,
    ExternalMagneticField,
    UserDefinedExternalField,
)
from .load_balancer import LoadBalancer
from .maxwellian_fluid_model import MaxwellianFluidModel
from .mhd_model import MHDModel
from .simulation import Simulation, collision_nu0
from .uniform_model import UniformModel

__all__ = [
    "DipoleExternalField",
    "ElectromagDiagnostics",
    "ElectronModel",
    "ExternalMagneticField",
    "FluidDiagnostics",
    "InfoDiagnostics",
    "LoadBalancer",
    "MHDDiagnostics",
    "MHDModel",
    "MaxwellianFluidModel",
    "MetaDiagnostics",
    "ParticleDiagnostics",
    "Simulation",
    "UniformModel",
    "UserDefinedExternalField",
    "collision_nu0",
]

# This exists to allow a condition variable for when we are running PHARE from C++ via phare-exe
#  It is configured to "True" in pyphare/pyphare/pharein/init.py::get_user_inputs(jobname)
#    which is called from Pybind when phare-exe (or similar) is in use
PHARE_EXE = False

venv_path = os.environ.get("VIRTUAL_ENV")

if venv_path is not None:
    pythonexe = os.path.join(venv_path, "bin/python3")
    arg = "import sys; print(sys.path)"
    p = subprocess.run([pythonexe, "-c", arg], stdout=subprocess.PIPE)
    s = p.stdout.decode()
    s = (
        s.replace("[", "")
        .replace("]", "")
        .replace('"', "")
        .replace("\n", "")
        .replace("'", "")
    )
    s = s.split(",")[1:]
    pythonpath = [ss.strip() for ss in s]
    sys.path = sys.path + pythonpath


def NO_GUI():
    """prevents issues when command line only and no desktop etc"""
    import matplotlib as mpl

    mpl.use("Agg")


def clearDict():
    """
    dict may contain dangling references from a previous simulation unless cleared
    """
    import pybindlibs.dictator as pp

    pp.stop()


def populateDict(simulation=None):
    from . import initialize

    if simulation is None:
        from .global_vars import sim

        simulation = sim

    initialize.general.populateDict(simulation)
    initialize.DictPopulator().add_vector_string(
        "simulation/models", simulation.model_options
    )

    if "HybridModel" in simulation.model_options:
        initialize.hybrid.populateDict(simulation)
    if "MHDModel" in simulation.model_options:
        initialize.mhd.populateDict(simulation)
