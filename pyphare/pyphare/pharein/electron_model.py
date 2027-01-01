from . import global_vars


class IsothermalClosure:
    closure_name = "isothermal"

    def __init__(self, *, Te=0.1):
        self.Te = Te

    def dict_path(self):
        return {"name/": IsothermalClosure.closure_name, "Te": self.Te}

    @staticmethod
    def name():
        return IsothermalClosure.closure_name


class ElectronModel:
    """
    ElectronModel sets the closure used to compute the fluid electron
    pressure in a Hybrid simulation (kinetic ions, fluid electrons). This
    pressure enters the generalized Ohm's law used to advance the electric
    field. Required in every Hybrid simulation.

    **Usage example:**

    .. code-block:: python

        import pyphare.pharein as ph

        ph.ElectronModel(closure="isothermal", Te=0.2)

    **Parameters**:

        * **closure** (``str``), currently only "isothermal" is implemented.
        * **Te** (``float``), default=0.1, electron temperature. With the isothermal
          closure, this temperature is constant in both space and time, and the
          electron pressure is simply `Te` times the electron density.
    """
    def __init__(self, *, closure, **closure_options):
        if closure == "isothermal":
            self.closure = IsothermalClosure(**closure_options)
        else:
            self.closure = None

        global_vars.sim.set_electrons(self)

    def dict_path(self):
        return [
            ("electrons/pressure_closure/" + k, v)
            for k, v in self.closure.dict_path().items()
        ]
