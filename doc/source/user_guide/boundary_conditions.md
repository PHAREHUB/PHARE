# Domain boundaries

By default, every direction of the simulation domain is periodic. A direction becomes non-periodic
as soon as one of its two boundaries is given in the `Simulation` kwarg `domain_boundaries`, which
then sets the behavior of each domain boundary.

```{note}
Non-periodic domain boundaries are currently only supported by the MHD model
(`model_options=["MHDModel"]`).
```

## Specifying boundaries

`domain_boundaries` is a dict whose keys are boundary locations, written `"<direction><side>"` with
direction `x`, `y` or `z` and side `lower` or `upper`:

```text
domain_boundaries={
    "<location>": {"type": "<boundary type>", "<parameter>": <value>, ...},
    ...
}
```

- `type` is required and selects one of the boundary types listed below;
- the other keys are the parameters of that type: all of them are required, and keys that the type
  does not take are rejected.

The following rules are checked when the `Simulation` is created:

- a direction whose two locations are absent from `domain_boundaries` is periodic;
- a direction with one location given is non-periodic, and its other location must be given too;
- locations beyond the simulation dimension (e.g. `zlower` in 2D) are rejected.

The resulting periodicity of each direction is available as the list of booleans
`sim.periodicities`.

## Boundary types

| `type`                     | Use case                  | Parameters                             |
| -------------------------- | ------------------------- | -------------------------------------- |
| `open`                     | outflow                   | none                                   |
| `reflective`               | perfectly conducting wall | none                                   |
| `super-magnetofast-inflow` | super-magnetofast inflow  | `density`, `pressure`, `velocity`, `B` |
| `line-tied`                | wall the plasma sticks to and field lines are frozen in, at rest or moving (solar surface) | `velocity` (optional) |

Each boundary type is implemented by imposing domain boundary conditions on the conservative
variables, on the magnetic field and, for some types, on the tangential component of the electric
field; see {doc}`/numerics/domain_boundary_conditions` for how these conditions are discretized.
Open, reflective and line-tied boundaries also decide the pressure in the ghost cells directly:
it is the pressure of the mirror cell, see {ref}`numerics-primitive-boundary-conditions`.

### Open

Density, momentum and total energy use a zero-gradient (Neumann) condition, and the magnetic field
in the ghost cells is extrapolated by the divergence-free transverse Neumann condition. The
velocity and the pressure in the ghost cells are those of the mirror cells.

### Reflective

An impermeable, perfectly conducting wall:

- density and total energy use a zero-gradient (Neumann) condition;
- momentum is symmetric: zero normal component, zero-gradient tangential components;
- the magnetic field in the ghost cells is extrapolated by the divergence-free transverse Neumann
  condition.

Additionally, the tangential electric field is set to zero on the boundary. Hence the normal
component of $\vb{B}$ verifies

$$
\eval{\pdv{B_n}{t}}_{\Gamma} = - \eval{\left(\curl \vb{E}\right) \cdot \vb{n}}_{\Gamma} = \eval{\left(\pdv{E_{t_1}}{t_2} - \pdv{E_{t_2}}{t_1}\right)}_{\Gamma} = 0
$$

so that $B_n$ is constant in time on the boundary:

$$
\eval{B_n}_{\Gamma}(t) = \eval{B_n}_{\Gamma}(t=0).
$$ (eq:usage_domain_boundaries_reflective_normal_b)

Eq. {eq}`eq:usage_domain_boundaries_reflective_normal_b` is the relation that must be satisfied by
the magnetic field at the surface of a perfect conductor.

The plasma slips freely along a reflective wall. If field lines cross the wall, use a line-tied
wall instead: a plasma sliding along a wall in which the field lines are held is not a consistent
state.

### Line-tied

A perfectly conducting wall so heavy that the plasma cannot move it, such as the solar surface seen
from the corona. The plasma sticks to it (no-slip) and the field lines that cross it are frozen in
it: their footpoints move with the wall and with nothing else.

The wall is at rest unless a `velocity` is given: three components, each a number or a function of
the coordinates and the time, `f(x, t)`, `f(x, y, t)` or `f(x, y, z, t)`. The wall moves along
itself, so the component normal to it must be `0` or `None`.

```python
def ux(x, y, z, t):
    return -omega(t) * (y - y0) * np.exp(-((x - x0) ** 2 + (y - y0) ** 2) / r0**2)

def uy(x, y, z, t):
    return omega(t) * (x - x0) * np.exp(-((x - x0) ** 2 + (y - y0) ** 2) / r0**2)

domain_boundaries = {
    "zlower": {"type": "line-tied", "velocity": (ux, uy, 0.0)},
    "zupper": {"type": "line-tied"},
}
```

- density uses a zero-gradient condition;
- in the ghost cells the pressure is that of the mirror cell, the normal velocity is reversed and
  the tangential velocity is $2\vb{u} - \vb{v}^*$, with $\vb{u}$ the velocity of the wall at the
  foot of the ghost cell and $\vb{v}^*$ the velocity of the mirror cell: half way, on the wall, the
  plasma moves with the wall;
- the magnetic field in the ghost cells is extrapolated by the divergence-free transverse Neumann
  condition, its tangential components reflected oddly about their value on the wall (extrapolated
  from the first two interior cells) instead of copied;
- the tangential electric field on the wall is the ideal one,

$$
\eval{\vb{E}_t}_{\Gamma} = - \left(\vb{u} \cross B_n \vb{n}\right)_t
$$ (eq:usage_domain_boundaries_line_tied_electric_field)

It vanishes on a wall at rest, where $B_n$ then stays at its initial value as on a reflective wall.
On a moving wall Faraday's law gives

$$
\eval{\pdv{B_n}{t}}_{\Gamma} = - \nabla_t \cdot \left(\vb{u}\, B_n\right)
$$

so the normal field is carried by the wall. Resistivity does not act on the wall: it would let the
footpoints slip.

A motion that follows the contours of $B_n$, $\vb{u} = \nabla_t \psi(B_n) \cross \vb{n}$, leaves
$B_n$ unchanged, and its electric field on the wall derives from a potential,
$\vb{E}_t = - \nabla_t \phi$ with $\phi = - G(B_n)$ and $G'(b) = b\, \psi'(b)$. Built from the
velocity as in Eq. {eq}`eq:usage_domain_boundaries_line_tied_electric_field`, this field is
curl-free only to the order of the scheme, and $B_n$ slowly drifts on the wall. Giving the
potential next to the velocity removes the drift: the electric field of each edge of the wall is
then the difference of $\phi$ between its two ends, and $B_n$ stays at its initial value to
round-off, on every refinement level.

```python
domain_boundaries = {
    "zlower": {"type": "line-tied", "velocity": (ux, uy, 0.0), "potential": phi},
    "zupper": {"type": "line-tied"},
}
```

`phi` is a function of the coordinates and the time, like the velocity components. The velocity is
still required: it is what the plasma next to the wall sees. Both must describe the same motion.

Three points to keep in mind when choosing the motion:

- it must vanish where $B_n$ does (on the inversion lines): a wall cannot hold field lines that do
  not cross it;
- a motion along the contours of $B_n$ (a twist) leaves $B_n$ unchanged, a motion across them piles
  the flux up and raises the Alfvén speed;
- it must vanish near the edges of the wall, where another wall takes over.

With an {doc}`external field </user_guide/external_field>`, the extrapolation applies to
$\vb{B}_1$ only and $B_n$ in Eq. {eq}`eq:usage_domain_boundaries_line_tied_electric_field` is the
total normal field. This is the recommended setup for a strongly magnetized plasma: declare the
current-free part of the field as the external field, so that neither the energy nor the boundary
rule has to resolve it.

### Super-magnetofast inflow

Imposes a uniform inflow state. It is valid when the inflow speed normal to the boundary exceeds the
fast magnetosonic speed, so that all characteristics enter the domain. Parameters:

- `density`, `pressure`: finite positive scalars;
- `velocity`: a 3-vector, or a scalar giving the inward normal speed (its sign is set from the side
  of the boundary). Its normal component must point into the domain: a negative scalar, or a vector
  pointing outwards or tangent to the boundary, raises a `ValueError`;
- `B`: a 3-vector.

```{note}
Only constant values are allowed to be passed as parameters for now.
```

In what follows, $\vb{v}_\text{in}$ and $\vb{B}_\text{in}$ denote the prescribed inflow velocity and
magnetic field.

Density, momentum and total energy are imposed through Dirichlet conditions. The tangential
components of the magnetic field are imposed in the ghost cells by the divergence-free transverse
Dirichlet condition, but the normal component cannot be enforced directly. Instead, the tangential
electric field is set on the boundary as:

$$
\eval{\vb{E}_t}_{\Gamma} = \vb{E}_{\text{in},t}, \qquad \vb{E}_\text{in} \equiv - \vb{v}_\text{in} \cross \vb{B}_\text{in}.
$$ (eq:usage_domain_boundaries_inflow_convective_electric_field)

Hence, according to Faraday's law

$$
\eval{\pdv{B_n}{t}}_{\Gamma} = - \eval{\left(\curl \vb{E}\right) \cdot \vb{n}}_{\Gamma} = \eval{\left( \pdv{E_{t_1}}{t_2} - \pdv{E_{t_2}}{t_1} \right)}_{\Gamma} = 0,
$$

so that $B_n$ remains constant throughout the simulation:

$$
\eval{B_n}_{\Gamma}(t) = \eval{B_n}_{\Gamma}(t=0).
$$ (eq:usage_domain_boundaries_inflow_normal_b)

```{note}
Since $B_n$ keeps its initial value on the boundary
(Eq. {eq}`eq:usage_domain_boundaries_inflow_normal_b`), the initial magnetic field must have the
same normal component as `B` on the whole inflow boundary. This is checked when the `MHDModel` is created, which raises a `ValueError` otherwise. The tangential
components of the initial magnetic field need not match `B`.
```

```{note}
`B` is the total magnetic field. With an external field (`DipoleExternalField` or
`UserDefinedExternalField`), the evolved perturbation $\vb{B}_1 = \vb{B} - \vb{B}_0$ and the
reduced energy are filled in the ghost cells from $\vb{B}_\text{in} - \vb{B}_0$, where $\vb{B}_0$ is the external field at the ghost
locations and at the time of the fill. The check on the normal component compares the total initial
field when `bx, by, bz` are given; it is skipped when the perturbation `b1x, b1y, b1z` is given
together with an external field.
```

## Example

A 1D domain with a super-magnetofast inflow at `xlower` and an open outflow at `xupper`:

```python
sim = ph.Simulation(
    ...,
    model_options=["MHDModel"],
    domain_boundaries={
        "xlower": {
            "type": "super-magnetofast-inflow",
            "density": 1.0,
            "pressure": 1.0,
            "velocity": 2.0,
            "B": [0.75, 1.0, 0.0],
        },
        "xupper": {"type": "open"},
    },
)

ph.MHDModel(
    vx=lambda x: 2.0 + 0 * x,
    bx=lambda x: 0.75 + 0 * x,
    by=lambda x: 1.0 + 0 * x,
)
```

Here the fast magnetosonic speed of the inflow state is about 1.7 (with `gamma=5/3`), so the inflow
speed of 2.0 is super-magnetofast. The initial `bx` equals `B[0]` on the inflow boundary, as
required for the normal component of the magnetic field.

## Common mistakes

- **Hybrid run with boundaries** (the default model is hybrid):

  ```text
  ValueError: non-periodic domain boundaries are only supported by the MHDModel; got model_options=['HybridModel']
  ```

  Fix: add `model_options=["MHDModel"]` (see {doc}`/user_guide/mhd_inputs`), or remove `domain_boundaries`.

- **Only one side of a direction given**:

  ```text
  ValueError: Direction 'x' is physical since one of its boundaries is given in 'domain_boundaries', but xupper is missing
  ```

- **Wrong location name**, or a direction beyond the simulation dimension (here `ylower` in 1D):

  ```text
  ValueError: Wrong boundary name ylower: should belong to ['xlower', 'xupper']
  ```

- **Unknown type**, for example `"wall"`:

  ```text
  ValueError: Boundary type wall is not valid: it should belong to ('open', 'reflective', 'super-magnetofast-inflow')
  ```

- **No `type` key**:

  ```text
  KeyError: "No key 'type' found in the domain_boundaries dict passed to xlower"
  ```

- **A parameter the type does not take**, e.g. `density` on an `open` boundary:

  ```text
  ValueError: Boundary type 'open' at 'xlower' does not take ['density']; expected keys: []
  ```

- **A missing inflow parameter** (here `B`):

  ```text
  KeyError: "Boundary type 'super-magnetofast-inflow' at 'xlower' requires 'B'"
  ```

- **Inflow velocity pointing out of the domain** (here `velocity=-2.0` at `xlower`):

  ```text
  ValueError: 'velocity' at inflow boundary 'xlower' must point into the domain, i.e. have a positive x component (or be a positive scalar), got -2.0
  ```

- **Negative inflow pressure** (or density):

  ```text
  ValueError: 'pressure' at inflow boundary 'xlower' must be a finite positive scalar, got -1.0
  ```

- **Initial `bx` different from the inflow `B[0]`** (here `bx=0.5` with `B[0]=0.75`):

  ```text
  ValueError: the initial x magnetic field on the inflow boundary 'xlower' must equal the boundary value B[0]=0.75, since the normal magnetic field stays at its initial value on an inflow face; max deviation 0.25
  ```

- **`domain_boundaries` not a dict**:

  ```text
  TypeError: A dict should be passed to argument 'domain_boundaries'
  ```
