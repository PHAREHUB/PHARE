# AMR tagging

With `refinement="tagging"`, refined regions are not given by the user but found from the solution
itself. At initialization and whenever the hierarchy is regridded, a criterion is evaluated in every
cell of a level. The cells where it is met are tagged, grown by `tag_buffer` cells, and clustered
into the patches of the next finer level. Refined regions therefore follow the structures of the
solution as it evolves.

This page gives the syntax. The criteria are defined in {ref}`tagging-for-refinement`.

## Enabling tagging

```python
import pyphare.pharein as ph

ph.Simulation(
    # ...
    refinement="tagging",
    max_nbr_levels=3,
    tag_buffer=1,
    tagging_threshold=0.1,
)
```

- `refinement="tagging"` selects tagging. The default, `"boxes"`, uses the fixed regions given by
  `refinement_boxes` instead.
- `max_nbr_levels` must be given: it defaults to 1, that is no refinement at all.
- `tag_buffer` (default 1) is the number of cells by which each tagged cell is grown in every
  direction before clustering.
- `tagging_threshold` (default 0.1) is the threshold applied to the magnetic field when the
  `tagging` keyword below gives no quantities.

Without the `tagging` keyword, the default criterion is applied to the magnetic field with threshold
`tagging_threshold`. The other keywords shaping the hierarchy (`clustering`, `nesting_buffer`,
`smallest_patch_size`, `largest_patch_size`) are described with
{py:class}`~pyphare.pharein.Simulation` in {doc}`simulation`.

## Choosing the criterion and the quantities

The `tagging` keyword is a dict whose keys are all optional:

```python
ph.Simulation(
    # ...
    refinement="tagging",
    max_nbr_levels=3,
    tagging={
        "method": "lohner-per-direction",
        "quantities": {"B": {"threshold": 0.5, "reltol": 0.02}, "rho": 0.5},
    },
)
```

- `method` is the criterion: `"default"` (the default), `"lohner-per-direction"` (Löhner's estimator
  in the form of PLUTO), `"lohner-cross-derivatives"` (Löhner's estimator in the form of FLASH, with
  cross derivatives) or `"gradient-scale"` (cell size over the gradient length of the quantity).
- `quantities` maps each tagged quantity to its threshold and the parameters of the method for this
  quantity, as a dict `{"threshold": ..., <parameter>: ...}`. A number alone is the threshold, the
  parameters then taking their defaults. A cell is tagged if the criterion is met for at least one
  quantity, each quantity being compared to its own threshold. Without `quantities`, the magnetic
  field is tagged with threshold `tagging_threshold`, except with `"gradient-scale"`, whose required
  `ref_magnitude` needs explicit quantities. A list of `(name, threshold or dict)` pairs is also
  accepted, a name given twice being an error.

The parameters of each method, given per quantity next to its threshold:

| Method              | Parameter       | Default   | Meaning                                                |
| ------------------- | --------------- | --------- | ------------------------------------------------------ |
| `"default"`         |                 |           | no parameter                                           |
| both Löhner methods | `reltol`        | $0.01$    | weight of the noise filter, $\geq 0$                   |
| both Löhner methods | `ref_magnitude` | $10^{-8}$ | reference magnitude added to the denominator, $\geq 0$ |
| `"gradient-scale"`  | `ref_magnitude` | required  | reference magnitude added to the magnitude, $> 0$      |

`ref_magnitude` is in the units of the quantity. An unknown parameter is an error.

Giving `tagging` without `refinement="tagging"` is an error.

### Taggable quantities

| Name                      | Hybrid | MHD | Quantity                              |
| ------------------------- | ------ | --- | ------------------------------------- |
| `B`                       | yes    | yes | magnetic field                        |
| `Bx`, `By`, `Bz`          | yes    | yes | one component of the magnetic field   |
| `rho` or `density`        | no     | yes | mass density                          |
| `rhoV` or `momentum`      | no     | yes | momentum density                      |
| `rhoVx`, `rhoVy`, `rhoVz` | no     | yes | one component of the momentum density |
| `Etot`                    | no     | yes | total energy density                  |

The electric field, the current density, the velocities, the pressures and the hybrid ion densities
are not available for tagging yet: they are rejected with an error.

### Choosing a threshold

The criteria are not on the same scale, so a threshold does not carry over from one method to
another.

- `"lohner-per-direction"` and `"lohner-cross-derivatives"` are dimensionless and lie between 0 and
  $1/(1 + \mathrm{reltol})$. Their thresholds are typically a few tenths.
- `"default"` measures the variations of the quantity in code units, absolutely when they are small
  compared with 1 and relatively when they are large.
- `"gradient-scale"` is the cell size over the gradient length of the quantity, so its threshold is
  the target ratio $\Delta x / L$. A smooth profile of length $L$ gives
  $\Delta x / L \cdot \|\vb{u}\| / (\|\vb{u}\| + u_\mathrm{ref})$, $u_\mathrm{ref}$ being
  `ref_magnitude`, and a jump $\Delta u$ over one cell gives
  $\Delta u / (2(\|\vb{u}\| + u_\mathrm{ref}))$ on both sides of it. Where the quantity is small
  compared with `ref_magnitude`, its variations are measured relative to `ref_magnitude` instead of
  its magnitude, which keeps noise around nulls from being refined.

{ref}`tagging-for-refinement` provides the definition of the criteria.

## Removing isolated tags

In a hybrid run the particle noise lifts the criterion above its threshold in scattered cells, away
from any structure. Each of these cells would get its own small fine patch. `"denoise"` removes
them before `tag_buffer` and clustering:

```python
ph.Simulation(
    # ...
    refinement="tagging",
    max_nbr_levels=3,
    tagging={"denoise": 4},  # 2D: keep a tag only if >= 4 of its 3x3 block are tagged
)
```

```{eval-rst}
.. plot::
   :filename-prefix: amr_tagging_denoise
   :include-source: False
   :caption: Tags of a 2D level before and after ``"denoise": 4``, drawn from the rule (not from
      a run). A tag stays if at least 4 cells of the 3×3 block around it, itself included, are
      tagged. The band two cells wide is kept, its tip included; the lone tag, the pair and the
      line one cell wide are removed.

   from phare_draw import *
   from matplotlib.patches import Rectangle

   nx, ny, K = 16, 9, 4
   tags = {(x, y) for x in (2, 3) for y in range(1, 8)}          # band 2 cells wide
   tags |= {(7, 4), (10, 7), (11, 7)}                             # lone tag, pair
   tags |= {(x, 2) for x in range(8, 15)}                         # line 1 cell wide

   def kept(c):
       return sum((c[0] + i, c[1] + j) in tags for i in (-1, 0, 1) for j in (-1, 0, 1)) >= K

   fig, axs = strip(2, ["raw tags", 'after "denoise": 4'], height=1.6, aspect=True)
   for a, cells in zip(axs, (tags, {c for c in tags if kept(c)})):
       grid(a, (0, 0, nx, ny))
       for x, y in cells:
           a.add_patch(Rectangle((x, y), 1, 1, color=C["ghost_edge"], alpha=0.9, zorder=3))
       a.set_xlim(-0.2, nx + 0.2)
       a.set_ylim(-0.2, ny + 0.2)
   finish(fig, axs)
```

- `"denoise": K` keeps a tagged cell only if at least K cells of its block of $3^{\mathrm{ndim}}$
  cells (itself included) are tagged. Neighbours in other patches count too.
- The default is 2, 4 and 7 in 1D, 2D and 3D on hybrid levels. These values keep every cell,
  corners included, of a structure at least two cells wide in each direction. In 1D, a tag needs
  one tagged neighbour.
- On MHD levels the default is 0 (off): a sharp front can be one cell wide there.
- `"denoise": 0` keeps every tag. `denoise` acts on the tags only, never on the fields.
- `denoise` must be an integer between 0 and $3^{\mathrm{ndim}}$, otherwise the `Simulation` raises
  `ValueError`.

## How often the hierarchy is rebuilt

Every 2 steps of a level, the finer levels can be rebuilt from new tags (a regrid). The `regrid`
keyword of the `Simulation` decides whether PHARE takes that chance:

```python
ph.Simulation(
    # ...
    refinement="tagging",
    max_nbr_levels=3,
    regrid="auto",  # default; "always" rebuilds the finer levels every 2 steps
)
```

```{eval-rst}
.. plot::
   :filename-prefix: amr_tagging_regrid
   :include-source: False
   :caption: ``regrid="auto"`` in 1D, drawn from the rule (not from a run). Left: every tag of
      level j is inside level j+1, so the finer level is kept, unless it has grown too large
      for its tags (cost rule below). Right: one tag left level j+1, so level j+1 is rebuilt
      from the new tags.

   from phare_draw import *
   from matplotlib.patches import Rectangle

   n = 24
   cases = [("tags inside level j+1: kept (unless too large)", [9, 10, 11, 12]),
            ("a tag outside level j+1: regrid", [11, 12, 13, 15])]
   fig, axs = strip(2, [c[0] for c in cases], height=1.1, aspect=False)
   for a, (_, tagged) in zip(axs, cases):
       grid(a, (0, 0, n, 1))
       a.add_patch(Rectangle((7, -0.15), 7, 1.3, fill=False, lw=2.5, ec=C["L1"], zorder=4))
       text(a, 10.5, 1.45, "level j+1", color=C["L1"])
       for c in tagged:
           inside = 7 <= c < 14
           a.add_patch(Rectangle((c, 0), 1, 1, color=C["ghost_edge"] if inside else C["bad"],
                                 alpha=0.9, zorder=3))
       a.set_xlim(3, 20)
       a.set_ylim(-0.3, 1.8)
   finish(fig, axs)
```

- `"always"` rebuilds the finer levels at every chance, as PHARE did before this keyword existed.
- `"auto"` tags the levels first and rebuilds only when it is needed:
  - a tag of a level lies outside the next finer level;
  - a tag of a finer level sits too close to that level's own edge for the next level to
    cover it, so that finer level must grow first;
  - a level has no tag left (its finer level is removed), or the finest level has tags (a new
    level is created, if `max_nbr_levels` allows it);
  - the finer level has grown larger than its tags need, and the time spent on the extra cells
    since its last rebuild reaches the time of a regrid.
- The refined regions differ slightly in time between the two choices, so the results are not
  bitwise identical; on the runs compared, the difference stayed within particle noise.
  `regrid="always"` with `tagging={"denoise": 0}` gives the behaviour of PHARE before these keywords.
- `regrid` is used only with `refinement="tagging"`. Any value other than `"auto"` or `"always"`
  raises `ValueError`.

## Examples

Default criterion on the magnetic field, as when `tagging` is not given:

```python
ph.Simulation(
    # ...
    refinement="tagging",
    max_nbr_levels=3,
    tagging_threshold=0.1,
)
```

Löhner's criterion on the density and on one magnetic field component of an MHD run, each with its
own threshold:

```python
ph.Simulation(
    # ...
    refinement="tagging",
    max_nbr_levels=4,
    tagging={"method": "lohner-per-direction", "quantities": {"rho": 0.4, "Bz": 0.3}},
)
```

Gradient scale on the magnetic field and the density of an MHD run, each with a reference magnitude
in its own units:

```python
ph.Simulation(
    # ...
    refinement="tagging",
    max_nbr_levels=3,
    tagging={
        "method": "gradient-scale",
        "quantities": {
            "B": {"threshold": 0.1, "ref_magnitude": 0.01},
            "rho": {"threshold": 0.2, "ref_magnitude": 0.05},
        },
    },
)
```
