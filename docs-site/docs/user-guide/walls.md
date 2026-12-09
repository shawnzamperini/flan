# Walls and Sputtering Runs

Material walls are faces of the background where particles land rather
than leave: the divertor targets and, on a SOLEDGE3X mesh, the main wall
too. With a sputtered source, the background plasma sputters impurity
atoms off them, and Flan follows those atoms, tallies where they land
back, and can let what lands sputter or reflect again. This page is
about setting up and reading such a run; the physics is described in
[Plasma-Wall Interaction](../physics/plasma-wall/wall-surfaces.md).

## Which faces are walls

| Background | Walls |
|---|---|
| Gkeyll | The z ends set to `"wall"` (`min_zbound_type`, `max_zbound_type`), where the field lines end on the targets |
| SOLEDGE3X | The wall the mask chi marks, everywhere the plasma touches it |
| HERMES | The divertor targets, the y ends of the legs and private flux regions |
| Slab | The face set with `slab_wall` |

## Turning it on

A sputtered source needs a wall, a yield table for the background ions on
the wall material, and the OpenADAS rates, since the atoms start neutral
and must ionize:

```cpp
inpts["imp_source_opt"] = "sputter";
inpts["sput_table_file"] = "/path/to/flan/data/sputtering/D_on_W.h5";
inpts["imp_atom_num"] = 74;           // the table's target
inpts["imp_mass_amu"] = 183.84;
inpts["imp_iz_recomb"] = "on";
inpts["openadas_root"] = "/path/to/openadas";
inpts["openadas_year"] = 50;
```

The sheath field is on by default (`sheath_model = "brooks"`). Each part
can be added on top:

| To add | Options | See |
|---|---|---|
| Light impurity ions (C, O, ...) sputtering too | `sput_proj_*` | [Sputtering](../physics/plasma-wall/sputtering.md#impurity-ions-sputtering-the-wall) |
| Self-sputtering by what lands | `sput_self = "on"`, `sput_self_table_file` | [Redeposition and Self-Sputtering](../physics/plasma-wall/redeposition.md) |
| Reflection of what lands | `sput_reflect = "on"` | [Reflection](../physics/plasma-wall/reflection.md) |
| A different sheath profile, or none | `sheath_model` | [The Sheath](../physics/plasma-wall/sheath.md) |
| Only parts of the wall made of the impurity | `sput_wall_regions` | [Wall regions](#wall-regions) below |

The tables in `data/sputtering/` are listed in
[Yield and Reflection Tables](../reference/tables.md).

## Wall regions

By default the whole wall is made of the impurity. To make only parts of
it so, such as a row of W tiles or a coated strip, set
`sput_wall_regions` to a file listing those parts:

```
# A # starts a comment, anywhere on a line.
outside 0.0                 # coverage outside every region (default 0)

region outer_target         # the name is only for the output
coverage 1.0                # share made of the impurity, default 1
phi -30 30                  # optional toroidal range, degrees
1.40 -1.30                  # vertices, R Z in m, 3 or more, in order
1.60 -1.30
1.60 -1.10
1.40 -1.10
end

region gap_between_tiles
coverage 0.0
1.48 -1.25
1.50 -1.25
1.50 -1.15
1.48 -1.15
end
```

Each region is a polygon in the poloidal plane, which can be concave but
mustn't cross itself, over a range of toroidal angle (every angle if
`phi` is left out). The range can't be more than a turn, and one
through 0 starts below 0, as above. Where regions overlap, the last one
listed wins, so smaller regions after a large one make holes and patches
in it. On the slab, R and Z stand for X and Y, and `phi` is a range of Z
in m.

Each wall element gets a coverage: the share of it inside the regions,
weighted by their coverages. It's worked out exactly from the element's
extent in the poloidal plane and its toroidal extent, so an element that
a polygon's edge cuts through is partly covered. The rate atoms are
sputtered off the element is its rate for a wall made of the impurity
times its coverage, and so is the self-sputtering yield of what lands on
it. Everything else is the same as for a whole wall: the ion flux and
the sheath on every element, and the deposition tallies, since atoms
landing on another material still stay there.

The run prints the area made of the impurity in its Wall section, and
warns about any region with none of the wall in it, which usually means
its vertices are off. If the regions cover none of the wall, the run
stops, since nothing would be sputtered. At `verbose` it also lists the wall area in each
region. The output file has each element's `coverage` and the regions
themselves, and `python/plot_sputtering.py` maps the coverage along the
wall with the regions drawn over it (see
[Looking at the results](#looking-at-the-results)).

Some things to keep in mind:

- On a SOLEDGE3X mesh the elements are the cell faces next to the wall,
  which can be up to about a cell from the wall outline, so let the
  polygons reach a cell or so past the wall on both sides.
- The yields are the yield table's, for a wall made of the impurity,
  scaled by the coverage. Reflection isn't scaled, since the reflection
  tables are for the impurity on itself.
- The coverage doesn't change during the run: the impurity building up
  on the other parts of the wall isn't followed.
- See [Sputtering](../physics/plasma-wall/sputtering.md#only-parts-of-the-wall)
  for how the coverage is worked out.

## Choosing the settings

- **Particles.** Each wall element only gets a few particles unless
  `imp_num` is well above the number of elements (thousands per toroidal
  plane times the toroidal cells), so per-element maps like the net
  erosion are noisy at 10$^4$ particles and need 10$^5$ or more. Totals
  (the share redeposited, the inventory) settle much sooner.
- **Time step.** The time step has to resolve the gyration of the ions:
  the gyroperiod of a W ion is $2\pi m/(ZeB)$, about 5 µs for W$^{+}$ and
  0.6 µs for W$^{8+}$ at 2.4 T. 10$^{-8}$ s still gives tens of steps per
  orbit for the charge states seen near the wall.
- **Maximum time.** Most sputtered atoms come back within microseconds,
  but the few that get away set how much impurity leaves the divertor.
  `imp_max_time` should be long enough for them to finish (milliseconds),
  or the impurity away from the targets is underestimated. The number that
  hit it is saved as the `fates_max_time` attribute.

## Looking at the results

`python/plot_sputtering.py` summarizes and plots a run:

```bash
python python/plot_sputtering.py case.nc --mesh /path/to/mesh_S3X.h5 --save case
```

`--mesh` (a SOLEDGE3X mesh file) only draws the wall outline, so leave it
out for a HERMES run. It prints the source, the share redeposited and
what it hit the wall with, the self-sputtered rate and multiplication
(with `sput_self = "on"`), what happened to the particles, the mean time
a particle was followed and the impurity inventory per zone and above the
X-point, checked against the source times the mean time followed. It
plots the gross and net erosion along the wall (with self-sputtering,
gross counts the self-sputtered atoms and net is `net_erosion_self`),
when the redeposited atoms landed (with the gyroperiod of a singly
charged ion at the strongest source marked) and their charge. On a
HERMES run it also plots the sputtered, self-sputtered, redeposited and
net rates along each target. With wall regions it prints the wall area
made of the impurity, draws the regions over the erosion maps, and maps
the coverage along the wall (`case_coverage.png` with `--save case`). It reads multi-zone runs only.
`python/plot_multizone.py` shows the impurity density.

## What to expect

For deuterium sputtering tungsten near threshold:

- **Most atoms come straight back.** The sputtered atoms are slow (a few
  eV), so they ionize a fraction of a millimeter from the wall, much
  closer than their gyroradius (millimeters). Most land back on the wall
  within their first gyration, in a microsecond or so, after one or two
  more ionizations. The ratio of the mean ionization length to the
  gyroradius, $p = \lambda_\text{iz}/\rho = \Omega/(n_e S)$, sets this
  (Fussmann et al., 1995). For a field parallel to the wall and no
  electric field, an atom that ionizes after a path $x\rho$ comes back
  within its first gyration with probability $1/(1 + x^2)$, and averaged
  over the exponential distribution of ionization lengths the share that
  comes back promptly is
  $\langle r\rangle = p^{-1}\int_0^\infty e^{-x/p}/(1 + x^2)\,dx$
  (0.62 at $p = 1$; `regression/fussmann.py`).
- **The ones that get away set the leakage.** The few percent that
  escape prompt redeposition carry the impurity along the field lines,
  and where they go is decided by the parallel forces on them.
- **The sheath raises the D$^+$ source near threshold.** At grazing
  field angles the ions hit far from the normal and, with the flow they
  enter the sheath with, with more energy than the formula gives, and the
  D on W yield rises with both. Near threshold `"sheath"` can give
  several times the `"formula"` source; well above it, the two come
  closer.
- **The sheath raises prompt redeposition.** Its field pulls the ions
  back to the wall faster than their gyration would, more so the more
  grazing the field. With `sheath_model = "off"` prompt redeposition is
  underestimated and more atoms escape than should.
- **Self-sputtering depends steeply on $T_e$.** The ions landing on the
  wall have a few times $qT_e$, and the W on W yield rises steeply over
  tens to hundreds of eV, so the multiplication is small at low $T_e$ and
  grows fast with it. The mean impact energy of what lands can be well
  below $q\phi_\text{wall} + 2T_i$ for the mean charge: atoms that ionize
  inside the sheath gain only the part of the drop between there and the
  wall, and some land as neutrals.
- **The thermal force is included when the background has heat fluxes.**
  The ions that escape are pushed along the field toward higher
  temperature, which competes with the friction with the main ion flow
  (see [Thermal Force](../physics/thermal-force.md)). Without heat fluxes, or with
  `imp_thermal_force = "off"`, that push is absent, and a warning at the
  start of the run says so.
