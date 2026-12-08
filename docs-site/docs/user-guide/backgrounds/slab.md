# Slab Background

The slab background (`bkg_source = "slab"`) is a box of uniform plasma in
a simple magnetic field, with everything about it set by the `slab_*`
input options. It needs no other code's output. It's there so Flan's
physics can be checked against analytic results: every
[regression case](../../verification/index.md) runs on it, and a case is
defined entirely by its input file, so a check can be repeated at other
densities, temperatures or fields by changing an option. It's also the
quickest way to try out an option or see what a piece of physics does.

The options are listed under
[Slab background](../../reference/input-options.md#slab-background).

## The box

**Straight slab** (`slab_major_radius = 0`, the default). A 5 cm cube,
x from 0 to 0.05 m and y and z from −0.025 to 0.025 m, in 8 × 8 × 8
cells. The computational coordinates are the Cartesian ones (x = X,
y = Y, z = Z). The fields are uniform or linear, so the grid only needs
to be fine enough to interpolate on, and to bin the output.

**Bent slab** (`slab_major_radius` = R₀ > 0). The box is bent into a
quarter of a torus, to give the magnetic field curvature: x is the major
radius R, from R₀ − 0.025 to R₀ + 0.025 m, y is the height Z, from −0.025
to 0.025 m, and z is the toroidal angle, from 0 to π/2, in 8 × 8 × 32
cells.

The background has 128 time frames, evenly spaced from 0 to `slab_tmax`.
The plasma is the same in every frame (only the electric field can change
in time), so the frames set the time resolution of the output.

## The plasma and fields

| Quantity | Straight slab | Bent slab |
|---|---|---|
| Density, temperatures | `slab_ne` (electrons and ions), `slab_te`, `slab_ti` | the same |
| Magnetic field | `slab_bmag` along +X, or turned by `slab_b_angle` from +X toward −Y | toroidal, `slab_bmag` R₀ / R |
| Field gradient | `slab_bgrad_y`: B = `slab_bmag` (1 + `slab_bgrad_y` Y) | from the 1/R field |
| Electric field | `slab_efield_y` along +Y, changing at `slab_efield_y_rate` | none |
| Flow | `slab_flow` along B | the same |
| Parallel heat fluxes | `slab_heat_flux_i`, `slab_heat_flux_e` | the same |

The heat fluxes are given as the size of the heat-flux skew directly: the
ion heat flux is `slab_heat_flux_i` × n Tᵢ v_th,i, with
v_th,i = √(Tᵢ/mᵢ), and likewise for the electrons. About 0.1 is a mild
skew. Positive is along B. With both at 0, the background has no heat
fluxes and the [thermal force](../../physics/thermal-force.md) is left
out.

The main ion and electron masses are `gkyl_ion_mass_amu` and
`gkyl_elec_mass_amu`.

Some combinations aren't allowed, and the run stops if they're asked
for: the bent slab with an electric field or `slab_bgrad_y`, and
`slab_b_angle` with an electric field or a gradient (E would have a part
along B, and the gradient would make ∇·B nonzero). A density,
temperature, field or `slab_tmax` must be above 0, and the field mustn't
reach 0 inside the box.

## Boundaries and the wall

The box's faces take the `*bound_type` options. For particles to stay in
the box, make them periodic. With `slab_bgrad_y` the field isn't
periodic in y, so leave those faces absorbing and keep the particles
away from them.

`slab_wall` makes one face of a straight slab (`"xmin"`, `"xmax"`,
`"ymin"` or `"ymax"`) a material wall, such as a divertor target, in
place of what its `*bound_type` gives. Particles that reach it land on
it, and with `imp_source_opt = "sputter"` the plasma sputters it, with
the sheath, self-sputtering and reflection as on any other wall (see
[Wall Surfaces](../../physics/plasma-wall/wall-surfaces.md#slab-one-wall-face)).
With the wall at y min, `slab_b_angle` is the angle between the field
and the wall, and the flow runs into it. The face across from the wall
can't be periodic, or particles would wrap onto the wall.

## Example

The regression case inputs in `regression/reg_*.cpp` are examples of
every use of the slab. A minimal straight slab with a flowing plasma,
periodic on every side:

```cpp
inpts["bkg_source"] = "slab";
inpts["slab_ne"] = 1e19;
inpts["slab_te"] = 10.0;
inpts["slab_ti"] = 10.0;
inpts["slab_flow"] = 1e4;        // m/s, along B
inpts["slab_bmag"] = 1.0;
inpts["slab_tmax"] = 50e-6;
for (const std::string side : {"min", "max"})
for (const std::string dir : {"x", "y", "z"})
	inpts[side + "_" + dir + "bound_type"] = "periodic";
```

## Limits

- The plasma is uniform; only the field can vary in space, and only the
  electric field in time.
- No neutrals and one ion species.
