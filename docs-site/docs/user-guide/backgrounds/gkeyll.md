# Gkeyll Backgrounds

[Gkeyll](https://gkeyll.readthedocs.io) gyrokinetic simulations of the
scrape-off layer are the background Flan was written for
(`bkg_source = "gkeyll"`, the default). The background is turbulent and
changes from frame to frame, and Flan follows the impurities through it
in time. The options are listed under
[Gkeyll](../../reference/input-options.md#gkeyll) on the Input Options
page.

!!! note "GPUs"
    Gkeyll backgrounds run on GPUs (`use_gpu = "cuda"`) as well as the
    CPU, the thermal force, the targets' sputtered source, the sheath
    field and self-sputtering included.

## Files

A run with a Gkeyll background reads the Gkeyll output files from `gkyl_dir`.
Each file name starts with `gkyl_casename`. In the names below, `<case>` is
`gkyl_casename`, `<elc>` and `<ion>` are `gkyl_elec_name` and
`gkyl_ion_name` (`elc` and `ion` by default), and `<n>` is the frame number,
for every frame from `gkyl_frame_start` to `gkyl_frame_end`.

These files are needed for every frame. Which moment files are needed
depends on `gkyl_moment_type`:

| `gkyl_moment_type` | Files for each frame |
|---|---|
| `"bimaxwellian"` (default) | `<case>-<elc>_BiMaxwellianMoments_<n>.gkyl`<br>`<case>-<ion>_BiMaxwellianMoments_<n>.gkyl` |
| `"maxwellian"` | `<case>-<elc>_MaxwellianMoments_<n>.gkyl`<br>`<case>-<ion>_MaxwellianMoments_<n>.gkyl` |
| `"m0m1m2"` | `<case>-<elc>_M0_<n>.gkyl`<br>`<case>-<elc>_prim_moms_<n>.gkyl`<br>`<case>-<ion>_prim_moms_<n>.gkyl` |

The potential, `<case>-field_<n>.gkyl`, is needed for every frame,
whatever the moment type.

For the thermal force (on by default with Nanbu collisions), Flan
calculates the parallel heat fluxes from the third moments when the run
saved them (`gkyl_heat_flux`, see
[Thermal force](../../physics/thermal-force.md#gkeyll)). These files are then
needed for every frame:

| Files for each frame | What Flan uses them for |
|---|---|
| `<case>-<elc>_M3par_<n>.gkyl`<br>`<case>-<ion>_M3par_<n>.gkyl` | $\int v_\parallel^3 f$, for the parallel heat flux |
| `<case>-<elc>_M3perp_<n>.gkyl`<br>`<case>-<ion>_M3perp_<n>.gkyl` | $\int v_\parallel v_\perp^2 f$, for the parallel heat flux |

Gkeyll saves them when `GKYL_F_MOMENT_M3PAR` and `GKYL_F_MOMENT_M3PERP`
are in each species' `diag_moments`, next to `GKYL_F_MOMENT_BIMAXWELLIAN`.
They also need the `"bimaxwellian"` moment type. Without them, the heat
fluxes are calculated from the conduction instead, which needs no more
files but is only an estimate (see the link above).

The geometry files are read once. They have no frame number:

| File | Needed | What Flan uses it for |
|---|---|---|
| `<case>-nodes.gkyl` | yes | Positions (R, Z, φ) of the grid's cell corners. Flan builds the whole geometry from them: the basis vectors, the Jacobian, the direction of the magnetic field and the toroidal angle of each point. |
| `<case>-bmag.gkyl` | yes | Magnetic field strength |
| `<case>-bcart.gkyl` | no | Gkeyll's direction of the magnetic field. Only used for the sign of B along the field line and to check that the geometry is field aligned. Without it B points along +z, Gkeyll's convention. |
| `<case>-b_i.gkyl` | no | Covariant components of the magnetic field direction, saved to the output for post-analysis |
| `<case>-gij.gkyl` | no | Metric coefficients, saved to the output for post-analysis |

A missing needed file stops the run, naming it; a missing optional one is
skipped, with a note at `"verbose"`. For example, with
`gkyl_casename = "my_run"` and the default species names,
frame 5 needs `my_run-elc_BiMaxwellianMoments_5.gkyl`,
`my_run-ion_BiMaxwellianMoments_5.gkyl` and `my_run-field_5.gkyl`.

Only Gkeyll's binary `.gkyl` format can be read.

Once the `bkg_from_pgkyl_*` files have been saved (see below), Flan doesn't
read the Gkeyll files again.

## Coordinates and geometry

Gkeyll's grid is field aligned: x is across the flux surfaces, y is the
binormal direction within them, and z runs along the field line. Flan
keeps Gkeyll's coordinates as they are, in one zone, so the starting
positions (`imp_xstart_val`, etc.) are in Gkeyll's units. Nothing
depends on what x, y and z mean beyond that: z can be an angle or a
length.

Only Gkeyll's tokamak and mirror geometries are supported; a run with
another geometry type stops. Gkeyll's own basis vectors and Jacobian
(`dxdz`, `dzdx`, `jacobgeo`) aren't read: in some tokamak geometries the
poloidal part of the tangent vector along the field line has the wrong
sign past the top of a flux surface, and the nodes give a consistent
geometry everywhere. Flan fits splines through the nodes and takes the
basis vectors, the Jacobian and the toroidal angle of each point from
them (see [Gkeyll geometry](../../developer/architecture.md#gkeyll-geometry)).

With `"verbose"` output, Flan reports how far the toroidal angle turns
over a z cell and across the y period, and how well Gkeyll's field
direction lines up with the field line. It warns if:

- a z cell is much longer than the cells beside it, so the nodes skip part
  of the field line (e.g., a flux surface top cut off by the `zmax` of the
  Gkeyll geometry input). Flan takes a straight line between the nodes
  there; rerunning the Gkeyll geometry with a larger `zmax` fixes it.
- the toroidal angle turns by more than 1.5π over a z cell. A turn of 2π or
  more can't be told from a smaller one, so the geometry may be wrong
  there; a finer Gkeyll grid along z avoids it.
- the grid folds over itself (the Jacobian changes sign) away from such a
  jump.
- Gkeyll's field direction is far from the field line, so the geometry may
  not be field aligned.

## Boundaries

What happens at each face of the grid is set by the `*bound_type`
options:

- **x**: usually absorbing at both ends, or `"core"` at an inner edge in
  the closed field lines, which puts a particle back at a random place on
  that face.
- **y**: periodic. Its two ends are a toroidal wedge apart, and a
  particle that wraps around has its velocity turned with the wedge.
- **z**: the ends of the field lines. On open field lines they are where
  the lines meet the divertor targets: `"absorbing"`, or `"wall"` to make
  them material surfaces (see [Targets](#targets)). A domain that spans
  both open and closed field lines uses `"lcfs"`: periodic inside the
  last closed flux surface (x < `lcfs_x`) and absorbing outside it.
- **Time**: `tbound_type` is what happens at the end of the frames:
  `"absorbing"` ends the particle, `"periodic"` loops back to the first
  frame, treating the turbulence as statistically steady.

`imp_xbound_buffer` (and `_y`, `_z`) absorb a particle within that
distance of an absorbing face.

## The plasma

From the moments, Flan reads the electron density and the electron and
ion temperatures. The ion density isn't used. The electric field is minus
the gradient of the potential, with the parallel part, which is far
smaller, kept on its own so it isn't lost when E is interpolated (see
[Fields at a particle](../../developer/architecture.md#fields-at-a-particle)).
The background ion flow is the parallel flow plus the E × B and grad-B
drifts. Only the `"bimaxwellian"` moment files have the ion parallel flow
and perpendicular thermal velocity, so collisions need
`gkyl_moment_type = "bimaxwellian"`.

The parallel heat fluxes for the thermal force come from Gkeyll's third
moments when the run saved them, or from Braginskii conduction otherwise
(`gkyl_heat_flux`; see
[Thermal Force](../../physics/thermal-force.md#gkeyll)).

## Targets

Gkeyll's grid is field aligned, so on open field lines the z ends are
where the field lines meet the divertor targets. To treat them as the
targets, set `min_zbound_type` and `max_zbound_type` to `"wall"`.
Impurities that reach them land on the wall, and with
`imp_source_opt = "sputter"` the plasma sputters them, with the sheath,
self-sputtering, reflection and impurity projectiles as on the other
backgrounds. Flan builds the targets from the nodes file, so no other
file is needed. See [Sputtering](../../physics/plasma-wall/wall-surfaces.md#gkeyll-the-z-ends).

## Saved background files

The first time a case runs with a Gkeyll background, Flan reads the Gkeyll
data with postgkyl and saves it as `bkg_from_pgkyl_*` files in the case
directory. Later runs load those files directly, which is much faster.

!!! note "Delete the background files after changing the background"
    The saved files are reused no matter what the Gkeyll options say. If you
    change `gkyl_dir`, `gkyl_casename`, the frames or the species, delete the
    `bkg_from_pgkyl_*` files so they're made again. Flan stops if the number
    of frames doesn't match, but it can't catch every change.

## Output

A Gkeyll background has one zone, so the output file has the
single-zone layout, with the geometry's metric coefficients, basis
vectors and the toroidal angle of each point (see
[Output File](../../reference/output-file.md)).

## Limits

- One ion species, with the electron density used for both.
- No neutrals: the impurities see only the ions and electrons.
- The background is used frame by frame, interpolated linearly in time.
- On the targets, everything but $\hat{\mathbf{b}}\cdot\hat{\mathbf{n}}$
  comes from the end cell, whose center can be well up the field line
  from the plate (see
  [Wall Surfaces](../../physics/plasma-wall/wall-surfaces.md#gkeyll-the-z-ends)).
