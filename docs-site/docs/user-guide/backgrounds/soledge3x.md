# SOLEDGE3X Backgrounds

Flan can follow impurities in a SOLEDGE3X plasma background, set with
`bkg_source = "soledge3x"`. This page explains how SOLEDGE3X backgrounds
work in Flan. An example
input is `regression/s3x_example.cpp`, and the options are listed under
[SOLEDGE3X](../../reference/input-options.md#soledge3x) on the Input Options page.

!!! note "GPUs"
    SOLEDGE3X backgrounds run on GPUs (`use_gpu = "cuda"`) as well as the
    CPU, thermal force, sputtered source, sheath field and
    self-sputtering included.

## Files

Everything is read from the directory `s3x_dir`:

- The mesh (`s3x_mesh_file`), with the cell corners, magnetic field and
  wall mask of every zone, and how the zones connect. Only axisymmetric
  meshes are supported.
- The reference file (`s3x_ref_file`), with the values SOLEDGE3X
  normalizes its output by.
- The plasma files `plasma_%05d.h5` from `s3x_frame_start` to
  `s3x_frame_end`, with the electron and ion density and temperature, the
  potential and the parallel ion flux of each frame. Or one plasma file,
  `s3x_plasma_file` (see [Steady backgrounds](#steady-backgrounds)).

The mesh, reference and plasma file options can also be full paths, so
files shared between runs can stay where they are.

The plasma is unnormalized with the reference values: densities by n0,
temperatures by T0, the potential by phi0, the parallel ion flow is G / n
times c0, and the time is tsimu times tau0. SOLEDGE3X's reference mass is
1 amu, so c0 and tau0 are not the main ion's sound speed and inverse
cyclotron frequency. The electric field is minus the gradient of the
potential, and the background ion flow is the parallel flow plus the
E x B and grad-B drifts, the same as for Gkeyll backgrounds.

Flan also needs the parallel conductive heat fluxes of the ions and
electrons, for the thermal force in the collisions. They come from the
fluxes on the cell faces when the plasma files have them, and from the
temperature gradient otherwise; see [Heat fluxes](#heat-fluxes).

SOLEDGE3X's (R, Z, phi) is right-handed, so phi increases clockwise seen
from above.

## Zones

SOLEDGE3X splits its grid into zones to handle the X-point, e.g., the
core, the scrape-off layer, the private flux region and the divertor
legs. Flan keeps the same zones, numbered from 1 like SOLEDGE3X, and every
particle knows which zone it is in. Within a zone, the computational
coordinates are:

- x: the psi cell index, from 0 to the zone's number of psi cells.
- y: the theta cell index, from 0 to the zone's number of theta cells.
- z: the toroidal angle phi, in radians, between the zone's
  `phicorners`. If they span less than the whole torus, the run is a
  toroidal wedge: a particle that leaves through one end comes back in
  at the other, with its velocity rotated by the wedge's width.

So x = 5.5, for instance, is the middle of the sixth psi cell of the zone.
The starting position of particles (`imp_xstart_opt`, etc.) is given in
these coordinates, in the zone set by `imp_zone_start_val`.

## Boundaries

What happens at each face of each zone comes from SOLEDGE3X's mesh, not
from the bound type options (`min_xbound_type`, etc.), which are only for
Gkeyll and slab backgrounds. A particle that crosses a face shared with
another zone continues in that zone. Faces at a divertor target are wall
faces, and faces at the outer psi boundary are absorbing faces. Both
absorb the particle, but they are counted separately in the particle
fates printed at the end of a run, and wall faces are material surfaces
(e.g., for [sputtering](../../physics/plasma-wall/sputtering.md)).

SOLEDGE3X's neighbor codes map to Flan's face codes as:

| SOLEDGE3X | Meaning | Flan |
|---|---|---|
| -1 | Target | -4 (wall) |
| -2 | Core | -2 (core) |
| -3 | Outer psi boundary | -1 (absorbing) |

Flan uses -4 rather than -3 for wall faces so that -3 never means
different things in the mesh file and in Flan's output.

A particle that crosses into the core is put back at a random place on
the core boundary, picked between the core zones in proportion to their
number of cells. With `s3x_chi_absorb = "on"`, a particle that ends a time
step in a cell inside the wall is absorbed.

The buffers (`imp_xbound_buffer`, etc.) still apply at absorbing, wall and
core faces, but in cell-index units for x and y (e.g., 0.5 is half a
cell).

## Walls

SOLEDGE3X doesn't fit its mesh to the wall: the mesh runs past it, and
the wall mask chi marks the cells inside it. With
`imp_source_opt = "sputter"`, the wall the plasma touches is the
staircase of cell faces between plasma and wall cells, with its
direction and area taken from the mesh's wall outline (see
[Wall Surfaces](../../physics/plasma-wall/wall-surfaces.md#soledge3x-a-wall-mask)).
A particle that ends a step inside the wall (with `s3x_chi_absorb = "on"`)
lands on the element between that cell and the one it came from.

## Ghost cells

Fields are interpolated across the faces shared by zones using ghost
cells, two cells deep on every side, filled from the neighboring zones.
SOLEDGE3X's plasma files have ghost cells of their own, and when the
background is loaded, Flan prints how they compare with Flan's. They
should match exactly everywhere except at the boundaries, where SOLEDGE3X
stores its boundary conditions, and at the X-point corners, which
SOLEDGE3X computes in its own way. Flan uses the average of the cells on
either side there. Only interpolation in the cells touching the X-point
is affected.

## Steady backgrounds

A converged SOLEDGE3X run, such as a 2D transport run's final save
(`plasmaFinal.h5`), can be used as a steady background: set
`s3x_plasma_file` to it, or load a single numbered frame
(`s3x_frame_start = s3x_frame_end`). With one frame:

- The plasma is the same at all times. The fields are that frame's
  wherever the particles' clocks are.
- There is no time range, so the time boundary (`tbound_type`) does
  nothing. Particles run until they are absorbed or reach
  `imp_max_time`, which then sets how long they're followed.
- The density is the steady-state density for a constant source, with
  `imp_source_scale_fact` (or the sputtered rate) read as a rate in
  atoms/s whatever `imp_tstart_opt` is: each particle's weight times the
  time it spends in a cell, summed, over the cell's volume. The start
  times don't matter, since the plasma doesn't change.

A 2D save has one toroidal plane and may have no ghost cells in phi.
Flan then makes them as copies of the plane, which is what they would be
for an axisymmetric plasma. A 2D run has no phi faces, so it never has
the fluxes the heat fluxes are usually taken from, even with
`saveFluxes`; Flan calculates them from the conduction instead (see
[Heat fluxes](#heat-fluxes)).

A transport run averages out the turbulence that carries impurities
across the field, so on a steady background that transport is usually
added back with `imp_anom_diff_rad` (and `imp_anom_diff_binorm`); see
[Anomalous diffusion](../../physics/anomalous-diffusion.md#anomalous-diffusion).

## Heat fluxes

The thermal force (see [Thermal Force](../../physics/thermal-force.md))
needs the parallel conductive heat flux $q_\parallel$ of the ions and the
electrons in every cell. `s3x_heat_flux` sets where it comes from:

| `s3x_heat_flux` | $q_\parallel$ from | For |
|---|---|---|
| `"faces"` | The fluxes saved through the phi faces | 3D runs that save face fluxes |
| `"conduction"` | $-\kappa_\parallel \nabla_\parallel T$ from the background | Files without the face fluxes, such as 2D runs |
| `"auto"` (default) | The faces if the first plasma file has them, the conduction otherwise | Any run |
| `"off"` | Nothing: no thermal force | |

The start of the run says which one is used. The heat fluxes are saved
with the background as `q_par_i` and `q_par_e` (W/m²), whichever way
they were found.

**From the face fluxes.** SOLEDGE3X can save the particle and energy
fluxes through every cell face (`fluxn` and `fluxE`, with `saveFluxes`).
These are the fluxes its own equations use, so no gradient is taken and
no conductivity assumed. Flan uses the phi faces, removes the part carried
by the flow, and divides out $b_\phi$ and the face area (details in
[Where the heat fluxes come from](../../physics/thermal-force.md#where-the-heat-fluxes-come-from)).
The constant that converts the saved fluxes to physical units is fitted
against the parallel flow and printed for each species; it must be
within 5% of $-2\pi c_0/a_0$. With `"faces"`, every plasma file must have
the fluxes for both species, or the run stops.

Only 3D runs have phi faces. A 2D run (`simu2D`) saves the fluxes on the
psi and theta faces only, which mix the parallel flux with the
cross-field transport and the drifts, so they can't be used.

**From the conduction.** Without the face fluxes, Flan calculates

$$
q_\parallel = -\kappa_\parallel \nabla_\parallel T, \qquad
\kappa_\parallel = c\, \frac{n T}{m \nu},
$$

for each species with Braginskii's parallel conductivity: $c = 3.16$ with
the electron-ion collision frequency for the electrons
(`s3x_kappa_coef_e`), and $c = 3.9$ with the ion-ion collision frequency
for the ions (`s3x_kappa_coef_i`). These are the values SOLEDGE3X uses.

- **Flux limiters.** As in SOLEDGE3X, $\kappa_\parallel$ is divided by
  $1 + |q_\text{SH}/q_\text{fl}|$, where $q_\text{SH}$ is the unlimited
  heat flux and $q_\text{fl} = \alpha\, n T \sqrt{T/m}$. By default
  $\alpha$ is the run's own, read from `KappaFluxLimiter` in
  `param_raptorX.txt` in `s3x_dir` (electrons first), so Flan limits the
  heat flux the same way the run did. `s3x_kappa_limit_e` and `_i` set
  other values, or 0 for no limit.
- **Along the flux surface.** The parallel gradient is taken from the
  temperature differences between neighboring cells in theta (and phi in
  3D), times the components of $\mathbf{b}$ along them. The psi
  difference is left out: $b$ has almost no component across the flux
  surface, but the temperature gradient across it is steep, and on a
  grid not exactly aligned with the surfaces the product would be
  larger than the real parallel gradient.
- **Walls.** Cells inside the wall mask (`chi`) have no heat flux. Next
  to a wall or target the gradient is one-sided, from the cells on the
  plasma side.

Compared with the face fluxes of a 3D turbulent run, averaged over phi
(the closest thing to what a 2D run computes):

- Where the plasma is collisional and the limiter barely acts, as in the
  divertor legs and the far scrape-off layer, the two agree to about 10%
  for both species.
- Where the limiter acts on a fluctuating heat flux, as in the near
  scrape-off layer of a turbulent run, the face fluxes average lower:
  the limiter applied to each fluctuation limits more than the limiter
  applied to the averaged gradient. The conduction comes out larger
  there. On a 2D run the limiter acts on the same smooth gradient as in
  Flan, so this difference doesn't arise.
- In the core, where the conductivity is high and the temperature almost
  uniform along the field, small gradients from the grid give large
  fluxes, and the conduction comes out much larger.

!!! warning "3D turbulent runs"
    On a 3D run with turbulence, a field line crosses many theta cells
    between phi planes, so the parallel gradient from neighbouring cells
    isn't reliable cell by cell. Flan warns when the conduction is used
    on a 3D background. Use `"faces"` there if the run can save its face
    fluxes. On 2D runs and steady backgrounds the conduction is the way
    to get the thermal force.

Zhdanov's closure, which some runs use, and the heat flux carried by the
current are not included; the conductivity is Braginskii's either way.

## Output

The output file has the multi-zone layout, with each zone's wall mask
`chi` and cell corners for plotting (see
[Output File](../../reference/output-file.md#multi-zone-runs)).
`python/plot_multizone.py` plots the impurity density or any background
quantity in the (R, Z) plane. The output is large for a full mesh, since
every zone stores its background and output for every frame.

## Limits

- Axisymmetric meshes only.
- One main ion species.
- No neutrals: the impurities see only the ions and electrons.
- The background is used frame by frame, interpolated linearly in time.
