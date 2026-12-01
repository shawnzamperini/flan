# Anomalous Diffusion Plan

Status: decisions accepted (2026-11-30). D1 to D5 done (2026-11-30), D6 docs
done (2026-12-01). Branch
`anomalous-diffusion`.

## Why

On a turbulent background (Gkeyll, turbulent HERMES or SOLEDGE3X) the
impurities are carried across the field by the fluctuating E x B flows the
background resolves. On a steady (transport) background those flows are
averaged out, and the only cross-field transport left is classical:
gyration, the steady drifts and Coulomb collisions. That is far smaller
than what is measured, so impurities stay on the flux surface they were
born on. Transport codes make up the difference with an anomalous
cross-field diffusion coefficient, typically D_perp of 0.1 to 1 m²/s, and
impurity transport codes such as DIVIMP and ERO do the same with a random
walk across the field. This adds that random walk to Flan, as an option
that is off by default.

## Approach

### Directions, not computational coordinates

A coefficient for each computational coordinate (Dx, Dy, Dz) would be the
simplest to add, but the computational coordinates aren't lengths or
physical directions on most backgrounds:

- SOLEDGE3X and HERMES: x and y are cell indices (psi and theta, or the
  grid's x and y) and z is the toroidal angle. A step of sqrt(2 D dt)
  metres can't be added to a cell index, and the length of one index
  changes from cell to cell.
- On those grids y runs along the flux surface in the poloidal plane, so
  it is mostly parallel to the field in the divertor legs and mixes
  parallel and perpendicular motion everywhere.
- The straight slab has x along the field; the bent slab has x = R
  across it.

Diffusion across the field is meant to model turbulent E x B transport,
which is perpendicular to B and has two physical directions: radial
(across the flux surfaces) and binormal (within the flux surface,
perpendicular to B). So the coefficients are for those:

| Option | Default | Direction |
|---|---|---|
| `imp_anom_diff_rad` | 0 (m²/s) | r̂: across the flux surfaces |
| `imp_anom_diff_binorm` | 0 (m²/s) | b̂ x r̂: within the flux surface, across B |

There is no parallel coefficient. Parallel transport is collisional, and
Flan already follows it (friction, the thermal force, collisional
diffusion along B); an anomalous parallel term would count it twice.

r̂ is the part of the gradient of the radial coordinate perpendicular to
b̂, normalized: r̂ = (∇ρ - (b̂·∇ρ) b̂) / |...|. Each background reader says
which computational coordinate ρ is:

| Background | ρ |
|---|---|
| Gkeyll | x (radial) |
| SOLEDGE3X | x (psi index) |
| HERMES | x (grid x, the flux surface label) |
| Slab, bent (`slab_major_radius > 0`) | x (= R) |
| Slab, straight | y (= Y; the field is along X or in the X-Y plane) |

For the straight slab with `slab_b_angle` the field is in the X-Y plane, so
r̂ is the part of Y across B, which still points into a `ymin`/`ymax`
wall. The reciprocal basis vectors (`dxdX`, ...) and b̂ are already on
the background, so r̂ needs nothing new from the files.

### The step

Once per impurity time step, after the position step and before the
bounds check, each charged particle is moved by

    ΔX = ξ_r sqrt(2 D_r dt) r̂ + ξ_b sqrt(2 D_b dt) b̂×r̂ + V_geo dt

with ξ_r, ξ_b independent standard normals from the particle's generator,
and r̂, b̂ found at the particle's position with the same trilinear
interpolation the Boris push uses. ΔX is Cartesian; it is mapped to the
computational displacement with the reciprocal basis vectors, as the
velocity is (Δx = ∇x · ΔX, and so on). Crossing a face or a zone boundary
then goes through the existing bounds check, unchanged.

- Only the position moves. The velocity is left as it is, so the Boris
  leapfrog staggering isn't disturbed and the whole gyro-orbit (the
  guiding center) moves with the particle.
- Neutrals don't diffuse: turbulence moves the plasma, and a neutral
  isn't tied to it (decision 4).
- With both coefficients 0 the routine isn't called and no random
  numbers are drawn, so runs that don't use it are bit-for-bit the same
  as before.
- Particles sub-stepped near a wall (sheath) get the same one step per
  impurity time step, after their sub-steps.

### The geometric drift V_geo

A random walk along a direction that changes in space is not the same
as the diffusion equation transport codes solve, ∂n/∂t = ∇·(D ∇⊥ n).
With the diffusion tensor D = D_r r̂r̂ + D_b (b̂×r̂)(b̂×r̂), the random walk
alone gives ∂n/∂t = ∂i ∂j (D_ij n), and the two differ by a drift

    V_geo = ∇·D = D_r [(∇·r̂) r̂ + (r̂·∇) r̂] + D_b [the same for b̂×r̂]

In a cylinder, for instance, ∇·r̂ = 1/R and V_geo = D/R outward: without
it the walk piles particles up toward the axis compared with the
diffusion equation. It matters most where flux surfaces bunch or spread,
near the X-point.

The cylinder shows where it comes from. Symmetric steps along R move
particles down the gradient of the number per unit R, N = 2πR n, not of
the density n. With n uniform there should be no flux, but N grows with
R, so more particles step in across a circle than step out, and the
walk pushes them toward the axis. The outward drift D/R cancels that.
The first term, (∇·r̂) r̂, is this change of area from one surface to
the next; the second, (r̂·∇) r̂, is the bending of the r̂ lines, since a
straight step along r̂ ends off the line it started on. The two
bracketed vectors depend only on the geometry,
so they are worked out once at load time by finite differences at the cell
centres (from the first time frame's B, since diffusion is for steady
backgrounds) and scaled by D_r and D_b at run time: six extra fields of
the grid's size, only allocated when a coefficient is above 0.
This is decision 3.

### Time step

The rms step, sqrt(2 D dt), must be small next to the cell size, so that
r̂ and the mapping to computational coordinates hold over a step. At
D = 1 m²/s and dt = 1e-8 s it's 0.14 mm. At the start of a run Flan prints
it and warns if it is above a tenth of the smallest cell's width across
the field (from 1/|∇⊥ρ| times the cell's ρ width).

### Turbulent backgrounds

Diffusion is meant for steady backgrounds. On a turbulent one it adds to
transport the background already resolves. Flan can't tell a turbulent
SOLEDGE3X or HERMES run from a steady one, so it doesn't refuse: it
prints a warning when either coefficient is above 0 and `bkg_source` is
`"gkeyll"`, and the docs say what it is for (decision 5).

### Where the code goes

- `include/anom_diffusion_hd.h`: the per-particle step, host and device
  (r̂, b̂×r̂, the interpolation, the sample and V_geo), shared by CPU and
  GPU so they stay in step, like `sheath_hd.h`.
- `include/anom_diffusion.h`, `src/anom_diffusion.cpp`: the per-cell
  fields (worked out at the start of a run), the OpenMP loop and the
  step-size check. `src/cuda/anom_diffusion.cu`: the kernel.
- `impurity_transport.cpp`: the step after `step_wrapper`, under a new
  `Timer::Section::Diffusion`.
- `Background`: an int for which coordinate is radial, set by each
  reader.
- Options: the usual set of files for each new option
  (`code-structure.md`, "Adding an input option").

## Phases

**D0. Decisions.** Accepted 2026-11-30.

**D1. Options and geometry (CPU).** `imp_anom_diff_rad`,
`imp_anom_diff_binorm` through options.h/.cpp, load_options.cpp,
save_results.cpp, options_device.h and cuda/options.cu, refusing negative
values. The radial-coordinate int on `Background`, set by every reader.
r̂ and b̂×r̂ helpers in `anom_diffusion_hd.h` with a unit test
(`test_anom_diffusion_cpu`): r̂ = Y and b̂×r̂ = Z for the straight slab
(Y and -Z with the sign of b̂), the turned field of `slab_b_angle`, R̂ on
the bent slab, and r̂ ⊥ b̂ and |r̂| = 1 on a HERMES and a SOLEDGE3X test
grid.

### D1 results (2026-11-30)

- `imp_anom_diff_rad` and `imp_anom_diff_binorm` go through every option
  file and are documented in `input-options.md`. Negative or NaN values
  stop the run. They don't do anything yet: the step comes in D2.
- `Background::get_radial_coord` / `set_radial_coord` (0, 1 or 2), set
  explicitly by every reader: 0 for Gkeyll, SOLEDGE3X, HERMES (both
  formats go through `read_hermes`) and the bent slab, 1 for the
  straight slab. Not on the device yet; D3 adds it there.
- `include/anom_diffusion_hd.h`: `coord_gradient` (the row of the
  reciprocal basis, in `interp_recp`'s order) and `radial_dirs` (r̂ and
  b̂×r̂ from B and that gradient; false where B is zero or the gradient
  has no part across B).
- `test_anom_diffusion_cpu` (9 tests): the helper on hand-made vectors,
  and every cell of the straight, turned (30°) and bent slabs, the
  SOLEDGE3X test case and the HERMES test grid. In each cell r̂ and b̂×r̂
  are unit vectors perpendicular to B and to each other, and r̂ matches an
  expectation worked out from the geometry alone: Y, (sin a, cos a, 0),
  R̂, the minor-radius direction of the circular surfaces (to 1e-3), and
  the part of R̂ across the HERMES grid's (Br, Bt, Bz) (to 1e-6).
- `ctest` passes in `build_cpu` and `build_gpu` except `MPITest`, which
  needs `srun` (login node).

**D2. The CPU step.** The wrapper, the OpenMP loop and the timer section;
V_geo fields at load time (unit test: V_geo = D/R R̂ on the bent slab to
the finite-difference accuracy); the step-size printout and warning; the
Gkeyll warning. Unit tests: with D = 0 no random numbers drawn and the
positions unchanged; for one cell, the mean and variance of many steps
match V_geo dt and 2 D dt along r̂ and b̂×r̂, and nothing along b̂.

### D2 results (2026-11-30)

How it ended up, where it differs from the outline above:

- The fields belong to an `AnomDiffusion::Diffusion` object
  (`anom_diffusion.h`, `src/anom_diffusion.cpp`), made by
  `follow_impurities` when either coefficient is above 0 and passed to
  `main_loop` like the sheath, rather than living on `Background`. With
  both 0 none is made and the loop doesn't call anything, so runs that
  don't use it are unchanged.
- In each cell it stores r̂, b̂×r̂, div(r̂r̂) and div((b̂×r̂)(b̂×r̂)) as
  computational components (∇x·v, ...), 12 fields of the grid's size
  with ghost cells filled like the background's. A step only
  interpolates them at the particle and adds them up (`step_one` in
  `anom_diffusion_hd.h`, for the GPU too). Interpolating the components
  rather than Cartesian vectors keeps them exact where they are constant
  in the coordinates (r̂ = (1, 0, 0) on the bent slab), and they need no
  rotation across a toroidal wedge's faces.
- The interpolation uses the zones' brackets of the particle's
  position, with clamped weights, not the cell indices it carries, since
  the step comes after the position step and before the indices are
  updated.
- div(T) = Σ_c (∇c)_j ∂T_ij/∂c, with ∂T/∂c from second-order
  three-point differences of the cell-center values along the zone
  (one-sided at its ends, so not across zone faces). Along a toroidal
  angle (`Zones::is_toroidal`: SOLEDGE3X and HERMES) the geometry is
  axisymmetric and ∂T/∂φ = ±(GT − TG) exactly, G the generator of
  rotations about Z, which also covers runs with one toroidal plane.
  B is the first time frame's.
- The rms step against the smallest cell width along each direction is
  printed at the start, with a warning above a tenth, and a warning on
  Gkeyll backgrounds. On a GPU build with `use_gpu = "cuda"` the run
  stops until D3.
- `Timer::Section::Diffusion` ("Anomalous diffusion") after the
  position update.

Tests (`test_anom_diffusion_cpu`, now 18):

- The fields on the straight slab (r̂ = (0, 1, 0), b̂×r̂ = (0, 0, 1), no
  drift, smallest widths the cell widths); on the bent slab, div(R̂R̂) =
  R̂/R to the differences' error in φ, (2Δφ)²/6 = 0.16% inside and twice
  that at the ends (the slab's φ isn't marked toroidal, so this checks
  the differences); on the SOLEDGE3X test torus, div(ρ̂ρ̂) = (1/ρ +
  cos θ/R) ρ̂ in every cell to 1% at worst (a 5% tolerance).
- One step of 200 000 particles at a point of the straight slab: means
  0, variances 2 D dt in y and z to 2%, no correlation, nothing along
  B. Neutrals and dead particles don't move, nothing moves binormally
  with D_b = 0, and exactly one normal is drawn per moved particle and
  coefficient above 0. On the bent slab without the random part the
  step is D_r dt / R outward.
- `enabled` and the refusal of negative or NaN coefficients.

A smoke run through the main loop (W⁺ at rest in the straight slab, no
collisions or ionization, 4000 particles, D_r = 1): with the slab's
50 µs time range, 100 of 4000 reach the y faces, as 2 erfc(25 mm /
√(4 D t)) ≈ 2.4% gives, and none with D = 0. The step cost a third of
the Boris push per call (0.34 ms against 1.04 ms, 8 threads), mostly the
12 interpolations and the normals; worth a look if it matters on large
runs.

**D3. The GPU step.** Kernel using `anom_diffusion_hd.h`, the V_geo
fields on the device, `test_anom_diffusion_cuda` comparing the GPU and
CPU means and variances.

### D3 results (2026-11-30)

- `Diffusion::to_device` copies the 12 fields to a GPU
  (`DiffusionDevice`, freed with `free_diffusion`), and their size is
  added to the background's in the GPU memory check.
- `src/cuda/anom_diffusion.cu`: `step_kernel`, one thread per live slot,
  draws the normals from the slot's generator (radial first, each only
  for a coefficient above 0, as on the CPU) and calls the same
  `step_one`. `anom_diffusion_wrapper` in `impurity_transport.cpp` picks
  the GPU or CPU step; `gpu_worker` and `main_loop` carry the device
  copy. The refusal on the GPU is gone.
- `test_anom_diffusion_cuda` (4 tests): 20 000 particles at random
  points of the straight, turned and bent slabs and the SOLEDGE3X test
  case, with neutrals and dead slots among them, each with its own
  generator. The host replays each slot's draws from a copy of its
  generator and calls `step_one`; the GPU's positions match to rounding,
  neutrals and dead slots don't move, and every generator drew exactly as
  many numbers as the replay. Swapping the order of the two draws in the
  kernel makes the two tests with both coefficients fail, so the check
  is sharp.
- The smoke case with 40 000 particles: 986 absorbed on the CPU, 980 on
  the GPU (counting noise about 31, analytic about 960). The GPU step
  took 3.3 µs per call against 2.2 ms on 8 CPU threads.

**D4. Regression case.** `reg_anom_diffusion.cpp` on the slab, with
`check_anom_diffusion.py`. W⁺ (`imp_init_charge = 1`,
`imp_iz_recomb = "off"`, `imp_collisions = "off"`) released as a pulse
from a point, so the only cross-field spreading besides the
diffusion is gyration, which doesn't grow in time:

- `rad`: straight slab, D_r only. The density's variance in Y grows as
  σ0² + 2 D_r t (σ0² from the gyroradius, measured at t = 0), and
  nothing in Z; the parallel (X) profile is the same as with D = 0.
- `binorm`: D_b only, the same in Z, nothing in Y.
- `wall`: `slab_wall = "ymin"` a distance d from the source and
  `imp_max_time = T`. The share absorbed by the wall is erfc(d / sqrt(4 D_r T)),
  read from the fates.
- `bent`: bent slab with a small major radius, D_r only. The mean R
  moves out at D_r ⟨1/R⟩ (the cylindrical diffusion equation); without
  V_geo it wouldn't move. This is the check of the geometric drift.
- `_gpu` variants of each.

### D4 results (2026-11-30)

`reg_anom_diffusion.cpp` and `check_anom_diffusion.py`, as outlined but
with these choices:

- The checker compares the `Nz` counts (one per particle per step, in
  its cell and nearest frame) with the model's cell probabilities summed
  over the same steps, frame by frame, so the 8 cells of the slab give
  exact comparisons without binning errors. The wall in the model is
  moved out by 0.5826 sqrt(2 D dt), the usual correction for absorption
  checked only at the end of each step.
- The largest deviation per cell and frame alone wasn't sharp: D off by
  3% only moved it from 3.2 to 4.3 counting errors. So D is also fitted
  to each diffusing direction's profiles over all frames and must be
  within 2% of the input, and on the bent slab the size of the
  geometric drift is fitted (alpha, 1 expected).
- The particle fates are only saved with a sputtered source, so the
  `wall` variant is checked through the counts, like the others, with
  the wall face as one of the absorbing boundaries.
- The first `wall` run failed (13.6% surviving against 18.2%): the
  sheath model, on by default, pulled W⁺ onto the wall. The case now sets
  `sheath_model = "off"`.

Results (seed 11, 50 000 particles, 3.75e-4 s; outputs in
`$PSCRATCH/flan_anom_diff/d4`):

| Variant | Max deviation | D fitted / input | Surviving, Flan / model |
|---|---|---|---|
| rad | 3.2 | 1.003 | 0.299 / 0.300 |
| rad_gpu | 2.4 | 0.997 | 0.302 / 0.300 |
| binorm | 2.4 | 0.994 | 0.298 / 0.296 |
| binorm_gpu | 2.1 | 0.999 | 0.295 / 0.296 |
| both | 2.4 | 0.992 (D_r), 0.995 (D_b) | 0.183 / 0.181 |
| both_gpu | 2.3 | 0.995, 0.997 | 0.183 / 0.181 |
| wall | 2.5 | 0.995 | 0.184 / 0.182 |
| wall_gpu | 2.0 | 1.005 | 0.178 / 0.182 |
| bent | 2.4 | 1.000 | 0.300 / 0.302 |
| bent_gpu | 2.6 | 0.997 | 0.304 / 0.302 |

On the bent slab the fitted drift factor is 1.03 (CPU) and 0.97 (GPU),
and the counts are 10 counting errors from the no-drift model: the
geometric drift is there and the right size. Each run took about a
minute on 8 CPU threads and 2 to 9 s on a GPU.

**D5. End-to-end check.** A steady SOLEDGE3X (or single-time HERMES)
background with D_r = 0.3 and 1 m²/s on CPU and GPU: the cost per step
against D = 0, the step-size warning, and the radial spread of the
tungsten density looking sensible, including near the X-point and across
zone boundaries. Kept out of the docs as results, per the conventions.

### D5 results (2026-11-30)

Run on a steady 2D SOLEDGE3X background (one plasma file, which needed
the steady-background support merged from `steady-bkg` first), with
ionization, collisions and the sheath field, at D_r = 0, 0.3 and 1 m²/s
on the GPU and 0 and 1 m²/s on the CPU. Per the conventions, only what
the check showed about the method is kept here:

- Cost: the diffusion step is about a third of a Boris push on the GPU
  (2.3 against 6.5 µs per step) and a seventh on the CPU, adding 3 to 5%
  to a run.
- The step-size warning fires at D_r = 1 with a 1e-8 s step (rms step
  0.15 of the smallest radial cell width) and not at 0.3. A run with a
  quarter of the step gives the same profiles and losses within the
  counting noise, so a step somewhat above the warning threshold is
  harmless there.
- With tungsten started across the near SOL, the density spreads across
  the separatrix into the core and out to the far SOL, more with larger
  D, and more of it reaches the wall mask and the core boundary.
  Profiles are continuous across the zone faces, and the maps show no
  seams at the X-point or between zones. A small dip just outside the
  separatrix is there at D_r = 0 too, so it isn't from the diffusion.
- With tungsten sputtered from the targets, nearly all of it is
  redeposited promptly, so that source says little about the radial
  spread in the main chamber; it was used for the cost only.

**D6. Docs.** A section on anomalous diffusion in
`physics/impurity-transport.md` (the directions, the step, V_geo, the
time step), the options in `input-options.md`, the case in
`regression/README.md`, the wrapper in `code-structure.md` and the
main-loop list.

## Decisions

1. **Radial and binormal coefficients, not Dx, Dy, Dz.** For the reasons
   in "Directions, not computational coordinates": the computational
   coordinates are cell indices and angles on SOLEDGE3X and HERMES, and y
   is partly parallel. No parallel coefficient.
2. **Option names** `imp_anom_diff_rad` and `imp_anom_diff_binorm`
   (m²/s, default 0), and constant in space. A radial profile D(ρ) from a
   file, and a radial pinch velocity as DIVIMP has, are left for later;
   a D varying in space also needs its gradient in V_geo.
3. **Include the geometric drift V_geo**, so the walk matches
   ∇·(D ∇⊥ n), at the cost of six fields on the grid while diffusion is
   on. Without it, densities near the X-point would be biased.
4. **Charged particles only.** Neutrals aren't moved.
5. **Warn, don't refuse,** on a Gkeyll background, since Flan can't tell
   whether a SOLEDGE3X or HERMES run is turbulent and someone may want a
   small sub-grid diffusion on a coarse turbulent run.
6. **Gaussian steps every time step**, rather than DIVIMP's fixed steps
   of ±sqrt(2 D dt): the same diffusion, and a Gaussian is right at every
   step rather than only after many.

## Later

- D(ρ) profiles (and the ∇D drift that goes with them).
- A radial pinch velocity.
- Diffusion coefficients that depend on charge state or mass.
