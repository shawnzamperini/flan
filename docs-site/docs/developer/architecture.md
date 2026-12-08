# Architecture

Flan is a C++ library, `libflan.so`. A simulation is a small C++ program, the
*input file*, that fills in an `Inputs` map of options and calls `flan()`.
Everything else happens inside the library. This page describes how the
library is organized and how a run flows through it; [CPU and GPU
Code](cpu-gpu.md) describes how the two versions of the main loop fit
together, and [Conventions](conventions.md) the rules the code follows. The [API Reference](../api/namespaces.md)
has the documentation for every function, generated from the comments in the
source code.

## Repository layout

| Directory | Contents |
|---|---|
| `src/` | The library source. One `.cpp` file per part of the code (options, background, Boris push, collisions, ...). |
| `src/cuda/` | The GPU (CUDA) versions of the main loop steps, plus the code that copies data to and from the GPU. Only built with CUDA enabled. |
| `include/` | Headers for `src/`. |
| `include/cuda/` | Headers for `src/cuda/`, and the small inline helpers used inside kernels (interpolation, indexing, ...). |
| `tests/` | Unit tests (GoogleTest), run with `ctest`. |
| `regression/` | The regression cases (`reg_*.cpp`) and their checkers (`check_*.py`), example inputs for SOLEDGE3X and HERMES, and the blank input file cases start from. See [Verification](../verification/index.md). |
| `python/` | Helper scripts: reading Gkeyll data with postgkyl (`read_gkyl.py`), generating the Nanbu table (`calc_nanbu_A.py`), making sputtering yield tables with RustBCA (`rustbca_yields.py`) and plotting (`flan_plots.py`, `plot_multizone.py` for multi-zone runs, `plot_sputtering.py` for sputtering runs) and checking backgrounds (`check_hermes_conventions.py` for a HERMES run's files, `check_hermes_bkg.py` for the HERMES background Flan built). |
| `data/sputtering/` | Sputtering yield tables made by `python/rustbca_yields.py`, e.g., `D_on_W.h5`. |
| `scripts/` | Case setup (`flan_setup.sh`) and job submission scripts. |
| `docs-site/` | This website (MkDocs). |
| `machines/` | Dependency scripts for each machine (`mkdeps.*.sh`). |
| `install-deps/` | The dependencies' build scripts, and `build-opts.cmake`, which they write for CMake. |

`src/tmp/` and `include/tmp/` hold old code kept for reference. They aren't
built.

## How a run works

An input file looks like this (see `regression/blank_input_file.cpp`):

```cpp
int main(int argc, char* argv[])
{
	MPI_Init(&argc, &argv);
	Inputs inpts {create_inputs()};  // Fill in the options
	flan(inpts);
	MPI_Finalize();
}
```

MPI must be initialized before `flan()` is called, and every rank calls it.
`flan()` (`src/flan.cpp`) then runs the simulation in five steps:

1. **Load the options.** `Options::load_options` starts from the defaults and
   overwrites them with the values in `inpts`. An unrecognized option name,
   a value of the wrong type or an invalid value stops the run.
2. **Read the background.** `Background::read_bkg` loads the plasma on rank 0,
   from a Gkeyll simulation (`Gkyl::read_gkyl`), a SOLEDGE3X simulation
   (`S3X::read_s3xe`), a HERMES simulation (`Hermes::read_hermes`) or the
   slab background set by the `slab_*` options (`Slab::read_slab`). It's
   then broadcast to every rank. Multi-zone readers like SOLEDGE3X's and
   HERMES's only read their files into an `Axisym::Mesh` (cell corners and
   B in SI units, and the toroidal handedness) and the plasma; the
   geometry, B, grad B, E and the flows come from the shared code in
   `axisym_mesh.cpp`. A reader for a shifted-metric grid (HERMES) also
   gives each zone a `zShift` table (`Zones::set_z_shift`). With it,
   plasma quantities are interpolated along the field line
   (`Utilities::interp_aligned`, shared with the GPU through
   `interp_hd.h`, called by `Background::interp_4d` with
   `aligned` set and `Background::interp_vec3`) and y derivatives are
   taken along it (`Axisym::aligned_dfdy`, `Axisym::grad_par`). B and the
   geometry are always interpolated at fixed z. Both readers mark their
   zones' z as the toroidal angle (`Zones::set_toroidal`). On a wedge of
   the torus (`Zones::is_wedge`), Cartesian vectors in the ghost cells
   past the z faces are rotated to the ghost's angle
   (`Zones::fill_ghosts(vX, vY, phi_sign)`), and `check_bounds_cpu`
   rotates the velocity of a particle that wraps in z. HERMES snapshots
   have no heat fluxes, so the reader calculates them from Braginskii
   conduction (`Axisym::calc_conductive_heat_fluxes`, with the
   frequencies in `braginskii.cpp`). The Gkeyll reader calculates the
   heat fluxes for the thermal force from the third moments
   (`Gkyl::calc_q_par`) or, for runs without them, from the conduction
   along z (`Gkyl::calc_conduction`); `Gkyl::heat_flux_source` decides
   which.
3. **Follow the impurities.** `ImpurityTransport::follow_impurities` follows
   this rank's share of the particles and records their statistics.
4. **Combine the statistics.** `Impurity::reduce_stats` adds up the
   statistics from every rank on rank 0, which then calculates the density,
   average velocities, average charge and average Nanbu `s` from them.
5. **Save the results.** `SaveResults::save_results` writes everything to
   `<case_name>.nc` on rank 0, and the timing summary is printed.

## The main loop

`follow_impurities` sets up the particle slots, the OpenADAS rate
coefficients and the random number generators, copies everything to the GPUs
if they're on, and then runs `main_loop` (`src/impurity_transport.cpp`).
Before the loop starts, the slots are filled, the starting cells are found
and the velocities are pushed back half a time step for the leapfrog scheme.
Then each pass through the loop runs these steps, in order:

| Step | Wrapper | CPU version | GPU version |
|---|---|---|---|
| Ionization/recombination (if on) | `ioniz_recomb_wrapper` | `ioniz_recomb_cpu` | `OpenADAS::ioniz_recomb_gpu` |
| Collisions (if on) | `collision_wrapper` | `collision_cpu` | `Collisions::collisions_gpu` |
| Boris push | `boris_wrapper` | `Boris::update_velocity_cpu` | `Boris::update_velocity_gpu` |
| Step | `step_wrapper` | `step_cpu` | `step_gpu` |
| Anomalous diffusion (if on) | `anom_diffusion_wrapper` | `AnomDiffusion::Diffusion::step_cpu` | `AnomDiffusion::step_gpu` |
| Bounds check | `check_bounds_wrapper` | `Boundary::check_bounds_cpu` | `Boundary::check_bounds_gpu` |
| Fill slots | `fill_slots_wrapper` | `Slots::fill_slots_cpu` | `Slots::fill_slots_gpu` |
| Find cell | `find_containing_cell_wrapper` | `find_containing_cell_cpu` | `find_containing_cell_gpu` |
| Record statistics | `record_stats_wrapper` | `Impurity::record_stats_cpu` | `ImpurityStats::record_stats_gpu` |

The loop ends once every slot is dead and no particles are left to launch.

A sputtered source and the sheath hook into these steps
(`src/sputtering.cpp`, `src/sheath.cpp`), on the GPU too:

- `Slots::fill_slots_cpu` starts new particles from
  `Sputtering::Source::sample_birth`, and `fill_slots_gpu` from the same
  routine on a device copy of the source (`Source::to_device`).
- `Boris::update_velocity_cpu` adds `Sheath::field_at` to the
  interpolated E. Particles that can reach the sheath field this step
  are pushed in sub-steps by `Boris::substep_cpu`, and the plain push and
  `step_cpu` skip them. The field, the sub-step count and the nearest wall
  element are shared with the GPU (`sheath_hd.h`, on a `SheathView`);
  `Boris::update_velocity_gpu` counts the sub-steps into `slots_d.nsub`,
  and its `substep_kernel` is `substep_cpu` per thread.
- `Boundary::check_bounds_cpu` puts absorbed particles on their wall
  element with `Sputtering::Deposition`, passing their impact energy and
  angle. `check_bounds_kernel` does the same into tallies on the device
  (`Deposition::to_device`), added to the host's after the run
  (`Deposition::add_from_device`). With self-sputtering or reflection,
  `Deposition::self` gives the `Sputtering::SelfSource`, whose `rebirth`
  turns the particle into a self-sputtered or reflected atom in place, so
  it carries on in the same slot with a new weight. The slot's generation
  and reflection count (`Slots::generation`, `Slots::reflections`) go
  with it. Reflection takes what's reflected back off the deposition
  tallies, which `Deposition::set_self` hands to the `SelfSource`. A
  runaway chain, or a particle reflected `sput_reflect_max` times, is
  noted inside the parallel loop and stops the run after it
  (`Boundary::avalanche_error`, `Boundary::reflect_limit_error`). On the
  GPU the kernel calls the same routine on a device copy
  (`SelfSource::to_device`, given that GPU's deposition tallies) with the
  slot's generator. It sets bits of a device flag (`SelfFlag`) for either
  stop, which `check_bounds_wrapper` reads after each step. The tallies
  are added to the host's after the run (`SelfSource::add_from_device`).

Anomalous diffusion (`src/anom_diffusion.cpp`) is set up by
`follow_impurities` only when `imp_anom_diff_rad` or
`imp_anom_diff_binorm` is above 0: it makes an `AnomDiffusion::Diffusion`,
which works out the per-cell fields from the background, and copies it to
each GPU (`Diffusion::to_device`, freed with `free_diffusion`; its size is
counted in the GPU memory check). `main_loop` and `gpu_worker` get a
pointer to it, null when it's off, and skip the step then. The step comes
after the position step, so the Boris push before it saw positions that
match the cell indices, and before the bounds check, which handles any
face or zone the step crosses.

The physics of each step is described in
[Orbits and the Push](../physics/orbits.md),
[Collisions](../physics/collisions.md) and
[Ionization and Recombination](../physics/ionization-recombination.md).

### Particle slots

The particles being followed are held in a fixed number of *slots*
(`Slots::Slots`, `src/slots.cpp`). There are `min(slot_cap, imp_num)` of
them. When a particle dies (it's absorbed at a boundary, or exceeds
`imp_max_time`), its slot is refilled with a new particle in the fill slots
step, until all of this rank's particles have been launched. The slots are
stored as a *structure of arrays*: one array per quantity (`t`, `x`, `vX`,
`q`, `state`, ...), indexed by slot. This is what lets each GPU thread work on
one slot with fast, contiguous memory access.

The particles are split as evenly as possible between the MPI ranks (the last
rank gets the remainder), and then between the GPUs on a rank (GPU 0 gets the
remainder).

## Fields at a particle

Interpolating the background at a particle's position and time is the most
common operation in the main loop. On the GPU it's done by building a
*stencil* once per particle (`Interpolate::build_stencil_4d`, in
`include/cuda/interpolate.cuh`) and reusing it for every field. The fields
are interpolated trilinearly in space and linearly in time.

In a zone with a `zShift` table (a shifted-metric HERMES grid), the plasma
(ne, Te, Ti, the flow and E) is interpolated along the field line instead.
The kernels call `Interpolate::interp_plasma` and `interp_plasma_vec3`, which
use the stencil in other zones and `Utilities::interp_aligned_flat`
(`include/interp_hd.h`) in these. The CPU's `Utilities::interp_aligned`
calls the same function, so the two follow the field line the same way. B
and the geometry always use the stencil.

On a background whose points sit at different toroidal angles (Gkeyll,
which has the angle of each point, `Background::get_tor_angle`), the
Cartesian components of a vector turn with the angle, so blending them
directly would shorten and tilt the result. `include/rotated_interp_hd.h`
turns each corner's vector about Z to the particle's angle (interpolated
from the corners') before blending. The push does this for B, E and the
reciprocal basis vectors, and the collisions for b and the flow
(`Background::interp_vec3` on the CPU, `Interpolate::interp_vec3_rotated`
on the GPU). E is rebuilt at the particle from its perpendicular part and
the parallel field kept on its own (`Background::get_epar`), since the
parallel field is far smaller than the perpendicular one and any tilt
between the interpolated b and E would swamp it.

## Gkeyll geometry

`Gkyl::read_gkyl` builds the geometry from the positions of Gkeyll's
grid nodes, (R, Z, φ) at each cell corner, in `GkylGeometry::basis_from_nodes`
(`src/gkyl_geometry.cpp`):

1. φ is unwrapped: Gkeyll stores it modulo 2π. Along z it's taken to change
   in one direction (the direction most z steps take), which holds unless
   the toroidal field reverses, so steps larger than π are still followed.
2. Jumps are found: a z cell much longer than the cells beside it on most
   field lines. Splines are split there.
3. R, Z and φ are fitted with not-a-knot cubic splines in each direction,
   one direction at a time, and evaluated with their derivatives at Flan's
   points. The tangent basis vectors come from the derivatives in
   cylindrical components, turned into Cartesian ones with the local φ.
   The reciprocal basis vectors are cross products over the signed
   Jacobian, so the two are dual to rounding.

B is Gkeyll's field strength along the tangent vector e_z (the field
line). Nothing here depends on what x, y and z are: z can be an angle or
a length. The change of φ across the y period (`Basis::dphi_dy`) is set on
the zone (`Zones::set_y_turn`), so the boundary code turns the velocity of
a particle that wraps in y (`include/boundary_hd.h`), as it does for a
wedge in z on SOLEDGE3X and HERMES grids.

The faces set to `"wall"` get their geometry the same way, from the
splines evaluated on each face (`GkylGeometry::face_geometry`): the
corners' positions and toroidal angles, and at each cell's centre the
unit normal into the plasma, $\pm\nabla c/|\nabla c|$ for the face's
coordinate $c$, kept in cylindrical components, and the area
$|J||\nabla c|\,\Delta a_1\Delta a_2$. They are stored on the
Background (`Background::WallFace`), and `Sputtering::Surface` makes
one element per cell face from them (`SurfaceElement::curvilinear`).
On a face the field lines end on, $\mathbf{b}\cdot\mathbf{n}$ comes
from the magnetic flux along the field line rather than from
$\mathbf{e}_z$ at the face (`GkylGeometry::flux_tube_b_n`): since B
lies along $\mathbf{e}_z$, $\nabla\cdot\mathbf{B} = 0$ makes
$C = |B|J/|\mathbf{e}_z|$ the same all along a field line, and on the
face $\mathbf{b}\cdot\mathbf{n} = C/(|B||\mathbf{e}_x\times
\mathbf{e}_y|)$. That needs only derivatives along the face, while
$\mathbf{e}_z$ at the face is the splines' derivative extrapolated to
the end of the field line, which can be well off where the last cells
are long and the field line bends. $C$ is the median along each line,
so a jump in the geometry doesn't change it. The source and the sheath
take $\mathbf{b}\cdot\mathbf{n}$ on a curvilinear element from the
element itself rather than from the plasma cell's B, since the end
cell's center can be far up the field line from the face.

## Data layout

The background and statistics arrays are `Vectors::Vector4D`s with dimensions
(t, x, y, z), and the geometry arrays are `Vectors::Vector3D`s with dimensions
(x, y, z). Both store the data as one flattened vector in row-major order, so
the last index varies fastest. A background with zones keeps its fields in
`Vectors::ZonedVector`s: each zone in the same row-major order, ghost cells
included, one zone after another. A single zone without ghost cells has the
same layout as a `Vector4D`. The GPU uses the same layout
(`Zones::flat_index`), and so does the netCDF output, so the data is copied as
is between them.

## Namespaces

| Namespace | Contents |
|---|---|
| `Options` | The `Options` class holding every input option, and loading them from the input file. |
| `Background` | The `Background` class holding the plasma and geometry, and `read_bkg`. |
| `Gkyl` | Reading a Gkeyll background. |
| `GkylGeometry` | The Gkeyll geometry from the grid nodes (see [Gkeyll geometry](#gkeyll-geometry)). |
| `RotatedInterp` | Interpolating vectors turned to a particle's toroidal angle (`include/rotated_interp_hd.h`). |
| `S3X` | Reading a SOLEDGE3X background. |
| `Slab` | The slab background, set by the `slab_*` options. |
| `Slots` | The particle slots, and creating new particles. |
| `ImpurityTransport` | `follow_impurities`, the main loop and the CPU/GPU wrappers. |
| `Boris` | The Boris push. |
| `Collisions` | The Nanbu collision model. |
| `OpenADAS` | Reading the OpenADAS rate coefficients, and ionization/recombination. |
| `Boundary` | The boundary conditions. |
| `AnomDiffusion` | Anomalous cross-field diffusion: the per-cell fields and the CPU and GPU steps. |
| `Impurity` | The `Statistics` class holding the results, recording them on the CPU, and `reduce_stats`. |
| `ImpurityStats` | Recording the statistics on the GPU, and the device-side `StatisticsDevice`. |
| `SaveResults` | Writing the netCDF output file. |
| `Interpolate`, `Indices`, `Utilities` | Interpolation, cell lookup and other helpers. |
| `Vectors` | `Vector3D` and `Vector4D`. |
| `Errors` | `fatal_error` and `check_cuda` (see below). |
| `Output` | Everything printed to the user: sections, wrapped messages, aligned fields, warnings, number formats and the verbosity levels (`include/output.h`). |
| `Timer`, `Constants`, `Nanbu` | Timing, physical constants and the tabulated Nanbu A(s). |
