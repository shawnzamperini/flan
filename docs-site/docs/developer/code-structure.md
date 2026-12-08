# Code Structure

Flan is a C++ library, `libflan.so`. A simulation is a small C++ program, the
*input file*, that fills in an `Inputs` map of options and calls `flan()`.
Everything else happens inside the library. This page describes how the
library is organized, how a run flows through it, and how the CPU and GPU
versions of the code fit together. The [API Reference](../api/namespaces.md)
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
| `regression/` | Input files for the test cases (drifts, friction force) and a blank input file to start from. |
| `python/` | Helper scripts: reading Gkeyll data with postgkyl (`read_gkyl.py`), generating the Nanbu table (`calc_nanbu_A.py`), making sputtering yield tables with RustBCA (`rustbca_yields.py`) and plotting (`flan_plots.py`, `plot_multizone.py` for multi-zone runs, `plot_sputtering.py` for sputtering runs) and checking backgrounds (`check_hermes_conventions.py` for a HERMES run's files, `check_hermes_bkg.py` for the HERMES background Flan built). |
| `data/sputtering/` | Sputtering yield tables made by `python/rustbca_yields.py`, e.g., `D_on_W.h5`. |
| `scripts/` | Case setup (`flan_setup.sh`) and job submission scripts. |
| `docs-site/` | This website. |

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
[Impurity Transport](../physics/impurity-transport.md),
[Collisions](../physics/collisions.md) and
[Ionization/Recombination](../physics/ionization-recombination.md).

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

## CPU and GPU code

Every main loop step has a CPU version and a GPU version, and a *wrapper* that
picks between them based on the `use_gpu` option. The wrappers are in
`src/impurity_transport.cpp`, and they all look like this:

```cpp
void step_wrapper(...)
{
#ifdef USE_CUDA
	if (opts.use_gpu_int() > 0)
	{
		// Defined in impurity_transport.cu
		step_gpu(slots_d, opts.imp_time_step(), opts_d, warnings_d.max_time);
		return;
	}
#endif

	// Defined above
	step_cpu(slots, bkg, opts, opts.imp_time_step(), max_time_ctr);
}
```

The physics is the same either way. The two versions are kept as close to
each other as possible, so a change to one usually needs the same change in
the other.

### Code shared by the CPU and GPU

Per-particle math that doesn't need the host classes can be written once and
called from both sides. Mark the function `FLAN_HD` (`include/host_device.h`):
nvcc compiles it for the host and the device, and the host compiler sees an
ordinary function. Shared functions are `inline` (or templates) in headers
named `*_hd.h`, take plain values, pointers and sizes rather than
`std::vector` or the host classes, and don't throw, allocate or print. The
CPU function keeps its interface and calls the shared one inside. For
example, `Utilities::trilinear_box` (`include/utilities_hd.h`) is used by the
CPU's `Utilities::trilinear_interpolate` and by the GPU interpolation
stencils. New per-particle physics should be written this way, so there is
only one version to keep up to date.

The boundary conditions are shared whole: `include/boundary_hd.h` has the
per-particle routines (`time_bc`, `check_faces`, `in_wall_cell`,
`turn_velocity`) that `Boundary::check_bounds_cpu` and the GPU's
`check_bounds_kernel` both call with the same `BoundaryParams`
(`Boundary::make_params`). Each GPU counts what happened
to its particles (`Boundary::Fates`) in device counters that
`add_fates_from_device` reads after the run.

Sputtering is shared through `include/sputtering_hd.h`: flat views of
the yield table, the source and the deposition tallies (`YieldView`,
`SourceView`, `DepositionView`), `sample_birth`, the deposition routines
`add_at_wall_face` and `add_into_wall_cell`, and self-sputtering and
reflection's `rebirth` on a `SelfView` (with `self_impact`, `roulette`,
and for reflection `get_reflection`, `sample_reflected` and
`reflected_direction`). The wall cells and wall faces with elements are
sorted keys searched by bisection, rather than hash maps, so the device
can search the same arrays. The tallies are added to through an adder
passed in: `omp atomic` on the CPU, `atomicAdd` on the GPU. Starts,
landings and rebirths work on a wall face of any axis, x, y or z.

The surface elements themselves are shared through
`include/wall_element_hd.h`, which both the sputtering and the sheath
code read: `ElementsView` and `element_normal`, the unit normal at a
point. On a toroidal zone the normal turns with the point's z (its
toroidal angle). On a curvilinear (Gkeyll) zone it is turned to the
angle the push gives the point (`element_angle`): each element keeps the
push's angle at the 3 x 3 cell centers about it in its layer, and the
angle at a point is interpolated from them as the push interpolates it
(`rotated_interp_hd.h`), held at the outer centers. The push turns the
background's vectors to that angle, so the particle's velocity, the
field and the normal are all in one frame. Near a z face that frame is
held at the end cells' centers, not the face's own angle. Where the
source and the sheath dot the normal with the plasma cell's vectors,
they use it at the cell's own angle (`SurfaceElement::normal_at_cell`).

The sheath is shared through `include/sheath_hd.h`: `Model`, `Params`,
the profiles (`potential`, `field`, `range`) and the sub-step count, and
a `SheathView` of the wall elements (with their `ElementsView` for the
normal) and their `Params` per frame, with
the plasma cells next to the wall as sorted keys and each one's elements
in CSR form. `distance`, `field_at` and `substeps` on a view are what
`Sheath::Sheath`'s members call, and what the GPU's push
(`Boris::push_one` in `cuda/boris.cu`) and `substep_kernel` call on a
device copy (`Sheath::to_device`, freed with `free_sheath`).

Vectors at a particle on a background with a toroidal angle per point
(Gkeyll) are interpolated through `include/rotated_interp_hd.h` (see
[Fields at a particle](#fields-at-a-particle)).

The anomalous diffusion is shared through `include/anom_diffusion_hd.h`:
`radial_dirs` (the radial and binormal directions from B and the
gradient of the radial coordinate), and `step_one` on a
`DiffusionView` of the twelve per-cell fields, which
`Diffusion::step_cpu` and the GPU's `step_kernel` call with the normals
each drew from the particle's generator.

The thermal force's sampler is shared the same way: `Collisions::sample_bkg`
and the skew helpers (`skew_at`, `skew_factor`, `skew_envelope_at`, `skew_envelope`) are in
`include/collisions_hd.h`, called by `nanbu_coll` and `nanbu_coll_kernel`.
The GPU's sampler counts go to device counters and are added to the
host's (`skew_counts_from_device`, `add_skew_counts`), so they're reduced
and printed together.

Results from the two sides agree statistically, not particle for
particle: the GPU works in float (see [Precision on the
GPU](#precision-on-the-gpu)) and draws its random numbers differently, so
it follows other trajectories. The tests compare them that way, or to a
few float roundings where the same inputs give the same path. A GPU run
with a fixed `seed` is reproducible: the trajectories and counts are the
same every time, and sums made with `atomicAdd` (the statistics) differ
only by rounding, since the order of the additions varies.

### CPU (OpenMP)

The CPU versions loop over the slots with `#pragma omp parallel for`. Each
OpenMP thread has its own random number generator.

### GPU (CUDA)

The GPU versions are split into a *kernel* (e.g., `step_kernel`) that runs one
thread per live slot, and a host function (e.g., `step_gpu`) that launches it in
blocks of 256 threads, or `Slots::heavy_block_size` (128) for the kernels that
use the most registers (ionization, collisions, the push). With so many
registers an SM holds only a block or two, and smaller blocks spread a launch
over more SMs. Launches are asynchronous, except in `DEBUG` builds,
where each one waits for the kernel to finish and checks for errors. Each
slot has its own random number generator (`init_rngs.cu`).

After filling the dead slots, `fill_slots_gpu` lists the live ones in
increasing order (`SlotsDevice::live_indices`). A kernel gets its slot from
`Slots::slot_of_thread`, which hands the list out in order, `per_warp` slots
to a warp, and its host function launches `Slots::num_blocks` blocks,
skipping the launch when there are none. The live particles then sit
together in warps instead of being scattered among dead slots, which a warp
would wait on. They aren't always packed 32 to a warp, though: the kernels'
lanes diverge, and a warp runs its lanes' different paths one after
another, so while there are fewer particles than the GPU has resident
warps, they're spread out as few to a warp as fills the GPU
(`Slots::per_warp_for`), and run side by side. The host knows the
length of the list without asking the GPU: it's the number of live slots
after the fill, and only the step and the boundary check kill particles,
before the next fill. A particle killed during a step stays listed until
then, so kernels still check the slot's state. Before the first fill, or
for slots set up by hand in a test, there's no list and thread k takes slot
k. Since each slot has its own generator and its own results, which thread
handles it doesn't change them. A new per-particle kernel should get its
slot the same way.

The collisions run as three kernels. `collision_prep_kernel`
(`prepare_collisions_gpu`) interpolates the plasma at each live, charged
slot once per step, ne, Te, Ti, the flow and, with the thermal force, the
heat fluxes and B, and works out each species' number of sub-steps. It
stores them in the `coll_*` arrays of `SlotsDevice`. Then
`nanbu_coll_kernel` runs for the ions and for the electrons, reading those
values instead of interpolating again. `collisions_gpu` does all three;
`collision_gpu` prepares and then collides with one species, for tests
and other callers that want one at a time. A kernel that needs the
plasma at the particles after the collisions and before the particles
move could read the same arrays.

Kernels can't use the host-side classes, so the data they need is copied to
the GPU into plain structs of device pointers:

| Host side | Device side | Copied with |
|---|---|---|
| `Background::Background` | `Background::BackgroundDevice` | `Background::to_device` |
| `Zones::Zones` | `Zones::ZonesView` (inside `BackgroundDevice`) | `Zones::to_device` |
| `Slots::Slots` | `Slots::SlotsDevice` | `Slots::to_device` |
| `Impurity::Statistics` | `ImpurityStats::StatisticsDevice` | `Statistics::to_device` |
| `OpenADAS::OpenADAS` | `OpenADAS::OpenADASDevice` | `OpenADAS::to_device` |
| `Options::Options` | `Options::OptionsDevice*` (only the options kernels use) | `Options::to_device` |
| `Sputtering::Source` | `Sputtering::SourceDevice` | `Source::to_device` |
| `Sputtering::Deposition` | `Sputtering::DepositionDevice` | `Deposition::to_device` |
| `Sputtering::SelfSource` | `Sputtering::SelfDevice` | `SelfSource::to_device` |
| `Sheath::Sheath` | `Sheath::SheathDevice` | `Sheath::to_device` |

Each has a matching `free_*` function. Everything is in global memory, so
any number of backgrounds can be on one GPU. The tallies made on a GPU
(deposition, self-sputtering, fates, warnings, sampler counts) are added
to the host's after the run (`add_from_device` and the `*_from_device`
functions), so the results and printed summaries are the same as a CPU
run's.

Before anything is copied, `follow_impurities` adds up the memory the
copies need (`Background::device_bytes`, `Statistics::device_bytes`,
plus the slots) and stops with a message if it won't fit on a GPU
(`gpu_memory_shortfall`). A new array that scales with the grid should
be counted in the matching `device_bytes`.

The zones' grids live in nested `std::vector`s in `Zones::Zones`, which
kernels can't use. `Zones::ZonesView` (`include/zones_hd.h`) holds the same
grids as flat arrays (every zone's values one after another, with per-zone
offsets), the face codes, the ghost cell centers and the `ZonedVector`
offsets. `Zones` rebuilds its host view whenever the zones change
(`Zones::view`), and `Zones::to_device` copies it to a GPU. The functions in
`zones_hd.h` (`cell_index`, `neighbor_index`, `bracket`, `center`,
`flat_index`) take either, so the CPU and the GPU find a particle's cell and
interpolation stencil with the same code. Each slot carries its zone
(`SlotsDevice::zone`), and the kernels pass it to these functions.
`StatisticsDevice` holds the statistics' flat `ZonedVector` data with each
zone's offset and size, and `ImpurityStats::index` finds a particle's entry in
its zone, as `ZonedVector::calc_index` does on the CPU.

With several GPUs, `follow_impurities` copies everything to each GPU and runs
`main_loop` on each in its own `std::thread` (`gpu_worker`). Counters that the
GPUs add to, like the ionization/recombination and `imp_max_time` warnings,
are kept on each GPU and summed on the host after the threads finish.
Each worker is pinned to its own OpenMP place (`pin_gpu_worker`): a
`std::thread` starts with its creator's binding, which `OMP_PROC_BIND` sets
to one core, and the workers would otherwise all share it.

The timer's sections on a GPU run mostly time the launches, since a launch
returns at once. The kernels' time shows up in the first section that
copies something back from the device each step (the dead-slot count in
"Filling slots", or the self-sputtering and reflection flags in
"Boundary conditions"). For the time each kernel takes, use `nsys profile -t cuda`.

### Precision on the GPU

The GPU does its arithmetic, and stores the background and the tables,
in float, and keeps the particles' state and the statistics in double.
On a consumer GPU FP64 runs at 1/64 of the FP32 rate, so float makes the
collision-bound runs several times faster (up to about 20×); on an A100,
where FP64 runs at half rate, it gains about 20%. The plan that made the
change and compared the two is in the git history (the `gpu-precision`
branch, `docs-site/docs/developer/gpu-precision-plan.md`).

`GpuReal` (`include/gpu_real.h`) names the GPU's working precision, float.
`FlanMath` has float and double overloads of the math functions, so a
function templated on its real type calls `FlanMath::sqrt(x)` and gets
the float one for a float `x`. Shared `*_hd.h` code is written that way
when the GPU should run it in float: the CPU calls it with double and is
unchanged, and the GPU calls it with `GpuReal` (for example
`Utilities::trilinear_box`, `Sheath::field_at`, `AnomDiffusion::step_one`,
`Collisions::sample_bkg`, `nanbu_one_minus_cos`).

What is float on the GPU:

- the background's plasma and field data and the reciprocal basis
  (`BackgroundDevice`), the OpenADAS tables, the anomalous diffusion's
  fields, and the collision kernel's per-slot values (`coll_*`);
- the interpolation, the Boris kicks and rotation, the sheath field, the
  collisions' sub-steps, ionization and recombination's probabilities,
  and the diffusion step.

What stays double, and why:

- **Times and positions.** `t += dt` in float can't take a step of 1e-8 s
  at 1e-3 s, and a float position near 1 m can't take the 1e-8 m a slow
  drift moves a particle per step. The background's times and the zones'
  grids are double with them, since they're compared against them.
- **Velocities.** A friction kick is about 1e-5 of v, of which a float
  velocity would keep two digits. Each change is computed in float and
  added to the double velocity.
- **Weights and the statistics.** A float sum stops growing at about 1e7
  times what's added to it; a cell takes 1e8 or more additions.
- **Draws tested against a small probability.** `next_float` has steps of
  6e-8, so `U < P` is off by up to 6e-8 / P, 6% at P = 1e-6.
  Ionization, recombination, the roulette, reflection and the CDF picks
  use `next_double`. The collisions' draws use `next_float` and
  `normal_float`.
- **Products outside float's range.** The SI form of Nanbu's coefficient
  (`nanbu_s_coeff_cuda`) passes through about 1e-55; it is formed in
  double, multiplied by dt, and only then rounded.
- **Data read once per particle step or event**, where float would save
  little: the wall mask `chi` and the sputtering yield tables, which are
  shared with the CPU.

Two places need more than "compute in float, add to double":

- **The Boris rotation** keeps v∥ and |v⊥| exactly in exact arithmetic,
  but in float it misses |v| by a few roundings each step, always the
  same way, so |v| drifts. After the rotation, in double, `push_one` puts
  back v⁻'s component along B and rescales v⁺'s perpendicular part to
  v⁻'s perpendicular speed (`UpdateVelocityGPU.UniformFieldKeepsSpeed`).
- **The collision sub-steps** change the velocity many times in one
  kernel. It is kept as a `RealPair`, float hi + lo combined by two-sum,
  which keeps about 48 bits with float instructions only, and turned
  back into double once per step.

When writing GPU code:

- On a consumer GPU every FP64 instruction costs tens of float ones, and
  that includes conversions between float and double and double
  compares. Keep double out of loops that run many times per particle;
  convert once, outside them.
- Do divisions, square roots and transcendentals in float where the
  values allow it: in double they are long instruction sequences.
- A kernel that draws many random numbers per particle should copy the
  slot's generator into a local `pcg32`, draw from that, and write it
  back (as `nanbu_coll_kernel` does). Drawing through `rngs_d[i]` reads
  and writes its state through the cache on every draw.
- Find what limits a kernel with Nsight Compute (FP64 pipe, memory and
  SM throughput); `ncu --page source --print-source sass` gives the
  instruction counts by opcode.

### Adding a feature that runs on both

1. Write the per-particle math once, as `FLAN_HD` functions in a
   `*_hd.h` header, taking a view (a struct of plain pointers and sizes)
   rather than the host class. Tallies are added through an adder
   template argument (`OmpAdd` on the CPU, `DeviceAdd` on the GPU).
2. Give the host class a `view()` for the CPU and a `to_device` that
   copies the same arrays to a GPU and returns the view with device
   pointers, plus a `free_*` function. Lookups that would use a hash map
   on the CPU use sorted keys and bisection, or CSR lists, so the device
   can search the same arrays.
3. Call the shared functions from the CPU loop and from the kernel, and
   pass the device copy through `follow_impurities`, `gpu_worker` and
   `main_loop` to the wrapper. If the GPU tallies anything, copy it back
   and add it to the host's after the run. A new per-particle kernel
   takes its slot from `Slots::slot_of_thread` and is launched over
   `Slots::num_blocks` blocks, as above.
4. Add any options the kernels read to `OptionsDevice` (see "Adding an
   input option" below), and count large arrays in `device_bytes`.
5. Write the GPU's arithmetic in `GpuReal`, keeping the particle state
   and tallies double (see [Precision on the GPU](#precision-on-the-gpu)).
6. Test that the two agree: a `*_cuda` test that runs the CPU routine one
   particle at a time with GPU slot i's generator (`pcg32(seed + i, i)`)
   and compares to a few float roundings where both draw the same
   numbers, or statistically where the GPU draws in float, and a `_gpu`
   variant of the feature's regression case that passes the same
   checker.

### Fields at a particle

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

### Gkeyll geometry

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

## Errors

An error that would give wrong results if the run carried on stops it with
`Errors::fatal_error(msg)` (`src/errors.cpp`). It prints the message on
stderr with the MPI rank, wrapped by `Output::error_text`, and calls
`MPI_Abort`, so every rank stops, not just the one that hit the error.
`Errors::check_cuda` does the same for a failed CUDA call. Device code can't
stop the run itself. A kernel that finds a problem the run can continue past
counts it instead, and the host reports the count at the end.

## Printing output

Everything Flan prints for the user goes through `Output` (`include/output.h`),
so the whole run looks the same; [Reading the Output](../running/reading-output.md)
shows the result. Don't write to `std::cout` or `std::cerr` directly. The
exceptions are `Errors::fatal_error`, and `printf` in GPU kernels and in the
CUDA error checks of debug builds, since device code can't call `Output`.

- **Rank 0 only.** `Output` prints only on rank 0, so a message needs no rank
  check. Data that only rank 0 has after a reduction still needs one around
  the code that computes it.
- **Sections and fields.** Each stage of a run opens with
  `Output::section("Name")`. Inside it, values are `Output::field("Label",
  value)` lines, whose values line up at `Output::value_column`. A label
  longer than 12 characters pushes its value out of line, so keep labels
  short. A field with an empty label continues the one above. Sentences
  are `Output::info`.
- **Width.** No line is wider than `Output::width` (72). `field`, `info`
  and `warn` wrap at word boundaries with a hanging indent. Join words that
  shouldn't be split with `Output::together`. Tables laid out by hand go
  through `Output::raw` and must fit too.
- **Levels.** Each message has a level, and the `verbosity` option sets the
  highest one printed. `normal` is what a user needs to follow and check a
  run. `verbose` (`Output::detail`, or a `Level` argument) adds what helps
  check it, such as file paths, memory and timing. `debug` (`Output::debug`)
  adds what only helps when working on Flan. `quiet` is for warnings, the
  output file and the total time. Silence is fine: a check that passes needs
  at most one line, and an option left at its default usually none.
- **Numbers.** Format them with `Output::num` (three significant figures,
  with a unit), `exact` (an input value as given), `count` (thousands
  separators), `percent`, `duration`, `bytes` and `range`, never with
  `operator<<` defaults.
- **Warnings.** `Output::warn` prints a warning where it happens and keeps
  it for the list at the end of the run. Say what went wrong and what to
  do about it. Something that can happen many times, once per particle or
  per frame, is counted with `Output::count_warning(key, n, text)`, where
  `{n}` in the text becomes the total. `Output::report_counts` (collective)
  then sums the counts over the ranks and prints each as one warning.
- **Progress.** A stage that can take more than a few seconds reports
  progress through `Output::Progress`, which prints one line per step, or
  only the slow steps. The main loop has its own, `RunProgress`
  (`particle_progress.h`), with the time left. Progress is one line per
  update, never a line rewritten in place, so it reads the same in a log
  file. Nothing is printed per particle, per step or per array.

## Building and testing

Flan is built with CMake. Every `src/*.cpp` file is compiled into the library,
and `src/cuda/*.cu` too when CUDA is enabled (`-DENABLE_CUDA=ON`), which also
defines `USE_CUDA`. CPU-only builds get placeholder versions of the GPU
functions in the `.cpp` files, inside `#ifndef USE_CUDA`, that stop the run if
they're ever called.

The unit tests in `tests/` are built with the library. The `*_cpu` tests are
always built, and the `*_cuda` tests only with CUDA. Run them with `ctest`
from the build directory. The regression cases in `regression/`
(`reg_*.cpp`) are full simulations on the slab background, compiled against
the library like any other input file, and checked against analytic results
by the scripts there (see `regression/README.md`).

## Adding an input option

An option has to be added in several places, which don't check each other:

1. `include/options.h` and `src/options.cpp`: the member with its default, a
   getter and a setter. A string option also needs its control integer, set in
   the setter, and the setter called in `initialize_control_ints`.
2. `src/load_options.cpp`: the option name in `load_input`, so it can be set
   from an input file.
3. `src/save_results.cpp`: the option in `save_input_options`, so it's saved
   in the output file.
4. If a kernel needs it: a field in `OptionsDevice` (`include/options_device.h`),
   set in `Options::to_device` (`src/cuda/options.cu`). A field that isn't set
   there is zero on the GPU.
5. `docs-site/docs/input-options.md`: the option, its type, default and
   description.
