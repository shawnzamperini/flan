# CPU and GPU Code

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

## Code shared by the CPU and GPU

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
[Fields at a particle](architecture.md#fields-at-a-particle)).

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

## CPU (OpenMP)

The CPU versions loop over the slots with `#pragma omp parallel for`. Each
OpenMP thread has its own random number generator.

## GPU (CUDA)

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

## Precision on the GPU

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

## Adding a feature that runs on both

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
