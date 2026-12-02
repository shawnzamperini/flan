# GPU Precision Plan

This page is the development plan for doing most of the GPU's arithmetic
in single precision (`float`) instead of double. The work goes on the
branch `gpu-precision`, from `main`.

Status: written 2026-12-02. Decisions 1 to 3 made. P0 done on a consumer
GPU and an A100 (go on both); P1 is next.

Earlier plans (the GPU port, the live-slot list, collision-kernel
divergence, the sheath, reflection, anomalous diffusion, the HERMES and
SOLEDGE3X couplings) are finished and were removed from these pages; they
are in the git history before the commit that added this page.

## Why

Every feature runs on the GPU now, and all of the GPU code is double
precision. Single precision is faster in four ways:

- **Arithmetic.** On consumer and workstation GPUs (e.g. a laptop's RTX
  A500) FP64 runs at 1/64 of the FP32 rate, so a kernel limited by FP64
  arithmetic can run many times faster. On the A100 (Perlmutter) FP64 is
  1/2 of the FP32 rate (9.7 against 19.5 TFLOPS without tensor cores), so
  arithmetic alone gains at most a factor of 2 there.
- **Special functions.** sqrt, log, exp, sin, cos and acos have hardware
  FP32 approximations; the FP64 versions are long software sequences on
  every GPU, the A100 included. The collision kernel (Box-Muller samples,
  Nanbu's cos χ from log, exp and acos, the Coulomb logarithm, the
  scattering angles) is full of them.
- **Memory traffic.** The slots, the background arrays and the lookup
  tables are all double. Each particle reads the background at its own
  cell, scattered across memory, so these loads are likely a larger cost
  than the arithmetic. Float halves the bytes per load, and halves the
  device memory a background frame needs.
- **Registers.** A double takes two registers. The main kernels use 104
  (collisions) to 255 registers per thread, which limits them to 8 warps
  per SM; fewer registers means more warps to hide memory latency.

Runs limited by the two host syncs per step (filling slots and the
all-dead check), such as single-particle cases, won't gain: they need
fewer syncs, not less precision.

## What has to stay double

Float has a 24-bit mantissa, a relative spacing of about 6e-8. Applied
everywhere it breaks:

- **Time.** `t += dt` with t ~ 1e-3 s and dt ~ 1e-8 s keeps about two
  digits of dt per add, so the clock is off by percents; at t ~ 1 s it
  stops.
- **Position.** Near x ~ 1 m floats are about 1e-7 m apart. A grad-B or
  curvature drift of a few m/s moves a particle about 1e-8 m per step at
  dt = 1e-8 s, below that spacing, so the drifts are lost or biased.
- **Tallies.** A float sum stops growing once it is about 1e7 times the
  addend; the statistics take 1e8 or more `atomicAdd`s of `weight * dt`.
  FP64 `atomicAdd` is native from sm_60.
- **Small velocity changes.** Friction changes v by about 1e-5 v per
  step, so a float velocity keeps about two digits of each kick. The
  rounding is unbiased to first order, but a slow loss of the friction
  drift can't be ruled out. Kicks can be computed in float and added to a
  double velocity.

One more needs a rewrite before it can be float:

- **Small scattering angles.** Nanbu's `cos_small = 1 + s log U` with
  s ~ 1e-4 keeps about three digits of 1 - cos χ in float, and the mean
  of 1 - cos χ is what sets friction and diffusion; the thermal force is
  a small skew on top of it. Computed as 1 - cos χ directly, there is no
  cancellation.

So the GPU goes to **mixed precision**: the state and the accumulators in
double, the background data, the tables and the arithmetic inside a step
in float.

## Approach

### One type for the GPU's working precision

`include/gpu_real.h` defines `using GpuReal = float;`. While the work is
under way a CMake option `FLAN_GPU_REAL` (`float` or `double`, default
`double`) chooses it, so the two can be compared on the same build tree.
After P7 one precision is kept and the option is removed (decision 2).
`GpuReal` stays as the one place that names the precision. This also
replaces `BkgFPType` in `flan_types.h`, whose comment says the CUDA path
assumes double.

### Double or GpuReal

Always double:

- slots: `t`, `pt`, `x`, `y`, `z`, `vx`/`vy`/`vz`, `vX`/`vY`/`vZ`,
  `weight`, `prompt_by`;
- every device tally: the statistics, deposition and redeposition, fates,
  skew counts;
- the background's `times` and its grid coordinates (`grid_*`,
  `X`/`Y`/`Z`), which the cell search compares positions against;
- times in `OptionsDevice` (`imp_max_time`, the time step).

GpuReal:

- background fields (ne, Te, Ti, B, E, flow, heat fluxes) and the
  metric and basis vectors;
- the per-slot `coll_*` caches;
- the OpenADAS rate tables, the Nanbu s-A table, the sputtering yield
  and sheath impact tables;
- the arithmetic inside collisions, the Boris rotation and E kick,
  ionization and recombination probabilities, the anomalous-diffusion
  step and the sheath push.

### Shared code stays shared

The `*_hd.h` headers (collisions, sheath, sputtering, interpolation,
boundaries, ...) are used by the CPU too. Their functions become
templates on the real type rather than being changed to float, so the CPU
keeps double and both still run the same code. Math goes through small
overloads (`flan_sqrt` etc.) that call `sqrtf` for float on the device
and `std::` functions otherwise. `pcg32` gets `next_float()` (24 random
bits) beside `next_double()`.

`--use_fast_math` is not used: it changes denormals and division for the
whole build and makes CPU-GPU comparisons harder. Intrinsics such as
`__logf` are used by hand where profiling shows they matter.

## Phases

**P0. Profile (go or no-go).** Nsight Systems for the kernel times
(Flan's timer sections are launch times on the GPU path, since launches
are asynchronous) and Nsight Compute per kernel: FP64 throughput against
peak, DRAM throughput against peak, occupancy, registers. Cases:
`reg_friction z10_gpu`, a sputtered-source slab case, and a Gkeyll case
with collisions and ionization at 1e5 particles. Both a consumer GPU (the
RTX A500 laptop) and an A100. Main-loop baseline on an A100 node
(4 A100-SXM4-80GB, one rank, fixed seed), from the GPU port:

| Case | CPU (64 threads) | GPU (4 A100) |
|---|---|---|
| `gradb` (1 particle, 10⁴ steps) | 2.08 s | 2.61 s |
| `z10` (friction, collisions) | 63 s | 2.83 s |
| Gkeyll, collisions and ionization, 50 frames, 1e5 particles | 90.6 s | 3.74 s |

These predate the live-slot list and the collision-kernel changes, so P0
measures `main` again. The work goes on for the kernels limited by FP64
arithmetic or by memory traffic on either GPU.

### P0 results, consumer GPU (2026-12-02)

RTX A500 Laptop GPU (GA107, sm_86, 4 GB), under WSL2, `main` at
4a3ddb4. Three cases cut to 100 steps (`imp_max_time`) so they run in
seconds: `reg_friction z10_gpu` (W10+, 2e4 particles, collision
sub-cycling), a Gkeyll turbulence background (50 frames, 2e4 particles,
collisions and ionization), and `reg_prompt_redep brooks_a5_gpu` (the
sheath field with near-wall sub-steps, no collisions). Nsight Compute on
150 to 200 launches from the middle of each run; percentages are of the
peak, weighted by kernel time.

| Case | Kernel | Share of GPU time | FP64 pipe | DRAM | Registers | Occupancy |
|---|---|---|---|---|---|---|
| `z10_gpu` | `nanbu_coll_kernel` | 98.5% | 87% | 0.1% | 110 | 30% |
| Gkeyll | `nanbu_coll_kernel` | 86% | 87% | 0.2% | 110 | 30% |
| Gkeyll | `update_velocity_kernel` (Boris) | 7% | 22% | 19% | 176 | 16% |
| Gkeyll | `collision_prep_kernel` | 5% | 28% | 19% | 158 | 23% |
| `brooks_a5_gpu` | `substep_kernel` | 96% | 85% | 1.3% | 255 | 11% |

The kernel that takes the time in each case is limited by the FP64 pipe,
with DRAM almost idle: on a consumer GPU, float arithmetic is what would
speed these runs up. The special-function (XU) pipe is under 1% in every
kernel, so the transcendentals are done in FP64 software sequences, which
is part of the FP64 load. The kernels after those (Boris and collision
prep on the Gkeyll background, about 12% together) sit at about half the
memory system's peak, so float storage of the background helps them.
**Go** for the consumer GPU.

Whole runs before cutting them short, for scale: `z10_gpu` takes 48 s on
the laptop against 2.8 s on four A100s; the Gkeyll case with 1e5
particles takes 13.4 minutes against 3.7 s.

Notes on profiling under WSL2:

- Nsight Compute needs GPU performance counters allowed on the Windows
  side (NVIDIA Control Panel, Developer, Manage GPU Performance Counters)
  and a `wsl --shutdown`.
- Nsight Systems records the CUDA API calls there but no kernel activity,
  so it gives no kernel times.
- Flan's timer sections are launch times on the GPU path: the kernels'
  time shows up at the first sync ("Filling slots"). Making launches
  synchronous with `CUDA_LAUNCH_BLOCKING=1` instead hung the run, after
  which WSL lost the GPU until `wsl --shutdown`.

### P0 results, A100 (2026-12-02)

One A100-SXM4-40GB on a Perlmutter GPU node (`srun --gpus=1`), the same
three cases and the same Nsight Compute windows, at 2e5 particles (2e4
leaves most of an A100 idle: ten times the particles take only about two
to three times as long). Percentages as above; "Memory" is the busiest
level of the memory system (L1, L2 or DRAM).

| Case | Kernel | Share of GPU time | FP64 pipe | Memory | DRAM | L1 hits | Registers | Occupancy |
|---|---|---|---|---|---|---|---|---|
| `z10_gpu` | `nanbu_coll_kernel` | 93% | 68% | 62% | 0.4% | 92% | 104 | 23% |
| Gkeyll | `nanbu_coll_kernel` | 64% | 66% | 50% | 1.6% | 87% | 104 | 23% |
| Gkeyll | `update_velocity_kernel` (Boris) | 14% | 6% | 72% | 25% | 18% | 180 | 12% |
| Gkeyll | `collision_prep_kernel` | 13% | 7% | 45% | 16% | 6% | 163 | 18% |
| Gkeyll | `ioniz_recomb_kernel` | 5% | 7% | 37% | 13% | 20% | 134 | 19% |
| `brooks_a5_gpu` | `substep_kernel` | 93% | 23% | 15% | 0.2% | 82% | 255 | 8% |

Main-loop times ("Following impurities", 100 steps; the sheath case runs
until its particles are gone, 3901 steps):

| Case | 2e4 particles | 2e5 particles |
|---|---|---|
| `z10_gpu` | 0.41 s | 0.90 s |
| Gkeyll | 0.62 s | 0.86 s |
| `brooks_a5_gpu` | 3.6 s | 7.7 s |

Each kernel is limited by something different on the A100:

- **`nanbu_coll_kernel`** is still mostly FP64-bound (two thirds of the
  pipe's peak), with its loads served from L1. Float arithmetic gains up
  to 2 here, more where FP64 software sequences for log, exp, acos and
  sqrt become hardware FP32 instructions.
- **The Gkeyll background kernels** (Boris, collision prep, ionization,
  about a third of the time together) are limited by memory: scattered
  loads of the background at each particle's cell, which mostly miss L1.
  On the laptop they were a smaller share only because the collision
  kernel was so much slower there. Float storage of the background halves
  those bytes.
- **`substep_kernel`** is limited by latency: neither the FP64 pipe nor
  memory is busy, and at 255 registers only 8% of the warps an SM can
  hold are resident to hide the waits. Float would help through fewer
  registers and shorter special-function sequences, by an amount P0
  can't predict.

**Go** for the A100 too, with a smaller expected gain than on the laptop.
P4 (collisions) and P5 (background) are where the A100 gains; P7 checks
`substep_kernel`'s register count.

**P1. Precision audit.** Every device variable listed as double or
GpuReal, with the reason, in a table on this page.

**P2. Plumbing.** `gpu_real.h`, the CMake option, templated `_hd`
functions, the math overloads, `pcg32::next_float`. Check: with
`GpuReal = double` every test and regression case gives bit-identical
results to `main`.

**P3. Small-angle rewrite.** Nanbu's sampler and the velocity rotation in
terms of 1 - cos χ (-s log U for small s, the A form through `expm1` and
`log1p`), in double first, on CPU and GPU. Check: unit test against the
current form in double, then float against double over s from 1e-6 to
10. Removes cancellation at small s in double too.

**P4. Collisions in float.** The collision kernels' arithmetic, the
`coll_*` caches and the s-A table. Check: `reg_friction` and
`reg_thermal_force` `_gpu` variants within their tolerances, and the
drift against the double GPU run within error bars.

**P5. Background and tables in float.** `BackgroundDevice` fields, the
OpenADAS tables, the yield and impact tables. Check: every `_gpu`
regression variant, the ADAS unit tests, device memory per frame halved.

**P6. The rest in float.** Boris rotation and E kick, anomalous
diffusion, the sheath push. Check: `reg_drifts` (a `_gpu` variant for
each drift, not only grad-B), `reg_anom_diffusion`, and
`test_sheath_cuda`'s energy conservation, now to float precision.

**P7. Measure and choose.** P0's cases again on both GPUs. If the float
build passes every regression case, float is kept: the consumer-GPU gain
alone is worth it, even if the A100's is small. Otherwise double is.
Then the CMake option and the other path are removed.

**P8. Docs.** What is float and why, in
[Code Structure](code-structure.md); Doxygen comments on each field kept
double saying why.

## Checks

- `*_cuda` unit tests: each templated `_hd` function, float against
  double on the device, with a stated tolerance; Nanbu's 1 - cos χ over
  a range of s; Box-Muller mean and variance in float.
- Every `_gpu` regression variant in both precisions while the option
  exists; the checkers unchanged except where a check was exact.
- One variant comparing the float GPU run with the CPU run of the same
  case (drift speed, friction rate) within statistics.

## Decisions

1. **Consumer GPUs are targets.** Development happens on a laptop GPU, so
   its speedup counts, not only the A100's.
2. **One precision after P7.** The build option exists only for the
   comparison, to keep the number of code variants down.
3. **The whole GPU path is converted,** multi-zone, sputtering, sheath,
   reflection and anomalous diffusion included, since all of it already
   runs on the GPU.

## Later

Not part of this plan, collected from the finished plans:

- Backgrounds too big for one GPU: keep only the frames around the
  particles' times on the device. Float halves the memory first.
- Fewer host syncs per step, for runs with few particles.
- Splitting the largest kernels or capping registers, once P7 shows what
  float did to the register counts.
