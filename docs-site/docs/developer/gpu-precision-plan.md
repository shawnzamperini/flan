# GPU Precision Plan

This page is the development plan for doing most of the GPU's arithmetic
in single precision (`float`) instead of double. The work goes on the
branch `gpu-precision`, from `main`.

Status: written 2026-12-02. Decisions 1 to 3 made. P0 done on a consumer
GPU and an A100 (go on both). P1 to P7 done (audit, plumbing,
small-angle rewrite, collisions in float, background and tables in
float, the rest in float, measured and chose float), P8 (docs) and P9
(`BkgFPType` removed): the plan is finished.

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
  s ~ 1e-4 keeps about three digits of each sample of 1 - cos χ in
  float, and the mean of 1 - cos χ is what sets friction and diffusion;
  the thermal force is a small skew on top of it. Computed as 1 - cos χ
  directly, there is no cancellation. (Measured in P3, the rounding is
  mostly unbiased: the mean over U was off by 4e-7 at s = 1e-4 and 1.5e-4
  at s = 1e-6. The rewrite is still the safer form.)

So the GPU goes to **mixed precision**: the state and the accumulators in
double, the background data, the tables and the arithmetic inside a step
in float.

## Approach

### One type for the GPU's working precision

`include/gpu_real.h` defines `GpuReal`. While the work was under way a
CMake option `FLAN_GPU_REAL` (`float` or `double`) chose it, so the two
could be compared on the same build tree. P7 kept float and removed the
option (decision 2). `GpuReal` stays as the one place that names the
precision.

`BkgFPType` in `flan_types.h`, the CPU background's type (always double),
is an old option that is removed at the end (P9), so the code has one
type name for a precision choice, `GpuReal`, and not two.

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
keeps double and both still run the same code. Math goes through the
overloads in `FlanMath` (`FlanMath::sqrt` etc.), which call `sqrtf` and
the other C float functions for float and the double ones for double, on
the host and the device. `pcg32` gets `next_float()` (24 random bits, one
draw) beside `next_double()`. A function is templated in the phase that
first calls it in float (P3 to P6), not ahead of time, so each change
comes with the code and the check that need it.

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

### P1 audit (2026-12-02)

Every struct the kernels read, by field. "Float" means GpuReal. A field
is made float where it is read in a hot kernel (collisions, the push and
its sub-steps, ionization, the background reads); lookups read once per
birth or landing stay double, since float gains nothing there and each
change is a chance of a mistake.

| Struct (header) | Fields | Precision | Why |
|---|---|---|---|
| `SlotsDevice` (`slots_device.h`) | `t`, `pt`, `x`, `y`, `z` | double | Time and position (see above) |
| | `vx`, `vy`, `vz`, `vX`, `vY`, `vZ` | double | Small kicks; changes are computed in float and added |
| | `weight`, `prompt_by`, `mass` | double | Weight goes into the tallies; `prompt_by` is a time |
| | `coll_ne`, `coll_te`, `coll_ti`, `coll_uX/Y/Z`, `coll_bX/Y/Z`, `coll_q_par_e/i` | float | Background values, read by the collision kernel each sub-step |
| | ints (`zone`, indices, `q`, `state`, ...) | int | |
| `ParticleInitDevice` (`cuda/slots.cuh`) | all | double | Initial state of a slot |
| `BackgroundDevice` (`background_device.h`) | `t_min`, `t_max`, `times` | double | Compared against particle times |
| | `ne`, `te`, `ti`, `bX/Y/Z`, `bmag`, `eX/Y/Z`, `emag`, `uX/Y/Z`, `q_par_i/e` | float | The scattered reads in Boris, collision prep and ionization; half the bytes |
| | `dxdX` ... `dzdZ`, `dXdx` ... `dZdz` | float | Basis vectors, used to convert velocities; relative precision is enough |
| | `chi` | float | A mask, compared with a threshold |
| | `X`, `Y`, `Z`, `grid_*`, `J`, `gij_*` | removed | Never allocated on the device: drop them from the struct in P2 |
| | `phi_sign` | double | A sign |
| `ZonesView` (`zones_hd.h`) | `centers`, `edges`, `z_shift` | double | Grid coordinates, compared against positions |
| `OptionsDevice` (`options_device.h`) | all | double | Read once per kernel; times and starting positions must be double. The minima (`min_ne` ...) are converted where used |
| `OpenADASDevice` (`openadas_device.h`) | `te`, `ne`, `rates` | float | Hot (`ioniz_recomb_kernel`); the kernel already does its probability arithmetic in float |
| Nanbu s-A table (`cuda/nanbu_s_a.cuh`) | `s`, `A` | float | Hot (each collision sub-step); 4993 values each, 7 significant digits in the file anyway |
| `Sheath::Params`, `SheathView` (`sheath_hd.h`) | `params` | float | Read each near-wall sub-step |
| | `lo`, `hi`, `thickness` | double | Distance from the wall comes from positions near a cell edge: with float edges it is off by about 1e-7 m, a percent of a Debye length |
| | `n_R`, `n_Z` | float | Unit normals |
| `StatisticsDevice` (`impurity_stats_device.h`) | all sums | double | atomicAdd tallies |
| `DepositionView`, `SelfView` (`sputtering_hd.h`) | all tallies | double | atomicAdd tallies |
| | `lifetime_edges`, `energy_edges` | double | Read once per landing |
| `SourceView` (`sputtering_hd.h`) | `cdf`, `frame_lo/hi`, `cell_bounds`, `phi_min/max` | double | Sampling a birth over up to 1e5 entries and placing it: positions and times |
| | yield tables, impact samples, `e_sheath`, `ti`, `te`, `energy` | double | Read once per birth; no gain |
| `YieldView` (`sputtering_hd.h`) | `yield`, `reflection` | double | Read once per landing; `reflected` is already float |
| `DiffusionView` (`anom_diffusion_hd.h`) | `f[]` | float | Hot when diffusion is on (interpolated each step) |
| | `D_r`, `D_b` | double | Constants |
| `BoundaryParams` (`boundary_hd.h`) | all | double | Times, buffers and the lcfs are compared against positions; `chi` follows the background's |
| `IonizRecombWarningsDevice` | counters | integer | |

Four things the audit found that change the approach:

1. **SI units leave float's range.** Float holds about 1e-38 to 3e38.
   In `nanbu_s_coeff_cuda` the product `imp_mass * mass_kg` for an
   impurity and an electron is about 1e-55, which is zero in float, and
   `eps0 * mu_ab` for electrons (about 8e-42) is below the smallest
   normal float. The coefficient itself (about 1e21 to 1e23 m^3/s^4) fits.
   It is computed once per particle per launch, outside the sub-step
   loop, so it stays double and is converted to float after. Any other
   formula that multiplies SI constants is kept in double the same way,
   or written with the constants combined into one.
2. **Random numbers that test a small probability stay double.** A
   float uniform from `next_float` (24 bits) has steps of 6e-8, so
   `U < P` is off by up to 6e-8 / P: 6% for P = 1e-6, which ionization
   at small dt reaches. Ionization and recombination, the roulette, the
   reflection test and the CDF picks keep `next_double`. The collision
   draws (Nanbu's U, the angles, the background sample and the skew's
   rejection test) use `next_float`, which takes one 32-bit number
   instead of two. At U = 2^-24 the tail of `-log U` is cut at 16.6, a
   Gaussian at 5.8 sigma, which is negligible.
3. **The velocity is changed by adding.** The Boris rotation and the E
   kick are written as v += dv, with dv computed in float. A velocity
   rotated in float and stored back would lose the double precision
   that the friction kicks are kept in.
4. **The GPU's ionization arithmetic is already float** (ne, te, dt and
   the probabilities in `calc_ioniz_recomb_probs`), and the CPU's is
   double. So the regression cases have passed with float there; P5
   only moves the tables to float.

**P2. Plumbing.** `gpu_real.h`, the CMake option, the math overloads,
`pcg32::next_float`, and dropping the `BackgroundDevice` fields that are
never allocated. Check: with `GpuReal = double` every test passes and a
run gives the same results as `main`.

Done 2026-12-02. `test_gpu_real_cpu` and `test_gpu_real_cuda` check
each `FlanMath` function in float and double on the host and the device,
and `next_float`'s distribution and that it takes one draw. Both builds
pass every test, and a float build configures and passes the new tests.
"The same results" needs a fixed `seed` (the default seeds from the
clock): with one, the short `z10_gpu` case gives identical counts, charge
states and densities on `main` and on this branch, and velocity sums that
differ by about 1e-15 relative, the same as two runs of `main`, since the
order of the GPU's `atomicAdd`s changes from run to run. That is the
standard for "unchanged" in the later phases too.

**P3. Small-angle rewrite.** Nanbu's sampler and the velocity rotation in
terms of 1 - cos χ (-s log U for small s, the A form through `expm1` and
`log1p`), in double first, on CPU and GPU. Check: unit test against the
current form in double, then float against double over s from 1e-6 to
10. Removes cancellation at small s in double too.

Done 2026-12-02. `Collisions::nanbu_one_minus_cos` and
`Collisions::nanbu_velocity_change` in `collisions_hd.h`, templated on
the real type, replace the separate CPU and GPU versions of the sampler
and the rotation, so both run one code. The sampler returns
u = 1 - cos χ; the change uses sin χ = sqrt(u (2 - u)), with no `acos`,
`cos` or `sin` of χ, and is added to the double velocity. In the middle
branch, u = -log(U + (1 - U) e^(-2A)) / A is evaluated as
`-log1p(x) / A` with x = (1 - U) `expm1(-2A)` while x > -1/2, and directly
below that: `log1p` alone loses digits at large angles with large A (x
near -1), and the direct log loses them at small A (argument near 1).
The GPU still runs it in double; P4 switches it to float.

- `test_nanbu_angle_cpu`: the old form's values in double (to its
  rounding, which grows as 1/A); small angles against the inversion in
  long double; float against double to 2e-6 for s from 1e-6 to 10 at all
  U; the mean of u against 1 - e^(-s); and the velocity change keeping
  |g| and turning it by χ, in both precisions. `test_nanbu_angle_cuda`:
  the device against the host in both precisions.
- Both builds pass every test. The collision regression cases (the five
  `reg_friction` and eight `reg_thermal_force` variants, CPU and GPU)
  pass `check_collisions.py`: 52 of 55 checks, with the same 3 expected
  misses as before (no sub-cycling, and the electron thermal force
  against the fluid result).
- In double, results change at the level of rounding only (the old and
  new forms differ by about 1e-16 of cos χ), so P3 is not compared
  against `main` sample by sample.

**P4. Collisions in float.** The collision kernels' arithmetic, the
`coll_*` caches and the s-A table. Check: `reg_friction` and
`reg_thermal_force` `_gpu` variants within their tolerances, and the
drift against the double GPU run within error bars.

Done 2026-12-02, on the laptop GPU (RTX A500). In `nanbu_coll_kernel`
the sub-steps run in `GpuReal`: the background sample (`sample_bkg`,
templated, with `normal_float` and `next_float` for its draws), the
relative velocity, s, A from the table, 1 - cos χ and dv, which is added
to the double velocity. Kept double: `nanbu_s_coeff_cuda` (its SI
products leave float's range, see P1), the skew eps and the unit vector
(once per launch), and `s_coeff * dt_sub`, formed in double so that
s_coeff / g³ can't overflow float for electrons. The `coll_*` caches and
the device s-A table (`nanbu_s_a.cuh`, and its generator) are
`GpuReal`. `collision_prep_kernel` still interpolates in double (P5 moves
the background) and works out the sub-step counts in double.

- Both builds pass every test. `test_collisions_cuda` compares the GPU
  with the CPU particle by particle in double; in float the GPU draws
  other random numbers, so there it compares each particle's velocity
  change as paired differences (mean 0 within 5 standard errors), the
  number of skewed samples exactly and the draws within statistics.
- `reg_friction z10_gpu` and `reg_thermal_force z10_gpu` pass
  `check_collisions.py` in both precisions, and float agrees with double
  within the error bars:

| Case | | Double | Float |
|---|---|---|---|
| `reg_friction z10_gpu` | τ_s (model 7.00 ± 0.38 µs) | 7.17 µs | 7.02 µs |
| | run time | 89 s | 9.0 s |
| `reg_thermal_force z10_gpu` | drift (model -1195 ± 64 m/s) | -1196 m/s | -1197 m/s |
| | run time | 272 s | 9.0 s |

The whole run is 10 to 30 times faster on the laptop GPU, from the
collision kernel alone.

**P5. Background and tables in float.** `BackgroundDevice` fields, the
OpenADAS tables, the yield and impact tables. Check: every `_gpu`
regression variant, the ADAS unit tests, device memory per frame halved.

Done 2026-12-02. Storage only: the `BackgroundDevice` plasma, field and
basis-vector arrays and the OpenADAS tables are `GpuReal`, converted by
`to_device` on the host. The interpolation (`interpolate.cuh`,
`interp_aligned_flat`) reads them into double and still interpolates in
double; whether that arithmetic goes to float is for P6, once the
kernels' own arithmetic is. The OpenADAS lookup is in `GpuReal`
throughout, as its probabilities already were. Left double, against the
P1 table: the wall mask `chi` (3D, read once per step through
`BoundaryParams`, which the CPU shares) and, as the P1 audit found, the
yield and impact tables (read once per birth or landing).
`Background::device_bytes` counts the fields at `GpuReal`'s size, which
`test_gpu_memory_cuda` checks against the measured drop in free memory.

- Both builds pass every test, and the OpenADAS GPU tests pass in float
  with the real rate files. Four GPU-against-CPU tests compared
  interpolated fields to 1e-8 to 1e-12; in float they take a tolerance a
  few float roundings wide (`tests/gpu_real_tolerance.h`), and the
  sheath test still matches the CPU's sub-step counts exactly.
- Every `_gpu` regression variant (24: friction, thermal force, grad-B
  drift, prompt redeposition, self-sputtering, reflection, anomalous
  diffusion, impurity-projectile sputtering) passes its checker in float
  and in double. E.g. prompt redeposition `drop0_gpu`: redeposited
  fraction 0.583 in float, 0.593 in double, Fussmann 0.587 ± 0.024.
- A double run of `bent_gpu` first reported "Using 0 GPU(s)": the GPU
  wasn't visible for a moment (WSL), and the run followed no particles
  but finished normally. `ImpurityTransport` now stops with an error when
  `use_gpu` is on and no GPU can be counted. The rerun passed.

**P6. The rest in float.** Boris rotation and E kick, anomalous
diffusion, the sheath push. Check: `reg_drifts` (a `_gpu` variant for
each drift, not only grad-B), `reg_anom_diffusion`, and
`test_sheath_cuda`'s energy conservation, now to float precision.

Done 2026-12-02.

- **Interpolation.** `trilinear_box` takes its values' type as a
  template parameter (double on the CPU, unchanged), and the GPU's 3D and
  4D interpolations run in `GpuReal`. The offset from the cell's corner is
  taken in double and then rounded, so a float weight is good to float's
  precision of the offset, not of the position. The shifted-metric path
  (`interp_aligned_flat`, HERMES zones with a zShift table) still
  interpolates in double.
- **Boris push.** The fields, the E kicks and the rotation are in
  `GpuReal`; v⁻ and v⁺ are double, and each change is added to them
  (rule 3). Rule 3 alone isn't enough: in float the rotation misses |v|
  by a few roundings each step, the same way every step, so |v| drifts
  (2e-3 over 1e6 steps at ωdt = 0.3) instead of wandering. After the
  rotation, in double, v⁺ gets v⁻'s component along B back and its
  perpendicular part is rescaled to v⁻'s perpendicular speed, to first
  order in the miss. Rescaling all of v would keep |v| but move speed
  from across B to along it, 2e-4 of v∥ over 1e5 steps.
  `UpdateVelocityGPU.UniformFieldKeepsSpeed` checks |v| and v∥ to 1e-10
  over 1e5 steps in both precisions.
- **Sheath field.** `Sheath::field` and `field_at` take the arithmetic's
  type as a template parameter (double by default, for the CPU); the push
  uses `GpuReal`. Finding the element and the distance stays double. The
  sub-step count is found once per step and stays double.
- **Anomalous diffusion.** `DiffusionViewT<T>`: the GPU's copy of the
  twelve fields is `GpuReal`, and the step and its normal draws
  (`std_normal<GpuReal>`) are in it; the displacement is added to the
  double position.
- **Drift variants.** Every `reg_drifts` variant has a `_gpu` version
  (the name followed by `_gpu`).

Results: every test passes in the double, float and CPU builds; the
GPU-against-CPU tests take float tolerances from
`tests/gpu_real_tolerance.h` (the sheath test's sub-step counts still
match exactly, and the diffusion test replays the step on the host in
`GpuReal`, so its draws still match one for one). Every `_gpu`
regression variant (27, with the five drifts) passes its checker in float
and in double. On the laptop GPU, `reg_friction z10_gpu` takes 10 s in
float and 87 s in double, and `reg_thermal_force z10_gpu` 21 s and
142 s; the cases dominated by host work or by the few GPU-heavy steps of
sputtering change little. One float run of `reg_prompt_redep drop0_gpu`
took 30 min, all of it waiting on the GPU; six reruns took 16 to 18 s
(double: 22 s), so it looks like a stall of the GPU under WSL, as with
the run that saw no GPU in P5. P7's timing runs should repeat each case
to catch another.

**P7. Measure and choose.** P0's cases again on both GPUs. If the float
build passes every regression case, float is kept: the consumer-GPU gain
alone is worth it, even if the A100's is small. Otherwise double is.
Then the CMake option and the other path are removed.

Done 2026-12-03: float is kept.

**FP64 left after P6.** Nsight Compute on the float build (laptop) found
the time-taking kernels still limited by FP64 instructions, which on a
consumer GPU include conversions between float and double (F2F) and
double compares:

- In `nanbu_coll_kernel`'s sub-steps, g = v - v_bkg was taken in double
  and dv added to the double velocity: a DADD and F2F per component per
  sub-step. The velocity is now a `RealPair` (`gpu_real.h`) through the
  sub-steps: float hi + lo, added to by Knuth's two-sum, which keeps
  about 48 bits with FP32 instructions only, and turned back into double
  once per step. This cut the electron launch's F2F from 1.0M to 0.22M
  and its DADD from 453k to 9k. `GpuReal.RealPairSum` checks 1e6
  additions against a double sum to 1e-6.
- `normal_float` kept its spare in pcg32's double `spare`; it has its own
  float `spare_f` now.
- In the Boris push, q/m, the direction of B for the v∥ restore, and
  the 4D time weight were double divisions (long DFMA sequences); they
  are in float. `substep_kernel`'s DFMA fell from 3.2M to 0.8M per
  launch.

What's left in `substep_kernel` is positions' arithmetic in double: the
offsets from the cell corners, the bounds checks, the cell searches and
the sheath distance (about 0.8M DFMA, 0.9M DSETP, 1.5M F2F per launch).

**Laptop timings.** P0's three cases, 2e4 particles, 1000 steps, three
runs each, the two precisions interleaved. The laptop GPU throttles when
hot (to 570 MHz from 2100 at 88 C, where a double run took three times as
long), so each run waits for the GPU to cool below 65 C, and its start
and end temperature and clock are logged; these ran at about 1950 MHz.

| Case | Double | Float | Speedup |
|---|---|---|---|
| `z10_gpu` (collisions) | 33.6 s | 4.2 s | 8.0× |
| `brooks_a5_gpu` (sheath sub-steps) | 15.5 s | 5.2 s | 3.0× |
| Gkeyll (collisions, ionization) | 16.4 s | 5.5 s | 3.0× |

Main-loop times, mean of three. The float runs vary more (4.0 to 6.0 s
for the last two), the double ones by a few percent.

**A100, first job.** The job ran the double build for both: it picked the
float build with `LD_LIBRARY_PATH`, but the cases on Perlmutter are
linked with an RPATH to the installed library, which is searched first.
Every "float" run matched its double one to 2%, its background used as
much memory as double's, and its kernel profiles matched P0's double
ones. Flan's banner now prints `GPU Precision`, and the job loads the
float build with `LD_PRELOAD` and checks the banner of both builds before
timing anything.

**A100, second job** (3046a44; one A100-SXM4-40GB, 1000 steps, mean of
three runs, every banner checked):

| Case | Particles | Double | Float | Speedup |
|---|---|---|---|---|
| `z10_gpu` | 2e4 | 1.15 s | 0.98 s | 1.18× |
| `brooks_a5_gpu` | 2e4 | 3.45 s | 2.92 s | 1.18× |
| Gkeyll | 2e4 | 1.18 s | 0.93 s | 1.27× |
| `z10_gpu` | 2e5 | 5.62 s | 5.79 s | 0.97× |
| `brooks_a5_gpu` | 2e5 | 7.71 s | 6.14 s | 1.26× |
| Gkeyll | 2e5 | 3.33 s | 2.87 s | 1.16× |

On the A100, where FP64 runs at half the FP32 rate, the gain is small, as
P0 expected. The one loss, `z10_gpu` at 2e5, was in `nanbu_coll_kernel`:
its FP64 pipe was down to 0.2%, but its SM to 21% and its memory system
at 65% with no DRAM traffic. The slot's generator was used through
`rngs_d[i]`, so every draw read and wrote its state through the cache;
in double the FP64 work hid that. The kernel now copies the generator in
before the sub-steps and writes it back after. On the laptop that took
the kernel's memory load from 65% to 5% (SM now 70%, FP32-bound) and
`z10_gpu` in float from 4.2 s to 1.6 s, against 33.6 s in double. The
full regression cases on the laptop: `reg_friction z10_gpu` 3.3 s in
float and 34 s in double, `reg_thermal_force z10_gpu` 4.2 s and 104 s,
both passing their checks in both.

**The choice.** Float passes every regression case and every test, so
by the rule above it is kept. It is 3× to 21× faster on the laptop GPU
and 1.2× to 1.3× faster on the A100 in five of the six cases there (the
sixth, a 3% loss before the generator fix, is the case that fix
addresses; the A100 wasn't rerun after it). `GpuReal` is `float`, and
the `FLAN_GPU_REAL` option, the double path in the tests (the exact
GPU-against-CPU comparisons, `tests/gpu_real_tolerance.h`) and the
banner's `GPU Precision` line are removed.

**P8. Docs.** What is float and why, in
[Code Structure](code-structure.md); Doxygen comments on each field kept
double saying why.

Done 2026-12-03. Code Structure has a section "Precision on the GPU":
what is float and what stays double and why, the Boris and collision
special cases, and notes for writing GPU code (FP64 and conversions in
loops, divisions in float, a local generator in draw-heavy kernels,
finding the limit with Nsight Compute). Its CPU-against-GPU paragraph and
the checklist for features that run on both now say the two agree
statistically. Doxygen notes say why the double fields stay double:
`BackgroundDevice`'s times, `phi_sign` and `chi`, `SlotsDevice`'s state,
`StatisticsDevice`'s sums and `YieldView`. `BackgroundDevice`'s tangent
basis fields, never allocated on the GPU, were removed. Running Flan
says the GPU works in single precision.

**P9. Remove `BkgFPType`.** Replace every `BkgFPType` with `double` (about
950 uses in some 30 files: the background and statistics classes, the
readers, `save_results.cpp`, the tests) and delete the alias from
`flan_types.h`. `mpi_type<T>` stays, since `Utilities` uses it for other
types. A change of names only, so it comes last, after the precision
work, to keep it out of the diffs that change results. Check: both
builds and every test, and a fixed-seed run unchanged against P8.

Done 2026-12-03. Every `BkgFPType` is `double` and the alias is gone from
`flan_types.h`. The Gkeyll reader returns the doubles it reads instead of
copying them into a `BkgFPType` vector. Both builds pass every test. With
`seed = 1`, `z10_gpu` and the Gkeyll case give the same output with the
P8 and P9 libraries: 126 of 132 and 145 of 152 variables identical, the
rest within 1.3e-15 relative (the order of the GPU's `atomicAdd`s).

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
