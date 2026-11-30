# Wall Reflection Plan

Status: decisions accepted (2026-11-30), decision 3 revised and notes
A to C added on review of the code. R0 to R6 done (2026-11-30); the merge to `main` waits for review. Branch
`reflection`. The "Later" item of the
[Sheath and Self-Sputtering Plan](sheath-plan.md).

## Why

At the moment an impurity that lands on a wall element either sticks or,
with self-sputtering, carries on as one of the atoms it sputtered (see
[Self-sputtering](../physics/sputtering.md#self-sputtering)). No impurity
is reflected. For tungsten on tungsten that leaves out a large share of
what comes off the wall. RustBCA (3.0.0, the version the yield tables use,
4000 ions per point) gives:

| E (eV) | Angle from normal | R_N | R_E | Mean E_r / E | Y (`W_on_W.h5`) |
|---|---|---|---|---|---|
| 50 | 70° | 0.025 | 0.006 | 0.26 | 0.010 |
| 100 | 45° | 0.026 | 0.004 | 0.15 | 0.056 |
| 100 | 70° | 0.17 | 0.053 | 0.31 | 0.105 |
| 100 | 85° | 0.31 | 0.10 | 0.33 | 0.115 |
| 300 | 0° | 0.007 | 0.0002 | 0.03 | 0.307 |
| 300 | 70° | 0.51 | 0.18 | 0.36 | 0.759 |
| 300 | 85° | 0.78 | 0.39 | 0.50 | 0.491 |
| 1000 | 70° | 0.56 | 0.23 | 0.40 | 2.22 |

R_N is the share of incident atoms reflected and R_E the share of their
energy carried off. Below about 50 eV nothing is reflected, but at the
oblique angles ions hit at after the sheath, from about 100 eV, R_N is
as large as the self-sputtering yield. And a reflected atom keeps a
large part of its energy (a third or more), where a sputtered one leaves
with a few eV. So it goes much farther into the plasma before it
ionizes, which should lower prompt redeposition and raise net erosion.

### What the reflected atoms look like

From RustBCA's `compound_bca_list_py` (its `incident` flag tells the
reflected projectiles from the sputtered target atoms, even for W on W),
20000 ions at 300 eV and 70°, the 10th, 50th and 90th percentiles of the
reflected atoms:

- energy, as a share of the impact energy: 0.09, 0.36, 0.65;
- angle from the normal: 45°, 67°, 81° (mirror reflection would be 70°);
- azimuth about the normal, from the incidence direction: -42°, 0°,
  +41°, so mostly forward;
- energy and angle are correlated (0.58): the fast ones leave close to
  the mirror direction.

So neither mirror reflection with the mean energy nor a cosine
distribution describes them, and the energy and direction have to be
sampled together.

Two notes on the RustBCA calls for R1:

- `compound_bca_list_py` takes its arguments as (energies, ux, uy, uz,
  ...), not in the order its docstring's first line gives.
- A reflected atom is a row with `incident` true, ux < 0 (moving out)
  and E > 0. Rows with ux < 0 and E = 0 are projectiles that stopped;
  counting them gives R_N = 0.72 instead of 0.51 at 300 eV and 70°.
  With the filter it matches `reflection_coefficient` (0.513, R_E 0.188
  against 0.184).

## Approach

### Data

For each (energy, angle) point of the impurity-on-wall table, RustBCA
gives R_N, R_E, and a list of reflected atoms with their energy share,
angle from the normal and azimuth. These go into the same HDF5 file as
the yields (`W_on_W.h5`), as new datasets made by `rustbca_yields.py`:

| Dataset | Shape | Contents |
|---|---|---|
| `/reflection` | (nE, nA) | R_N |
| `/reflection_energy` | (nE, nA) | R_E |
| `/reflection_err` | (nE, nA) | Counting error of R_N |
| `/reflected` | (nE, nA, nR, 3) | Up to nR reflected atoms per point: E_r / E, cos of the angle from the normal, azimuth from the incidence direction |
| `/num_reflected` | (nE, nA) | How many of the nR are filled |

nR around 256 keeps the file a few MB (decision 2). Points with R_N = 0
have no atoms.

### What a landing does

Where the shared `rebirth` (`sputtering_hd.h`, CPU and GPU) now works out
the yield Y, it also looks up R_N, bilinear in log E and angle like the
yield. A particle of weight w that lands then stands for w R_N reflected
atoms and w Y sputtered ones. It still carries on as one particle (the
slots don't grow mid-run, as for self-sputtering):

1. Tallies: w lands on the element; w R_N is reflected off it, and only
   w (1 − R_N) sticks (redeposited); w Y is self-sputtered. The
   deposition tallies are added at full weight before `rebirth` runs, so
   `rebirth` takes w R_N back off `redeposited` and `prompt` (note A).
2. It carries on with weight w (R_N + Y), as a reflected atom with
   probability R_N / (R_N + Y) and as a sputtered one otherwise (decision
   4). Roulette as now, on w (R_N + Y).
3. A reflected atom starts as a neutral where it hit, a thousandth of a
   cell into the plasma, like a sputtered one. Its energy and direction
   come from one atom of the table's list, picked at random. Between grid
   points the point itself is picked at random with the bilinear weight
   times its R_N, so the reflected atoms are the bilinear mix of
   R_N times the distribution (decision 3). The
   direction is built from the element's normal and the impact
   direction's part along the wall, which sets azimuth 0; at normal
   incidence the azimuth is uniform.
4. Its generation stays the same (it wasn't sputtered); a new per-slot
   count of reflections goes up by one, and a run stops, as for an
   avalanche, if a particle reaches `sput_reflect_max` (decision 5).

The impact energy and angle are the ones self-sputtering already works
out (`self_impact`): from the velocity with the sheath on, plus Z times
the floating drop along the normal with it off.

### Where it can run

Like self-sputtering, reflection needs the wall elements of the sputtered
source, so it needs `imp_source_opt = "sputter"`. It doesn't need
`sput_self`: with self-sputtering off, Y is taken as 0 in the split
above. The table comes from `sput_self_table_file` in both cases (option
names in decision 7). The self-sputtering object (`SelfSource`) is then
built when either option is on (note B).

## Phases

**R0. Check the data and the design.**

- R_N and R_E for W on W against published BCA values (Eckstein, IPP
  9/132, and SDTrimSP data if a copy is available), at the table's grid.
  Note where BCA is known to be weak (low energies, near the threshold).
- RustBCA's reproducibility for the list call (seeding), as
  `rustbca_yields.py` handles for `sputtering_yield`.
- How many reflected atoms per point (nR) the distributions need: compare
  the energy and angle percentiles from nR = 64, 256 and 1024 against
  20000.
- Check that bilinear mixing of neighbouring points is close enough to a
  direct RustBCA run between grid points, at a few points where R_N
  changes fast (grazing, near threshold).
- Confirm that the wall elements, and so reflection, exist only with
  `imp_source_opt = "sputter"`.
- Record the results here; settle decisions 2 to 5.

### R0 results (2026-11-30)

RustBCA 3.0.0 through `compound_bca_list_py`, with the materials and
seed of `W_on_W.h5`. The check scripts were throw-away; what they found:

- **Seeding.** The list call reads `LIBRUSTBCA_SEED` like
  `sputtering_yield`: the same seed gives identical output, a run of 2N
  ions starts with the N-ion run's reflected atoms in the same order,
  and another seed differs. So a point comes out the same in every
  table, and a pilot run can be extended, as for the yields. R_N from
  the list (reflected = `incident`, ux < 0, E > 0) agrees with
  `reflection_coefficient` within counting error (0.515 against 0.522
  at 300 eV, 70°; 0.174 against 0.172 at 100 eV, 70°, 4000 ions each).
- **Published values.** Against Eckstein's TRIM.SP tables for W on W
  (IPP 9/117, 1998: Kr-C potential, E_s = 8.68 eV, equipartition of
  Lindhard-Scharff and Oen-Robinson stopping; 16 energies from 20 eV to
  1 keV, angles 0° to 85°), with RustBCA run at the same points (4000 to
  2×10^5 ions):

  | E (eV) | R_N, RustBCA / TRIM.SP, 45° to 85° | At 0° |
  |---|---|---|
  | 1000 | 0.92 to 1.01 | 0.91 |
  | 500 | 0.87 to 0.92 | 0.72 |
  | 300 | 0.78 to 0.84 | 0.44 |
  | 200 | 0.63 to 0.75 | 0.17 |
  | 100 | 0.30 to 0.49 | (both < 0.001) |
  | 50 | 0.04 to 0.26 | (both 0) |

  So above 300 eV the two agree within about 20% (10% at 1 keV), and
  below 200 eV RustBCA reflects much less: by 2 to 3 at 100 eV, and its
  onset is at about 35 eV at grazing against 20 to 25 eV for TRIM.SP.
  The mean energy of the reflected atoms (R_E / R_N) is lower in RustBCA
  too, by 10 to 30% at oblique angles (0.33 against 0.42 to 0.48 at
  100 eV, 75° to 85°). E_s of 8.68 instead of 8.79 eV changes RustBCA's
  R_N by under 10%.

  The difference isn't specific to reflection: RustBCA's yields in
  `W_on_W.h5` are also below TRIM.SP's near threshold (0.07 to 0.4 times
  at 50 eV, 0.55 to 0.9 at 100 eV) and above them at grazing angles from
  200 eV (up to 2 times at 85°). The balance of reflection against
  sputtering, which sets decision 4's split, shifts the same way: R_N / Y
  at 100 eV, 75° is 1.8 in RustBCA against 3.1 in TRIM.SP; R_N passes Y
  at about 60° against 55° at 100 eV (IPP 9/54 also gives 55°).

  IPP 9/54 (1985, TRIM.SP) agrees qualitatively with both: R_N at normal
  incidence of order 1% with a reflected mean energy of a few percent of
  E_0, reflection passing sputtering at about 55° (100 eV) and 80°
  (1 keV), and reflection dominant at grazing incidence. It notes that
  non-local electronic loss above the surface lowers R_N by about 25%,
  and that BCA neglects spikes, which may matter for W. With no
  experiment to decide between the two codes for W self-reflection, the
  factor of 2 to 3 below 100 eV is the model uncertainty to state in the
  docs. The cause wasn't found: RustBCA's model options can't be set
  through its Python calls, and there's no RustBCA source or Rust
  toolchain on the system to try them.
- **Where reflection matters (RustBCA).** A pass over the table's whole grid
  (2000 ions per point): nothing is reflected below 40 eV; it starts at
  about 40 eV at grazing and 50 eV at 45°. **R_N is larger than Y at
  oblique angles below a few hundred eV** (at 94 eV, 0.15 against 0.11
  at 70° and 0.29 against 0.11 at 87°; at 316 eV it passes Y from about
  75°), and R_N + Y passes 1 from about 300 eV at 60° and over. At normal
  incidence R_N stays below 0.05. The table's fine energies (5% apart
  from 17 to 67 eV) also cover reflection's onset.
- **nR (decision 2).** Percentiles and KS distances of the first nR
  atoms against about 20000, at eight points from 50 eV to 3 keV and 0°
  to 85°. The errors are counting errors, KS about 0.85 / sqrt(nR) at
  every point; the mean E_r / E is off by about 4% (rms) at nR = 256 and
  2% at 1024, the median polar angle by 1.5° and 0.6°. nR = 256: the
  per-point errors are random, so they average out over the many points
  a run's landings use, and they're well below BCA's own uncertainty at
  these energies. Stored as float32, 1320 points × 256 × 3 is 4 MB
  before compression (the tables are now 47 kB each). `--n-reflected`
  lets a table store more.
- **Mixing (decision 3, revised).** Six points between grid points
  where R_N changes fast (100 eV 62.5°, 300 eV 82.5°, 86.6 eV 70°,
  72.9 eV 77.5°, 290 eV 2.5°, 50.8 eV 87.5°), each against a direct run
  of about 20000 reflected atoms: bilinear R_N within 2% of the direct
  run's (within 2 sigma), and the R_N-weighted mixture's distributions
  within KS 0.008 to 0.016, the sampling noise (0.045 at 2.5°, where
  the direct run had only 1400 atoms). Weighting by the bilinear weight
  alone was slightly worse where R_N varies across the cell (KS 0.016 to
  0.020).
- **Energy-angle correlation.** corr(E_r / E, cos θ_r) from -0.2 (0°)
  to -0.8 (3 keV, 85°), -0.58 at 300 eV 70°: the fast atoms leave
  close to the mirror direction. A list of atoms keeps this; separate
  marginals wouldn't.
- **Where it can run.** In `flan.cpp` the elements, their plasma cells
  and the sheath drops exist only on the sputtered `Source`, built with
  `imp_source_opt = "sputter"`, and `SelfSource` needs it. Confirmed.
- **Cost of the tables (for R1).** Seconds per ion from 1e-5 to 4e-3
  depending on the point. With the yields' settings (about 2000
  reflected atoms per point, 10^4 to 2×10^6 ions), about 1.4×10^8 ions
  and 6 core-hours, so `rustbca_yields.py` runs points in parallel
  (`--procs`) for R1. The 2000 atoms give R_N a counting error of about
  2%, as for Y, and the first nR of them are stored.

Decisions 2 to 5 settled: nR = 256 (float32); mixing weighted by R_N as
revised; the split of decision 4 unchanged (it matters, since R_N > Y
over much of the range that W ions hit at); `sput_reflect_max` = 1000.

**R1. Tables.**

- `rustbca_yields.py --reflection`: R_N, R_E and the reflected atoms per
  point, added to a table (re-using its yields) or made with them. Root
  attributes record the settings, as for the yields. Per point: a pilot
  run, then enough ions for about `--target-counts` reflected atoms
  (10^4 to 2×10^6, as for the yields), the first `--n-reflected` (256)
  of them stored as float32. Once an angle reflects nothing, lower
  energies at that angle are set to 0 without running them. Points run
  in parallel (`--procs`), since a table is about 6 core-hours.
- Regenerate `data/sputtering/W_on_W.h5` with reflection; the yields must
  come out the same.
- C++: the table reader (`YieldTable` or a `ReflectionTable` beside it)
  reads the new datasets if present, and says so if reflection is on and
  they're missing. A flat view for the shared code.
- Tests (`*_cpu`): lookups against hand values; sampling from a made-up
  table reproduces its stored atoms; point picking gives the bilinear
  weights times R_N, and never a point with R_N = 0.
- Python check: the regenerated table's R_N at a few points against
  `reflection_coefficient`.

### R1 results (2026-11-30)

- **Chunks instead of a pilot run.** `compound_bca_list_py` returns
  every particle it followed, so one call of up to 2×10^6 ions could
  need gigabytes per worker. Each point is run in chunks of `n_min`
  ions, chunk k seeded `seed` × 10^6 + k, until `target_counts`
  reflected atoms have been counted or `n_max` ions run. A fresh run
  reproduces a table bit for bit, and `--reuse` copies reflection points
  as well as yields. Reused tables' RustBCA version, commit and date are
  kept as `reused_*` attributes (there's no RustBCA clone here, so the
  run's own `rustbca_commit` is "unknown").
- **The table.** `data/sputtering/W_on_W.h5` regenerated with
  `--reflection --reuse` on a shared CPU node (20 CPUs): 68 minutes,
  11 CPU-hours. Every yield dataset, the grid and the materials are
  identical to the old table. 827 of 1320 points reflect; 97 of them
  (normal incidence, low energy) store fewer than 256 atoms. R_N is
  below 2×10^-5 under 30 eV. The file is 2.1 MB (47 kB before).
- **Check against `reflection_coefficient`** (40000 ions) at seven
  points from 52 eV to 10 keV and 0° to 89°: R_N and R_E agree within
  counting error (largest 2.5 sigma, 0.179 against 0.170 at 1059 eV,
  45°). R_E agrees with R_N times the stored atoms' mean energy share
  (median ratio 0.998).
- **C++.** `YieldTable` reads the reflection if the file has
  `/reflection`, and stops on missing or inconsistent datasets
  (shapes, counts, R_N > 0 without atoms or the reverse, atoms that
  aren't reflected ones). `YieldView` carries it; `bilinear_cell` and
  `interpolate` are shared by `get_yield` and the new `get_reflection`;
  `sample_reflected` picks the point by bilinear weight times R_N, then
  an atom. `Hdf5::read_dataset` reads floats. Until R3 the GPU copy of
  the view leaves the reflection out (null pointers).
- **Tests** (`test_sputtering_cpu`): reading and interpolating R_N,
  every stored atom returned at the grid points, point picking against
  the expected weights (to 2 / 10^5, never a point with R_N = 0), bad
  tables, and the repository's W on W table. CPU and GPU suites pass
  except `MPITest` (needs `srun`).
- **Nothing else changed.** `get_yield` now goes through the shared
  bilinear helper; against the old code it gives the same bits at 10^6
  random points of the W on W table (same compiler and flags as
  `build_cpu`). `reg_self_sputter` (y05, y125, w_te20, w_te50 and the
  `_gpu` variants) passes `check_self_sputter.py`.

**R2. Reflection on the CPU.**

- Options (`sput_reflect`, `sput_reflect_max`), through every file in
  "Adding an input option" (`code-structure.md`), documented in
  `input-options.md`.
- `SelfSource` built when `sput_self` or `sput_reflect` is on, with Y = 0
  when `sput_self` is off (note B); the start-up message says which.
- The shared `rebirth` does the split, the tallies and the reflected
  atom, drawing the new random numbers only with reflection on (note C;
  its comment lists the order). It takes w R_N back off `redeposited[e]`
  and, for a prompt return, `prompt[e]`, so the deposition adders return
  the prompt flag (note A). `check_bounds_cpu` sets the slot: charge 0,
  reflection count + 1, generation unchanged, time since birth and
  prompt window reset as for a sputtered atom (prompt redeposition is
  measured from when it last left the wall).
- `Slots` gets the per-slot reflection count (int, zeroed at birth).
- Tallies and output: `reflected` per element, `reflected_total`,
  `reflected_mean_R`, mean reflected energy and angle, a `fates_reflected`
  count, and `redeposited` counting only what sticks, so `net_erosion`
  stays source plus self-sputtered minus redeposited. A summary line at
  the end of the run.
- Tests: the split and tallies for one landing with fixed numbers;
  reflection on with `sput_self` off; with `sput_reflect = "off"` every
  output is bit-identical to now (an existing case's output file,
  compared before and after).
- Regression: the existing self-sputtering and drift cases still pass.

### R2 results (2026-11-30)

- **Done as planned**, with these details:
    - `SelfSource` has self-sputtering on unless `sput_reflect` is on
      without `sput_self`. A `SelfSource` built only for self-sputtering
      (as the existing tests and the GPU tests do) needn't set
      `sput_self`.
    - `rebirth` decides prompt with a shared `is_prompt`, the same test
      the deposition tallies use. The deposition adders didn't have to
      return the flag.
    - `SelfSource` gets the deposition tallies through
      `Deposition::set_self`. With reflection on, `view()` stops the run
      if they aren't set.
    - With reflection on, `flan.cpp` and `SelfSource::to_device` stop
      the run if `use_gpu` is on, until R3.
    - Reflection's output (`reflected`, the `reflected_*` attributes,
      `fates_reflected`) is written only with reflection on, so a run
      without it has the same file as before plus the two input options.
- **Tests.** Four new ones in `test_sputtering_cpu`:
    - `ReflectRebirth`: the split, within 4σ over 6000 landings, and
      every tally, including `redeposited` and `prompt` taken back off.
      Each reflected atom's energy and direction matches one of the
      table's two stored atoms.
    - `ReflectOnly`: with `sput_self` off, every landing reflects and the
      generation doesn't change. `sput_reflect_max` sets reflect_limit.
    - `ReflectBoundary`: the slot after `check_bounds_cpu`, and the fate
      count.
    - `ReflectChecks`: a table without reflection, and no deposition
      tallies.
  
  `ctest` passes in `build_cpu` and `build_gpu`, except `MPITest`, which
  needs `srun`.
- **Bit-identical with reflection off.** I built the R1 commit (30d8dec)
  and this one and ran `reg_self_sputter` y125 and w_te50 with each, at
  one thread with a fixed seed. The case now takes `FLAN_SEED`; by
  default the seed comes from the clock. Every output variable and
  result attribute is the same bit for bit. The only differences are the
  two new input options and the table paths.
- **Regression.** These all pass:
    - `reg_self_sputter` (y05, y125, w_te20, w_te50) through
      `check_self_sputter.py`.
    - Its `_gpu` variants, since the kernel's call changed.
    - `reg_drifts`, all six variants, 24 of 24 checks.

**R3. GPU.**

- The table to the device with the self-sputtering view, the per-slot
  reflection count (on the live-slot list and in the G8 memory check),
  the tallies with `atomicAdd`. The same random-number order as the CPU
  (`rebirth`'s comment lists it).
- Tests (`*_cuda`): the GPU rebirth gives the CPU's for the same
  generator state.

### R3 results (2026-11-30)

- **Done as planned.**
    - `SelfSource::to_device` takes that GPU's deposition tallies. With
      reflection on, it copies the table's reflection and points the
      view's `redeposited` and `prompt` at those tallies.
    - `SlotsDevice` has the per-slot reflection count. It's zeroed at
      birth and copied both ways like the generation.
    - The kernel updates the slot and the fate count as
      `check_bounds_cpu` does.
    - The avalanche flag is now a set of bits, `SelfFlag`: one bit for
      the avalanche and one for the reflection limit. The kernel sets
      them with `atomicOr`.
    - The GPU stops the run with the same message as the CPU, now in
      `Boundary::reflect_limit_error`.
    - The refusals added in R2 are gone.
- **Nothing else needed.** The live-slot list holds slot indices, so it
  needs no change. The memory check's 384 bytes a slot still covers one
  more int, and the reflection table is about 2 MB.
- **Tests (`test_self_sputter_cuda`).**
    - The HERMES-target and SOLEDGE3X wall-cell comparisons with the CPU
      now also run with reflection and self-sputtering on. They compare
      each slot's reflection count, the reflected tallies, `prompt` and
      the reflected fate count, with the same tolerances as before.
    - With these seeds, 39 and 23 particles carry on as reflected atoms.
    - A new `ReflectLimitFlag` checks that the flag is raised only at
      `sput_reflect_max`, and never the avalanche flag.
  
  `ctest` passes in both trees, except `MPITest`.
- **Regression.** `reg_self_sputter`'s `_gpu` variants pass
  `check_self_sputter.py`. Whole runs with reflection on the GPU are
  checked in R4 with the `_gpu` variants of `reg_reflection`.
- **Note.** Run a test binary by hand with `OMP_NUM_THREADS` set, as
  `ctest` does. Otherwise the CPU half of these tests starts a thread
  per core of a shared login node for each one-slot boundary call, and
  takes many minutes instead of a second.

**R4. Regression case.**

- `reg_reflection` on the slab wall, set by `slab_*` options, with
  constant-R tables made by a helper (as `make_self_tables.py` does for
  the yields): R_N fixed, every reflected atom with the same energy share
  and a fixed direction, Y = 0 or a constant.
- `check_reflection.py`: bookkeeping (reflected weight R_0 times landed,
  exactly or binomially with roulette, as `check_self_sputter.py`); the
  chain sum, total landed against the first landings over (1 − f_r R_0)
  with f_r the measured return fraction of reflected atoms; the reflected
  atoms' start energies and directions against the table; with Y > 0,
  the split between reflected and sputtered against R_0 : Y_0.
- A RustBCA-table variant printed, not checked: mean R_N and reflected
  energy, the change in prompt redeposition and net erosion against the
  same case without reflection.
- `_gpu` variants of each, through the same checker.

### R4 results (2026-11-30)

- **New tallies.** The checks need the weight by reflection count, as
  `check_self_sputter.py` uses the generations, so the output gained
  them:
    - `reflection_weight`: the weight carried on as atoms reflected k
      times.
    - `reflection_landed`: the weight landing from atoms reflected k
      times.
  
  They're on the CPU and the GPU, written only with reflection on, and
  covered by the unit tests and the GPU comparison.
- **Changed behaviour: a sputtered atom's reflection count goes back to
  0.** It's a new atom. In R2 and R3 it kept the count of the particle
  that landed, which mixed the reflection counts of different atoms and
  made `sput_reflect_max` count across atoms.
- **Case and checker.** `reg_reflection`, `make_reflection_tables.py` and
  `check_reflection.py` are as planned. The constant table has R0 =
  0.5 and Y0 = 0.3, and every reflected atom leaves with half the impact
  energy at cos 0.8. The variants:
    - `r05`: reflection alone.
    - `r05_y03`: with self-sputtering.
    - `w_te20` and `w_te50` with their `_noref` twins.
    - The `_gpu` variants of each.
  
  Each takes under a minute.
- **Results.** Every check passes on the CPU and the GPU.
    - `r05`: the bookkeeping per reflection count is exact (worst 0.46
      of the binomial tolerance where roulette plays). The tallies agree
      to 2e-13.
    - The chain: T_r/S is 0.397 on the CPU and 0.401 on the GPU, against
      the predicted 0.397 and 0.401. f_0 is 0.59, f_r 0.52 to 0.53: the
      reflected atoms are faster, so fewer are back by `imp_max_time`.
    - `r05_y03`: 16445 of 26172 particles were reflected against an
      expected 16358 ± 78 (CPU), and 16147 of 25834 against 16146 (GPU).
    - The reflected atoms' mean angle matches acos(C0) to 1e-9 degrees.
      Their mean energy is within 0.1% of S0 times the mean impact
      energy.
    - RustBCA, printed only: the mean R_N is 0.001 at Te = 20 eV and
      0.005 at 50 eV. The W lands near the normal at 60 to 120 eV, where
      R_N is small. The reflected atoms leave at about 0.3 of the impact
      energy, about 60 degrees from the normal. Net erosion changes by 1
      to 2%, within the scatter between runs.
- **Still passing.** `reg_self_sputter` (y05, y125 and their `_gpu`
  variants). `ctest` in both trees, except `MPITest` (needs `srun`) and
  sometimes `LiveSlotsCUDATest` (below).
- **Found: `LiveSlotsCUDATest` fails intermittently.** It isn't caused
  by reflection: `main` fails it too, in 5 of 8 runs interleaved with
  the branch's 3 of 8. It fails more often when the node is busy.
    - Positions and velocities differ in the same 1103 slots between the
      runs with and without the live-slot list.
    - `compute-sanitizer` initcheck and memcheck report no
      uninitialized read or out-of-bounds access, even in a failing run,
      so it's timing-dependent.
  
  It belongs to the live-slot work, not this plan. It needs its own
  look.
    - *Resolved later, on branch `live-slots-flaky`.* The test never set
      the impurity mass, and `Slots` left it uninitialized, so it was
      whatever was in memory. When that was 0, the push and collisions
      gave NaN in every live slot of both runs, and NaN != NaN counted
      as a difference. The live-slot list was never at fault, and runs
      were not affected: they always set the mass. `Slots` now starts
      the mass and Z at 0, the test sets them from the options, and it
      checks that the live slots are finite and compares the runs bit
      for bit.

**R5. End-to-end runs.**

- HERMES and SOLEDGE3X example cases with and without reflection, on the
  GPU: net erosion, prompt redeposition, the reflected share, and the run
  time. Record here.

### R5 results (2026-11-30)

- **Setup.** The GPU plan's scratch end-to-end driver (not in the
  repository), with reflection switched on by an environment variable.
    - HERMES (TCV-X21 R1_rev, last 20 snapshots, 160 000 W) with the
      sputtered source, the `"borodkina"` sheath, self-sputtering and the
      thermal force.
    - SOLEDGE3X (DIII-D wall cells, 40 000 W) with the same but no
      thermal force.
    - Each with and without reflection, two seeds, on one compute node's
      4 GPUs (job 62318283).
    - One HERMES pair (4000 W) on the CPU.
- **Results.** Rates are over the D+ source. "Prompt" is the prompt
  redeposited rate. "Net erosion" is `net_erosion_self` summed over the
  elements.

  | Case | Mean R_N | Reflected | Prompt | Net erosion | Self-sputtered | Reflected atoms leave with |
  |---|---|---|---|---|---|---|
  | HERMES, without | | | 0.6909 | 0.3250, 0.3249 | 0.0186, 0.0185 | |
  | HERMES, with | 0.00157 | 0.00109 | 0.6917 | 0.3254, 0.3252 | 0.0186 | 24 eV, 60 degrees |
  | SOLEDGE3X, without | | | 1.0053 | 0.0006, 0.0007 | 0.0060, 0.0061 | |
  | SOLEDGE3X, with | 0.00032 | 0.00032 | 1.0056 | 0.0007, 0.0008 | 0.0060, 0.0062 | 34 to 40 eV, 61 to 63 degrees |

    - The W lands at 60 to 80 eV, about 20 degrees from the normal,
      where RustBCA's R_N is a few tenths of a percent. Reflection
      changes net erosion and prompt redeposition by about 0.1%, within
      a few times the scatter between seeds.
    - The CPU pair agrees with the GPU: mean R_N 0.00158 and reflected
      rate 0.00110. Its reflected atoms' mean energy, 17 eV, comes from
      about 25 reflected particles.
    - Reflection matters more where W lands at grazing incidence or with
      a few hundred eV (R0's table). The slab cases show the machinery
      at large R.
- **Run time.** HERMES's "Following impurities" went from 27.6 s to
  35.2 and 35.4 s with reflection, on both seeds. SOLEDGE3X was 13 to
  15 s either way.
    - The cost per step is the same: Boris 7.0 µs a call with and
      without, collisions 7.6 and 7.7, filling slots 32.8. There are 18%
      more steps (239 441 against 202 526 over the 4 GPUs).
    - A reflected atom's clock starts again when it leaves the wall, as a
      self-sputtered atom's does, so the last reflections keep the run
      going for part of another `imp_max_time`. About 980 particles carry
      on as reflected atoms, against 18 000 self-sputtered.
    - A run whose length is set by its slowest chains gets longer with
      either. Its cost per particle-step doesn't.

**R6. Docs and merge.**

- `sputtering.md`: a Reflection section (the data, what a landing does,
  output), "Making a new table", and Limitations (no reflection removed;
  BCA at low energy, with R0's comparison to TRIM.SP as the
  uncertainty; reflected atoms always neutral), and in Output the note that
  `generation_landed` counts landings and that the deposition histograms
  include reflected landings. `input-options.md`: which `sput_self_*`
  options reflection uses. `code-structure.md` if the view or slots
  change. Then merge to `main`.

### R6 results (2026-11-30)

- `sputtering.md`:
    - The table layout has the reflection datasets and the `reused_*`
      attributes, and the repository's table list says `W_on_W.h5`
      has reflection.
    - A new Reflection section: why it matters, the data and how a
      reflected atom is drawn, what a landing does, the output, and what
      to expect.
    - The self-sputtering output notes that `generation_landed` counts
      landings, and that the deposition histograms include reflected
      landings while `redeposited` counts only what sticks.
    - "Making a new table" has `--reflection`, `--n-reflected` and
      `--procs`, and how long `W_on_W.h5` took.
    - Validation has the table check, `reg_reflection`, and the TRIM.SP
      comparison as the uncertainty.
    - Limitations no longer says there's no reflection. It has BCA at low
      energy and the neutral reflected atoms instead.
    - References: IPP 9/117 and 9/54.
- `code-structure.md`: the boundary step's reflection, the slot's
  reflection count, the deposition hand-off, the `SelfFlag` bits and
  `reflect_limit_error`, and the shared reflection routines.
- `input-options.md` already gives the `sput_self_*` options reflection
  uses (R2).

## Decisions

1. **Where the reflection data comes from.** Accepted: RustBCA, the
   same code and settings as the yields, so reflection and sputtering
   come from one model. Rejected: fitted formulas (Thomas et al.), made
   for light ions and giving no distributions.
2. **How the reflected atoms' distribution is stored.** Accepted: a
   list of reflected atoms per grid point, sampled whole, which keeps the
   energy-angle correlation. The other choice, separate tabulated
   distributions of energy, polar angle and azimuth, is smaller but loses
   the correlation (0.58 at 300 eV, 70°). nR set in R0.
3. **Between grid points.** Accepted, revised: pick a neighbouring
   point at random with probability proportional to its bilinear weight
   times its R_N, then an atom from it. This is exactly the bilinear mix
   of R_N times the distribution, consistent with the interpolated R_N,
   and never picks a point with R_N = 0 (which has no atoms). Picking by
   the bilinear weight alone, as first proposed, could pick an empty
   point near threshold and weights the points' distributions wrongly.
   R0 checks it against direct runs.
4. **One particle, two outcomes.** Accepted: carry on with weight
   w (R_N + Y), reflected with probability R_N / (R_N + Y), as above. It
   keeps every expected rate and fits the existing roulette. Rejected:
   reflection first and sputtering only for the rest, which biases
   neither rate but makes the sputtered chain lighter where R_N is large
   and so plays more roulette there.
5. **Stopping long chains.** Accepted: a per-slot reflection count
   and `sput_reflect_max` (default 1000), leaving the generation (and its
   outputs) to mean self-sputtering only. R_N + Y can pass 1 at grazing
   impacts, but each reflection loses energy, so chains should end;
   the limit catches the case where they don't. A reflected atom keeps
   its generation, so `generation_landed[g]` counts landings, not
   particles; `self_chain_multiplication` uses `generation_weight`,
   which only grows on sputtering, and is unaffected.
6. **Charge of a reflected atom.** Accepted: neutral, as ERO and GITR
   take it. BCA doesn't give charge states, and most reflected heavy
   atoms leave as neutrals.
7. **Option names.** Accepted: `sput_reflect` ("off", "on") and
   `sput_reflect_max`, with the data in `sput_self_table_file` (which then
   names the impurity-on-wall table, used by both). The other choice, a
   new `sput_wall_table_file` replacing `sput_self_table_file`, reads
   better but changes existing inputs. With reflection on and
   `sput_self` off, `sput_self_table_file` (R_N), `sput_self_min_weight`
   (roulette) and `sput_self_max_gen` (generation tallies) are still
   used; `input-options.md` says so under `sput_reflect`.

### Notes from the code (accepted with the decisions)

A. **Redeposited counts only what sticks.** The deposition tallies
   (`redeposited`, `prompt`, and the charge, prompt-charge, time and
   impact histograms) are added at full weight w in `add_at_wall_face`
   and `add_into_wall_cell`, which also pick the element, before
   `rebirth` runs. `rebirth` takes w R_N back off `redeposited[e]`, and
   off `prompt[e]` if the return was prompt (the flag is passed in). The
   histograms stay distributions of everything that lands, and the docs
   say so.

B. **Self-sputtering object without `sput_self`.** `SelfSource` is built
   only with `sput_self = "on"` (`flan.cpp`), and the boundary only calls
   `rebirth` if it exists. It is built when either option is on, with
   Y = 0 when `sput_self` is off (R2).

C. **Random-number order.** The new draws (reflected or sputtered, the
   grid point, the atom) are made only with reflection on, so
   `sput_reflect = "off"` is bit-identical to now. A reflected atom
   skips the Thompson energy and cosine direction draws. The GPU uses
   the same order.
