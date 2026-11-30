# Wall Reflection Plan

Status: decisions accepted (2026-11-30), decision 3 revised and notes
A to C added on review of the code. Branch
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

**R1. Tables.**

- `rustbca_yields.py --reflection`: R_N, R_E and the reflected atoms per
  point, added to a table (re-using its yields) or made with them. Root
  attributes record the settings, as for the yields.
- Regenerate `data/sputtering/W_on_W.h5` with reflection; the yields must
  come out the same.
- C++: the table reader (`YieldTable` or a `ReflectionTable` beside it)
  reads the new datasets if present, and says so if reflection is on and
  they're missing. A flat view for the shared code.
- Tests (`*_cpu`): lookups against hand values; sampling from a made-up
  table reproduces its stored atoms; bilinear point picking gives the
  weights.

**R2. Reflection on the CPU.**

- Options (`sput_reflect`, `sput_reflect_max`), through every file in
  "Adding an input option" (`code-structure.md`), documented in
  `input-options.md`.
- The shared `rebirth` does the split, the tallies and the reflected
  atom; `check_bounds_cpu` sets the slot (charge 0, reflection count).
- Tallies and output: `reflected` per element, `reflected_total`,
  `reflected_mean_R`, mean reflected energy and angle, a `fates_reflected`
  count, and `redeposited` counting only what sticks, so `net_erosion`
  stays source plus self-sputtered minus redeposited. A summary line at
  the end of the run.
- Tests: the split and tallies for one landing with fixed numbers; with
  `sput_reflect = "off"` every output is the same as now.

**R3. GPU.**

- The table to the device with the self-sputtering view, the per-slot
  reflection count, the tallies with `atomicAdd`. The same random-number
  order as the CPU (`rebirth`'s comment lists it).
- Tests (`*_cuda`): the GPU rebirth gives the CPU's for the same
  generator state.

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

**R5. End-to-end runs.**

- HERMES and SOLEDGE3X example cases with and without reflection, on the
  GPU: net erosion, prompt redeposition, the reflected share, and the run
  time. Record here.

**R6. Docs and merge.**

- `sputtering.md`: a Reflection section (the data, what a landing does,
  output), "Making a new table", and Limitations (no reflection removed;
  BCA at low energy; reflected atoms always neutral). `code-structure.md`
  if the view or slots change. Then merge to `main`.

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
