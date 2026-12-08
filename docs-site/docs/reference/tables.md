# Yield and Reflection Tables

Sputtering yields and reflection coefficients are read from tables made
ahead of time with RustBCA and kept in `data/sputtering/`. Running Flan
doesn't need RustBCA; only making a new table does. This page describes
the files, the tables in the repository and how to make a new one.

## Table files

Each projectile and target pair has its own HDF5 file,
`data/sputtering/{projectile}_on_{target}.h5`, e.g., `D_on_W.h5` for
deuterium on tungsten.

| Dataset | Shape | Units | Contents |
|---|---|---|---|
| `/energy` | (nE) | eV | Incident energies, log spaced |
| `/angle` | (nA) | degrees | Incident angles from the surface normal |
| `/yield` | (nE, nA) | atoms/ion | Sputtering yield |
| `/yield_err` | (nE, nA) | atoms/ion | Counting error of the yield |
| `/num_samples` | (nE, nA) | | Number of ions run for each point |
| `/projectile/Z`, `/projectile/mass_amu` | scalar | , amu | Projectile atomic number and mass |
| `/projectile/Es`, `/projectile/Ec` | scalar | eV | Projectile surface binding and cutoff energies |
| `/target/Z`, `/target/mass_amu` | scalar | , amu | Target atomic number and mass |
| `/target/n` | scalar | m$^{-3}$ | Target number density |
| `/target/Es`, `/target/Eb`, `/target/Ec` | scalar | eV | Target surface binding, bulk binding and cutoff energies |

A table made with `--reflection` (see [Reflection](../physics/plasma-wall/reflection.md)) also has:

| Dataset | Shape | Units | Contents |
|---|---|---|---|
| `/reflection` | (nE, nA) | atoms/ion | Particle reflection coefficient $R_N$ |
| `/reflection_energy` | (nE, nA) | | Energy reflection coefficient $R_E$ |
| `/reflection_err` | (nE, nA) | atoms/ion | Counting error of $R_N$ |
| `/reflection_num_samples` | (nE, nA) | | Ions run for the reflection at each point |
| `/num_reflected` | (nE, nA) | | Reflected atoms stored at each point, up to nR |
| `/reflected` | (nE, nA, nR, 3) | | The stored reflected atoms (float32): energy over the incident energy, cosine of the angle from the normal, azimuth (degrees) from the incidence direction's part along the surface |

The root group's attributes record where the table came from: the
projectile and target names, the RustBCA version and commit, the date, the
command that made it, the RustBCA models above, and the sampling settings
(`seed`, `target_counts`, `n_min`, `n_max`, `refine`, `fine_step` and
`fine_factor`, and `n_reflected` with reflection). A table made with
`--reuse` keeps the reused table's RustBCA version, commit and date as
`reused_rustbca_version`, `reused_rustbca_commit` and
`reused_created`. Flan only
reads datasets, so everything it needs is a dataset rather than an
attribute.

A table can be looked at with `h5dump` or h5py, e.g.,

```python
import h5py
with h5py.File("data/sputtering/D_on_W.h5") as f:
    print(dict(f.attrs))
    print(f["energy"][:], f["angle"][:], f["yield"][:])
```

### Tables in the repository

| File | Projectile | Target | Energies | Angles |
|---|---|---|---|---|
| `D_on_W.h5` | D | W | 66: 41 from 10 eV to 10 keV, plus 25 from 197 to 672 eV | 20, 0 to 85° every 5°, 87° and 89° |
| `W_on_W.h5` | W | W | 66: 41 from 10 eV to 10 keV, plus 25 from 17 to 60 eV | 20, as above; with reflection (nR = 256) |
| `He_on_W.h5` | He | W | 66: 41 from 10 eV to 10 keV, plus 25 from 118 to 400 eV | 20, as for D |
| `B_on_W.h5` | B | W | 66: 41 from 10 eV to 10 keV, plus 25 from 50 to 169 eV | 20, as for D |
| `C_on_W.h5` | C | W | 66: 41 from 10 eV to 10 keV, plus 25 from 42 to 142 eV | 20, as for D |
| `O_on_W.h5` | O | W | 66: 41 from 10 eV to 10 keV, plus 25 from 35 to 119 eV | 20, as for D |

The D on W yields, as a function of energy at a few angles and as a
function of angle at a few energies (made with `--plot-only` and
`--save-plots`). The threshold is about 200 eV at every angle. Above a few
keV the yield rises toward grazing incidence, peaking around 85°, and
near threshold it's highest at moderate angles.

![D on W sputtering yield vs. energy](../assets/images/sputtering/D_on_W_energy.png)

![D on W sputtering yield vs. angle](../assets/images/sputtering/D_on_W_angle.png)

Interpolating this table agrees with RustBCA run at energies and angles
between the table's points to within the statistical error: within about
5% above 280 eV, and within the (large) counting error of RustBCA itself
just above threshold, where the yield is below $10^{-5}$.

The He, B, C and O tables are for
[impurity ions sputtering the wall](../physics/plasma-wall/sputtering.md#impurity-ions-sputtering-the-wall).
The heavier the projectile, the more of its energy it can give a W atom,
and the lower the threshold: the first sputtering in the tables is near
120 eV for He, 50 eV for B, 47 eV for C and 42 eV for O, against about
200 eV for D. Their extra energies are just above threshold, as D's are.

W on W (`W_on_W.h5`, for [self-sputtering](../physics/plasma-wall/redeposition.md#self-sputtering)) has a much
lower threshold, about 40 eV at normal incidence, since a W projectile
can give all its energy to a W atom ($\Lambda = 1$). The yield passes 1
near 900 eV at normal incidence and a few hundred eV at 60°, and reaches
about 5 at normal incidence and 10 at 60° by 10 keV. Impacts above
10 keV use the 10 keV yield (see [Sputtering](../physics/plasma-wall/sputtering.md#how-flan-uses-a-table)), and are counted in the output.

## How the tables are made

The tables are made with `python/rustbca_yields.py`, which runs
[RustBCA](https://github.com/lcpp-org/RustBCA) at each energy and angle
of the grid (see [Sputtering](../physics/plasma-wall/sputtering.md#where-the-yields-come-from)
for the models it uses). Two things need care: the counting error where
the yield is tiny, and the steep rise of the yield just above threshold.

### Statistics

The yield at each energy and angle is the number of sputtered atoms
divided by the number of ions run, $N$. Its error is the counting error,
$\sqrt{Y N}/N$. Near threshold, $Y$ can be $10^{-4}$ or smaller, so a fixed
$N$ is either too noisy there or very slow everywhere else. Instead, each
point is run twice:

1. A pilot run with $N_\text{min}$ ions ($10^4$ by default) estimates $Y$.
2. A run with enough ions to count about 2000 sputtered atoms (about 2%
   error), $N = 2000 / Y$, but no fewer than $N_\text{min}$ and no more than
   $N_\text{max}$ ($2\times10^6$ by default). If the pilot run sputtered
   nothing, $N_\text{max}$ ions are used.

RustBCA runs every ion with the same seed, and ion $i$ always uses random
stream $i$, so running more ions repeats the first ones rather than adding
to them. This is why the second run replaces the pilot run rather than
adding to it. The seed is set with `--seed` (default 0), so a table can be
remade exactly.

The energies are run from highest to lowest. Once an angle sputters nothing
with $N_\text{max}$ ions, that energy is below threshold at that angle, and
so are the lower energies. They're set to $Y = 0$ without running them
(their `num_samples` is 0). This saves running millions of ions just to get
zero.

### Energies near threshold

Just above threshold the yield rises very steeply. For D on W it goes up
about fivefold between neighboring energies of a 41-point grid from 10 eV
to 10 keV (19% apart), and interpolating that grid was off from RustBCA by
17% at 280 eV and by a factor of 3.5 at 230 eV. Interpolating $\log Y$
instead didn't help. This is the range that matters most for D on W, since
D ions hit a divertor target with roughly $3T_e + 2T_i$, a few hundred eV
at typical temperatures.

So after the main grid is run, energies about 5% apart are added across
the threshold region: from the highest energy where every angle sputtered
nothing up to 3 times the lowest energy where any angle sputtered
something (`--fine-step` and `--fine-factor`, or `--no-refine` to turn
this off). For D on W this adds 25 energies between 197 and 672 eV.

## Making a new table

Activate the `flan` environment, which has RustBCA, and run the script
with the projectile and target:

```bash
conda activate flan
python python/rustbca_yields.py D W
```

This writes `data/sputtering/D_on_W.h5`. It prints each energy as it
finishes. The `D_on_W.h5` table took about 3 hours on 20 cores (RustBCA
runs the ions in parallel on every core): 70 minutes for the main grid and
100 minutes for the energies near threshold, where most points need the
full $N_\text{max}$ ions. Before a full run, try
`--quick`, which uses a coarse grid and few ions and takes seconds:

```bash
python python/rustbca_yields.py D W --quick --out test.h5 --plot
```

The options are:

| Option | Default | Description |
|---|---|---|
| `projectile`, `target` | `D`, `W` | Names from the script's `MATERIALS` table. A target needs a density and bulk binding energy. |
| `--out` | `data/sputtering/{projectile}_on_{target}.h5` | Output file |
| `--emin`, `--emax` | 10, 10000 | Energy range (eV) |
| `--ne` | 41 | Number of log-spaced energies |
| `--angles` | 0 to 85 every 5, 87, 89 | Angles from the normal (degrees), between 0 and 90 |
| `--target-counts` | 2000 | Sputtered atoms to aim for at each point |
| `--n-min` | 10000 | Ions in each pilot run, and the fewest per point |
| `--n-max` | 2000000 | Most ions per point |
| `--seed` | 0 | RustBCA seed |
| `--no-refine` | | Don't add energies near threshold |
| `--fine-step` | 0.05 | Fractional spacing of the energies added near threshold |
| `--fine-factor` | 3 | Energies are added up to this times the lowest energy that sputters anything |
| `--reuse FILE` | | Copy points from an existing table made with the same settings instead of running them |
| `--target-Es` | | Override the target's surface binding energy (eV) |
| `--reflection` | | Also compute the reflection coefficients and store reflected atoms (see [Reflection](../physics/plasma-wall/reflection.md)) |
| `--n-reflected` | 256 | Reflected atoms stored per point |
| `--procs` | the CPUs, up to 20 | Worker processes for the reflection (one angle at a time each) |
| `--quick` | | Coarse grid (9 energies, 4 angles) and few ions, for testing |
| `--plot` | | Plot the table after making it |
| `--plot-only FILE` | | Only plot an existing table |
| `--save-plots PREFIX` | | Save the plots as `PREFIX_energy.png` and `PREFIX_angle.png` instead of showing them |

For reflection, add `--reflection`. With `--reuse` and an existing
table, only the reflection is run:

```bash
python python/rustbca_yields.py W W --reflection --procs 20 \
    --reuse data/sputtering/W_on_W.h5
```

Each point is run in chunks of `--n-min` ions, each with its own seed,
until `--target-counts` reflected atoms have been counted or `--n-max`
ions run, so a table comes out the same every time. Once an angle
reflects nothing, lower energies at that angle are set to 0 without
running them. The reflection for `W_on_W.h5` took 68 minutes on 20 CPUs
(11 CPU-hours), most of it at the points that reflect least.

### Remaking or extending a table

Every point is independent, and RustBCA is seeded the same way for each,
so a point comes out the same in any table made with the same materials,
seed, `--target-counts`, `--n-min` and `--n-max`. `--reuse FILE` copies the
points of an existing table instead of running them again, e.g., to add
energies or angles to a table without remaking the rest. The script checks
that the existing table was made with the same settings, which are saved
as attributes of each table, and stops if not.

### Adding a projectile or target

The materials are defined in the `MATERIALS` dictionary at the top of
`python/rustbca_yields.py`. Add an entry with:

| Key | Units | Needed for | Description |
|---|---|---|---|
| `Z` | | both | Atomic number |
| `m` | amu | both | Mass |
| `Es` | eV | both | Surface binding energy. For a target, usually the heat of sublimation. |
| `Ec` | eV | both | Cutoff energy, below which RustBCA stops following a particle |
| `Eb` | eV | target | Bulk binding energy (often 0 for metals) |
| `n` | m$^{-3}$ | target | Number density |

RustBCA's `scripts/materials.py` (in `$FLANSOFT/RustBCA`) has values for
many elements, but calls them example values, so check them. The values in
use now are:

| Material | Z | m (amu) | $E_s$ (eV) | $E_c$ (eV) | $E_b$ (eV) | n (m$^{-3}$) |
|---|---|---|---|---|---|---|
| D | 1 | 2.014 | 1.5 | 0.1 | | |
| W | 74 | 183.84 | 8.79 | 3.0 | 0 | $6.306\times10^{28}$ |

$E_s$ for W is its heat of sublimation, the same binding energy that will
be used for the energy distribution of sputtered atoms (Thompson, 1968). RustBCA's `materials.py` uses
8.9 eV. Near threshold the yield is sensitive to $E_s$.

Then make the table, look at the plots, check it against reference data
(see [Validation](../verification/sputtering.md)), add it to the
[table of files above](#tables-in-the-repository), and commit it with the
command that made it in the commit message.
