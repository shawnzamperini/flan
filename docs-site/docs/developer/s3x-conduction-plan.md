# SOLEDGE3X Conductive Heat Flux Plan

Status: decisions accepted as proposed (2026-12-01). Branch
`s3x-conduction`.

## Why

The thermal force needs the parallel conductive heat fluxes of the
electrons and ions (`q_par_e`, `q_par_i`). On a SOLEDGE3X background, Flan
works them out from the particle and energy fluxes SOLEDGE3X saves through
the phi faces (`fluxn/phi`, `fluxE/phi`), since B goes almost straight
through those faces and the flux there is almost all parallel.

A 2D SOLEDGE3X run (`simu2D = .TRUE.`) has no phi faces to save: all
toroidal derivatives are zero, so even with `saveFluxes = .TRUE.` its
files only have the fluxes through the psi and theta faces. Flan then
has no heat fluxes, and the thermal force is left out with a warning.
2D transport runs are the ones used as steady backgrounds, so for those
backgrounds the thermal force is always missing.

### Why not the theta faces

The theta faces are where the parallel flux crosses in a 2D run, but
B is at a shallow angle to them (b·n ≈ 0.1–0.3). With the drifts on, the
E x B and magnetic drift fluxes through a theta face are as large as the
parallel part. On a 2D run with the drifts on, a fit of the ion
particle flux through the theta faces against the parallel flux
crossing them (G b·n A) leaves about 80% of the rms flux unexplained,
whatever face area convention is used. The parallel part can't be
separated from those faces reliably, so they aren't used.

## Approach

Calculate the heat fluxes from the conduction, as Flan already does for
HERMES (`hermes_heat_flux = "conduction"`):

    q_par = -kappa_par grad_par T

with Braginskii's kappa_par from each species' collision times, and a
flux limiter. `Axisym::calc_conductive_heat_fluxes` already does this on
any axisymmetric-mesh background (SOLEDGE3X shares the code), including
the target cells, which conduct no heat through the wall face. What's
needed for SOLEDGE3X:

- **The option**, `s3x_heat_flux`, picking where the heat fluxes come
  from: `"faces"` (the phi faces, as now), `"conduction"`, `"off"`, or
  `"auto"` (decision 1).
- **The conductivity and limiter** SOLEDGE3X used, so the heat flux is
  the one the run had (decisions 2 and 3). SOLEDGE3X sets the flux
  limiter for each species (`KappaFluxLimiter`, electrons first), and
  the HERMES path has one limiter for both, so `Axisym::Conduction`
  gets one for each species. HERMES sets both to `hermes_kappa_limit_alpha`,
  so it doesn't change.
- **The wall mask.** SOLEDGE3X marks cells inside the wall with chi = 1
  and penalizes the plasma there. A gradient taken across into those
  cells uses a temperature that means nothing physically. Cells next to
  chi = 1 cells get the same treatment as target cells: a one-sided
  gradient and no conduction into the wall, and q_par = 0 inside the wall
  (decision 4).
- **2D saves.** b · grad T on one toroidal plane, whose phi ghost cells
  are copies of the plane (from the steady-background work), so the phi
  derivative is zero. `gradient` should already give that; H2 checks it.

Nothing new is needed on the GPU: the heat fluxes are background fields
that are worked out on the CPU when the background is read, and they
are copied to the GPUs with the rest of it.

### Checking it against the face fluxes

A 3D SOLEDGE3X run that saves its face fluxes has both: the heat flux
from the phi faces, and the n and T the conduction is calculated from.
Computing both on the same frames, cell by cell, checks the
conductivity, the limiter and the target and wall cells against what
SOLEDGE3X actually did. The face-derived value is everything in the
energy flux that isn't carried by the flow (conduction, the parts from
coupling between species in the Zhdanov closure, and anything else), so
the comparison also shows how much the parts left out matter
(decision 5). This is phase H3, and is the main check of the method.

## Decisions

1. **Default of `s3x_heat_flux`.** Proposed: `"auto"`, which uses the
   phi faces when the files have them and the conduction otherwise, and
   prints which it used. `imp_thermal_force` is on by default, so a 2D
   background would get the thermal force without any new option.
   Alternative: default `"faces"`, keeping today's behavior, with
   `"conduction"` set explicitly.

2. **Conductivity.** Proposed: the same Braginskii form as the HERMES
   path, kappa_par = coef n T e² / (m nu), with nu each species' total
   collision frequency, and options `s3x_kappa_coef_e` (default
   3.16 / sqrt(2), as for HERMES, whose nu_ee has no sqrt(2)) and
   `s3x_kappa_coef_i` (3.9). SOLEDGE3X's own coefficients aren't in its
   input file, so H3 checks these against the face fluxes; if they're off
   by a clear constant factor, the defaults change to match and the docs
   say why. The Zhdanov closure (`collisionalClosure = 1`) and
   Braginskii's (`2`) are close for one ion species; H3 runs on a
   Braginskii run, and H5 compares 2D runs where it's possible.

3. **Flux limiter.** Proposed: options `s3x_kappa_limit_e` and
   `s3x_kappa_limit_i`, with the same harmonic form as HERMES
   (kappa / (1 + |q_SH / q_fl|), q_fl = alpha n T sqrt(T / m)), and
   default -1: read `KappaFluxLimiter` from `param_raptorX.txt` in
   `s3x_dir` if it's there, no limit otherwise. A value set in the input
   is used instead of the file's. The form of SOLEDGE3X's limiter is
   also checked in H3, in the cells where it's active (near the
   targets). Alternative: plain options with no default from the file.

4. **Wall-mask cells.** Proposed as above: treated as walls, q_par = 0
   inside, one-sided next to them. With `s3x_chi_absorb = "off"` (where
   particles move through the wall cells), q_par is still 0 inside, so
   there's no thermal force there.

5. **What's left out.** Proposed: only the conduction from each
   species' own temperature gradient. Left out are the heat flux from
   the coupling between species (the Zhdanov terms, with their own
   `ZhdanovFluxLimiter`) and the electron heat flux carried by the
   parallel current (0.71 Te j_par / e in Braginskii's form). H3 says how
   large they are next to the conduction; if they matter, adding them is
   a later item with its own plan.

6. **No new slab regression case.** This is how a background is read,
   not new physics in the push: the slab sets its heat fluxes directly
   (`slab_heat_flux_*`), and the thermal force from a given heat flux
   already has its regression case (`check_collisions.py`). The checks
   are a unit test on a test grid with a set temperature (H2) and the
   comparison with the face fluxes (H3).

## Phases

**H0. Decisions.** Accepted as proposed, 2026-12-01.

**H1. Options and reading.** `s3x_heat_flux`, `s3x_kappa_coef_e`,
`s3x_kappa_coef_i`, `s3x_kappa_limit_e`, `s3x_kappa_limit_i` through
options.h/.cpp, load_options.cpp, save_results.cpp (and the device
options if they need to be there; they shouldn't, since the heat flux is
done before the GPU starts), documented in `input-options.md`.
`Axisym::Conduction` gets a limiter for each species. `read_s3xe.cpp`
picks faces or conduction per `s3x_heat_flux`, and with `"faces"` and
no phi faces in the files, stops with a message pointing to
`"conduction"`. `param_raptorX.txt` is read for `KappaFluxLimiter` if
decision 3 is accepted. The wall mask is handled in
`calc_conductive_heat_fluxes` through a mask the reader passes (HERMES
passes none).

### H1 results (2026-12-01)

- The five options go through the option files and are documented in
  `input-options.md`. None are needed on the GPU. A limiter option is
  negative for the run's own (from `param_raptorX.txt`), 0 for no limit,
  and above 0 for that value. The coefficients must be above 0.
- `Axisym::Conduction` has `limit_alpha_e` and `limit_alpha_i` (HERMES
  sets both from `hermes_kappa_limit_alpha`), an optional `wall_mask`,
  and `flux_surface_x`. With `flux_surface_x` the parallel gradient is
  (b·∇y) dT/dy + (b·∇z) dT/dz, leaving out the x term: x is the psi
  index, so B·∇x = 0 in the equilibrium, and the small b·∇x from Flan's
  geometry times the much larger radial gradient would otherwise swamp
  the parallel gradient. SOLEDGE3X's own parallel derivative has no psi
  term either. This wasn't in the plan's outline.
- The target-cell treatment now covers any cell with a wall on one y
  side: a wall face of the zone, or with the mask, a wall cell. Without a
  mask it gives the same as before, and HERMES's tests pass unchanged.
- `read_s3xe` chooses faces or conduction once, from the first plasma
  file (`"auto"` needs both species' phi fluxes for the faces), and
  prints which. The main ion's charge comes from
  `plasma_composition/spec1/charge` (1 if it isn't there).
- The existing reader test that read files without face fluxes now sets
  `s3x_heat_flux = "off"`, since `"auto"` would use the conduction.
- Smoke run on a 2D steady background (sputtered W, thermal force on,
  CPU): the limiters are read from the run's input file. q_par is 0 in
  wall cells and finite everywhere, and |q| / q_fs stays below each
  species' limiter. In the near-SOL zone the ion heat flux comes out
  larger than the electron one (medians 5.5e5 and 1.8e5 W/m²). That's
  unusual for conduction and is something for H3 to check.

**H2. Unit test.** On the SOLEDGE3X test grid in
`test_read_s3xe_cpu.cpp` (the reader's tests): a temperature linear along the field gives
q_par = -kappa grad_par T in the interior, the limiter reduces it as
expected, target cells and cells next to chi = 1 conduct nothing into
the wall, cells with chi = 1 have q_par = 0, and a one-plane (2D) save
gives the same as a 3D one with the plane copied. HERMES's tests must
still pass with the per-species limiter.

### H2 results (2026-12-01)

The test mesh had a purely toroidal field, which gives no parallel
gradient in an axisymmetric plasma. `s3x_test_files.h` can now add a
poloidal field along theta-hat (`bpol`, a fraction of Bphi, staying on
the circular flux surfaces) and a block of wall cells across zone 3's
theta range (`chi_zone3_theta`). The tests, `S3XConduction.*` and
`S3XKappaFluxLimiter.Parse`:

- **Interior:** with T linear in R, the analytic grad_par T is
  -0.1 T0 bpol sin θ / sqrt(1 + bpol²). q_par matches -kappa_par times it
  to within 0.3% in all three zones and both frames. That includes a
  cell whose y neighbor is across a zone face, and cells next to the wall
  row in psi, which the psi term would otherwise reach.
- **WallsAndTargets:** wall cells (the block and the last psi row) have
  q_par = 0. The target cells at both ends of zone 3 and the cells on
  either side of the block have the half-face value, to within 1e-5. If
  the wall cells aren't treated as walls, this test fails (checked by
  breaking that on purpose).
- **FluxLimiter:** with limiters set per species, q_par = q_SH / (1 +
  |q_SH| / q_fl). The limiters are chosen so that the limiting matters.
  The same limiters written in `param_raptorX.txt` (with a commented-out
  line before it and Fortran `d` and `E` exponents) give identical
  results, and limiters set in the input take precedence over the file.
- **Parse:** the namelist line in any case, `!` comments, `2.`, `1.d5`
  and `3.E-1`. A commented-out line, a longer key containing the name,
  a single value or a missing file give nothing.
- **TwoDimensionalSave:** a one-plane save with no phi ghost cells gives
  the same q_par as a six-plane save of the same plasma, in every plane.
- **Choice:** `"auto"` uses the conduction for files without the phi
  face fluxes and says so. `"faces"` stops the run for them.

All CPU and GPU tests pass except `MPITest`, which needs `srun`. The
HERMES tests pass unchanged.

**H3. Comparison with the face fluxes.** On a 3D run with phi-face
fluxes, load the same frames twice, with `s3x_heat_flux = "faces"` and
`"conduction"`, and compare the saved `q_par_e` and `q_par_i` cell by
cell, in `python/check_s3x_conduction.py`: the ratio's median and spread
in the plasma cells, maps of both, and where they differ (near the
targets, near the X-point, in the far SOL). Decide from it whether the
default coefficients or limiter form change (decisions 2 and 3), and
record the results here in general terms.

### H3 results (2026-12-01)

The comparison used one frame of a 3D turbulent run (full torus, 32
planes, Braginskii closure, `KappaFluxLimiter = 0.2, 2.`) that saved its
face fluxes. A small scratch driver read the frame with `"faces"` and
with `"conduction"` and dumped both per cell, with n, T, chi and b·∇x,
b·∇y, b·∇z, for Python scripts. These stay out of the repository: they
need a run with face fluxes, and they're about this check rather than
something to run again. The fitted face constant was within 1% of
−2π c0 / a0.

**The electron conductivity was half of SOLEDGE3X's.** Where the plasma
is quiet (the divertor legs), conduction and faces agreed in shape
(correlation 0.99), but the electron heat flux came out at 0.45–0.52 of
the faces' in every leg zone, while the ions agreed. The cause is the
collision time. Flan's `nu_ei` is exactly Braginskii's 1/τ_e, and its
`nu_ii` his 1/τ_i. The HERMES path follows Hermes-3: coefficient 3.16/√2
with τ_e = 1/(ν_ee + ν_ei), and ν_ee ≈ 0.71 ν_ei, which gives about 0.41
of Braginskii's κ_e = 3.16 n T τ_e / m_e. In Braginskii's form, τ_e is the
electron-ion time alone, since his 3.16 already accounts for e-e
collisions. So, under decision 2, the SOLEDGE3X path now uses
Braginskii's form: `s3x_kappa_coef_e` defaults to 3.16, and
`Axisym::Conduction::elec_ee = false` leaves ν_ee out of τ_e. HERMES
keeps Hermes-3's form. After the change, in the legs:

| | Electrons, slope (median ratio) | Ions, slope (median ratio) |
|---|---|---|
| Leg zones, each | 1.00–1.03 (1.08) to 1.57 (1.18) | 0.92–0.98 (0.78–0.99) |
| Cells within 3 of a wall in y | 1.035 (1.11), corr 0.995 | 0.999 (1.28), corr 0.996 |

The cells next to walls (where the half-face treatment of H1 applies)
agree as well as the rest, so that treatment matches the run.

**Flux limiter form: not tested.** In the legs the limiter changes κ_e by
only 1–15%, so this comparison can't tell limiter forms apart. The
harmonic form stays (decision 3).

**Turbulent 3D zones: conduction isn't reliable cell by cell.** In the
core and main SOL there was no correlation between the two (correlation
about 0), and the conducted heat flux sat at the flux limiter. A field
line moves about 10–30 theta cells between neighboring phi planes, so a
difference in phi at fixed theta compares unrelated turbulent structures,
and the theta difference at fixed phi mostly measures their perpendicular
gradient. This is a limit of taking the parallel gradient from
differences on a grid that isn't field-aligned, and SOLEDGE3X's own
operator isn't available to Flan. The faces are right for those runs,
and `"auto"` already uses them when a 3D run saved them. With
`"conduction"` on a 3D background, Flan now prints a warning that
suggests `"faces"`.

**Toroidal averages (the closest a 3D run gets to a 2D one).**
Conduction from the toroidally averaged n and T, against the toroidally
averaged face heat flux, away from walls:

| Region | Electrons, median ratio | Ions, median ratio |
|---|---|---|
| Divertor legs | 1.08–1.12 | 0.77–0.99 |
| Far SOL | 1.07 | 1.05 |
| Near SOL | 1.3–3.6 | 1.05–1.5 |
| Core | 7–49 | 1.3–6.7 |

The signs agree in 96–100% of cells. Where the averages disagree, the
cause is the averaging rather than the closure. In the near SOL,
SOLEDGE3X limits each cell's conduction with its local, turbulent
gradient (a median factor of 0.23 there, against 0.85–0.99 in the legs
and far SOL), so its mean heat flux is smaller than conduction from the
mean gradient. In the core, κ is so large that the tiny averaged
gradient left by the 3D run is enough to reach the limiter.

**The psi term has to be left out (confirms H1).** On the 2D run, the
theta term of b·∇Te in the core is 0.005 eV/m (rms), as it should be on
closed surfaces in a converged run. The psi term would be 50–60 times
that: the psi lines are within about 1e-4 of the flux surfaces, but the
radial gradient is steep. Kept, the psi term would make the core's
heat flux an artifact of the grid. In the SOL and legs it would be 0–60%
of the theta term, mostly a few percent.

**On the 2D run** (with the new electron form), the core electrons are
far from the limiter (|q| / q_fs at most 0.008), and in the near SOL the
electron and ion heat fluxes are now comparable (medians 4.2e5 and
5.5e5 W/m²). That answers most of the question H1 left open: the
electron heat flux had been halved.

**Not checked:** the 2D run uses the Zhdanov closure and the 3D run the
Braginskii one, so the difference between them (decision 2) isn't
tested. The terms left out (decision 5) are within the 3–10% the legs
agree to, at least there.

**H4. GPU.** A short run on the GPU with `"conduction"` on a 2D
background, checking the heat fluxes are copied (the memory check
already counts them) and the thermal force gives the same within the
Monte Carlo error as the CPU.

### H4 results (2026-12-01)

The case: 20 000 W⁺ ions started at 5 eV all over the near-SOL ring of a
2D steady background, with Nanbu collisions, ionization and
recombination, the sheath, and the heat fluxes from the conduction,
followed for 1e-4 s (1e4 steps of 1e-8 s). There was one CPU run and six
GPU runs with different seeds (the Monte Carlo noise), all with the
thermal force on, and one GPU run with it off. A scratch driver set them
up. Nothing on the GPU needed changing, since the heat fluxes are
background fields that are already copied.

- **The GPU uses the heat fluxes.** It samples as many collisions with a
  skew as the CPU (about 2.6e7 ion and 1.2e9 electron samples in 1000
  steps, with 0.0066 of ion draws clipped on both).
- **Where the impurities go agrees.** CPU and GPU differ by 3.4–3.8%
  (rms, relative) in zone 7's radial profile and 7.0–7.3% in its theta
  profile, the same as two GPU seeds differ (4.0% and 8.1%). Particle
  fates agree too: 101–115 of 20 000 absorbed in the wall mask, the rest
  alive at the end.
- **The thermal force is a clear effect, and the same on both.** The
  impurities' parallel velocity along the direction the force pushes
  (up the temperature gradient, -sign q_par), weighted by particle-steps
  in each cell:

  | Run | Against q_par_i (m/s) | Against q_par_e (m/s) |
  |---|---|---|
  | GPU, thermal force on, 6 seeds | 636 ± 15 | 817 ± 16 |
  | CPU, thermal force on | 659 | 842 |
  | GPU, thermal force off | −436 | 251 |

  The CPU is 1.5 standard deviations from the GPU's mean, and one GPU
  seed is as high. Turning the thermal force on changes the velocity by
  about 1000 m/s, against a noise of 15.

The GPU ran 25–50 times faster than 32 CPU threads on this case (about
19 s against 746 s for the full run, on a shared login node).

**H5. End to end.** A sputtered tungsten run on a 2D steady background
with the thermal force on and off, CPU and GPU, to see that it runs and
that the difference goes the expected way (the ion thermal force pushes
impurities up the Ti gradient, toward the upstream SOL).

### H5 results (2026-12-01)

The case: tungsten sputtered off the walls of a 2D steady background by
the D⁺ ions, with the Brooks sheath, Nanbu collisions, ionization and
recombination, radial anomalous diffusion of 1 m²/s, and the heat fluxes
from the conduction (`"auto"`, since the file has no face fluxes).
Particles were followed for up to 5e-4 s at 1e-8 s steps. On the GPU
there were 200 000 particles, two seeds each with the thermal force on
and off; on the CPU, 20 000 with it on and off. A scratch driver set
them up. All runs completed without problems. The GPU runs took about
4–5 minutes each on a shared login node, most of it in the long tail of
the last particles.

About 99.7% of the sputtered tungsten is redeposited, almost all
promptly, so 0.25–0.3% of the particles are still alive at 5e-4 s and the
inventory is mostly in the divertor legs. What stands out from the seed
spread:

| | Thermal force on | Off |
|---|---|---|
| Alive at 5e-4 s, of 200 000 (GPU) | 595, 576 | 484, 487 |
| Alive at 5e-4 s, of 20 000 (CPU) | 59 | 57 |
| W inventory (atoms, GPU) | 1.44e13, 1.41e13 | 1.34e13, 1.32e13 |
| Share in the leg zone nearest the targets | 0.646, 0.627 | 0.684, 0.672 |
| Leg zone toward the SOL: mean distance from the target (cells) | 19.29, 19.31 (CPU 19.5) | 18.21, 18.20 (CPU 17.8) |

So with the thermal force on, more tungsten survives prompt
redeposition (about 20% more), there's about 7% more of it, and in the
legs it sits further from the targets. That's the expected direction:
the ion thermal force pushes it up the temperature gradient, away from
the targets. The CPU runs show the same shift in the leg, though with
too few particles for the other numbers.

**Not resolved:** the core and main SOL. Only a handful of particles get
there in these runs, and the inventories there change by orders of
magnitude between seeds, in both directions. One seed seemed to show the
thermal force spreading tungsten along the main SOL, but the other seed
showed the opposite. Seeing the thermal force upstream in a sputtered run
would take far more particles, or a source started in the SOL as in H4,
where the effect on the parallel velocity is clear.

**H6. Docs.** `running/soledge3x.md` (where the heat fluxes come from,
and that 2D runs use the conduction), `physics/thermal-force.md`,
`input-options.md`, and this plan's results.

### H6 results (2026-12-01)

- `running/soledge3x.md` has a new **Heat fluxes** section (the anchor
  the `s3x_heat_flux` option links to): the four choices, the face
  fluxes and why 2D runs don't have them, the conduction (coefficients,
  per-species limiters read from the run, the parallel gradient along
  the flux surface, walls), how it compares with the face fluxes in
  general terms, a warning for 3D turbulent runs, and what is left out.
  The paragraphs in Files and Steady backgrounds that said the heat
  fluxes come only from the phi faces now point to it.
- `physics/thermal-force.md`: the availability note, "Where the heat
  fluxes come from" and "Using it" cover the conduction and
  `s3x_heat_flux`. The run now stops (not warns) when `"faces"` files
  lack the fluxes in a frame, and the table says so.
- `input-options.md`: the link points to the new section.

Not done here: H3's comparison scripts and the H4/H5 drivers and plots
stay in scratch.

## Later

- The Zhdanov coupling terms and the electron heat flux from the
  current, if H3 shows they matter.
