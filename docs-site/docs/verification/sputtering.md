# Sputtering and the Sheath

The sputtered source, the [sheath](../physics/plasma-wall/sheath.md) and
prompt redeposition are checked on a wall of the
[slab](../user-guide/backgrounds/slab.md), against Fussmann's model of
prompt redeposition, Borodkina and Tsvetkov's sheath and quantities the
checkers work out from the inputs.

| Case | Checks |
|---|---|
| `reg_prompt_redep` | Tungsten sputtered off a wall in a field parallel to it, ionizing to W⁺ and gyrating, comes back in its first gyration as often as Fussmann's model says |
| `reg_sheath_angles` | D⁺ test ions falling through the `"borodkina"` sheath field conserve energy and hit at Borodkina and Tsvetkov's angles |
| `reg_sheath_impacts` | The sputtered source from the sheath's D⁺ impacts against the source from the formula and against the mean impact energy |
| `reg_proj_sputter` | C and O ions sputtering the wall: each projectile's rate, the coronal charge states and the atoms started from the source |
| `reg_wall_regions` | Only parts of the wall made of tungsten (`sput_wall_regions`): each element's coverage, its sputtered and self-sputtered rates |

## Prompt redeposition

`reg_prompt_redep` sputters tungsten off a wall of the slab background,
in a field parallel to it, and compares the prompt fraction with
Fussmann's $\langle r\rangle(p)$ for p from about 0.1 to 10.

Fussmann's model gives the fraction of sputtered atoms that come back to
the wall in their first gyration after ionizing, for a field parallel to
the wall, cosine emission, and no electric field. It depends only on
p = e B / (m n_e S0), the mean ionization length over the gyroradius. For
an atom that ionizes after x gyroradii it is 1 / (1 + x²); Flan samples
ionization as a Poisson process, so the comparison is with that averaged
over the exponential distribution of x, ⟨r⟩(p) (`fussmann.py`, which
also checks 1 / (1 + x²) from the geometry by Monte Carlo).

The runs meet the model's assumptions with a few settings:

- The field is at 0.01 degrees to the wall, so the plasma reaches it, but
  an ion moves only about 1e-3 of a gyroradius along B toward the wall in
  a gyration.
- Ionization stops at W+ (`imp_iz_max_charge = 1`). Otherwise W+ would
  ionize again about 2π (S1 / S0) / p times per gyration, close to once at
  p = 1, which the model leaves out. The `full` variant allows it, to show
  how much it matters; it's printed but not checked.
- Collisions, the thermal force and the electric field are off.

The script works out p from the inputs saved in each file, with S0 from
the same OpenADAS file Flan used, interpolated the same way. A run passes
if Flan's prompt fraction (returns within one W+ gyroperiod of first
ionizing, over the source) is within 4 standard errors plus 0.01 of
⟨r⟩(p).

The cases with the sheath field on (`sheath_model`, `"off"` in the
others):

- `drop0` turns the field on with a drop of 1e-4 Te (`sheath_drop`).
  That is Fussmann's case again, and it is checked the same way.
- `<model>_a<angle>` put B at 2° to 20° to the wall with either profile.
  The script prints the prompt fraction and the redeposited ions' mean
  charge, impact energy and angle, and plots them against the angle
  (`check_redeposition_sheath.png`). They aren't checked; the gap between
  the profiles is the sensitivity to the profile's shape.
- `brooks_ref` is Brooks' reference case (D-T at 75 eV, 1e20 m⁻³,
  B = 5 T at 87° from the normal, f_D = 0.25 and a 3 Te drop set with
  `sheath_fd` and `sheath_drop`, collisions on). It is printed beside his
  numbers, not checked. Flan's W⁰ ionizes within about 0.06 mm (OpenADAS),
  several times nearer the wall than Brooks' 0.40 mm, so deep in the
  magnetic presheath: it gains less of the drop and comes back sooner, at
  a lower charge and nearer the normal. That difference comes from the
  ionization rates, not the sheath.

## The sheath

- **Energy.** Unit tests release ions of charge 1 and 4 at rest in front
  of the wall, with the field at 30°, and check that they hit it with
  $Ze\Delta\phi$ to $10^{-3}$, for both models and time steps from
  $10^{-10}$ to $10^{-8}$ s.
- **Impact angles.** `reg_sheath_angles` pushes D$^+$ test ions from
  $10\rho_s$ through the `"borodkina"` field, as the main loop does, and
  compares their impact angles with Borodkina and Tsvetkov's PIC-checked
  distributions at 45° and 60°. Energy is conserved to $4\times10^{-4}$ of
  the drop. The distributions agree in shape and width, and their means to
  within a few degrees, which is how much the mean moves with how the ions
  start (the paper doesn't say exactly).
- **Prompt redeposition.** `reg_prompt_redep`'s `drop0` variant has the
  sheath on with almost no drop and recovers Fussmann's model. Its
  variants at field angles from 2° to 20° show how much the sheath raises
  prompt redeposition, and that `"brooks"` and `"borodkina"` give nearly
  the same answer.

### Impact angles in detail

D⁺ test ions start 10 ρ_s from a slab wall with a Maxwellian at Ti
shifted by c_s along B (only those moving toward the wall), and fall
through the `"borodkina"` sheath field with no collisions, taking the
same steps as Flan's main loop, sub-steps near the wall included. Two
checks:

- **Energy conservation, to 1e-3 of the drop.** Each ion should hit with
  its starting energy plus e(φ(start) − φ_wall), whatever its orbit. This
  is the exact check of the field and the near-wall push.
- **The impact angle distribution** against Borodkina and Tsvetkov's
  model curves, read off their figure: the mean within 5° and the
  standard deviation within 3°. Their paper doesn't say how the
  Maxwellian is shifted, and the shift moves the mean by several degrees
  (29° to 39° at 60° for 0.5 to 2 c_s), so the mean's tolerance is wide.
  At 45° Flan's distribution lies on theirs; at 60° it has the same shape
  and width, about 4° nearer the normal.

## D⁺ impacts

`reg_sheath_impacts` makes the sputtered source on the slab with
synthetic yield tables flat in angle, and checks:

- With a constant yield, the source is the same with both values of
  `sput_impact_opt`.
- With a yield linear in energy, $Y_\text{eff}$ is the slope times the
  mean impact energy, and that is the drop plus the flux-weighted mean
  starting energy, worked out from the shifted Maxwellian, within its
  counting error, at field angles from 0° to 85° and $T_i/T_e$ from 0.5
  to 2.
- With $\mathbf{B}$ along the normal, the field only adds to the speed
  along it, so the distribution of impact angles follows from the
  starting Maxwellian and the drop.
- In Borodkina and Tsvetkov's two cases the mean angle matches the test
  ions at the same plasma (from `reg_sheath_angles`) to within the grid's
  error.

It also prints the source from RustBCA's D on W with both options at a
few $T_e$ and field angles. `reg_sheath_angles` checks the push the test
ions use against the main loop and against the paper.

### In detail

With `sput_impact_opt = "sheath"`, the sputtered source averages the yield
over the energies and angles D⁺ test ions hit the wall with after falling
through the sheath field (`Sheath::ImpactTable`). The test ions start
10 ρ_s out with a Maxwellian at Ti shifted by c_s along B, weighted by
their speed along B. The field is static, so each hits with its starting
energy plus the drop, and the flux-weighted mean starting energy is Ti
(across B) plus an integral over the shifted Maxwellian along B
(`check_sheath_impacts.py`), about 0.5 Te + 3 Ti in all; the `"formula"`
energy has 2 Ti. The variants are named by their parts (see
`reg_sheath_impacts.cpp`): the table and plasma (`const`, `lin`, `bor`,
`dw`), then the field's angle to the normal (`a<deg>`), Te (`te<Te>`),
Ti / Te (`ti<r>`, moved onto the impact table's grid) and `formula`. The
script checks:

- Every `"sheath"` run: no test ion lost, energy conserved to 1e-3 of the
  drop, and the histograms add up to the ion flux and the source.
- `const` (Y = 0.02): the same source with both options.
- `lin` (Y = 1e-3 E / eV, flat in angle): the yield is 1e-3 times the
  mean impact energy, which is the drop plus the mean starting energy
  within 4 standard errors (from the spread of the starting energies and
  the 2000 test ions).
- `lin_a0`: with B along the normal the field only adds to the speed
  along it, so the angles follow from the starting Maxwellian and the
  drop; the flux-weighted mean within 4 standard errors.
- `bor_a45`, `bor_a60`: the flux-weighted mean angle against the
  sampler's at the same plasma (`reg_sheath_angles_a<alpha>_sampler`),
  within 4 standard errors plus 2°. The table takes λ_D / ρ_s to the
  nearest power of 2, and these cases, with a large Debye length, are
  sensitive to it: at 45° (λ_D / ρ_s = 0.18) a factor √2 moves the mean
  angle by up to 2°.

The `dw` runs print the mean impact energy, angle, yield and source with
both options, not checked.

## Impurity projectiles

`reg_proj_sputter` has D⁺ flow onto a wall at y min of the slab with 2%
C and 1% O (densities over $n_e$) flowing in with it. Each projectile's
ions hit with the formula's energy for their charge, and sputter W with
their own RustBCA table. The W atoms are followed for 20 steps only,
without atomic physics or collisions, so they fly straight off the wall
the way they started. After the run, the same source is made again from
the same options and atoms are started from it as the main loop starts
them. The checker then checks:

- Each projectile's rate is the ion flux times its density over $n_e$
  times the sum over its charge states of $f_q Y_\text{eff}(q)$, with
  the yields averaged over the thermal energies by the checker's own
  integration of the tables, and the rates add up to the source.
- With coronal charge states, the fractions against the checker's own
  coronal equilibrium from the ADF11 files.
- The atoms started: their share by projectile and charge; the ion's
  thermal energy, which goes as $Y(E)\,e^{-x}$; and the atom's energy,
  Thompson's distribution cut off at that projectile's $\Lambda$ times
  the ion's energy.
- The atoms the run followed (on the CPU, or the GPU with `_gpu`): their
  mean speed off the wall against the births'.

The variants are `fixed` (C⁴⁺ and O⁶⁺) and `coronal`, at $T_e = T_i$ of
20 eV or another (`_te10`, `_te50`), and on the GPU (`_gpu`).

## Wall regions

`reg_wall_regions` has `reg_self_sputter`'s slab and plasma, but only
parts of the wall at y min are tungsten. The case writes its own wall
regions file, in the slab's $(X, Y)$, with the wall the line
$Y = -0.025$ m:

- an arch, coverage 1: a box with a notch cut out of its bottom, so the
  wall goes in and out of it, through a concave polygon;
- a patch, coverage 0.4, listed after the arch and overlapping it, so it
  wins where they overlap;
- a band, coverage 1, limited to $-0.01 < Z < 0.01$ m.

Every edge the wall crosses is inside a cell, so most elements are
partly covered. The checker works out each element's coverage on its
own, by a scanline along the wall: each polygon covers the stretches
between where the wall crosses its edges, taken in pairs. It then
checks:

- The coverage against the saved one, to $10^{-12}$.
- Every element's rate in every frame is its flux times the yield times
  its area times its coverage, to $10^{-12}$. The plasma is uniform, so
  the rate per covered area is the same on every covered element and 0
  off them, and the source is the sum of the elements' rates.
- With self-sputtering at a constant yield $Y_0 = 0.5$ (`cov_self`),
  each element's self-sputtered rate is $Y_0 c$ times the rate that
  landed on it, and 0 on uncovered elements, though atoms land there
  too.
- The GPU runs (`_gpu`) have the same coverage and source as the CPU
  ones, and the same shares redeposited and self-sputtered within the
  statistics.

`check_wall_regions.png` shows the coverage and the sputtered rate per
unit area on the wall, with the regions' outlines.

## Yields

!!! note "To do"
    Compare the D on W yields with Eckstein's tabulated values (Eckstein,
    2007; Eckstein, 2002) and the Bohdansky-Eckstein fit, at normal
    incidence and as a function of angle, and add the plots here. Expected
    features: a threshold of roughly 200 eV at normal incidence, and at
    high energy a yield that rises toward grazing incidence before falling
    near 90°.

<!--
Plots to add, made with `python python/rustbca_yields.py --plot-only
data/sputtering/D_on_W.h5 --save-plots ...` plus the reference data:

![D on W yield vs. energy, RustBCA and Eckstein](../assets/images/sputtering/D_on_W_energy_eckstein.png)

![D on W yield vs. angle, RustBCA and Eckstein](../assets/images/sputtering/D_on_W_angle_eckstein.png)
-->

## Running

```bash
export OPENADAS_ROOT=<directory with scd50/ and acd50/>
for v in p01 p03 p1 p3 p10 b4 full drop0 brooks_ref p01_gpu p1_gpu drop0_gpu; do
    <build dir>/reg_prompt_redep $v
done
for m in brooks borodkina; do for a in 2 5 10 20; do
    <build dir>/reg_prompt_redep ${m}_a$a
done; done
for v in a45 a60 a45_sampler a60_sampler; do <build dir>/reg_sheath_angles $v; done
python <flan>/regression/make_impact_tables.py
for v in const_a60 const_a60_formula lin_a0 lin_a60 lin_a85 lin_a60_ti0.5 \
        lin_a85_ti2 bor_a45 bor_a60; do
    <build dir>/reg_sheath_impacts $v
done
for te in 20 50 100; do for a in 60 85; do
    <build dir>/reg_sheath_impacts dw_te${te}_a$a
    <build dir>/reg_sheath_impacts dw_te${te}_a${a}_formula
done; done
for v in fixed fixed_te10 fixed_te50 coronal coronal_te10 coronal_te50 \
        fixed_gpu coronal_gpu coronal_te10_gpu; do
    <build dir>/reg_proj_sputter $v
done
python <flan>/regression/make_self_tables.py
for v in cov cov_self cov_gpu cov_self_gpu; do
    <build dir>/reg_wall_regions $v
done
python <flan>/regression/check_redeposition.py .
python <flan>/regression/check_sheath_angles.py .
python <flan>/regression/check_sheath_impacts.py .
python <flan>/regression/check_proj_sputter.py .
python <flan>/regression/check_wall_regions.py .
```

`reg_prompt_redep` reads the D on W table from `data/sputtering/` and the
OpenADAS rates from `OPENADAS_ROOT`; its runs take about one (p01) to
several (p10) minutes each on 16 cores. The sheath angle runs take about
2 (a45) and 4 (a60) minutes on 16 cores, and a few seconds for the
`_sampler` variants. `reg_sheath_impacts` needs the tables
`make_impact_tables.py` writes in the working directory, and its `bor`
variants are checked against the `_sampler` outputs of
`reg_sheath_angles`, so run them in the same directory. `reg_proj_sputter`
reads the D, C and O on W tables, and for `coronal` the C and O rates of
year 89 from `OPENADAS_ROOT`; its runs take a few seconds.
`reg_wall_regions` reads the D on W table and the OpenADAS rates, and for
`cov_self` the table `make_self_tables.py` writes; it writes its regions
file in the working directory, and its runs take a few seconds.

## References

- G. Fussmann et al., "High-Z elements as target materials in fusion
  devices", in *Plasma Physics and Controlled Nuclear Fusion Research
  1994*, IAEA, Vol. 2, p. 143 (1995).
- I. E. Borodkina and I. V. Tsvetkov, "Modelling of charged particle
  dynamics in the sheath and plasma-facing surface sputtering", *Physics
  Procedia* **71**, 25 (2015).
- J. N. Brooks, "Near-surface sputtered particle transport for an oblique
  incidence magnetic field plasma", *Phys. Fluids B* **2**, 1858 (1990).
- W. Eckstein, "Sputtering yields", in *Sputtering by Particle Bombardment*,
  Topics Appl. Phys. **110**, 33 (2007).
- W. Eckstein, "Calculated sputtering, reflection and range values",
  IPP Report 9/132 (2002).
