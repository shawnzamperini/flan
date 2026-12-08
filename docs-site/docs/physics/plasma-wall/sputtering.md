# Sputtering

Ions from the background plasma that hit a wall knock atoms out of it. This
is physical sputtering, and it's the main source of impurities such as
tungsten from divertor targets. How many atoms come out per incident ion is
the sputtering yield $Y$, which depends on the projectile, the wall
material, and the ion's energy and angle of incidence.

With `imp_source_opt = "sputter"`, Flan follows the atoms the background
plasma sputters off the wall of a SOLEDGE3X background, off the targets of
a HERMES background, or off a wall face of the slab background. Impurity
ions in the plasma, such as C or O, can sputter it too
([Impurity ions sputtering the wall](#impurity-ions-sputtering-the-wall)). The
sheath's electric field pulls the ions they become back to the wall
([The sheath](sheath.md#the-sheath)), and with `sput_self = "on"` the impurities
landing on the wall sputter more of it
([Self-sputtering](redeposition.md#self-sputtering)). All of this runs on GPUs
as well as the CPU. The regression cases `reg_prompt_redep`,
`reg_sheath_angles`, `reg_sheath_impacts`, `reg_self_sputter` and
`reg_reflection` check it (see `regression/README.md`).

## Where the yields come from

The yields are computed with [RustBCA](https://github.com/lcpp-org/RustBCA)
(Drobny and Curreli, 2021), a binary collision approximation (BCA) code.
A BCA code follows the incident ion and the target atoms it sets moving
through a series of two-body collisions, and counts the target atoms that
leave the surface with enough energy to escape.

RustBCA is installed into the `flan` conda environment when the
environment is set up (see [Installation](../../user-guide/installation.md#rustbca)),
pinned to version 3.0.0 (commit `51bee88`). The tables are made ahead of
time with `python/rustbca_yields.py`, which calls RustBCA's
`sputtering_yield` function, and are kept in the repository in
`data/sputtering/`. Running Flan doesn't need RustBCA, only making a new
table does.

`sputtering_yield` simulates a single-element, semi-infinite target with a
flat surface. It uses RustBCA's default models, which can't be changed
through that function:

| Setting | Model |
|---|---|
| Interatomic potential | Kr-C |
| Electronic stopping | Lindhard-Scharff, nonlocal (`LOW_ENERGY_NONLOCAL`) |
| Mean free path | Liquid (amorphous target) |
| Scattering integral | Mendenhall-Weller quadrature |
| Surface binding | Average (`AVERAGE`), with the target's surface binding energy $E_s$ |
| Bulk binding | Individual, with bulk binding energy $E_b$ |

These are written into each table file along with the RustBCA version, so
it's always known how a table was made.

### Angle convention

The angle of incidence is measured from the surface normal, in degrees: 0
is head-on and 90 is grazing.

## How Flan uses a table

A table is read by `Sputtering::YieldTable` (`src/sputtering.cpp`), which
checks it as it's read: the run stops with a message if a dataset is
missing, the yield has the wrong shape, there are fewer than two energies
or angles, the energies aren't positive and increasing, the angles aren't
increasing within 0 to 90°, or a yield is negative.

The yield at energy $E$ and angle $\theta$ is bilinearly interpolated,
linear in $\log_{10} E$ and in $\theta$. $Y$ itself is interpolated rather
than $\log Y$, because $Y = 0$ below threshold. Outside the table:

- Below the lowest energy, $Y = 0$. Tables start below threshold, so this
  is the right answer, not an extrapolation.
- Above the highest energy, the yield at the highest energy is used.
- Angles are clamped to the table's range, so 90° uses the largest angle
  in the table (89° for the default angles).

## Sputtered source

With `imp_source_opt = "sputter"`, Flan finds the wall surfaces and
calculates the rate atoms are sputtered off each surface element in each
background time frame (`Sputtering::Source`),

$$
S = \Gamma\, Y_\text{eff}\, A,
$$

using the plasma in the element's plasma cell. The yield table is set with
`sput_table_file`, and its target must be the impurity being followed
(`imp_atom_num`).

### Ion flux onto the wall

Ions move along the field with the parallel flow $u_\parallel$ and across it
with the $\mathbf{E}\times\mathbf{B}$ drift, so their velocity into the wall
is $-(u_\parallel\hat{\mathbf{b}} + \mathbf{v}_E)\cdot\hat{\mathbf{n}}$, where
$\hat{\mathbf{n}}$ is the element's normal (pointing into the plasma) and
$\mathbf{v}_E = \mathbf{E}\times\mathbf{B}/B^2$. The flux is

$$
\Gamma = n_i \max\left(0,\ -(u_\parallel\hat{\mathbf{b}} + \mathbf{v}_E)\cdot\hat{\mathbf{n}}\right),
$$

with $n_i = n_e$. The parallel flow and the drift are perpendicular,
separate parts of the motion: the parallel flow is the part along
$\hat{\mathbf{b}}$, and $\mathbf{v}_E$ has no part along it. Near a
divertor target, where the field hits the wall at a grazing angle and
$\hat{\mathbf{b}}\cdot\hat{\mathbf{n}}$ is small, the drift can carry as
many ions onto the wall as the parallel flow. In a turbulent background it
also carries the turbulent fluctuations, so the source changes from frame
to frame. The grad-B drift in the background's flow isn't used, since it's
mostly a magnetization flow that doesn't carry ions onto the wall.

`sput_flux_opt = "parallel"` leaves out the $\mathbf{E}\times\mathbf{B}$ part,
and `sput_bohm_floor = "on"` makes the parallel flow onto the wall at least
the sound speed $c_s = \sqrt{e(T_e + T_i)/m_i}$ (the Bohm criterion), for
backgrounds whose flow next to the wall is too slow.

### Impact energy and effective yield

`sput_impact_opt` sets where the energies and angles the ions hit the
wall with come from. By default (`"sheath"`) they come from D$^+$ test
ions pushed through the sheath field (see
[below](#d-impacts-from-the-sheath)); `"formula"` uses the formula in
this section and a fixed angle. The formula sets out what goes into the
impact energy, so it comes first.

Without `sput_proj_*`, only the background ions sputter (impurity ions
can be added, see
[below](#impurity-ions-sputtering-the-wall)). Electrons are far too light: one can give
a W atom at most $4m_e M/(m_e + M)^2 \approx 10^{-5}$ of its energy, far
below the binding energy. $T_e$ comes in only because the electrons set
the sheath potential the ions are accelerated by. An ion gains energy
falling through the sheath and presheath in front of the wall,

$$
E_\text{sheath} = Z\left[-\tfrac{1}{2}T_e\ln\!\left(2\pi\frac{m_e}{m_i}\left(1 + \frac{T_i}{T_e}\right)\right) + \tfrac{1}{2}T_e\right],
$$

the floating sheath drop plus $\tfrac{1}{2}T_e$ for the presheath, about
$3.3\,T_e$ for deuterium at $T_i = T_e$. On top of that is its thermal
energy. The ions hitting a wall are weighted toward the fast ones (by
their speed into it), so their thermal energy has the distribution
$p(\varepsilon) = (\varepsilon/T_i^2)\,e^{-\varepsilon/T_i}$, with mean
$2T_i$. The mean impact energy is $E_\text{sheath} + 2T_i$.

The yield is averaged over these energies at the fixed angle
`sput_angle_val` (60° by default),

$$
Y_\text{eff} = \int_0^\infty Y(E_\text{sheath} + \varepsilon)\, p(\varepsilon)\, d\varepsilon.
$$

This matters near threshold, where the yield rises steeply, so the yield
at the mean energy can be far from the mean yield. The integral is done
with the midpoint rule on 300 points up to $30\,T_i$, since the yield's
kink at threshold would spoil a Gauss-Laguerre rule.

The sheath formula assumes no secondary electron emission from the wall,
which would make the drop smaller.

### D⁺ impacts from the sheath

The formula leaves out what the sheath does to the ions' direction. With
the field at a grazing angle, the magnetic presheath turns the ions from
along $\mathbf{B}$ toward the wall, but only partly, so the angle they
hit at depends on the field's angle and the plasma, and goes with their
energy: the ions that come in fast along $\mathbf{B}$ are turned least.
Near threshold the yield of D on W rises steeply with both energy and
angle, so a fixed angle can be far off. With `sput_impact_opt =
"sheath"` (the default) Flan instead pushes D$^+$ test ions through the
same sheath field the impurities feel (`sheath_model`, with
`sheath_fd` and `sheath_drop`), and averages the yield over what they
hit with (`Sheath::sample_impacts`, `Sheath::ImpactTable`).

**The test ions.** Each push is one-dimensional: a flat wall, a uniform
$\mathbf{B}$ at the angle $\theta$ to its normal, and the potential of
the sheath model as a function of the distance from the wall. The ions
start $10\rho_s$ from the wall, where the field is negligible, with a
Maxwellian at $T_i$ shifted by $c_s = \sqrt{e(T_e + T_i)/m_i}$ along
$\hat{\mathbf{b}}$ toward the wall (the flow the Bohm criterion asks for
at the sheath's edge). Only those moving toward the wall along
$\mathbf{B}$ enter, and each is weighted by its speed along $\mathbf{B}$,
its share of the flux into the sheath. They're pushed by the Boris
scheme at 100 steps per gyroperiod, sub-stepped near the wall as in the
main loop (see [Sub-stepping near the wall](sheath.md#sub-stepping-near-the-wall)),
and the velocity where each crosses the wall gives its impact energy and
its angle from the normal. An ion that goes back past $20\rho_s$ or
hasn't hit after 2000 gyroperiods is counted as lost. The field is
static and $\mathbf{B}$ does no work, so each ion hits with its starting
energy plus the drop; how far that holds (about $10^{-4}$ of the drop) is
saved with the output.

**The table.** In units of $\rho_s$, $c_s$ and $T_e$, an ion's path
depends only on $\theta$ (which also sets how the drop is split), $T_i/T_e$
and $\lambda_D/\rho_s$, so impact energies scale with $T_e$ and the
angles don't change. Flan makes a table on a grid of these: 0.5° in
$\theta$ (up to 89.5°), 0.1 in $\ln(T_i/T_e)$ and a factor of 2 in
$\lambda_D/\rho_s$, with 2000 test ions at each point. Only the points
the run's wall elements and frames fall on are made, at the start of the
run, in parallel. A point takes from a fraction of a second at moderate
angles to over a second near grazing incidence on 16 cores, and a
divertor typically needs about a hundred points. Each element in each
frame uses its nearest point, with the energies times its own $T_e$.

**The effective yield** is then the flux-weighted average over the
point's test ions $k$,

$$
Y_\text{eff} = \sum_k w_k\, Y(T_e\,\varepsilon_k, \alpha_k),
\qquad \sum_k w_k = 1,
$$

with $\varepsilon_k$ the impact energy over $T_e$ and $\alpha_k$ the
angle, and the mean impact energy and angle saved in the output are the
same averages. `sput_angle_val` isn't used.

**Mean impact energy.** It's the drop plus the flux-weighted mean energy
the ions start with: $T_i$ across $\mathbf{B}$, and along it the shifted
Maxwellian weighted by speed, together about
$\tfrac{1}{2}T_e + 3T_i$. The formula's $\tfrac{1}{2}T_e$ for the
presheath and $2T_i$ for an unshifted Maxwellian give about $T_i$ less.
The extra $T_i$ comes from the ions entering the sheath already flowing
at $c_s$, which the formula counts only through $T_e$.

**Limitations.**

- The $\mathbf{E}\times\mathbf{B}$ part of the flux (see
  [Ion flux onto the wall](#ion-flux-onto-the-wall)) gets the same
  energies and angles as the parallel part.
- The test ions see a uniform plasma and field and no collisions, and
  start the same way everywhere.
- The grid in $\lambda_D/\rho_s$ is coarse: a point can be up to a factor
  $\sqrt{2}$ off. At $\lambda_D/\rho_s \sim 0.01$ (dense, cold divertor
  plasmas) that moves the mean angle a few tenths of a degree, at
  $\sim 0.2$ (low density, strong field) by up to 2°.
  Along a target the mean angle steps by about that much where the
  elements cross from one point to the next.
- 2000 test ions resolve the distribution down to about 1/2000 of the
  flux. Where the plasma is cold enough that only the far tail of the
  ions is above threshold, the source comes out exactly 0, where
  `"formula"`, which integrates its thermal distribution to $30\,T_i$,
  gives a tiny one. Those places sputter many orders of magnitude less
  than the hot ones, so the total isn't affected.
- The sheath model's drop has no secondary electron emission.
- The test ions are pushed on the CPU, before the impurities are
  followed, whether those are followed on the CPU or the GPU.

### Impurity ions sputtering the wall

Light impurities in the plasma, such as C, O, B or He, hit the wall too.
They're a small part of the ion flux, but they're heavier than D, so they
can give a W atom more of their energy, and they're more highly charged,
so the sheath accelerates them more. Their yields are higher and their
thresholds lower, and where the plasma is cold enough that D barely
sputters, a few percent of them can make most of the source.

`sput_proj_atom_nums` lists them by atomic number, and for each one
`sput_proj_concs` gives its ion density as a fraction $c_k$ of $n_e$,
`sput_proj_tables` its yield table on the wall material, and
`sput_proj_charges` and `sput_proj_openadas_years` its charge states (see
[Input Options](../../reference/input-options.md#impurity-projectiles)). For C and O at 2% and
1% of $n_e$, in coronal equilibrium:

```cpp
inpts["sput_proj_atom_nums"] = "6, 8";
inpts["sput_proj_concs"] = "0.02, 0.01";
inpts["sput_proj_tables"] = "<flan>/data/sputtering/C_on_W.h5, "
    "<flan>/data/sputtering/O_on_W.h5";
inpts["sput_proj_charges"] = "coronal";
inpts["sput_proj_openadas_years"] = "89, 89";
inpts["openadas_root"] = "<directory with scd89/ and acd89/>";
```

**Flux.** The impurity ions are taken to flow into the wall with the
background ions, so species $k$'s flux is $c_k\Gamma$, with $\Gamma$ the
background ion flux above (its parallel and $\mathbf{E}\times\mathbf{B}$
parts alike). The background ions' own density stays $n_e$: the
impurities don't dilute them.

**Charge states.** With a fixed charge (an integer in
`sput_proj_charges`) all of a species' ions hit in that state. With
`"coronal"` they hit in the coronal-equilibrium distribution at the
element's $n_e$ and $T_e$, from the species' OpenADAS ionization (scd) and
recombination (acd) rates, which balance between neighboring states:

$$
\frac{f_{q+1}}{f_q} = \frac{S_q}{\alpha_{q+1}}.
$$

$c_k$ is the density of the species' ions, so the fractions are over the
ions only ($q \ge 1$), adding up to 1. The ladder stops where a rate is
at the floor OpenADAS fills empty entries with.

**Rate.** Each charge state $q$ falls through $q$ times the drop, so its
sheath energy is $E_\text{sheath}(q)$ above with $Z = q$. Its thermal
energy has the same distribution $p(\varepsilon)$ at $T_i$ as the
background ions', and its effective yield $Y_{\text{eff},k}(q)$ is
averaged the same way, with the species' own table. The rate is

$$
S = \Gamma A \left[ Y_\text{eff} + \sum_k c_k \sum_q f_{k,q}\, Y_{\text{eff},k}(q) \right],
$$

the first term the background ions'. The `yield` saved in the output is
the bracket: atoms sputtered per background ion.

**With `sput_impact_opt = "sheath"`**, each impurity charge state gets
test ions of its own, pushed through the same sheath field as the D$^+$
ones, with its mass (from its yield table) and charge. Ions of charge $q$
are accelerated through the presheath's $\tfrac{1}{2}T_e$ along
$\mathbf{B}$, so they enter the magnetic presheath drifting at
$\tfrac{1}{2}m u^2 = q\,\tfrac{1}{2}T_e$, with a Maxwellian at $T_i$ on
top (the background ions drift at $c_s$, as above). They start
$10\rho_s$ from the wall, or 10 of their own gyroradii if those are
bigger. Their mean impact energy is the formula's plus $\tfrac{1}{2}T_i$
(a drifting Maxwellian weighted by its flux has $\tfrac{1}{2}mu^2 +
\tfrac{5}{2}T_i$, against the formula's $2T_i$), where the background
ions' is the formula's plus $T_i$. Only charge states with more than
$10^{-3}$ of a species' ions get test ions; rarer ones use the formula.
Each charge state with test ions adds as many points to the impact table
as the background ions have, so coronal C and O can make the table a few
times slower to build.

**Starting the atoms.** An atom is sputtered by one of the projectiles
(the background ions or an impurity charge state) in proportion to the
atoms each sputters at its element (see
[Starting the sputtered atoms](#starting-the-sputtered-atoms)), and its
energy is cut off at that projectile's $\Lambda$: 0.23 for C and 0.29 for
O on W, against 0.043 for D. The atoms impurities sputter start much
faster, so they get further into the plasma before ionizing.

**Limitations.**

- The concentrations are given, the same everywhere along the wall and
  in every frame, and the impurity ions flow in with the background
  ions. Forces that move them along the field relative to the background
  ions, such as the thermal force, aren't in their flux.
- Coronal equilibrium at the wall's $T_e$ leaves out transport. Ions
  reaching the wall come along the field from hotter plasma, where they
  were ionized further, and they don't have time to recombine, so they're
  usually in higher states than coronal equilibrium at the wall gives.
  Fixed charges bracket it: a run with each species at a likely upper
  charge (e.g. C$^{4+}$, O$^{6+}$) beside the coronal run gives the
  range.
- The impurities' thermal energy is at $T_i$, the background ions'
  temperature.
- The background ions aren't diluted, so their flux is overestimated by
  up to $\sum_k q_k c_k$ (14% for C$^{4+}$ at 2% and O$^{6+}$ at 1%).
  Where the impurities make most of the source, this hardly matters.

`reg_proj_sputter` (in `regression/`) checks each projectile's rate, the
coronal fractions, and the atoms started from the source against their
expected distributions, and that the atoms a CPU or GPU run follows leave
the wall as fast as those predict.

### Output

The source is saved in the `sputtering` group (see
[Output File](../../reference/output-file.md#the-source)).
A summary is printed at the start of the run: the total rate, the ion
flux onto the wall and how much came from each part, and the flux-weighted
mean impact energy, angle and yield, and with `"sheath"` the size of the
table. With impurity projectiles, a line for each projectile gives its
rate, its share of the source, its yield per ion of its own and its mean
charge onto the wall and of the ions that sputter.

## Starting the sputtered atoms

With `imp_source_opt = "sputter"`, every particle is a W atom sputtered off
the wall (`Sputtering::Source::sample_birth`), and the `imp_*start_opt`,
`imp_zone_start_val`, `imp_temp_start_opt` and `imp_init_charge` options
aren't used:

1. **Which element and when.** Each time frame stands for the times
   nearer to it than to any other frame, a window of length $\Delta t$, so
   an element sputters $S\,\Delta t$ atoms in it. A frame and element are
   picked with that weight, and the time uniformly in the frame's window.
2. **Where.** Uniformly along the element's face and its range of
   toroidal angle, a thousandth of a cell inside the plasma cell, so the
   atom doesn't start in the wall cell.
3. **Which ion sputtered it.** With impurity projectiles, first which
   projectile and charge, in proportion to the atoms each sputters at the
   element; without them it's always the background ions, and nothing is
   drawn. Near threshold only the fast ions sputter,
   so the energy $E_i$ of the ion is picked from the ions that sputter,
   whose energies go as $Y(E)\,p(\varepsilon)$, the same integrand as
   $Y_\text{eff}$, with the projectile's table and its charge's sheath
   energy. With `sput_impact_opt = "sheath"`, one of the point's test ions
   is picked with weight $w_k Y_k$ instead, which gives its energy.
4. **How fast.** The atom's energy is from the Thompson distribution,
   $f(E) \propto E/(E + E_b)^3$, with the target's surface binding energy
   $E_b$ from the yield table (8.79 eV for W). The distribution is cut off
   at the most energy the ion can give a target atom in one collision,
   $\Lambda E_i$ with $\Lambda = 4m_1m_2/(m_1 + m_2)^2$ (0.043 for D on W,
   0.23 for C and 0.29 for O),
   and sampled exactly by inverting its cumulative distribution. So near
   threshold, where most D on W sputtering is, the atoms are slow: a
   300 eV ion can give a W atom at most 13 eV.
5. **Which way.** A cosine distribution about the element's normal.

The atoms start neutral. Each one's weight, the number of real atoms/s it
stands for, is $\bar{S}/N$, where $\bar{S}$ is the total rate averaged over
the frames' windows and $N$ = `imp_num`, so the densities come out in
m$^{-3}$. (A "manual" run does the same with `imp_source_scale_fact` in
place of $\bar{S}$.) The atoms are picked in proportion to where they're
sputtered, so they all have the same weight. If nothing is sputtered, the
run stops.

## Limitations

- **Pure, fresh targets.** Each table is for a single-element target with
  nothing implanted in it. A real wall holds deuterium and other
  impurities near its surface, and can be rough, both of which change the
  yield.
- **Physical sputtering only.** Chemical sputtering, sputtering of loosely
  bound surface atoms (ad-atoms) and evaporation aren't included.
- **Threshold region.** Near threshold, the yield depends strongly on the
  surface binding model and $E_s$, and BCA codes are least accurate there.
  For D on W this is the energy range that matters most at typical
  divertor temperatures, so the uncertainty in the yield is largest where
  it counts.
- **No sputtering by other impurities** in the plasma, or by the
  followed impurity on a wall of another material. Only the followed
  impurity is reflected, off its own wall material (W on W), and the
  D$^+$ isn't.
- **Reflection at low energy.** BCA is least reliable at the tens of eV
  most W lands with, and there RustBCA and TRIM.SP differ by a factor of
  2 to 3 in $R_N$ (see [Validation](../../verification/self-sputtering.md#reflection)).
- **Reflected atoms are neutral** and start where the particle hit. The
  table's atoms are for a flat, fresh surface, and a point's distribution
  is represented by 256 atoms.
- **D$^+$ impacts from a one-dimensional model.** The D$^+$ energies and
  angles come from test ions in a uniform plasma and the analytic sheath
  field (see [D⁺ impacts from the sheath](#d-impacts-from-the-sheath)),
  with the $\mathbf{E}\times\mathbf{B}$ part of the flux given the same
  ones. With `sput_impact_opt = "formula"` every ion hits at the fixed
  `sput_angle_val`. The impurities' own impacts come from the push.
- **Gkeyll plasma from the end cell.** On Gkeyll targets everything but
  $\hat{\mathbf{b}}\cdot\hat{\mathbf{n}}$ comes from the end cell, whose
  center can be well up the field line from the plate. A finer grid
  near the targets would bring it closer.
- **Atoms start on the staircase.** An atom starts at a staircase face,
  but its direction is about the outline's normal, which can be tilted
  from the face's. A direction that points back through the face goes
  into the wall cell, and the atom is absorbed on its first step (with
  `s3x_chi_absorb = "on"`). For a cosine distribution, that's 0.8% of
  atoms where the two normals are 10° apart, 7% at 30° and 15% at 45°.
  Starting positions are also off the real wall by up to about a cell.
- **Sputtered atoms' distributions.** The Thompson energy and cosine
  angle distributions are the usual approximations. RustBCA could give the
  real distributions for each impact energy and angle instead.

## References

- J. Drobny and D. Curreli, "RustBCA: A high-performance
  binary-collision-approximation code for ion-material interactions",
  *J. Open Source Softw.* **6**, 3298 (2021).
- W. Eckstein, "Sputtering yields", in *Sputtering by Particle Bombardment*,
  Topics Appl. Phys. **110**, 33 (2007).
- W. Eckstein, "Calculated sputtering, reflection and range values",
  IPP Report 9/132 (2002).
- W. Eckstein, "Sputtering, reflection and range values for plasma edge
  codes", IPP Report 9/117 (1998).
- W. Eckstein, "Self-sputtering and reflection", IPP Report 9/54 (1985).
- M. W. Thompson, "The energy spectrum of ejected atoms during the high
  energy sputtering of gold", *Philos. Mag.* **18**, 377 (1968).
- G. Fussmann et al., "High-Z elements as target materials in fusion
  devices", in *Plasma Physics and Controlled Nuclear Fusion Research
  1994*, IAEA, Vol. 2, p. 143 (1995).
- J. N. Brooks, "Near-surface sputtered particle transport for an oblique
  incidence magnetic field plasma", *Phys. Fluids B* **2**, 1858 (1990).
- I. E. Borodkina and I. V. Tsvetkov, "Modelling of charged particle
  dynamics in the sheath and plasma-facing surface sputtering", *Physics
  Procedia* **71**, 25 (2015).
- P. C. Stangeby, "The Chodura sheath for angles of a few degrees between
  the magnetic field and the surface of divertor targets and limiters",
  *Nucl. Fusion* **52**, 083012 (2012).
- D. Coulette and G. Manfredi, "Kinetic simulations of the Chodura and
  Debye sheaths for magnetic fields with grazing incidence", *Plasma Phys.
  Control. Fusion* (2016), arXiv:1509.04479.
