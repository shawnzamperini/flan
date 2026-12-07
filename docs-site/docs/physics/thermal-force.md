# Thermal Force

An impurity ion in a plasma with a temperature gradient along the magnetic
field is pushed toward the hotter side. This is the thermal force. For a
heavy impurity of charge state $Z$ in a collisional plasma it is

$$
F_\text{th} = 0.71\,Z^2\,\nabla_\parallel T_e + 2.65\,Z^2\,\nabla_\parallel T_i ,
$$

with the temperatures in energy units. It grows as $Z^2$, like the friction
with the main ion flow that it usually competes with, and the balance of
the two has a lot to say about whether impurities stay near a target or
leak upstream.

Flan does not add this force as a term in the equation of motion. It comes
out of the [collision model](collisions.md), once the background particles
an impurity collides with are sampled from the right distribution. This
page explains how, where the needed heat fluxes come from, and how well
it works.

!!! note "Where it is available"
    The thermal force needs the parallel heat fluxes of the background.
    Flan gets them from SOLEDGE3X backgrounds (from the fluxes on the phi
    faces, or calculated from the conduction for files without them, such
    as 2D runs; `s3x_heat_flux`), from HERMES backgrounds (calculated from
    the conduction, `hermes_heat_flux = "conduction"`), from Gkeyll
    backgrounds (from the third moments, or calculated from the conduction
    for runs without them; `gkyl_heat_flux`) and from the slab
    (`slab_heat_flux_i` and `_e`). It runs on the CPU and the GPU, with the
    same sampler. For other backgrounds a warning at the start of the run
    says the thermal force isn't included.

## Where the force comes from

Coulomb collisions are much stronger with slow particles than with fast
ones: the collision rate goes as $1/g^3$, where $g$ is the relative speed.

In a plasma with a temperature gradient, the particles arriving at a point
from the hot side are faster than those arriving from the cold side. Since
there is no net flow (beyond the plasma's flow velocity), the slower
particles from the cold side must be slightly more numerous to make up for
it. An impurity sitting there is therefore hit from both sides, but the
particles from the cold side are slower and collide with it more
effectively. The net push is toward the hot side.

The same lopsidedness of the distribution is what carries heat down the
temperature gradient. So the thermal force and the conductive heat flux
are two faces of one thing: the background distribution isn't a
Maxwellian. A Maxwellian is symmetric about the flow velocity, carries no
heat flux, and gives no thermal force, no matter how the temperature
varies in space.

This is why the Nanbu collision model, which samples the colliding
background particle from a Maxwellian, has no thermal force by itself, and
also how to give it one: sample from the skewed distribution instead.

## The skewed distribution

With `imp_thermal_force = "on"` (the default), the background ion or
electron that an impurity collides with is sampled from

$$
f = f_M \left[1 + \epsilon\, w_\parallel \left(a + b\,w^2 + c\,w^4\right)\right],
$$

where $f_M$ is the Maxwellian with the local density, flow and
temperature, $\mathbf{w} = (\mathbf{v} - \mathbf{u})/v_\text{th}$ is the
velocity relative to the flow in units of the thermal speed
$v_\text{th} = \sqrt{T/m}$, and $w_\parallel$ is its component along the
magnetic field. Two things describe the skew.

### Its size, $\epsilon$

$$
\epsilon = \frac{q_\parallel}{n\,T\,v_\text{th}},
$$

where $q_\parallel$ is the species' parallel conductive heat flux,
positive along $\mathbf{B}$. $n T v_\text{th}$ is the plasma's thermal
energy density moving at the thermal speed, roughly the largest heat flux
it could carry, so $\epsilon$ is the heat flux as a fraction of that.
$\epsilon = 0$ is a Maxwellian, and $|\epsilon| \sim 0.1$ is a mild skew.
Each species has its own $\epsilon$.

### Its shape, $a$, $b$ and $c$

The shape says at which speeds the particles lean along the heat flux and
at which against it. It is set by three conditions on the skewed
distribution:

1. **No extra flow.** The flow is already in the Maxwellian's drift, so
   the skew must not add any.
2. **The heat flux is $q_\parallel$.**
3. **The push on a slow, heavy impurity is right.** The push is
   proportional to the average of $w_\parallel^2 (a + b w^2 + c w^4)/w^3$
   over the Maxwellian, which weights slow particles heavily.

The first two alone give the lowest-order shape, $w_\parallel (w^2/5 - 1)$
(Grad's 13-moment distribution, $c = 0$). It carries the right heat flux
but puts too much of the lean on slow particles, so it pushes too hard.
With the heat flux of a collisional plasma, $q_\parallel =
-\kappa \nabla_\parallel T$ with Braginskii's conductivities, it would
give $3.31\,Z^2 \nabla_\parallel T_i$ from the ions and
$1.90\,Z^2 \nabla_\parallel T_e$ from the electrons.

The third condition fixes this. Writing the wanted push as a fraction
"push" of the lowest-order shape's, the three conditions give

$$
c = \frac{1 - \text{push}}{25}, \qquad b = \frac{1}{5} - 14c, \qquad a = -1 + 35c .
$$

| Species | Push | Thermal force it gives |
|---|---|---|
| Ions | 0.80 | $2.65\,Z^2\,\nabla_\parallel T_i$ |
| Electrons | 0.37 | $0.71\,Z^2\,\nabla_\parallel T_e$ |

A push below 1 moves the lean to faster particles, which collide less. The
electron value is much lower because collisions with ions slow fast
electrons far less than slow ones, so the real distortion of the electron
distribution sits at high speeds.

The push is a property of the background's distribution, not of the
impurity. The values above are those of a collisional (fluid) plasma, and
the electron one is for a hydrogenic plasma ($Z_\text{eff} = 1$).

## Where the heat fluxes come from

$q_\parallel$ of each species is saved with the background in the output
file (`q_par_i` and `q_par_e`, in W/m²).

### SOLEDGE3X and HERMES

For a SOLEDGE3X background whose plasma files have the fluxes on the cell
faces (`fluxn` and `fluxE`, saved by 3D runs with `saveFluxes`), Flan
computes $q_\parallel$ for the ions and electrons from them. These are the
fluxes SOLEDGE3X's own equations use, so no temperature gradient is taken
and no conductivity is assumed.

- **Only the conductive part is used.** `fluxE` is the total energy flux.
  The part carried by the flow, $(\tfrac{5}{2}T + \tfrac{1}{2}m u_\parallel^2)$
  times the particle flux, is subtracted, because the flow is already in
  the Maxwellian's drift. What is left is the heat flux that goes with the
  skew.
- **The fluxes on the toroidal ($\phi$) faces are used.** The magnetic
  field is mostly toroidal, so the parallel fluxes cross these faces,
  while the fluxes on the poloidal faces are mixed with the cross-field
  transport. The flux through a $\phi$ face is the parallel flux times
  $b_\phi$ and the face's area, which is divided out. A cell's value is
  the average of its two $\phi$ faces.
- **The normalization is checked.** One constant, $C$, converts the saved
  fluxes to physical units. Flan fits it by comparing the saved particle
  flux with the parallel flow it already reads, prints it at the start of
  the run for each species, and compares it with the expected
  $-2\pi c_0/a_0$. A difference of more than 5% stops the run, since the
  heat fluxes couldn't be trusted.

The plasma files must have the face fluxes for both species, in every
frame, or the run stops.

Files without the face fluxes, which includes every 2D run, get
$q_\parallel = -\kappa_\parallel \nabla_\parallel T$ instead, with
Braginskii's conductivity and the run's own flux limiters. `s3x_heat_flux`
chooses between the two; by default the face fluxes are used when the
files have them. See
[Heat fluxes](../running/soledge3x.md#heat-fluxes) on the SOLEDGE3X page
for how the conduction is calculated and how well it agrees with the face
fluxes. HERMES backgrounds are calculated from the conduction in the same
way (see [HERMES](../running/hermes.md)).

### Gkeyll

A Gkeyll run can save the third moments of each species' distribution,
$M_{3\parallel} = \int v_\parallel^3 f\,d^3v$ and
$M_{3\perp} = \int v_\parallel v_\perp^2 f\,d^3v$ (the `M3par` and `M3perp`
files). Half the mass times their sum is the parallel flux of kinetic
energy. Subtracting the part carried by the flow, as for SOLEDGE3X, leaves
the conductive heat flux:

$$
q_\parallel = \tfrac{m}{2}\left(M_{3\parallel} + M_{3\perp}\right)
  - \tfrac{1}{2} m n u_\parallel^3
  - u_\parallel\left(\tfrac{3}{2} n T_\parallel + n T_\perp\right),
$$

with $n$, $u_\parallel$, $T_\parallel$ and $T_\perp$ from the
BiMaxwellian moments. This is the heat flux of Gkeyll's own distribution,
so no conductivity is assumed, and it holds whether or not the plasma is
collisional. Gkeyll's $v_\parallel$ is along $\mathbf{b}$, so
$q_\parallel$ is positive along B as Flan's is. Every frame must have the
third moments of both species, or the run stops. At the few points where
$n$ or $T$ comes out zero or negative, $q_\parallel$ is set to 0 and the
number of such points is reported.

Runs without the third moments get
$q_\parallel = -\kappa_\parallel \nabla_\parallel T$ instead, with
Braginskii's conductivity. The gradient is taken along the grid's $z$, which
follows the field line. Gkeyll runs often scale their collision
frequencies down (`nu_frac`), and the conductivity, inversely proportional
to the collision frequency, should use the same scaling: set
`gkyl_nu_frac` to the run's value. Gkeyll runs are kinetic because they
are not very collisional, and there Braginskii's conduction can be several
times the heat flux of the distribution itself. No flux limiter is applied
unless `gkyl_kappa_limit_e` and `_i` are set; when they are compared with
the third moments, values well below the usual fluid ones (0.2 to 0.5) may
be needed. Saving the third moments is better than either. `gkyl_heat_flux`
chooses between the two; by default the moments are used when the first
frame has them. See [Gkeyll files](../running/running-flan.md#gkeyll-files)
for how to ask Gkeyll for them.

From the moments, the ion skew is usually small in the interior but can
exceed 1, and is then capped (see [Sampling](#sampling)), at the points
next to the sheaths and where the density is low. Impurities started at
the targets see more capped samples than those in the interior.

## Sampling

A velocity is drawn from the skewed distribution by rejection. The
candidates come from an envelope $f_M\,G$ that is at least $f$ at every
velocity, with

$$
G(w) = 1 + |\epsilon| \left(|a|\,w + |b|\,w^3 + |c|\,w^5\right),
$$

which bounds the skew factor $F = f/f_M$ because $|w_\parallel| \le w$.
A candidate is kept with probability $\max(F, 0)/G$. The envelope is a
mixture of four isotropic distributions, each easy to draw from: the
Maxwellian, with weight 1, and $w^k f_M$ for $k = 1, 3, 5$, with weights
$|\epsilon|\,|a|\,\langle w\rangle$, $|\epsilon|\,|b|\,\langle w^3\rangle$
and $|\epsilon|\,|c|\,\langle w^5\rangle$ (averages over the unit
Maxwellian: $\langle w\rangle = 1.60$, $\langle w^3\rangle = 6.38$,
$\langle w^5\rangle = 38.3$). For $w^k f_M$, $w^2$ is a sum of
$(k + 3)/2$ exponentials of mean 2, and the direction is uniform.

On average a sample takes as many candidates as the envelope's total
weight, about $1 + 2|\epsilon|$ for the ion and electron shapes: 1.14 at
$\epsilon = 0.07$ and 3.0 at $|\epsilon| = 1$. A bound on $F$ taken
from its largest value up to some speed would be much looser, since $F$
grows as $w^5$: up to $5\,v_\text{th}$ it is $1 + 32|\epsilon|$ for the
ion shape and $1 + 59|\epsilon|$ for the electron shape, so that many
draws per sample. Where $q_\parallel = 0$, a single Maxwellian draw is
made, exactly as with the option off.

The expansion behind the skewed distribution assumes $\epsilon$ is small,
and two things happen where it isn't. Both are counted.

| What | When | What is done |
|---|---|---|
| Clipped draw | $F < 0$: the skew factor is negative in the tails | The draw is dropped |
| Capped skew | $\lvert\epsilon\rvert > 1$ | $\epsilon$ is set to $\pm 1$ |

Clipping makes the sampled distribution carry less heat flux than asked
for. For the ion shape, the sampled heat flux is 99% of the target at
$\epsilon = 0.07$, 84% at $|\epsilon| = 0.3$ (0.9% of the candidates
clipped) and 60% at $|\epsilon| = 1$. For the electron shape it is 91%
at $\epsilon = 0.1$ and 51% at $|\epsilon| = 1$. The density is kept,
and the flow and temperature change a little: at $|\epsilon| = 0.3$ with
the ion shape the mean moves by $0.006\,v_\text{th}$ toward the hot
side and the temperature rises by 0.8%.

The counts are printed at the end of the run and saved in the
`thermal_force` group of the output file, for ions and electrons:

| Attribute | Meaning |
|---|---|
| `samples` | Background particles sampled with a skew |
| `draws` | Candidates drawn, kept or not |
| `negative` | Clipped draws |
| `eps_capped` | Samples where $\lvert\epsilon\rvert$ was capped at 1 |

`negative / draws` is about the share of the distribution that was clipped. If it
is more than a percent or so, or if many samples were capped, the heat
flux is too large for the expansion in much of the region the impurities
are in, and the thermal force there is only approximate.

## Tests

The tests in `tests/test_thermal_force_cpu.cpp` use the slab background
(`bkg_source = "slab"`): a uniform plasma with the magnetic field along
$x$ and ion and electron heat fluxes along the field with
$\epsilon = 0.1$ (`slab_heat_flux_i` and `slab_heat_flux_e`). The
regression case `regression/reg_thermal_force.cpp` checks the drift at
force balance in a full run, for tungsten and for carbon (see below).
`regression/check_collisions.py` also turns each drift into the
coefficients it corresponds to, $\beta_i = -m_z \nu_s v_\text{drift} /
(Z^2 \nabla_\parallel T_i)$ and the same for $\alpha_e$, for comparison
with the fluid values.

- **The kick is the right size.** Tungsten at rest is collided millions
  of times, and its mean change in velocity along the field is compared
  with the exact expectation for Nanbu's model at that time step. It
  agrees within the statistical error (2 to 3%) for ions and electrons, at
  a time step long enough ($s_0 = 3$) that the kick is well below its
  small-step value. The kick is against the heat flux, there is none
  across the field, and none with the option off.
- **The small-step limit is the textbook force.** With Braginskii's heat
  flux, the force in the limit of a small time step is $2.65\,Z^2
  \nabla_\parallel T_i$ and $0.71\,Z^2 \nabla_\parallel T_e$, to 0.2%.
  This is a calculation, not a simulation: it ties together the collision
  rate in Nanbu's $s$, the conductivities and the fitted shapes.
- **Force balance.** Tungsten left to collide with ions that carry a heat
  flux and don't flow doesn't come to rest. It drifts against the heat
  flux at the speed where friction cancels the thermal force, and that
  speed matches the expected one within the statistical error (2%). Its
  temperature settles at the ions'.
- **Light impurities.** The skew is fitted for a slow, heavy impurity,
  so how the force changes with the impurity's mass comes only from the
  collisions. Carbon (C$^{4+}$ in deuterium, starting at the ion
  temperature) drifts at the speed set by Stangeby's mass-dependent
  coefficient,
  $\beta_i = 3(\mu + 5\sqrt{2}\,Z^2(1.1\mu^{5/2} - 0.35\mu^{3/2}) - 1)
  / (2.6 - 2\mu + 5.4\mu^2)$ with $\mu = m_z/(m_z + m_i)$, which is
  about $2.05\,Z^2$ for C in D against $2.65\,Z^2$ in the heavy limit.
  The friction here is that between two Maxwellians, since carbon at the
  ion temperature is not slow next to the ions. Measured against Flan's
  own friction rate, the force is a few percent below Stangeby's value,
  as for tungsten (see [The time step](#the-time-step)).
- **Sub-cycling recovers the force.** One time step with $s_0 \approx 3$
  is split into 30 sub-steps, and the kick matches 30 times the exact
  kick of one such sub-step, well above the kick without sub-cycling. A
  step that doesn't need splitting gives exactly the same result as with
  sub-cycling off.

## The time step

Nanbu's model turns the relative velocity of each sampled pair by an
angle that depends on $s \propto \Delta t / g^3$ of that pair (see
[Collisions](collisions.md#the-nanbu-model)). The thermal force comes
from the slowest background particles, which have the largest $s$. Once
their $s$ is large they are already deflected as much as they can be, and
a longer time step adds nothing more. The force per unit time therefore
falls as the time step grows.

Let $s_0$ be $s$ for a background particle at the thermal speed hitting an
impurity at rest. For ions:

| $s_0$ | Thermal force, relative to a small step | Drift at force balance, in $\epsilon\,v_\text{th}$ |
|---|---|---|
| $\to 0$ | 1.00 | $-0.48$ |
| 0.1 | 0.83 | $-0.45$ |
| 1 | 0.51 | $-0.39$ |
| 3 | 0.30 | $-0.32$ |
| 10 | 0.11 | $-0.22$ |

The friction on a slow impurity falls too, though less, so the drift at
which the two balance is less affected than the force.

For the same time step, $s_0$ of the electrons is about
$\sqrt{m_i/m_e} \approx 60$ times that of the ions. In hot, thin plasma
both are small. In cold, dense plasma the ion value is usually still
small, but the electron one may not be, and the electron thermal force is
then underestimated. $s_0$ grows with density and $Z^2$, and falls with
temperature as $T^{-3/2}$.

### Sub-cycling

A smaller `imp_time_step` would fix this, but it slows down everything
else. Instead, Flan splits only the collision. When $s_0$ of a time step
is above a target, the collision is done as $n$ collisions of
$\Delta t / n$, each with a newly sampled background particle:

$$
n = \min\left(n_\text{cap},\ \left\lceil \frac{s_0}{s_\text{target}} \right\rceil\right)
$$

The impurity then meets $n$ background particles in the step in place of
one, and each sub-step has $s_0 / n$. The plasma at the impurity's
position is interpolated once for all of them, and the impurity's
velocity is updated after each. Ions and electrons are handled
separately, each with its own $s_0$. Where $s_0$ is already at or below
the target, nothing changes.

The target sets how close the forces get to their small-step values, as
long as the cap isn't reached:

| Target | Ion thermal force | Electron thermal force | Friction |
|---|---|---|---|
| 0.1 | 0.83 | 0.91 | 0.88 |
| 0.03 (default) | 0.91 | 0.96 | 0.94 |
| 0.01 | 0.95 | 0.98 | 0.97 |

The shortfall shrinks slowly, as about $s_\text{target}^{2/3}$, because
there are always some background particles slow enough to have $s > 1$
(those below $s_0^{1/3}$ thermal speeds), and the forces lean heavily on
the slow ones. Getting within a percent would take a target near 0.001.

The cap limits the cost in very collisional plasma. Once $s_0$ exceeds
$s_\text{target}\,n_\text{cap}$ (3.84 with the defaults), the forces fall
off again as in the table above, with $s_0 / n_\text{cap}$ in place of
$s_0$. An impurity in plasma that collisional is already tied closely to
the background flow.

The two options are `imp_coll_subcycle_target` (default 0.03) and
`imp_coll_subcycle_cap` (default 128). A cap of 1 turns sub-cycling off.
It applies to all Nanbu collisions, with or without the thermal force,
and on the CPU and the GPU.

## Using it

The thermal force is on by default, so with a SOLEDGE3X or Gkeyll
background nothing needs to be set, on the CPU or the GPU: the heat fluxes
come from the face fluxes (SOLEDGE3X) or the third moments (Gkeyll) if the
files have them, and from the conduction otherwise. To compare with a run without it:

```cpp
inpts["imp_thermal_force"] = "off";
```

What Flan does in each situation:

| Situation | Result |
|---|---|
| Heat fluxes available | Thermal force included (CPU and GPU) |
| No heat fluxes (`s3x_heat_flux`, `gkyl_heat_flux` or `hermes_heat_flux` set to `"off"`) | Warning, run goes ahead without it |
| Only one species has a heat flux | Run stops |
| Option off, collisions on | Warning that the thermal force is left out |

## Limitations

- **Parallel only.** The skew is along the magnetic field. The thermal
  force from temperature gradients across the field is not included.
- **Average force only.** The skew is fitted to give the right mean force
  on a slow, heavy impurity. For lighter impurities, whose thermal speed
  isn't small next to the background ions', the collisions include the
  impurity's own motion. For carbon in deuterium this reproduces
  Stangeby's mass-dependent ion coefficient (see [Tests](#tests)); other
  mass ratios and the electron coefficient for light impurities haven't
  been checked.
- **Fitted to a collisional plasma.** The push values are those of a
  fluid closure. Where the plasma is not collisional the heat flux read
  from the background is still used as is, but the shape of the real
  distribution may differ. With a Gkeyll background the heat flux comes
  from the kinetic distribution (its third moments), but the push values
  are still the fluid ones.
- **Hydrogenic electron coefficient.** The electron push is for
  $Z_\text{eff} = 1$.
- **Large skews are approximate.** See [Sampling](#sampling).
- **A few percent low.** Even with sub-cycling the force is somewhat
  below the fluid value, and more so where the cap on sub-steps is
  reached. See [The time step](#the-time-step).

## References

- S. I. Braginskii, "Transport processes in a plasma", in *Reviews of
  Plasma Physics*, Vol. 1, p. 205 (1965).
- S. Chapman, "Thermal diffusion in ionized gases", *Proc. Phys. Soc.*
  **72**, 353 (1958).
- H. Grad, "On the kinetic theory of rarefied gases", *Commun. Pure Appl.
  Math.* **2**, 331 (1949).
- K. Nanbu, "Theory of cumulative small-angle collisions in plasmas",
  *Phys. Rev. E* **55**, 4642 (1997).
- P. C. Stangeby, *The Plasma Boundary of Magnetic Fusion Devices*, IOP
  Publishing (2000).
