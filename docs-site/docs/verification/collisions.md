# Collisions and the Thermal Force

Two regression cases check the [collisions](../physics/collisions.md)
and the [thermal force](../physics/thermal-force.md) against fluid
results on the [slab](../user-guide/backgrounds/slab.md):

| Case | Checks | Fluid result |
|---|---|---|
| `reg_friction` | Tungsten at rest (or carbon at the ion temperature) in a flowing plasma is dragged up to the flow speed | Spitzer slowing-down time (between two Maxwellians for carbon) |
| `reg_thermal_force` | Tungsten (or carbon) in a plasma with parallel heat fluxes drifts against them | The drift where friction cancels $Z^2(\beta_i \nabla T_i + 0.71 \nabla T_e)$, with Stangeby's mass-dependent $\beta_i$ (2.61 for W in D, 2.05 for C in D) |

Their variants change the charge state (`z10`, `z5`, `c4`), turn
collision sub-cycling off (`_nosub`), keep one species' heat flux
(`_ions`, `_elec`), turn the thermal force off (`_off`) or run on the
GPU (`_gpu`); they're listed at the top of each file.

## What is checked

Each variant is checked against two things:

- **The fluid result, to 10%.** This is the physics check.
- **What the collision model should give at the run's time step, to 3%**
  plus the statistical error. Flan's collision model (Nanbu's) sits a few
  percent below the fluid result at any finite time step, by an amount
  that can be calculated (see [The time step](../physics/thermal-force.md#the-time-step)). This
  tighter check catches changes the 10% check would let through.

The model's expectation is worked out for an impurity that is slow next
to the ions, so the carbon variants (`c4`, `c4_ions`), which start at the
ion temperature, are checked against fluid only. For them the fluid
check is not circular: the heat-flux skew is fitted to the heavy limit,
and how the thermal force changes with the impurity's mass comes only
from the collisions.

Some variants are meant to miss the fluid result: those with collision
sub-cycling off, which show what sub-cycling corrects, and
`reg_thermal_force z10_elec`, where the default cap on sub-steps is too
small for the electrons (see the note at the top of
`reg_thermal_force.cpp`). The script recognizes them from the inputs:
most of the force being checked comes from a species whose sub-steps are
still more collisional than the target. Their table entry reads `miss
(expected)` and doesn't count as a failure; they are still held to the
model's expectation.

The numbers in the table (slowing-down times, drifts) can also be
compared between versions of the code.

## Effective thermal-force coefficients

After the checks, the script prints the thermal-force coefficients of the
`reg_thermal_force` runs: the β_i and α_e of F = Z² (β_i ∇T_i + α_e ∇T_e)
that Flan's drift corresponds to. At force balance the friction m_z ν_s
v_drift cancels the thermal force, so each coefficient is −m_z ν_s v_drift
/ (Z² ∇T). `z10_ions` gives β_i, `z10_elec` gives α_e, and the runs with
both heat fluxes give their sum. These numbers are for comparison only and
are not checked.

The friction rate ν_s is taken two ways. The fluid (Spitzer) rate gives the
coefficient that a fluid code would infer from Flan's drift. Flan's own
rate, measured by the `reg_friction` run with the same plasma, time step
and sub-cycling, isolates the force Flan actually applies. The two differ
by Nanbu's friction shortfall at a finite step. Because the friction and
the thermal force fall short by about the same factor, the drift is closer
to fluid than either force is on its own.

The table also lists three references:

- What the collision model should give at the run's step.
- The heavy-limit fluid value (2.65 or 0.71) that the heat-flux skew is
  fitted to. Getting it back is a consistency check, not an independent
  one.
- Stangeby's mass-dependent β_i(μ), with μ = m_z / (m_z + m_i).

∇T is not an input of the slab. It is the gradient that would carry the
run's heat flux in a collisional plasma (Braginskii's conductivities).

## Unit tests of the thermal force

The tests in `tests/test_thermal_force_cpu.cpp` use the slab background
(`bkg_source = "slab"`): a uniform plasma with the magnetic field along
$x$ and ion and electron heat fluxes along the field with
$\epsilon = 0.1$ (`slab_heat_flux_i` and `slab_heat_flux_e`). The
regression case `regression/reg_thermal_force.cpp` checks the drift at
force balance in a full run, for tungsten and for carbon (see [What is checked](#what-is-checked)).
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
  as for tungsten (see [The time step](../physics/thermal-force.md#the-time-step)).
- **Sub-cycling recovers the force.** One time step with $s_0 \approx 3$
  is split into 30 sub-steps, and the kick matches 30 times the exact
  kick of one such sub-step, well above the kick without sub-cycling. A
  step that doesn't need splitting gives exactly the same result as with
  sub-cycling off.

## Running

```bash
for v in z10 z10_nosub z5 z10_gpu c4; do <build dir>/reg_friction $v; done
for v in z10 z10_ions z10_elec z10_nosub z10_off z10_gpu z5 c4_ions; do
    <build dir>/reg_thermal_force $v
done
python <flan>/regression/check_collisions.py .
```

The runs take from seconds to a few minutes each on a laptop.
