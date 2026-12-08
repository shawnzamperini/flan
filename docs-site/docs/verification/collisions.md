# Collisions and the Thermal Force

## Thermal force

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
  as for tungsten (see [The time step](../physics/thermal-force.md#the-time-step)).
- **Sub-cycling recovers the force.** One time step with $s_0 \approx 3$
  is split into 30 sub-steps, and the kick matches 30 times the exact
  kick of one such sub-step, well above the kick without sub-cycling. A
  step that doesn't need splitting gives exactly the same result as with
  sub-cycling off.
