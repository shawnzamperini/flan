# Orbits and the Push

Flan follows each impurity ion along its full orbit, gyromotion
included. No guiding-center approximation is made. For a heavy impurity
such as tungsten, the gyroradius in the scrape-off layer is comparable to
the size of the turbulent structures and to the distance a sputtered atom
travels before it ionizes, so the guiding-center picture breaks down
where it matters most. Each particle is pushed through the background's
electric and magnetic fields with the Boris algorithm, and between
pushes its charge state and velocity are changed by ionization and
recombination and by Coulomb collisions.

## Each time step

Every particle being followed advances by one time step,
`imp_time_step`, through these steps in order:

1. **Ionization and recombination** (`imp_iz_recomb = "on"`): the charge
   state may change. See
   [Ionization and Recombination](ionization-recombination.md).
2. **Collisions** (`imp_collisions = "nanbu"`): the velocity is scattered
   by the background ions and electrons, which also gives the friction and
   thermal forces. See [Collisions](collisions.md) and
   [Thermal Force](thermal-force.md).
3. **Boris push**: the velocity is updated by the Lorentz force (below),
   with the sheath's field added next to a wall (see
   [The Sheath](plasma-wall/sheath.md)).
4. **Step**: the position moves by $\mathbf{v}\,\Delta t$, and the
   particle's time advances.
5. **Anomalous diffusion** (`imp_anom_diff_rad` or `imp_anom_diff_binorm`
   above 0): charged particles take a random step across the field. See
   [Anomalous Diffusion](anomalous-diffusion.md).
6. **Boundaries**: a particle that leaves its cell for another zone
   carries on there; at the grid's edges it is absorbed, wrapped around,
   put back in at the core, or lands on a wall.
7. **Statistics**: each particle's weight, velocity and charge are added
   to the cell it's in, for the output's density, flow and charge.

Finished particles are replaced by new ones until all `imp_num` have
been started. A particle is also stopped once it has been followed for
`imp_max_time`. Every step runs on the CPU (OpenMP) or the GPU (CUDA),
with the same physics either way (see
[Architecture](../developer/architecture.md#the-main-loop)).

## Coordinates

The background is given on a computational grid $(x, y, z)$ that is
generally curvilinear, e.g., field aligned. The Lorentz force is much
simpler to evaluate in Cartesian space, so each particle carries its
position on the grid and two velocities:

- $(v_X, v_Y, v_Z)$: the Cartesian velocity, which the Boris push
  updates.
- $(v_x, v_y, v_z)$: the velocity in computational coordinates, which
  moves the particle on the grid.

After the Cartesian velocity has been updated, the computational velocity
is found with the reciprocal (contravariant) basis vectors $\nabla x$,
$\nabla y$, $\nabla z$:

$$
v_x = \frac{\partial x}{\partial X} v_X + \frac{\partial x}{\partial Y} v_Y
    + \frac{\partial x}{\partial Z} v_Z
$$

and similarly for $v_y$ and $v_z$. The basis vectors are stored at the
cell centers and interpolated to the particle's position.

## The Boris push

The Boris algorithm is the standard method for pushing charged particles
through electric and magnetic fields. It is second-order accurate and
time reversible. A magnetic field alone does no work, and the algorithm
conserves energy exactly in that case, so the gyro-orbit doesn't drift
over the many gyroperiods a particle is followed for.

**Leapfrog staggering.** Positions and velocities are staggered by half a
time step:

$$
\mathbf{x}_n = \mathbf{x}(t_n), \qquad \mathbf{v}_n = \mathbf{v}(t_n - \Delta t/2).
$$

Particles start with their position and velocity at the same time, so the
velocity is pushed back by half a step before they're followed.

**The push.** With the charge-to-mass ratio $q/m$ ($q = Ze$ for charge
state $Z$), the velocity is advanced from $\mathbf{v}_n$ to
$\mathbf{v}_{n+1}$:

1.  Half an electric kick:

    $$
    \mathbf{v}^- = \mathbf{v}_n + \frac{q}{m}\mathbf{E}\,\frac{\Delta t}{2}
    $$

2.  Rotation about $\mathbf{B}$. With

    $$
    \mathbf{t} = \frac{q}{m}\mathbf{B}\,\frac{\Delta t}{2}, \qquad
    \mathbf{s} = \frac{2\mathbf{t}}{1 + |\mathbf{t}|^2},
    $$

    $$
    \mathbf{v}' = \mathbf{v}^- + \mathbf{v}^- \times \mathbf{t}, \qquad
    \mathbf{v}^+ = \mathbf{v}^- + \mathbf{v}' \times \mathbf{s}
    $$

3.  The second half of the electric kick:

    $$
    \mathbf{v}_{n+1} = \mathbf{v}^+ + \frac{q}{m}\mathbf{E}\,\frac{\Delta t}{2}
    $$

The rotation leaves $|\mathbf{v}^+| = |\mathbf{v}^-|$, so all the change
in energy comes from the electric field. The computational velocity is
then found from the new Cartesian one, and the particle moves:

$$
\mathbf{x}_{n+1} = \mathbf{x}_n + \mathbf{v}_{n+1}\,\Delta t.
$$

The push is `Boris::update_velocity_cpu` in `src/boris.cpp` on the CPU
and `update_velocity_kernel` in `src/cuda/boris.cu` on the GPU, one
thread per particle. On the GPU the arithmetic of each step is in single
precision, while the particle's position, velocity and time are kept in
double (see [CPU and GPU Code](../developer/cpu-gpu.md#precision-on-the-gpu)).

## Fields at the particle

Before the push, $\mathbf{E}$ and $\mathbf{B}$ are found at the particle's
position and time:

1. Each Cartesian component, and the magnitude, is interpolated
   trilinearly in space between the centers of the cell the particle is
   in and its neighbors on the particle's side, at the two background
   frames either side of the particle's time.
2. The two are interpolated linearly in time to the particle's time.
3. The interpolated vector is rescaled to the interpolated magnitude.

Interpolation keeps the fields continuous as a particle crosses cell
boundaries and frames. With fields constant in each cell, particles get
unphysical kicks at every boundary and drift off the field line. In time
it matters for time-dependent drifts such as the polarization drift.

The rescaling in step 3 is a trade-off. An interpolated vector is almost
always shorter than the true field, which would make the gyroradius
wrong. Rescaling gets the orbit right, at the cost of a small
discontinuity at cell boundaries. A particle spends far more time inside
a cell than crossing a boundary, so the orbit matters more.

Some backgrounds need more care:

- **Gkeyll**: the grid's points sit at different toroidal angles, so the
  Cartesian components of a vector turn from one to the next. Each
  corner's vector is turned to the particle's angle before they're
  blended. The parallel electric field is far smaller than the
  perpendicular one, and any tilt between the interpolated $\mathbf{b}$
  and $\mathbf{E}$ would swamp it, so it is kept on its own and added
  back along the interpolated $\mathbf{b}$.
- **HERMES**: neighboring y cells are on different field lines at the
  same z, so the plasma and $\mathbf{E}$ are interpolated in y along the
  field line instead (see
  [HERMES Backgrounds](../user-guide/backgrounds/hermes.md#how-the-background-is-built)).
- **Next to a wall**, the sheath's field, far thinner than a cell, is
  added to $\mathbf{E}$ as an analytic function of the distance from the
  wall, and particles that can reach it are pushed in sub-steps (see
  [The Sheath](plasma-wall/sheath.md)).

## Neutrals

Neutral particles ($Z = 0$) are followed in the same loop as the ions.
With $q = 0$ both electric kicks vanish and $\mathbf{t} = \mathbf{s} = 0$,
so $\mathbf{v}_{n+1} = \mathbf{v}_n$: a neutral moves in a straight line
at constant velocity, unaffected by the fields. It has no Coulomb
collisions and can't recombine, so its velocity changes only when it
ionizes; from then on it gyrates.

## The time step

The time step has to resolve the gyration of the fastest-gyrating
charge state the particles reach, with some steps to spare: the
gyroperiod is $2\pi m/(ZeB)$, about 12 µs for W⁺ at 1 T and $Z$ times
less for W$^{Z+}$. A step of 10⁻⁸ s gives tens of steps per orbit for
the charge states usual in the scrape-off layer. The collisions and
ionization put their own limits on the step, which Flan checks and
handles by sub-cycling (see [Collisions](collisions.md) and
[Ionization and Recombination](ionization-recombination.md#choosing-the-time-step)).

The step is the same for every particle. `imp_time_step_opt =
"variable"` and `imp_time_step_min` are accepted but not used yet.

## Options

| Option | What it sets |
|---|---|
| `imp_time_step` | The time step (s) |
| `imp_max_time` | The longest a particle is followed (s) |
| `imp_atom_num`, `imp_mass_amu` | The impurity |

See [Input Options](../reference/input-options.md#time-step).

## Limitations

- The fields are those of the background at its resolution, interpolated;
  structure finer than a cell isn't there, except the sheath, which is
  added analytically.
- The impurities are trace: they don't change the background or its
  fields, and they don't interact with each other.

## Verification

The gyration and the ExB, polarization, grad-B and curvature drifts are
checked against the single-particle results in
[Orbits and Drifts](../verification/drifts.md).
