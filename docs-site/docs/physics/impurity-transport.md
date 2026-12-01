# Impurity Transport

Flan follows impurity ions through a background plasma (usually from Gkeyll) by 
integrating each particle's full orbit, including its gyromotion. No 
guiding-center approximation is made. Each particle is pushed through the 
background electric and magnetic fields with the Boris algorithm, and its
charge state and velocity are updated between pushes by ionization/recombination
and Coulomb collisions.

## The main loop

Particles are held in a fixed number of *slots*. Each pass through the main loop
(`ImpurityTransport` namespace, `impurity_transport.cpp`) advances every alive
particle in the slots by one time step, `imp_time_step`:

1. **Ionization/recombination** (if `imp_iz_recomb = "on"`): the charge state
   may change based on OpenADAS rate coefficients. See
   [Ionization/Recombination](ionization-recombination.md).
2. **Collisions** (if `imp_collisions = "nanbu"`): the velocity is scattered
   by the background ions and electrons with the Nanbu model. See
   [Collisions](collisions.md).
3. **Boris push**: the velocity is updated from the Lorentz force
   (described below).
4. **Step**: the position is moved forward by $\mathbf{v}\,\Delta t$, and the
   particle's time is advanced.
   If `imp_anom_diff_rad` or `imp_anom_diff_binorm` is above 0, charged
   particles then take a random step across the field (see
   [Anomalous diffusion](#anomalous-diffusion)).
5. **Bounds check**: particles that leave the domain are absorbed, wrapped
   (periodic boundaries) or otherwise handled by the boundary conditions.
6. **Fill slots**: the slots of dead particles are filled with newly launched
   particles until none are left to follow.
7. **Find cell**: the grid cell and background time frame that contain each
   particle are found.
8. **Record statistics**: each particle's contribution to the impurity density
   and other outputs is added to the cell it's in.

The loop runs until every slot is dead and there are no particles left to 
launch. A particle is also killed once it has been followed for longer than
`imp_max_time`.

Each step has a CPU (OpenMP) and GPU (CUDA) implementation. A wrapper function
picks between them based on `use_gpu`, so the physics is the same either way.

## Coordinates

The background is defined on a computational grid $(x, y, z)$ that is generally 
curvilinear, e.g., field-aligned coordinates. The Lorentz force is much simpler to 
evaluate in Cartesian space, though, so each particle carries two velocities:

- $(v_X, v_Y, v_Z)$: the Cartesian velocity. This is what the Boris algorithm
  updates.
- $(v_x, v_y, v_z)$: the velocity in computational coordinates. This is what moves
  the particle on the grid.

After the Cartesian velocity has been updated, the computational velocity is found with the
reciprocal (contravariant) basis vectors $\nabla x$, $\nabla y$, $\nabla z$:

$$
v_x = \frac{\partial x}{\partial X} v_X + \frac{\partial x}{\partial Y} v_Y 
    + \frac{\partial x}{\partial Z} v_Z
$$

and similarly for $v_y$ and $v_z$. The basis vectors are stored at the cell 
centers, and are trilinearly interpolated to the particle's position.

## The Boris algorithm

The Boris algorithm is the standard method for pushing charged particles
through electric and magnetic fields. It is second-order accurate and 
time-reversible. A pure magnetic field does no work, and the algorithm
conserves energy exactly in that case, so the
gyro-orbit doesn't drift over the many gyro-periods a particle is followed for.

### Leapfrog staggering

Positions and velocities are staggered by half a time step (leapfrog):

$$
\mathbf{x}_n = \mathbf{x}(t_n), \qquad \mathbf{v}_n = \mathbf{v}(t_n - \Delta t/2)
$$

Particles are launched with the position and velocity at the same time, so the
velocity is pushed *backwards* by half a time step ($-\Delta t/2$) before the
main loop starts. This sets up the staggering.

### Field interpolation

Before the push, $\mathbf{E}$ and $\mathbf{B}$ are found at the particle's position and time:

1. Each Cartesian component, and the magnitude, is trilinearly interpolated in
   space between the centers of the cell containing the particle and its
   neighbors on the particle's side. This is done for the particle's nearest
   background time frame and the neighboring frame on the particle's side in
   time, so the particle's time is always between the two frames.
2. The two values are linearly interpolated in time to the particle's time.
3. The interpolated vector is rescaled to the interpolated magnitude.

Interpolation keeps the fields continuous as a particle crosses cell boundaries
and background time frames. With piecewise-constant fields, particles get
unphysical "kicks" at every boundary and drift off the field line (numerical
diffusion). Interpolating in time also matters for time-dependent drifts like the 
polarization drift.

The rescaling in step 3 is a deliberate trade-off. An interpolated vector is
almost always shorter than the true field, which would make the gyroradius
wrong. Rescaling to the interpolated magnitude gets the gyro-orbit right, at the cost of a
small discontinuity at cell boundaries. A particle spends far more time inside
a cell than crossing a boundary, so getting the orbit right matters more.

### The push

With the charge-to-mass ratio $q/m$ (where $q = Z e$ for charge state $Z$), the 
velocity is advanced from $\mathbf{v}_n$ to $\mathbf{v}_{n+1}$:

1.  **Half electric kick:**

    $$
    \mathbf{v}^- = \mathbf{v}_n + \frac{q}{m}\mathbf{E}\,\frac{\Delta t}{2}
    $$

2.  **Magnetic rotation.** With

    $$
    \mathbf{t} = \frac{q}{m}\mathbf{B}\,\frac{\Delta t}{2}, \qquad
    \mathbf{s} = \frac{2\mathbf{t}}{1 + |\mathbf{t}|^2}
    $$

    the velocity is rotated about $\mathbf{B}$ in two steps:

    $$
    \mathbf{v}' = \mathbf{v}^- + \mathbf{v}^- \times \mathbf{t}, \qquad
    \mathbf{v}^+ = \mathbf{v}^- + \mathbf{v}' \times \mathbf{s}
    $$

3.  **Second half electric kick:**

    $$
    \mathbf{v}_{n+1} = \mathbf{v}^+ + \frac{q}{m}\mathbf{E}\,\frac{\Delta t}{2}
    $$

The rotation leaves $|\mathbf{v}^+| = |\mathbf{v}^-|$, so all energy change comes
from the electric field. Finally, $(v_x, v_y, v_z)$ are calculated from the new
Cartesian velocity (see [Coordinates](#coordinates)), and the step moves the
particle:

$$
\mathbf{x}_{n+1} = \mathbf{x}_n + \mathbf{v}_{n+1}\,\Delta t
$$

### Implementation

The CPU version is `Boris::update_velocity_cpu` in `src/boris.cpp`, parallelized
over particles with OpenMP. The GPU version is `update_velocity_kernel` in
`src/cuda/boris.cu`, with one thread per particle. The two use the same push.
The GPU version builds the interpolation stencils with the helpers in
`include/cuda/interpolate.cuh`. The core of the push is:

```cpp
// Charge state times the (positive) elementary charge, divided by mass
double q_m {slots.q()[i] * -Constants::charge_e / slots.mass()};

// t vector
for (int j {}; j < 3; ++j) t[j] = q_m * B_local[j] * 0.5 * dt;
double tmag2 {t[0]*t[0] + t[1]*t[1] + t[2]*t[2]};

// s vector
for (int j {}; j < 3; ++j) s[j] = 2 * t[j] / (1.0 + tmag2);

// Half electric kick
for (int j {}; j < 3; ++j) vminus[j] = v[j] + q_m * E_local[j] * 0.5 * dt;

// Magnetic rotation
vminus_cross_t = Utilities::cross_product(vminus, t);
for (int j {}; j < 3; ++j) vprime[j] = vminus[j] + vminus_cross_t[j];
vprime_cross_s = Utilities::cross_product(vprime, s);
for (int j {}; j < 3; ++j) vplus[j] = vminus[j] + vprime_cross_s[j];

// Second half electric kick
slots.set_vX(i, vplus[0] + q_m * E_local[0] * 0.5 * dt);
slots.set_vY(i, vplus[1] + q_m * E_local[1] * 0.5 * dt);
slots.set_vZ(i, vplus[2] + q_m * E_local[2] * 0.5 * dt);
```

`Constants::charge_e` is the electron charge ($-1.602\times10^{-19}$ C), so
`q * -charge_e` is the positive ion charge $Ze$.

## Neutrals

!!! note "Neutrals are handled correctly"
    Particles in charge state $Z = 0$ are followed in the same loop as the ions and
    need no special treatment in the Boris push. With $q = 0$:

    - $q/m = 0$, so both electric kicks vanish,
    - $\mathbf{t} = \mathbf{s} = 0$, so there is no magnetic rotation,

    and $\mathbf{v}_{n+1} = \mathbf{v}_n$. A neutral moves in a straight line
    at constant velocity, as it should, and it isn't affected by the fields.

The other steps also treat neutrals correctly:

- **Collisions:** neutrals are skipped, since they don't undergo Coulomb collisions.
- **Ionization/recombination:** a neutral can ionize to $Z = 1$ but can't
  recombine, so its recombination probability is zero. Once it's ionized, the
  next Boris push uses the new charge, and the particle starts to gyrate.

A neutral's velocity can only change when it ionizes. Until then, it 
just streams through the plasma.

## Anomalous diffusion

On a turbulent background (Gkeyll, or a turbulent SOLEDGE3X or HERMES
run), impurities are carried across the field by the fluctuating
$\mathbf{E}\times\mathbf{B}$ flows the background resolves. On a steady
(transport) background those flows are averaged out, and the only
cross-field transport left is classical: gyration, the steady drifts and
Coulomb collisions. That is far smaller than the transport seen in
experiments, so impurities would stay close to the flux surface they were
born on. Transport codes make up the difference with an anomalous
cross-field diffusion coefficient, and impurity transport codes such as
DIVIMP and ERO add a random walk across the field. Flan does the same
with two options, both 0 (off) by default:

| Option | Direction |
|---|---|
| `imp_anom_diff_rad` | $\hat{\mathbf{r}}$: across the flux surfaces (m²/s) |
| `imp_anom_diff_binorm` | $\hat{\mathbf{b}}\times\hat{\mathbf{r}}$: within the flux surface, across $\mathbf{B}$ (m²/s) |

The coefficients are constant in space. There is no parallel coefficient:
transport along the field is collisional, and Flan already follows it.

### Directions

The coefficients are given for physical directions rather than for the
computational coordinates, since on most backgrounds those aren't lengths
(SOLEDGE3X and HERMES use cell indices and the toroidal angle) and one of
them mixes parallel and perpendicular motion. The radial direction is the
part of the gradient of the background's flux-surface label $\rho$ that
is perpendicular to $\hat{\mathbf{b}}$, normalized:

$$
\hat{\mathbf{r}} = \frac{\nabla\rho - (\hat{\mathbf{b}}\cdot\nabla\rho)\,\hat{\mathbf{b}}}
{|\nabla\rho - (\hat{\mathbf{b}}\cdot\nabla\rho)\,\hat{\mathbf{b}}|}
$$

and the binormal direction is $\hat{\mathbf{b}}\times\hat{\mathbf{r}}$.
$\nabla\rho$ is one of the reciprocal basis vectors the background already
has, so nothing more is needed from the files. $\rho$ is:

| Background | $\rho$ |
|---|---|
| Gkeyll | $x$ (radial) |
| SOLEDGE3X | $x$ (the psi index) |
| HERMES | $x$ (the grid's flux-surface index) |
| Slab, bent (`slab_major_radius > 0`) | $x$ ($= R$) |
| Slab, straight | $y$ (the field is along $X$, or in the $X$-$Y$ plane with `slab_b_angle`) |

### The step

Once per time step, after the position step and before the bounds check,
each alive, charged particle is moved by

$$
\Delta\mathbf{X} = \xi_r\sqrt{2D_r\Delta t}\;\hat{\mathbf{r}}
+ \xi_b\sqrt{2D_b\Delta t}\;\hat{\mathbf{b}}\times\hat{\mathbf{r}}
+ \mathbf{V}_\mathrm{geo}\,\Delta t
$$

with $\xi_r$ and $\xi_b$ independent standard normals from the particle's
random number generator (each drawn only when its coefficient is above
0). Gaussian steps give the right spread after every step, not only
after many. Only the position moves: the velocity is unchanged, so the
leapfrog staggering of the Boris push isn't disturbed and the whole
gyro-orbit moves with the particle. A step that crosses a face, a zone
boundary or a wall goes through the usual bounds check.

Neutrals aren't moved, since turbulence moves the plasma and a neutral
isn't tied to it. With both coefficients 0 nothing is set up and no
random numbers are drawn, so runs that don't use the diffusion are
unchanged, bit for bit.

### The geometric drift

A random walk along directions that change in space isn't the same as
the diffusion equation transport codes solve,

$$
\frac{\partial n}{\partial t} = \nabla\cdot\left(\mathsf{D}\,\nabla n\right),
\qquad
\mathsf{D} = D_r\,\hat{\mathbf{r}}\hat{\mathbf{r}}
+ D_b\,(\hat{\mathbf{b}}\times\hat{\mathbf{r}})(\hat{\mathbf{b}}\times\hat{\mathbf{r}})
$$

The walk alone gives $\partial n/\partial t = \partial_i\partial_j(D_{ij} n)$,
and the two differ by a drift

$$
\mathbf{V}_\mathrm{geo} = \nabla\cdot\mathsf{D}
= D_r\,\nabla\cdot(\hat{\mathbf{r}}\hat{\mathbf{r}})
+ D_b\,\nabla\cdot\big((\hat{\mathbf{b}}\times\hat{\mathbf{r}})(\hat{\mathbf{b}}\times\hat{\mathbf{r}})\big)
$$

with $\nabla\cdot(\hat{\mathbf{r}}\hat{\mathbf{r}}) = (\nabla\cdot\hat{\mathbf{r}})\,\hat{\mathbf{r}}
+ (\hat{\mathbf{r}}\cdot\nabla)\,\hat{\mathbf{r}}$.

A cylinder shows where it comes from. Symmetric steps along $R$ move
particles down the gradient of the number per unit $R$, $2\pi R\,n$,
rather than of the density $n$. With $n$ uniform there should be no
flux, but the number per unit $R$ grows with $R$, so more particles step
in across a circle than step out, and the walk alone piles them up
toward the axis. Here $\nabla\cdot(\hat{\mathbf{R}}\hat{\mathbf{R}}) = \hat{\mathbf{R}}/R$,
and the outward drift $D/R$ cancels the pile-up. The first term,
$(\nabla\cdot\hat{\mathbf{r}})\,\hat{\mathbf{r}}$, is the change of area
from one flux surface to the next; the second,
$(\hat{\mathbf{r}}\cdot\nabla)\,\hat{\mathbf{r}}$, is the bending of the
$\hat{\mathbf{r}}$ lines. Both matter most where flux surfaces bunch up
or spread out, such as near an X-point.

### Fields and interpolation

The directions and the two divergences depend only on the geometry and
$\mathbf{B}$, so they are worked out once at the start of the run, at
the cell centers, from the first time frame's $\mathbf{B}$ (the
diffusion is meant for steady backgrounds). The divergences use
second-order differences of the cell-center values along each zone
(one-sided at a zone's ends). Along a toroidal angle (SOLEDGE3X and
HERMES), the geometry is axisymmetric and the derivative is the exact
rotation about the vertical axis, which also covers runs with a single
toroidal plane.

All four vectors are stored as computational components ($\nabla x\cdot\mathbf{v}$
and so on), twelve fields of the grid's size with ghost cells filled like
the background's. A step trilinearly interpolates them to the particle's
position, using the zone's cell brackets around the position, and adds
them up, so the displacement is already in computational coordinates.
Interpolating the components rather than Cartesian vectors keeps them
exact where they are constant in the coordinates (on the bent slab
$\hat{\mathbf{r}}$ is $(1, 0, 0)$ everywhere), needs no rotation across
the faces of a toroidal wedge, and carries on smoothly across zone faces.
Where $\mathbf{B}$ is zero, or $\nabla\rho$ has no part across it, there
are no directions; the fields are 0 there and particles don't diffuse.
The number of such cells is printed if there are any.

### Time step

The rms step, $\sqrt{2D\Delta t}$, must be small next to the cells, so
that the directions and the geometric drift hold over one step. At the
start of a run Flan prints the rms step in each direction against the
smallest cell width along it, and warns if the step is above a tenth of
that width. Lower `imp_time_step` if it does. The check is on the
smallest cell, so going somewhat above the threshold often makes little
difference elsewhere; halving or quartering the time step and comparing
is the way to tell.

### Turbulent backgrounds

On a turbulent background the diffusion adds to the transport the
background already resolves. Flan can't tell a turbulent SOLEDGE3X or
HERMES run from a steady one, so it doesn't refuse; it prints a warning
when either coefficient is above 0 on a Gkeyll background. A small
diffusion on a coarse turbulent run, standing in for what the grid
doesn't resolve, is a possible use.

### Implementation

The per-particle step is `AnomDiffusion::step_one` in
`include/anom_diffusion_hd.h`, shared by the CPU and the GPU. The
`AnomDiffusion::Diffusion` class (`include/anom_diffusion.h`,
`src/anom_diffusion.cpp`) works out the fields, prints the step size and
warnings, and steps the particles on the CPU (`step_cpu`, with OpenMP).
Its device copy (`to_device`) is used by the GPU kernel
(`AnomDiffusion::step_gpu`, `src/cuda/anom_diffusion.cu`), one thread per
particle with the particle's generator. The time spent is reported as
"Anomalous diffusion" in the timing summary.

The regression case `reg_anom_diffusion` compares the counts in each
cell and time frame with the diffusion equation with absorbing walls,
on the straight slab and, for the geometric drift, the bent slab (see
`regression/README.md`).
