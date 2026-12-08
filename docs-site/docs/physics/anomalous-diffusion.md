# Anomalous Diffusion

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

## Directions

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

## The step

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

## The geometric drift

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

## Fields and interpolation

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

## Time step

The rms step, $\sqrt{2D\Delta t}$, must be small next to the cells, so
that the directions and the geometric drift hold over one step. At the
start of a run Flan prints the rms step in each direction against the
smallest cell width along it, and warns if the step is above a tenth of
that width. Lower `imp_time_step` if it does. The check is on the
smallest cell, so going somewhat above the threshold often makes little
difference elsewhere; halving or quartering the time step and comparing
is the way to tell.

## Turbulent backgrounds

On a turbulent background the diffusion adds to the transport the
background already resolves. Flan can't tell a turbulent SOLEDGE3X or
HERMES run from a steady one, so it doesn't refuse; it prints a warning
when either coefficient is above 0 on a Gkeyll background. A small
diffusion on a coarse turbulent run, standing in for what the grid
doesn't resolve, is a possible use.

## Implementation

The per-particle step is `AnomDiffusion::step_one` in
`include/anom_diffusion_hd.h`, shared by the CPU and the GPU. The
`AnomDiffusion::Diffusion` class (`include/anom_diffusion.h`,
`src/anom_diffusion.cpp`) works out the fields, prints the step size and
warnings, and steps the particles on the CPU (`step_cpu`, with OpenMP).
Its device copy (`to_device`) is used by the GPU kernel
(`AnomDiffusion::step_gpu`, `src/cuda/anom_diffusion.cu`), one thread per
particle with the particle's generator. The time spent is reported as
"Anomalous diffusion" in the timing summary.

## Limitations

- **Constant coefficients.** $D$ is the same everywhere, for every
  charge state and in every frame. A profile $D(\rho)$ would also need
  the drift from the gradient of $D$.
- **No pinch.** There is no convective velocity across the field, only
  diffusion.
- **A model, not physics.** The coefficients stand in for transport the
  background doesn't resolve, and have to be chosen, e.g., to match the
  background's own anomalous coefficients or a measurement.

## Verification

`reg_anom_diffusion` compares the counts in each cell and frame with the
diffusion equation with absorbing walls, on the straight slab and, for
the geometric drift, the bent slab; see
[Anomalous Diffusion](../verification/diffusion.md) in Verification.
