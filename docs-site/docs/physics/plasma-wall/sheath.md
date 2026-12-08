# The Sheath

Between the plasma and a wall there is a potential drop of about
$3T_e/e$, the floating sheath drop, which holds the electrons back so
that as many leave to the wall as ions. With the field at a grazing angle
to the wall, it's in two layers: the magnetic presheath (Chodura layer),
a few ion sound gyroradii $\rho_s = c_s/\Omega_i$ thick, where the ions
are turned from along $\mathbf{B}$ toward the wall, and the Debye sheath,
a few Debye lengths $\lambda_D$ thick, next to the wall. Both are far
thinner than a cell of the background (tens of µm and a fraction of a mm,
against mm to cm), so the background doesn't hold them. Yet a sputtered W
atom typically ionizes inside them, and their field pulls the ion back to
the wall, much harder than its gyration alone would.

`sheath_model` adds this field to the push, as an analytic function of
the distance $d$ from the wall, in the plasma cells next to a wall. It's
`"brooks"` by default, and `"off"` leaves it out (and then needs
`sput_impact_opt = "formula"`, since the D$^+$ impacts come from the same
field). The background's own
field already holds the collisional presheath, so only these two layers
are added.

## The drop and how it's split

The drop at the wall is the floating drop,

$$
\phi_\text{wall} = -\frac{T_e}{2e}\ln\!\left(2\pi\frac{m_e}{m_i}\left(1 + \frac{T_i}{T_e}\right)\right),
$$

with the plasma of the wall element's cell in each background frame
(about $2.8\,T_e$ for D at $T_i = T_e$). It's split between the layers by
the angle $\theta$ between the field and the wall's normal (Stangeby,
2012; Borodkina and Tsvetkov, 2015). The magnetic presheath takes
$-(T_e/e)\ln\cos\theta$, which grows as the field gets more grazing,
and the Debye sheath the rest, a share

$$
f_D = 1 - \frac{\ln\cos\theta}{\lambda_w},\qquad \lambda_w = \frac{e\phi_\text{wall}}{T_e}.
$$

Past Stangeby's critical angle, where $-\ln\cos\theta$ would be more
than the whole drop (about 86.5° for D at $T_i = T_e$), $f_D = 0$ and the
whole drop is in the presheath. Kinetic simulations show the Debye sheath
fading smoothly toward that angle rather than at it (Coulette and
Manfredi, 2016), but give no value to hold it at.

`sheath_fd` sets $f_D$ and `sheath_drop` sets $e\phi_\text{wall}/T_e$ in
place of these, to compare with models that fix them.

## Its shape

The two models differ in how the drop falls off with $d$:

- **`"brooks"`** is Brooks' (1990) two exponentials,
  $$
  \phi(d) = f_D\,\phi_\text{wall}\,e^{-d/2\lambda_D} + (1 - f_D)\,\phi_\text{wall}\,e^{-d/\rho_s},
  $$
  the form GITR and ERO use, so Flan compares directly with them. Brooks
  used a constant $f_D$; Flan uses the split above.
- **`"borodkina"`** is Borodkina and Tsvetkov's (2015) analytic profile: a
  Debye layer solved from Poisson's equation next to the wall, joined to
  an exponential presheath with decay length $\rho_s\sin\theta$. It has
  been checked against PIC simulations. Past the critical angle it's the
  presheath alone, anchored at the wall. Comparing it with `"brooks"`
  shows how much a result depends on the profile's shape.

$\rho_s = c_s/\Omega_i$ with $c_s = \sqrt{e(T_e + T_i)/m_i}$, and the
field is $E = -d\phi/dd$ along the element's normal, pointing at the
wall. Its integral from the wall out is the whole drop for both models.

## Distance from the wall

Each plasma cell next to a wall knows its wall elements. A particle in
one of those cells is $d$ from an element's face, measured along the
element's normal across the cell: the fraction of the way from that face
to the opposite one, times the cell's thickness along the normal. This
is exact on the slab and on HERMES's rectangular target cells. On a
SOLEDGE3X staircase it's the distance along the outline's normal, with
the same mismatch the [source](wall-surfaces.md#soledge3x-a-wall-mask) has.

The field is only added in the cells next to the wall, so in a cell
thinner than the sheath it stops at the cell's far side. The share of the
drop that leaves out is printed at the start of the run (the largest over
the elements and frames), with a warning when there is any.

## Sub-stepping near the wall

A W ion crosses the Debye sheath in about a nanosecond, which is also a
usual time step, so a plain push would get the energy it gains in the
sheath wrong. Each step, a charged particle that could reach the field
in that step is pushed in $N$ sub-steps instead of one, with $N$ set so
that no sub-step moves it more than 2% of the scale length of the layer
it can reach (the Debye sheath's if it can get there in this step, the
presheath's if not), from its speed plus what the rest of the drop could
add. $N$ is between 2 and 20000. The sub-steps are Boris pushes like the
main one, and a particle leaving the grid in one hits the wall with its
velocity where it crossed. Particles away from the wall don't pay for
any of this.

So an ion of charge $Z$ falling from rest through the drop hits the wall
with $Ze\Delta\phi$ to about $10^{-3}$, at time steps from $10^{-10}$
to $10^{-8}$ s.

## Options

| Option | What it sets |
|---|---|
| `sheath_model` | `"brooks"` (default), `"borodkina"` or `"off"` |
| `sheath_fd` | The Debye sheath's share of the drop, in place of the one from the angle |
| `sheath_drop` | The drop over $T_e$, in place of the floating drop |

See [Input Options](../../reference/input-options.md#sheath).

## Limitations

- **No secondary electron emission**, which would lower the drop.
- **An analytic profile.** The field is a function of the distance from
  the wall alone, set by the plasma of the cell next to it, with no
  collisions or time dependence inside the sheath. Comparing the two
  models shows how much a result depends on the profile's shape.
- **Only in the cells next to the wall.** In a cell thinner than the
  sheath, the part of the drop beyond it is left out; the run says how
  much.

## Verification

Energy conservation through the drop, the impact angles against
Borodkina and Tsvetkov's distributions, and prompt redeposition with the
sheath are checked in
[Sputtering and the Sheath](../../verification/sputtering.md).

## References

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
