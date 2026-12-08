# Backgrounds

Flan follows impurities through a background plasma that another code has
already computed, or through a simple one set by input options. The
impurities are trace: they don't change the background. `bkg_source`
chooses it:

| `bkg_source` | Background | Typical use |
|---|---|---|
| `"gkeyll"` (default) | A [Gkeyll](gkeyll.md) gyrokinetic simulation | Impurities in scrape-off layer turbulence |
| `"soledge3x"` | A [SOLEDGE3X](soledge3x.md) simulation, turbulent or a steady transport solution | Impurities from the divertor and main walls, over the whole edge |
| `"hermes"` | A [HERMES](hermes.md) simulation, from JAX-Hermes3 or BOUT++ Hermes-3 | Impurities in edge turbulence on a single-null grid |
| `"slab"` | The [slab](slab.md): a box of uniform plasma set by options | Checking the physics, trying out options |

## What each provides

Every background gives the electron density, the electron and ion
temperatures, the potential and electric field, the magnetic field and
its gradient, and the ion flow, in every cell at every time frame. The
ion flow is the parallel flow plus the E × B and grad-B drifts. They
differ in their geometry and in what else they carry:

| | Gkeyll | SOLEDGE3X | HERMES | Slab |
|---|---|---|---|---|
| Grid | Field aligned, one zone | Axisymmetric mesh, many zones | Hypnotoad single null, six zones | A box, straight or bent into a torus |
| Coordinates | Gkeyll's (x, y, z) | Cell indices in ψ and θ, toroidal angle | Cell indices, toroidal angle | Cartesian, or (R, Z, φ) bent |
| In time | Frames of a turbulent run | Frames, or one steady frame | Output times of a turbulent run | Steady (E can change) |
| Interpolation along y | At fixed z | At fixed z | Along the field line (`zShift`) | At fixed z |
| Heat fluxes (thermal force) | Third moments, or conduction | Face fluxes, or conduction | Conduction | Set by options |
| Walls | The z ends, with `"wall"` | The wall mask's staircase | The divertor targets | One face, with `slab_wall` |
| Output layout | One zone | Multi-zone | Multi-zone | One zone |

All four run on GPUs as well as the CPU, with every feature.

## How a background is used

Whatever the background, a particle carries its position in the
background's computational coordinates (x, y, z) and its zone, and its
velocity in Cartesian coordinates. The push is done in Cartesian space,
and the basis vectors of the grid turn the velocity back into motion on
the grid (see [Orbits and the Push](../../physics/orbits.md)). The fields
are interpolated to the particle trilinearly in space and linearly in
time.

The results (impurity density, flow and charge) are binned on the
background's own grid and frames, so the output's resolution is the
background's. A background with one frame is steady: particles run until
they're absorbed or reach `imp_max_time`, and the density is the
steady-state one for a constant source.

The edges of the grid are boundaries, absorbing, periodic, core or wall.
On the slab and Gkeyll backgrounds they're set with the `*bound_type`
options; SOLEDGE3X and HERMES backgrounds take them from the mesh. Wall
faces are material surfaces that particles land on and that the plasma
can sputter (see [Walls and Sputtering Runs](../walls.md)).
