# Gkeyll Geometry and Electric Field Plan

**Status:** G0 done; decisions 1 to 3 settled (2026-12-07). G3 and G4
done; next: G5. G2a (the reader) and G2b (the push) are done and checked on the test
run (see each). The reader: the bases are dual to rounding,
$E_\parallel$ matches $-(\partial\phi/\partial z)/|\mathbf{e}_z|$ to
rounding, and $J$ matches `jacobgeo` closely away from the jump.

This is a development plan. When it is finished the page is removed and
what is worth keeping moves to the user and developer docs.

## The problem

Flan builds the Cartesian electric field and $\nabla B$ of a Gkeyll
background from gradients in the computational coordinates $(x, y, z)$
and Gkeyll's reciprocal basis vectors $\nabla x$, $\nabla y$, $\nabla z$
(the `dzdx` file), in `Gkyl::calc_gradients`:

$$
\nabla f = \frac{\partial f}{\partial x}\nabla x
  + \frac{\partial f}{\partial y}\nabla y
  + \frac{\partial f}{\partial z}\nabla z .
$$

This is right only if the reciprocal basis is dual to the tangent basis
$\mathbf{e}_x$, $\mathbf{e}_y$, $\mathbf{e}_z$ (the `dxdz` file), that is,
$\mathbf{e}_a \cdot \nabla b = \delta_{ab}$. The Gkeyll thermal force work
found that on its test run (a WEST lower single null SOL run; the path is
in the roadmap) they are not:

- In the lower half of the field line ($z < 0$) they are roughly dual,
  with diagonal and off-diagonal terms tens of percent off.
- In the upper half ($z > 0$) they are not dual at all: some products
  that should be 0 are of order 10, and some that should be 1 are near 0
  or negative.
- This is in the raw files, read with postgkyl, so it isn't Flan's
  reading.
- The magnetic field lies along $\mathbf{e}_z$ everywhere, and the flow
  agrees with $u_\parallel$, so the tangent basis looks right.
- Flan's parallel electric field, $\mathbf{b}\cdot\mathbf{E}$, disagrees
  with $-(\partial\phi/\partial z)/|\mathbf{e}_z|$ along the whole field
  line, in places with the opposite sign.

The parallel conduction in the thermal force work avoided this by taking
$\mathbf{b}\cdot\nabla z = (\mathbf{b}\cdot\mathbf{e}_z)/|\mathbf{e}_z|^2$
from the tangent basis. $\mathbf{E}$ and $\nabla B$ still use the
reciprocal basis, so the parallel electric force, the $\mathbf{E}\times
\mathbf{B}$ and $\nabla B$ drifts, and anything else built from them may
be wrong on this background.

### Leads

- The run's input uses `GKYL_GEOMETRY_FROMFILE`: its geometry was read
  from files written separately, possibly by another run or another
  version of Gkeyll. The data directory also has a `Nz128` directory with
  its own `mapc2p` and `nodes` files, which suggests geometry at another
  resolution. The geometry files may not match the run's grid, or
  `dzdx` and `dxdz` may come from different sources.
- The `nodes` and `mapc2p` files give the Cartesian positions of the grid
  points. Finite differences of them give a tangent basis that doesn't
  depend on either file.
- Inverting the tangent basis,
  $\nabla x = (\mathbf{e}_y \times \mathbf{e}_z)/J$ and cyclic, with
  $J = \mathbf{e}_x\cdot(\mathbf{e}_y\times\mathbf{e}_z)$, gives a
  reciprocal basis that is dual by construction. $J$ can be checked
  against `jacobgeo`.
- `calc_gradients` assumes a uniform computational grid and takes the
  basis from 4D arrays where only the first time index holds data (its
  own comment calls this a landmine).

## Decisions

1. **Where the basis comes from: the node positions only** (decided
   2026-12-07). The tangent basis comes from derivatives of the `nodes`
   file, the reciprocal basis and $J$ from cross products of it, and
   $\mathbf{b} = \mathbf{e}_z/|\mathbf{e}_z|$. Flan stops reading `dxdz`,
   `dzdx`, `bcart` and `jacobgeo` for this. Nothing in it depends on what
   the computational coordinates mean: $z$ can be a poloidal angle, a
   length along the field line, or anything else, as long as the nodes
   and the plasma fields are on the same grid.
   - The node components are $(R, Z, \phi)$ for the tokamak and mirror
     geometries, read from the `geometry_type` in the file's metadata. Any
     other geometry type stops the run with a clear message (Gkeyll's
     user-supplied `mapc2p` geometry is deprecated and not supported).
   - Positions are interpolated with tensor cubic splines through the
     nodes and differentiated there. The spline is split at a cell much
     longer than its neighbours (a jump in the geometry, such as a flux
     surface top cut off by the Gkeyll input), with a warning, since a
     spline through a jump rings in the cells around it.
   - $\phi$ is unwrapped along $z$ on the assumption that it changes in one
     direction along a field line, which holds unless the toroidal field
     reverses (in a mirror $\phi$ doesn't change along the field line at
     all). A change of $2\pi$ or more in one cell can't be told apart
     from a smaller one, so it can't be detected: the largest change is
     reported at verbose output, with a warning above $1.5\pi$.
   - The vectors are kept in cylindrical components and turned into
     Cartesian ones with the local $\phi$, never interpolated as Cartesian
     components, which rotate by up to radians inside a cell.
   - `dxdz` is not patched for Gkeyll's sign error. If present it may be
     compared with the node basis as a check, away from the affected
     region; it is not needed.
   - Accuracy depends on the resolution of the Gkeyll grid along the field
     line.
2. **The parallel electric field: directly from the potential**
   (decided 2026-12-07). $E_\parallel = -(\partial\phi/\partial z)/
   |\mathbf{e}_z|$. This is the exact form of $\mathbf{b}\cdot\mathbf{E}$
   in field-aligned coordinates ($\mathbf{b}\cdot\nabla x =
   \mathbf{b}\cdot\nabla y = 0$), which the tokamak and mirror geometries
   are by construction. The full 3D gradient can't give it: the radial
   field is several thousand times larger, so a tiny misalignment between
   the interpolated $\mathbf{b}$ and $\nabla x$ swamps it. The
   perpendicular field uses the reciprocal basis. At the start of the run
   Flan checks that $\mathbf{b}$ from the background lies along
   $\mathbf{e}_z$, and warns if it doesn't.
3. **The reader's error handling: folded into G2** (decided
   2026-12-07). A failed `read_gkyl.py` call is ignored now (the
   `system()` result isn't checked), so a missing file prints a Python
   traceback and the run goes on. In G2 a failure on a needed file stops
   the run with a clear message, and optional data is skipped cleanly.

## Steps

### G0: diagnose

On the test run, with scripts in a scratch directory (numbers stay
there, not in the docs):

- Map $\mathbf{e}_a\cdot\nabla b$ over the whole grid, for every pair.
- Compare $J$ from the tangent basis with `jacobgeo`, and with the
  reciprocal basis ($1/J = \nabla x\cdot(\nabla y\times\nabla z)$).
- Take finite differences of the node positions (`nodes`, `mapc2p`,
  both the run's and the `Nz128` ones) and compare with `dxdz`.
- Check that the computational grid is uniform and that Flan's grid
  vectors match the nodes Gkeyll's files are evaluated at.
- From the run's input and Gkeyll's source, find how the geometry files
  were written and which coordinates each is with respect to.

Outcome: which file is wrong, and whether it is Gkeyll's output, the
geometry file the run read, or the way Flan pairs them. If Gkeyll's
output is wrong, write down what to ask the Gkeyll developers.

Done 2026-12-07. Found:

- Gkeyll computes the geometry at the Gauss points of each cell; there
  `dxdz` and `dzdx` are exactly dual where the field line runs upward,
  and exactly anti-dual ($\mathbf{e}_a\cdot\nabla b = -\delta_{ab}$)
  past the top of the flux surface.
- The cause is in Gkeyll's tokamak geometry: $dR/d\theta$ and
  $dZ/d\theta$ are computed so that $dZ/d\theta \ge 0$ always, so past an
  upper turning point the poloidal part of $\mathbf{e}_z$ has the wrong
  sign. `jacobgeo` is $|J|$, which hides it, and `dzdx` is divided by it.
  `bcart`, which Flan uses for $\mathbf{b}$, is built from the same
  $\mathbf{e}_z$, so Flan's field direction is wrong there too.
- The node positions are consistent and right-handed everywhere.
- A Gkeyll input `zmax` below the top of the flux surfaces cuts the top
  off: the turning-point search accepts `zmax` as the top, and one cell
  jumps across the gap. Only a new Gkeyll geometry fixes that.
- Gkeyll's radial tangent $\mathbf{e}_x$ is noisy along $\mathbf{e}_z$;
  the nodes are smoother.
- Evaluating Cartesian basis components away from the Gauss points is
  poor, because they rotate inside a cell.
- The basis from the nodes alone agrees with the sign-corrected `dxdz` to
  a percent or two where `dxdz` is reliable, and gives a smoother
  $\nabla B$ where it isn't.

The questions for the Gkeyll developers (the $dZ/d\theta$ sign, the
silent `zmax` cut, the $\mathbf{e}_x$ noise) and the numbers are in the
scratch notes.

### G1: choose

Settle decisions 1 to 3 with the user, from G0. Done 2026-12-07.

### G2a: the reader

- Read the `nodes` file and its `geometry_type`; stop on a type other
  than tokamak or mirror.
- Build the basis as decision 1 says, as 3D arrays (no time index), at
  the points where Flan stores its background: unwrap $\phi$, find jumps
  in the node spacing (warn, split the spline there), take derivatives in
  cylindrical components, then turn them into Cartesian ones. Store the
  toroidal angle of each point too (for G2b).
- $\mathbf{b}$ from $\mathbf{e}_z$ in place of `bcart`. `bcart`, if
  present, only gives the sign of $\mathbf{b}$ along $\mathbf{e}_z$ and
  the alignment check (a summary line at verbose, a warning if the median
  angle is large).
- `calc_gradients`: $\mathbf{E}$ and $\nabla B$ from the node basis. At
  the grid points $\mathbf{b}\cdot\nabla x = \mathbf{b}\cdot\nabla y = 0$
  exactly, so $\mathbf{b}\cdot\mathbf{E} = -(\partial\phi/\partial z)/
  |\mathbf{e}_z|$ there. Also store $E_\parallel$ as its own scalar (for
  G2b). The conduction's $\mathbf{b}\cdot\nabla z$ becomes
  $1/|\mathbf{e}_z|$ from the same basis.
- Stop reading `dxdz`, `dzdx` and `jacobgeo`; $J$ comes from the node
  basis. (No comparison with `dxdz`: off its Gauss points it isn't
  meaningful.)
- A grid that folds over itself (a Jacobian of the other sign) is
  reported with the jump it lies in, or on its own if it lies elsewhere.
- Decision 3: check the result of each `read_gkyl.py` call; stop the run
  (`Errors::fatal_error`) when it fails on a needed file, naming the file,
  and skip optional data (such as `gij`) cleanly, with a note at verbose.
  `read_gkyl.py` exits with an error status on any failure.

### G2b: the push

Found while starting G2: the push interpolates $\mathbf{B}$, $\mathbf{E}$,
the flow and the reciprocal basis at the particle as Cartesian components
between neighbouring points, on the CPU and the GPU. Along a Gkeyll field
line those points can be a radian or more apart in $\phi$, so this has the
same problem as the reader had. And even with each field right at the
grid points, interpolating $\mathbf{E}$ and $\mathbf{b}$ separately mixes
the radial field, thousands of times larger, into $\mathbf{b}\cdot
\mathbf{E}$ through the small change of $\mathbf{b}$ between points.

- Background: an optional toroidal angle at each point. Where it is set,
  every interpolated vector sample is rotated about $Z$ from its point's
  angle to the particle's before the samples are blended (as the HERMES
  field-aligned interpolation already does with $z$). The particle's
  angle is interpolated from the same array without wrapping across
  periodic faces.
- The push takes $E_\parallel$ from its own array and rebuilds
  $\mathbf{E} = \mathbf{E}_\perp + E_\parallel\mathbf{b}$ at the particle,
  with $\mathbf{E}_\perp$ the interpolated $\mathbf{E}$ less its part along
  the interpolated $\mathbf{b}$.
- The same on the GPU (`boris.cu`, `collisions.cu`), with a `*_gpu`
  check. Backgrounds without the angle array (slab, SOLEDGE3X, HERMES)
  are unchanged.
- Found during G2b: Gkeyll's periodic $y$ faces are a toroidal wedge
  apart ($\phi = \pm y + f(x, z)$ in the supported geometries), but a
  particle that wrapped in $y$ kept its Cartesian velocity. The zones now
  carry a turn per unit $y$ (`Zones::set_y_turn`, measured from the nodes
  across the $y$ period), and the boundary code turns the velocity about
  $Z$ on a wrap, as it already did for wedges in $z$. Gkeyll backgrounds
  have no ghost cells, so interpolation never reaches across the $y$
  faces.

Done: the shared routine is `rotated_interp_hd.h` (CPU push,
`Background::interp_vec3`, GPU push and collisions). Checked at random
points inside cells of the test run against interpolating Cartesian
components directly: the interpolated $\mathbf{B}$ keeps its length,
$\mathbf{b}\cdot\mathbf{E}$ equals the interpolated $E_\parallel$ to
rounding (directly, the error was many times $E_\parallel$ itself), and
the tilt of $\mathbf{b}$ out of the flux surface drops by about three
orders of magnitude. CPU and GPU runs agree within the noise;
`reg_drifts` passes on both.

### G3: tests

- Unit tests on node positions from analytic geometries with known bases:
  one where $z$ is a poloidal angle (circular flux surfaces with helical
  field lines) and one where $z$ is a length along the field line. Check
  duality, $J$, $\mathbf{b}$, $\phi$ unwrapping over steps larger than
  $\pi$, and $\mathbf{E}$ and $\nabla B$ from a known potential and $B$.
- A geometry with a jump in it: warned about, and the cells next to it
  unaffected.
- An unsupported `geometry_type` stops the run.
- A missing needed file stops the run; a missing optional file doesn't.
- Run the CPU and GPU tests and the regression cases that use the push
  and drifts (`reg_drifts` and its checker), although the slab doesn't
  use this code, to make sure nothing else moved.

Done: `test_gkyl_geometry_cpu` (the spline; the basis of a torus with
$z$ a poloidal angle and $\phi$ steps over $\pi$, and of a helix with $z$
a length; a jump found and split with the cells beside it right; an
unsupported type and a missing needed file stopping the run, a missing
optional one skipped; the turned interpolation exact on a field uniform
in cylindrical components, with $\mathbf{b}\cdot\mathbf{E} = E_\parallel$;
the velocity turn on a $y$ wrap), and a $y$-turn case in
`test_boundary_zones_cuda` (GPU against CPU). Not covered by a unit
test: $\mathbf{E}$ and $\nabla B$ from a known potential, since
`calc_gradients` is internal to the reader; G4 checks it on the real
case.

### G4: the real case

On the test run:

- $\mathbf{b}$, $|\mathbf{e}_z|$ and $J$ against `dxdz` and `jacobgeo`
  where `dxdz` is reliable (the lower half of the field line), and
  $\mathbf{b}$ with the right poloidal direction past the top.
- $\nabla B$ against $-(B/R)\hat{\mathbf{R}}$, the toroidal-field part,
  and against finite differences of $B$ along the nodes.
- The perpendicular field against the $\mathbf{E}\times\mathbf{B}$ flow if
  Gkeyll gives one.
- An impurity run before and after, CPU and GPU, to see what changes.

Done. $\mathbf{b}$, $|\mathbf{e}_z|$ and $J$ agree with Gkeyll's files to
about a percent (fractions of a degree for $\mathbf{b}$) where those are
right, and with the poloidal part flipped back where they aren't; the
poloidal direction of $\mathbf{b}$ no longer reverses past the top of the
flux surface. $\nabla B$ is within a few percent of $-(B/R)\hat{\mathbf{R}}$
except beside a jump in the geometry. Gkeyll's gyrokinetic output has no
$\mathbf{E}\times\mathbf{B}$ flow to compare with. In a short impurity run
(tens of microseconds) the fates, charge and density profiles are the
same as before within the noise, except near a jump; CPU and GPU agree.
The effect of the corrected upper half and $E_\parallel$ needs longer runs
to show.

### G5: docs and tidying

- `running/running-flan.md`: the geometry files table (which files are
  used for what, and what Flan checks).
- `developer/code-structure.md`: how the Gkeyll reader builds the basis
  from the nodes.
- The roadmap: remove the Gkeyll geometry item and the `read_gkyl.py`
  error-handling item, and add the leftovers.
- Remove this page and its nav entry.
