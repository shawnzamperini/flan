# Gkeyll Geometry and Electric Field Plan

**Status:** not started (written 2026-12-07). Next: G0.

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

## Decisions to make

1. **Where the basis comes from.** Gkeyll's `dzdx` as now, the inverse of
   `dxdz`, or both bases from finite differences of the node positions.
   This depends on G0.
2. **The parallel electric field.** Whether $E_\parallel$ should come
   from $-(\partial\phi/\partial z)/|\mathbf{e}_z|$ directly, even if the
   perpendicular field uses the reciprocal basis, since it is the part
   that matters most for impurities along the field line.
3. **Whether to fold in the reader's error handling.** A failed
   `read_gkyl.py` call is ignored (the `system()` result isn't checked),
   so a missing file prints a Python traceback and the run goes on. It is
   in the same reader and would come up in G2 anyway.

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

### G1: choose

Settle decisions 1 to 3 with the user, from G0.

### G2: the reader

- Build the basis as chosen, as 3D arrays (no time index), and check its
  duality at the start of the run: a summary line at verbose, and a
  warning if it is far off.
- `calc_gradients`: $\mathbf{E}$ and $\nabla B$ from the chosen basis,
  and $E_\parallel$ as decision 2 says. Keep the conduction's
  $\mathbf{b}\cdot\nabla z$ consistent with it.
- Decision 3, if taken: stop the run when `read_gkyl.py` fails on a
  needed file, and skip optional data (such as `gij`) cleanly.
- The GPU uses the background arrays as built on the CPU, so no GPU code
  is expected to change; check that.

### G3: tests

- A unit test on an analytic geometry (for example a sheared, rotated
  mapping with known bases): duality, $J$, and $\mathbf{E}$ from a known
  $\phi$ and $\nabla B$ from a known $B$.
- If decision 3 is taken, a test that a missing needed file stops the
  run.
- Run the CPU and GPU tests and the regression cases that use the push
  and drifts (`reg_drifts` and its checker), although the slab doesn't
  use this code, to make sure nothing else moved.

### G4: the real case

On the test run:

- $E_\parallel$ against $-(\partial\phi/\partial z)/|\mathbf{e}_z|$ along
  the field line, and the perpendicular field against the
  $\mathbf{E}\times\mathbf{B}$ flow if Gkeyll gives one.
- $\nabla B$ against finite differences of $B$ along the nodes.
- An impurity run before and after, CPU and GPU, to see what changes.

### G5: docs and tidying

- `running/running-flan.md`: the geometry files table (which files are
  used for what, and what Flan checks).
- `developer/code-structure.md`: how the Gkeyll reader builds the basis.
- The roadmap: remove the Gkeyll geometry item (and the `read_gkyl.py`
  item if decision 3 is taken), and add the leftovers.
- Remove this page and its nav entry.
