# Wall Surfaces

A wall is made of *surface elements*, one per cell face on it. Each has
a position, an area, a unit normal into the plasma and the plasma cell
in front of it. The plasma sputters each element with the flux and
energies of that cell ([Sputtering](sputtering.md)), the sheath's field
is measured from it ([The Sheath](sheath.md)), and particles that land
are tallied on it ([Redeposition](redeposition.md)), so the output has
the gross and net erosion along the wall.

The elements are built by `Sputtering::Surface` (`src/sputtering.cpp`).
How depends on whether the background's grid is fitted to the wall.

## HERMES: grids fitted to the targets

A hypnotoad grid ends at the divertor targets, so the targets are the
zone faces Flan marks as wall faces (the y ends of the legs and PFRs).
Every cell face on a target is a surface element with its own normal,
pointing into the plasma, and its own area, which are the target's. There
is no wall mask and nothing to correct, unlike on a SOLEDGE3X mesh
(below). The outer edges of the SOL and the PFRs
are absorbing faces, not walls, and aren't sputtered.

## Slab: one wall face

The slab background can have one face of its box as a wall
(`slab_wall`), with the magnetic field at an angle to it
(`slab_b_angle`). It's for checking sputtering and redeposition against
analytic results. The box is Cartesian, so the wall is flat. Its surface
elements are the cell faces on that side of the box, with the box's normal
and the cells' areas, as for a HERMES target. In the output, the elements'
R, Z and phi are the slab's X, Y and Z (`cartesian` = 1).

## Gkeyll: the z ends

Gkeyll's grid is field aligned: z runs along the field, so on open field
lines the z ends of the grid are where the field lines end on the
divertor targets. With `min_zbound_type` and `max_zbound_type` set to
`"wall"`, each cell face on those ends is a surface element.

The faces are curved and twisted in space: their R, Z and toroidal angle
all change across them. So their geometry comes from the Gkeyll nodes
(the cell corners in R, Z and phi), evaluated on the face: the normal
into the plasma from the gradient of z, the area from the Jacobian, and
the toroidal angle at each corner. An element keeps its normal in
cylindrical components and its corners' angles, and turns the normal to
the toroidal angle of the point it is used at, so a sputtered atom's
direction and the sheath's field are right anywhere on the face.

The field meets the targets at a grazing angle (usually under a few
degrees), so $\hat{\mathbf{b}}\cdot\hat{\mathbf{n}}$ is small and has to be
accurate. It is taken from the element itself, using the flux along the
field line: $|B|J/|\mathbf{e}_z|$ is the same all along a field line, so
its value at the face gives $\hat{\mathbf{b}}\cdot\hat{\mathbf{n}}$ there.
The rest of the plasma (density, temperatures, flow and electric field)
is the end cell's. The end cell's center can be well up the field line
from the plate, where the field's angle to the plate is different, which
is why $\hat{\mathbf{b}}\cdot\hat{\mathbf{n}}$ isn't taken there.

Gkeyll's own flux through its z boundaries includes the
$\mathbf{E}\times\mathbf{B}$ and grad-B drifts across them, which fits
the default `sput_flux_opt = "parallel_exb"`. On grazing targets the
$\mathbf{E}\times\mathbf{B}$ part of an element's flux can be larger
than the parallel part and of either sign, and the flux is cut off at
zero where it points out of the wall, so it can change the source a lot
and move it between the targets; comparing with
`sput_flux_opt = "parallel"` shows how much.

The sheath drop and impact energies are Flan's (the floating drop and
`sput_impact_opt`), as on the other backgrounds, not taken from Gkeyll's
potential at the boundary. D$^+$ on W is near the sputtering threshold at
SOL temperatures, so the source depends strongly on these energies; see
[Energies near threshold](../../reference/tables.md#energies-near-threshold).

## SOLEDGE3X: a wall mask

SOLEDGE3X doesn't fit its mesh to the wall. The mesh runs past the wall,
and a mask, chi, marks the cells inside the wall (chi = 1) and in the
plasma (chi = 0). So the divertor targets at the ends of the mesh
(SOLEDGE3X's -1 faces, Flan's wall faces) are inside the material, and the
surface the plasma actually touches is wherever a plasma cell sits next to
a wall cell. In the poloidal plane, that's a staircase of cell faces. The
mesh file also has the real wall as an outline (`/walls`), which runs
smoothly through the staircase.

Neither is good enough alone. The staircase faces are where a sputtered
atom can start (an atom in a chi = 1 cell is absorbed) and say which
cell's plasma to use, but they point along the grid rather than
perpendicular to the wall, and there's more of them than there is wall:
a staircase is up to $\sqrt{2}$ times longer than the slope it follows.
The outline has the right direction and length, but cuts through cells.

So each staircase face becomes a surface element that keeps the face's
position and plasma cell, but takes its direction from the outline:

- **Normal.** The element's normal $\hat{n}_\text{wall}$ is that of the
  outline segment nearest to the middle of the face, pointed into the
  plasma. It's the normal for the ion flux onto the wall and for the
  direction sputtered atoms leave in.
- **Area.** The face's own area is projected onto the wall,
  $A = A_\text{face}\,|\hat{n}_\text{face}\cdot\hat{n}_\text{wall}|$. A
  stretch of wall of length $L$ at angle $a$ to the grid is covered by
  steps of total length $L|\cos a|$ and $L|\sin a|$ in the two grid
  directions, whose projections add up to $L\cos^2 a + L\sin^2 a = L$, so
  the elements' areas add up to the wall's, not the staircase's.

Where the nearest outline segment is more than 2 cell widths from a face,
the outline doesn't describe that part of the wall (chi marks something it
doesn't include), and the element falls back to the face's own normal and
area. The same happens everywhere if the mesh file has no outline. How
many elements fall back depends on how closely a mesh's chi follows its
outline.

## Limitations

- **Atoms start on the staircase** (SOLEDGE3X). An atom starts at a
  staircase face, but its direction is about the outline's normal, which
  can be tilted from the face's. A direction that points back through
  the face goes into the wall cell, and the atom is absorbed on its first
  step (with `s3x_chi_absorb = "on"`). For a cosine distribution, that's
  0.8% of atoms where the two normals are 10° apart, 7% at 30° and 15% at
  45°. Starting positions are also off the real wall by up to about a
  cell.
- **Gkeyll plasma from the end cell.** On Gkeyll targets everything but
  $\hat{\mathbf{b}}\cdot\hat{\mathbf{n}}$ comes from the end cell,
  whose center can be well up the field line from the plate. A finer grid
  near the targets would bring it closer.
