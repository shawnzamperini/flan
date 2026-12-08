# Impurity Sources

Every run follows `imp_num` particles. Each stands for some number of
real impurity atoms (its *weight*), so the impurity density comes out in
physical units. Where the particles start, and how much each stands for,
depends on `imp_source_opt`:

- **`"manual"`** (default): the particles start where, when and how the
  `imp_*start` options below say, and the source's size is
  `imp_source_scale_fact`.
- **`"sputter"`**: the particles are the atoms the background plasma
  sputters off the wall. Where and when they start, how fast, and how
  much each stands for all follow from the plasma at the wall (see
  [Sputtering](../physics/plasma-wall/sputtering.md#starting-the-sputtered-atoms)),
  and the options below aren't used.

The options are listed under
[Source and starting conditions](../reference/input-options.md#source-and-starting-conditions).

## Where and when

Each of the starting time and the three coordinates is chosen the same
way, with an `_opt` option:

| Option | `"single_value"` | `"range"` | `"full_range"` |
|---|---|---|---|
| Time | `imp_tstart_val` | uniform in `imp_trange_min` to `_max` | uniform over the background's frames |
| x | `imp_xstart_val` | uniform in `imp_xrange_min` to `_max` | uniform over the grid |
| y | `imp_ystart_val` | uniform in `imp_yrange_min` to `_max` | uniform over the grid |
| z | `imp_zstart_val` | uniform in `imp_zrange_min` to `_max` | uniform over the grid |

The coordinates are the background's computational ones (see
[Backgrounds](backgrounds/index.md)): Gkeyll's own, cell indices and the
toroidal angle on SOLEDGE3X and HERMES grids, and meters on the straight
slab. On a multi-zone background they're in the zone
`imp_zone_start_val` (numbered from 1); Gkeyll and slab backgrounds have
one zone. Uniform in a coordinate is uniform in that coordinate, not in
volume.

## How fast, and in which charge state

Each particle starts in charge state `imp_init_charge` (0 for a neutral
atom), with a velocity drawn from an isotropic Maxwellian:

- `imp_temp_start_opt = "main_ion"` (default): at the local ion
  temperature, as for impurities that have come into equilibrium with
  the plasma.
- `"single_value"`: at `imp_temp_start_val` (eV).

`imp_vX_start_val`, `imp_vY_start_val` and `imp_vZ_start_val` (m/s) are
added to the drawn velocity, in Cartesian components. With a starting
temperature of 0, every particle starts with exactly that velocity, as
the [drift regression cases](../verification/drifts.md) do.

## How much each particle stands for

`imp_source_scale_fact` is the size of the source, shared evenly between
the `imp_num` particles:

- For a source spread over time (`imp_tstart_opt = "range"` or
  `"full_range"`), it's a rate, in atoms/s, and each frame's density is
  that of a steady source near the frame's time.
- For a pulse (`"single_value"`), it's a number of atoms, and the density
  is that of the pulse as it spreads.
- On a steady background (one frame), it's always a rate, and the density
  is the steady-state one.

With the default of 1, the density is per atom/s (or per atom) of source,
and can be scaled afterwards. With a sputtered source, the sputtered rate
takes its place.

## How long they're followed

A particle is followed until it's absorbed at a boundary or a wall, it
reaches the end of the background's frames (with
`tbound_type = "absorbing"`), or it has been followed for `imp_max_time`.
On a steady background only the first and last apply, so `imp_max_time`
should be long enough for most particles to be absorbed; the number that
reach it is printed at the end of the run.

## How many particles

The statistics in each cell go as the number of particles that pass
through it, which can be checked in the output's `Nz` (particle counts).
Totals settle with far fewer particles than maps do. Particles are
followed `slot_cap` at a time (a million by default); more particles
only make the run longer, not bigger.
