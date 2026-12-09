# Output File

A run saves its results to `<case_name>.nc` in the directory it runs in.
It's a netCDF-4 file with groups, readable by any netCDF reader, e.g.,
`netCDF4` or `xarray` in Python:

```python
import netCDF4
nc = netCDF4.Dataset("my_case.nc")
nz = nc["output/nz"][:]            # impurity density (time, x, y, z)
t = nc["geometry/time"][:]         # time of each frame
print(nc["input/imp_num"][:])      # every input option is saved
```

The `flan` environment also has `flan_plots` for single-zone runs,
`python/plot_multizone.py` for multi-zone ones and
`python/plot_sputtering.py` for the sputtering group (see
[Walls and Sputtering Runs](../user-guide/walls.md#looking-at-the-results)).

Every variable has `description` and `units` attributes. Units in
computational coordinates, which depend on the background, are given as
`(?)`. Data a background doesn't have (e.g., the metric coefficients of a
SOLEDGE3X background, or heat fluxes when there are none) is left out.

## Layout

| Group | Written | Contents |
|---|---|---|
| (root) | always | `version` and `commit`, the Flan version and git commit that made the file |
| `input` | always | Every input option the run used, under its own name |
| `geometry` | always | The frames' times, and on a single-zone background the grid and its geometry |
| `background` | single zone | The background plasma at every frame |
| `output` | single zone | The impurity results at every frame |
| `zones`, `zone1`, `zone2`, ... | multi-zone | The same per zone (see [Multi-zone runs](#multi-zone-runs)) |
| `sputtering` | `imp_source_opt = "sputter"` | The wall, the sputtered source and what landed back on it |
| `thermal_force` | thermal force on | How the skewed sampling went |

Gkeyll and slab backgrounds have one zone; SOLEDGE3X and HERMES
backgrounds have several.

## Dimensions

| Dimension | Size |
|---|---|
| `time` | Background frames |
| `x`, `y`, `z` | Cells in each direction (per zone on a multi-zone background) |
| `grid x`, `grid y`, `grid z` | Cell edges, one more than the cells |
| `track` | Points in the particle track (`save_track = "on"`) |

4D arrays are (time, x, y, z), and 3D geometry arrays (x, y, z), in C
order.

## geometry

| Variable | Shape | Units | Contents |
|---|---|---|---|
| `time` | (time) | s | Time of each frame |
| `x`, `y`, `z` | (x), (y), (z) | (?) | Cell centers in computational coordinates |
| `grid_x`, `grid_y`, `grid_z` | (grid x), ... | (?) | Cell edges in computational coordinates |
| `X`, `Y`, `Z` | (x, y, z) | m | Cell centers in Cartesian coordinates |
| `grid_X`, `grid_Y`, `grid_Z` | (grid x, grid y, grid z) | m | Cell corners in Cartesian coordinates |
| `J` | (x, y, z) | | Jacobian |
| `tor_angle` | (x, y, z) | rad | Toroidal angle of each point, continuous over the grid (Gkeyll) |
| `gij_00`, `gij_01`, ..., `gij_22` | (x, y, z) | (?) | Metric coefficients |
| `dXdx`, `dYdx`, ..., `dZdz` | (x, y, z) | (?) | Tangent basis vectors |
| `dxdX`, `dxdY`, ..., `dzdZ` | (x, y, z) | (?) | Reciprocal basis vectors |
| `b_x`, `b_y`, `b_z` | (x, y, z) | (?) | Covariant components of the magnetic field direction (Gkeyll) |

## background

All (time, x, y, z).

| Variable | Units | Contents |
|---|---|---|
| `ne` | m$^{-3}$ | Electron density |
| `Te`, `Ti` | eV | Electron and ion temperatures |
| `q_par_e`, `q_par_i` | W/m$^2$ | Parallel conductive heat fluxes, positive along B, for the [thermal force](../physics/thermal-force.md) |
| `Vp` | V | Plasma potential |
| `E_X`, `E_Y`, `E_Z` | V/m | Electric field |
| `E_par` | V/m | Parallel electric field, kept on its own (Gkeyll) |
| `Ui_X`, `Ui_Y`, `Ui_Z` | m/s | Background ion flow |
| `B_X`, `B_Y`, `B_Z`, `B_R` | T | Magnetic field |
| `dBdX`, `dBdY`, `dBdZ` | T/m | Gradient of the field strength |

## output

All (time, x, y, z). The averages are over the particles in each cell
and frame, weighted by their weights.

| Variable | Units | Contents |
|---|---|---|
| `Nz` | | Particle counts, unweighted: how well each cell is sampled |
| `nz` | m$^{-3}$ | Impurity density |
| `v_X`, `v_Y`, `v_Z` | m/s | Average Cartesian velocity |
| `v_x`, `v_y`, `v_z` | (?)/s | Average velocity in computational coordinates |
| `qz` | | Average charge |
| `nanbu_s` | | Average Nanbu collisionality $s$ with the background ions (see [Collisions](../physics/collisions.md)) |

With `save_track = "on"`, `track_t`, `track_x`, `track_y`, `track_z`,
`track_vx`, `track_vy` and `track_vz` (track) hold one particle's path,
for testing.

## Multi-zone runs

With more than one zone, each zone has its own grid, so the file is laid
out differently:

- `input` and `geometry/time` are the same as usual.
- `zones` has the number of cells in each zone (`nx`, `ny`, `nz`) and
  `faces`, what is across each face of each zone: a zone number (from 1),
  -1 for an absorbing face, -2 for a core face, -4 for a wall face or -5
  for an LCFS face. The
  rows are the xmin, xmax, ymin, ymax, zmin and zmax faces.
- `zone1`, `zone2`, ... each have their own x, y, z and grid dimensions,
  and `geometry`, `background` and `output` groups with the usual
  variables for that zone's cells. The geometry also has the wall mask
  `chi` and `R_corners` and `Z_corners`, the (R, Z) cell corners in
  meters, for plotting.

The output is large for a full SOLEDGE3X mesh, since every zone stores
its background and output for every frame. It grows with the number of
cells and frames.

## sputtering

Written with `imp_source_opt = "sputter"`. It has an `element`
dimension, one per [surface element](../physics/plasma-wall/wall-surfaces.md),
and uses the file's `time` dimension. Its attributes record the settings
the source was made with (`sput_table_file`, `sput_flux_opt`,
`sput_bohm_floor`, `sput_angle_val`, `sput_impact_opt` and, with
self-sputtering or reflection, `sput_self_table_file`) and `source_rate`,
the total rate averaged over the run: each particle stands for
`source_rate` / `imp_num` atoms/s.

### The source

One entry per surface element (the `element` dimension), and per time
frame and element for what changes with the plasma:

| Variable | Shape | Units | Contents |
|---|---|---|---|
| `zone`, `i`, `j`, `k` | (element) | | Plasma cell of the element (zones numbered from 1) |
| `face` | (element) | | Face of the plasma cell on the wall (0 to 5: xmin, xmax, ymin, ymax, zmin, zmax) |
| `R0`, `Z0`, `R1`, `Z1`, `R_mid`, `Z_mid` | (element) | m | The face's corners and middle |
| `phi_min`, `phi_max` | (element) | rad | The element's range of toroidal angle |
| `phi_mid` | (element) | rad | Toroidal angle of the middle of the face (curvilinear zones only, else 0) |
| `n_R`, `n_Z` | (element) | | Unit normal into the plasma |
| `n_phi` | (element) | | Toroidal part of the normal, at `phi_mid` (curvilinear zones only, else 0) |
| `b_n` | (element) | | $\hat{\mathbf{b}}\cdot\hat{\mathbf{n}}$ at the middle of the face (curvilinear zones only, else 0) |
| `cartesian` | (element) | | 1 on a Cartesian zone (the slab), where R, Z and phi are X, Y and Z, and `n_R`, `n_Z` the X and Y parts of the normal |
| `area`, `area_face` | (element) | m$^2$ | The element's area, and its cell face's |
| `wall_dist` | (element) | m | Distance from the face to the wall outline |
| `fallback` | (element) | | 1 if the face's own normal and area are used |
| `coverage` | (element) | | Share of the element made of the impurity, from the [wall regions](../user-guide/walls.md#wall-regions) (`sput_wall_regions`); 1 without them |
| `flux` | (time, element) | m$^{-2}$s$^{-1}$ | Ion flux onto the wall |
| `flux_par`, `flux_exb` | (time, element) | m$^{-2}$s$^{-1}$ | Its parallel and E x B parts, positive into the wall |
| `energy` | (time, element) | eV | Mean impact energy of the background ions |
| `yield` | (time, element) | atoms/ion | Effective yield, atoms sputtered per background ion (by every projectile), for a wall made of the impurity (not scaled by `coverage`) |
| `ion_angle` | (time, element) | degrees | Mean angle the ions hit at, from the normal (`sput_angle_val` with `"formula"`) |
| `rate` | (time, element) | atoms/s | Sputtered atoms: `flux` x `yield` x `area` x `coverage` |
| `total_rate` | (time) | atoms/s | Sum over the elements |

With `sput_impact_opt = "sheath"` the group also has the energies and
angles of the ions hitting the wall, averaged over the frames' windows
like `source_rate`:

| Variable | Shape | Units | Contents |
|---|---|---|---|
| `ion_energy_edges` | (ion_energy_edge) | eV | Edges of the energy bins, 20 per decade from 0.01 eV to 100 keV |
| `ion_energy_hist`, `ion_angle_hist` | (ion_energy_bin), (ion_angle_bin) | ions/s | Ions hitting the wall by impact energy, and by angle from the normal in 1° bins |
| `sputtering_ion_energy_hist`, `sputtering_ion_angle_hist` | (ion_energy_bin), (ion_angle_bin) | atoms/s | The atoms sputtered by the ions in each bin, so they add up to `source_rate` (to the background ions' share of it, with impurity projectiles) |

and the attributes `ion_impact_points` (points in the table),
`ion_impact_num_ions` (test ions at each), `ion_impact_lost` and
`ion_impact_max_energy_error` (the most an ion's impact energy is off its
starting energy plus the drop, over the drop). `sput_impact_opt` is saved
as an attribute either way.

Each projectile, the background ions first and then the `sput_proj_*`
species, is along a `projectile` dimension (only the background ions
without them):

| Variable | Shape | Units | Contents |
|---|---|---|---|
| `proj_atom_num`, `proj_conc` | (projectile) | | Atomic number, and density over $n_e$ (1 for the background ions) |
| `proj_charge_opt` | (projectile) | | Fixed charge, or 0 for coronal |
| `proj_mass_amu`, `proj_lambda` | (projectile) | amu, | Mass (from the yield table) and $\Lambda$ on the target |
| `proj_source_rate` | (projectile) | atoms/s | Its share of `source_rate`; they add up to it |
| `proj_sputtering_charge` | (projectile) | | Mean charge of its ions, weighted by the atoms they sputter |
| `proj_charge_fractions` | (projectile, charge_state) | | Share of its ions in each charge state (0 to its atomic number) over the wall, weighted by their flux and averaged over the frames' windows |
| `proj_yield` | (projectile, time, element) | atoms/ion | Effective yield per ion of its own, averaged over its charge states |
| `proj_charge` | (projectile, time, element) | | Mean charge of its ions at the wall |
| `proj_rate` | (projectile, time, element) | atoms/s | Atoms its ions sputter; they add up to `rate` |

With `"sheath"` there are also `proj_ion_energy_hist`,
`proj_ion_angle_hist`, `proj_sputtering_ion_energy_hist` and
`proj_sputtering_ion_angle_hist` (projectile, bin): the histograms above
for each projectile, the first row the background ions'. Charge states
that use the formula (less than $10^{-3}$ of a species' ions) aren't in
them.

With `sput_wall_regions`, the regions themselves are saved in a group
`wall_regions` under `sputtering`, so they can be drawn without the file
they came from. Its attributes are `sput_wall_regions` (the file) and
`outside` (the coverage outside every region), and it has a `region` and
a `vertex` dimension:

| Variable | Shape | Units | Contents |
|---|---|---|---|
| `name` | (region) | | Name of the region |
| `coverage` | (region) | | Its coverage |
| `has_phi`, `phi_lo`, `phi_hi` | (region) | | 1 if it has a toroidal range, and the range as given (degrees; Z in m on the slab) |
| `first_vertex`, `num_vertices` | (region) | | Where its polygon's vertices start in `R` and `Z` (from 0), and how many there are |
| `R`, `Z` | (vertex) | m | The polygons' vertices, one after another (X and Y on the slab) |


### Deposition

Where the atoms landed back on the wall (see
[Redeposition](../physics/plasma-wall/redeposition.md#redeposition)):

| Variable | Shape | Units | Contents |
|---|---|---|---|
| `source_mean` | (element) | atoms/s | Sputtered rate averaged over the frames' windows |
| `redeposited` | (element) | atoms/s | Rate atoms land back on the element |
| `net_erosion` | (element) | atoms/s | `source_mean - redeposited`, negative where more land than leave |
| `lifetime_edges` | (lifetime_edge) | s | Edges of the time since birth bins, 10 per decade from 10$^{-10}$ to 10$^{-1}$ s |
| `redeposited_lifetime` | (lifetime_bin) | atoms/s | Redeposited rate by time since birth |
| `redeposited_charge` | (charge) | atoms/s | Redeposited rate by charge when they landed (0 to Z) |
| `prompt` | (element) | atoms/s | Rate atoms land back on the element promptly |
| `prompt_charge` | (charge) | atoms/s | Prompt rate by charge when they landed |

and the attributes `redeposited_total`, `redeposited_wall_face` (atoms
absorbed at a wall face with no element on it: the ends of the zones of a
SOLEDGE3X background, which are inside the material) and
`redeposited_unassigned` (atoms that went more than a cell into the wall
in one step, so their element isn't known), and `prompt_total`.

How they hit the wall is tallied too, from each atom's velocity as it's
absorbed: its kinetic energy, and its angle from the normal of the
element it lands on. With the [sheath](../physics/plasma-wall/sheath.md) on, this is the
energy and angle it hits with, since the push has carried it through
the sheath.

| Variable | Shape | Units | Contents |
|---|---|---|---|
| `impact_energy_edges` | (impact_energy_edge) | eV | Edges of the energy bins, 20 per decade from 0.01 eV to 100 keV |
| `impact_energy` | (impact_energy_bin) | atoms/s | Redeposited rate by impact energy |
| `impact_angle` | (impact_angle_bin) | atoms/s | Redeposited rate by angle from the normal, 1° bins from 0 to 90° |
| `redeposited_energy` | (element) | eV atoms/s | Rate times impact energy, summed over the atoms landing on the element; over `redeposited`, the mean impact energy there |

with the attributes `mean_impact_energy`, `mean_impact_angle` and
`mean_lifetime` (the mean time since birth when they landed).

### Self-sputtering

With `sput_self = "on"`:

| Variable | Shape | Units | Contents |
|---|---|---|---|
| `self_sputtered` | (element) | atoms/s | Rate self-sputtered off the element |
| `net_erosion_self` | (element) | atoms/s | `source_mean + self_sputtered - redeposited`, the net erosion with self-sputtering |
| `generation_weight` | (generation) | atoms/s | Rate carried into each generation; 0 is the D$^+$ source |
| `generation_landed` | (generation) | atoms/s | Rate landing on the wall from each generation |

and the attributes `self_sputtered_total`, `self_landed`,
`self_mean_yield` (times the coverage where it lands, with wall regions), `self_mean_impact_energy` and `self_mean_impact_angle`
(over what landed), `self_multiplication` ($T/(S + T)$),
`self_chain_multiplication` (from the generations,
$\sum_{g \ge 2} W_g / \sum_{g \ge 1} W_g$), `self_roulette_lost` (the
rate roulette ended), `self_min_weight`, and `self_num_below_threshold`
and `self_num_above_table` (landings below the table's lowest energy, with
$Y = 0$, and above its highest, with the highest energy's yield). The
`fates_self_sputtered` attribute counts the particles that carried on.
`net_erosion` and `redeposited` count every generation, so with
self-sputtering the redeposited rate can be more than the D$^+$ source.
`self_landed` and `generation_landed` count landings, so with
[reflection](../physics/plasma-wall/reflection.md#reflection) an atom that's reflected and lands again counts
each time, in its own generation. `redeposited` counts only what sticks,
but the deposition's histograms (`redeposited_lifetime`,
`redeposited_charge` and the impact energy and angle) count every
landing, reflected ones included.



### Reflection

With `sput_reflect = "on"`:

| Variable | Shape | Units | Contents |
|---|---|---|---|
| `reflected` | (element) | atoms/s | Rate reflected off the element, $\sum wR_N$ |
| `reflection_weight` | (reflections) | atoms/s | Rate carried on as atoms reflected $k$ times ($k \ge 1$; 0 is left empty) |
| `reflection_landed` | (reflections) | atoms/s | Rate landing on the wall from atoms reflected $k$ times |

and the attributes `reflected_total`, `reflected_mean_R` (over what
landed), `reflected_carried` (the weight carried on as reflected atoms),
`reflected_mean_energy` and `reflected_mean_angle` (their mean energy and
angle from the normal as they leave), and `fates_reflected`, the count of
particles that carried on as reflected atoms. `redeposited` and
`net_erosion_self` count only what stuck, so reflected atoms that leave
for good add to the net erosion. Without reflection none of these is
written.


### What happened to the particles

The `fates_*` attributes count particles, unweighted:

| Attribute | Particles that |
|---|---|
| `fates_absorbed` | were absorbed at an absorbing face |
| `fates_wall_face` | were absorbed at a wall face |
| `fates_chi` | were absorbed inside the wall mask (SOLEDGE3X) |
| `fates_core` | were put back in at a core face |
| `fates_time_end` | reached the end of the background's time range |
| `fates_max_time` | were followed longer than `imp_max_time` |
| `fates_crossings` | crossed into another zone (counted each time) |
| `fates_runaway` | were absorbed after too many zone crossings in one step |
| `fates_self_sputtered` | carried on as self-sputtered atoms |
| `fates_reflected` | carried on as reflected atoms (with reflection on) |

## thermal_force

With the thermal force on, the group's attributes count how the skewed
sampling of the background particles went (see
[Thermal Force](../physics/thermal-force.md#sampling)), for the ions
(`ions_`) and electrons (`electrons_`): `samples`, the background
particles sampled with a skew; `draws`, the Maxwellian draws they took;
`negative`, draws clipped where the skew factor went below 0; and
`eps_capped`, samples with $|\epsilon|$ capped at 1.
