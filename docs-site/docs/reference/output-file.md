# Output File

## Sputtered source

The source is saved in the netCDF file's `sputtering` group, which has an
`element` dimension and uses the file's `time` dimension:

| Variable | Shape | Units | Contents |
|---|---|---|---|
| `zone`, `i`, `j`, `k` | (element) | | Plasma cell of the element (zones numbered from 1) |
| `face` | (element) | | Face of the plasma cell on the wall (0 to 5: xmin, xmax, ymin, ymax, zmin, zmax) |
| `R0`, `Z0`, `R1`, `Z1`, `R_mid`, `Z_mid` | (element) | m | The face's corners and middle |
| `phi_min`, `phi_max` | (element) | rad | The element's range of toroidal angle |
| `n_R`, `n_Z` | (element) | | Unit normal into the plasma |
| `area`, `area_face` | (element) | m$^2$ | The element's area, and its cell face's |
| `wall_dist` | (element) | m | Distance from the face to the wall outline |
| `fallback` | (element) | | 1 if the face's own normal and area are used |
| `flux` | (time, element) | m$^{-2}$s$^{-1}$ | Ion flux onto the wall |
| `flux_par`, `flux_exb` | (time, element) | m$^{-2}$s$^{-1}$ | Its parallel and E x B parts, positive into the wall |
| `energy` | (time, element) | eV | Mean impact energy of the background ions |
| `yield` | (time, element) | atoms/ion | Effective yield, atoms sputtered per background ion (by every projectile) |
| `ion_angle` | (time, element) | degrees | Mean angle the ions hit at, from the normal (`sput_angle_val` with `"formula"`) |
| `rate` | (time, element) | atoms/s | Sputtered atoms |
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

A summary is also printed at the start of the run: the total rate, the ion
flux onto the wall and how much came from each part, and the flux-weighted
mean impact energy, angle and yield, and with `"sheath"` the size of the
table. With impurity projectiles, a line for each projectile gives its
rate, its share of the source, its yield per ion of its own and its mean
charge onto the wall and of the ions that sputter. The `source_rate` attribute of the group is the total rate averaged
over the run (see below).

## Self-sputtering

In the `sputtering` group:

| Variable | Shape | Units | Contents |
|---|---|---|---|
| `self_sputtered` | (element) | atoms/s | Rate self-sputtered off the element |
| `net_erosion_self` | (element) | atoms/s | `source_mean + self_sputtered - redeposited`, the net erosion with self-sputtering |
| `generation_weight` | (generation) | atoms/s | Rate carried into each generation; 0 is the D$^+$ source |
| `generation_landed` | (generation) | atoms/s | Rate landing on the wall from each generation |

and the attributes `self_sputtered_total`, `self_landed`,
`self_mean_yield`, `self_mean_impact_energy` and `self_mean_impact_angle`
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

A summary is printed at the end of the run: $T$ and $T/S$, the
multiplication both ways, what landed with its mean yield, energy and
angle, the deepest generation and what roulette ended.

While the last chains finish, no new particles start, so the progress
line can stay at the same "% remaining" for a while.

## Reflection

In the `sputtering` group, with reflection on:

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

A summary is printed at the end of the run: the reflected rate and mean
$R_N$, and the reflected atoms' rate, mean energy and angle.

## Multi-zone runs

With more than one zone, the netCDF file is laid out differently from a
Gkeyll one, since each zone has its own grid:

- `input` and `geometry/time` are the same as usual.
- `zones` has the number of cells in each zone (`nx`, `ny`, `nz`) and
  `faces`, what is across each face of each zone: a zone number (from 1),
  -1 for an absorbing face, -2 for a core face or -4 for a wall face. The
  rows are the xmin, xmax, ymin, ymax, zmin and zmax faces.
- `zone1`, `zone2`, ... each have their own x, y, z and grid dimensions,
  and `geometry`, `background` and `output` groups with the usual
  variables for that zone's cells. The geometry also has the wall mask
  `chi` and `R_corners` and `Z_corners`, the (R, Z) cell corners in
  meters, for plotting.
- `sputtering`, with `imp_source_opt = "sputter"`, has the wall surfaces
  and the rate the background sputters atoms off them. See
  [Sputtering](../physics/plasma-wall/sputtering.md).

The output is large for a full SOLEDGE3X mesh, since every zone stores
its background and output for every frame. It grows with the number of
cells and frames.
