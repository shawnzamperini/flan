# Input Options

Input options are set in your input file through the `inpts` map, e.g.:

```cpp
inpts["case_name"] = "my_case";
inpts["imp_num"] = 10000;
inpts["imp_mass_amu"] = 183.84;
```

Any option you don't set uses the default value listed below. The options
are grouped by what they control.

!!! note "Mistakes in options stop the run"
    Flan stops with an error before the simulation starts if an option name
    isn't recognized (e.g., a typo), a value has the wrong type, or a string
    option has a value that isn't one of its valid values. The type must
    match the table exactly. For example, `inpts["imp_num"] = 1e4` is a
    double, so use `inpts["imp_num"] = 10000` for an int option.

## Run control

| Option | Type | Default | Description |
|---|---|---|---|
| `case_name` | string | `"undefined"` | Name of the simulation case. The results are saved to `<case_name>.nc`. |
| `use_gpu` | string | `"off"` | Whether to run the simulation on GPUs. Valid values: `"off"`, `"cuda"`. |
| `seed` | int | `-1` | Base seed for the random number generators. A negative value (the default) seeds them from the clock so each run is different. Set it to 0 or above to make a run repeatable. The MPI rank is added to the seed so each rank gets a different sequence. |
| `slot_cap` | int | `1048576` | Maximum number of particle slots, i.e., the most particles followed at once. The number of slots used is the smaller of this and `imp_num`. |
| `print_interval` | int | `10` | Number of progress updates printed while particles are followed. For example, 10 prints an update every 10% of particles. |
| `verbosity` | string | `"normal"` | How much Flan prints while it runs. `"quiet"`: the banner, warnings, errors, the output file and the total time. `"normal"`: what a user needs to follow and check a run. `"verbose"`: also details that help check a run, such as file paths and the time spent in each routine. `"debug"`: also details that only help when debugging Flan. See [Reading the Output](../user-guide/console-output.md). Valid values: `"quiet"`, `"normal"`, `"verbose"`, `"debug"`. |
| `save_track` | string | `"off"` | Whether to save particle tracks to the output file. Valid values: `"off"`, `"on"`. |

## Background plasma

Which background is read, and floors on its plasma. Each background has
its own options below; see
[Backgrounds](../user-guide/backgrounds/index.md).

| Option | Type | Default | Description |
|---|---|---|---|
| `bkg_source` | string | `"gkeyll"` | Source of the background plasma: the slab background (a box of plasma in simple fields, set entirely by the `slab_*` options and used by the regression cases and unit tests), a Gkeyll simulation, a SOLEDGE3X simulation or a HERMES (JAX-Hermes3 or BOUT++ Hermes-3) simulation. Valid values: `"slab"`, `"gkeyll"`, `"soledge3x"`, `"hermes"`. |
| `min_ne` | float | `1e15` | Lower limit on the electron density (m^-3). |
| `min_te` | float | `0.1` | Lower limit on the electron temperature (eV). |
| `min_ti` | float | `0.1` | Lower limit on the ion temperature (eV), applied when calculating collisions with the background ions and when sampling starting velocities with `imp_temp_start_opt = "main_ion"`. |

## Slab background

Used with `bkg_source = "slab"`. See [Slab
Background](../user-guide/backgrounds/slab.md).

| Option | Type | Default | Description |
|---|---|---|---|
| `slab_ne` | float | `1e19` | Electron (and ion) density of the slab background (m^-3). Only used with `bkg_source = "slab"`. |
| `slab_te` | float | `10.0` | Electron temperature of the slab background (eV). Only used with `bkg_source = "slab"`. |
| `slab_ti` | float | `10.0` | Ion temperature of the slab background (eV). Only used with `bkg_source = "slab"`. |
| `slab_flow` | float | `0.0` | Plasma flow of the slab background along the magnetic field, which is in +X (m/s). Only used with `bkg_source = "slab"`. |
| `slab_heat_flux_i` | float | `0.0` | Ion parallel conductive heat flux of the slab background, in units of n T_i v_th,i with v_th,i = sqrt(T_i / m_i). Positive is along the field (+X). This is the size of the heat-flux skew that gives the ion thermal force; about 0.1 is a mild skew. Only used with `bkg_source = "slab"`. |
| `slab_heat_flux_e` | float | `0.0` | Electron parallel conductive heat flux of the slab background, in units of n T_e v_th,e with v_th,e = sqrt(T_e / m_e). Positive is along the field (+X). Only used with `bkg_source = "slab"`. |
| `slab_bmag` | float | `1.0` | Magnetic field strength of the slab background (T). The field is along +X (turned by `slab_b_angle`, toroidal in the bent slab), uniform unless `slab_bgrad_y` is set. Only used with `bkg_source = "slab"`. |
| `slab_tmax` | float | `50e-6` | End of the slab background's time range, which starts at 0 (s). The output has 128 time frames evenly spaced over it. Only used with `bkg_source = "slab"`. |
| `slab_efield_y` | float | `0.0` | Electric field of the slab background in +Y at t = 0 (V/m), uniform in space. It is across the magnetic field, so it gives an ExB drift in -Z of E / B. Only for a straight slab (`slab_major_radius = 0`). Only used with `bkg_source = "slab"`. |
| `slab_efield_y_rate` | float | `0.0` | Rate at which the slab background's electric field in +Y changes (V/m/s): E_Y = `slab_efield_y` + `slab_efield_y_rate` * t. A changing field gives a polarization drift along it. Only for a straight slab. Only used with `bkg_source = "slab"`. |
| `slab_bgrad_y` | float | `0.0` | Relative gradient of the slab background's magnetic field strength in +Y (1/m): B_X = `slab_bmag` * (1 + `slab_bgrad_y` * Y). It gives a grad-B drift. Don't make the y boundaries periodic with it. Only for a straight slab. Only used with `bkg_source = "slab"`. |
| `slab_major_radius` | float | `0.0` | If above 0, the slab background's box is bent into a quarter of a torus of this major radius (m), to give the magnetic field curvature: x becomes the major radius R (from 2.5 cm inside to 2.5 cm outside this value), y the height Z and z the toroidal angle (0 to pi/2). The field is then toroidal with strength `slab_bmag` * `slab_major_radius` / R, and the flow and heat fluxes are along it. 0 is the straight slab, with the field along +X. Only used with `bkg_source = "slab"`. |
| `slab_wall` | string | `"none"` | Which face of the slab background's box is a material wall, such as a divertor target: `"none"`, `"xmin"`, `"xmax"`, `"ymin"` or `"ymax"`. Particles that reach it are absorbed and counted as hitting the wall, and with `imp_source_opt = "sputter"` the plasma sputters it. It replaces what that face's `*bound_type` gives, and the face across from it can't be periodic. Only for a straight slab. Only used with `bkg_source = "slab"`. |
| `slab_b_angle` | float | `0.0` | Angle (degrees, -90 to 90) the slab background's magnetic field is turned from +X toward -Y: B = `slab_bmag` (cos a, -sin a, 0), with the flow along it. With `slab_wall = "ymin"` it's the angle between the field and the wall, and the flow runs into the wall. Only for a straight slab without `slab_efield_y`, `slab_efield_y_rate` or `slab_bgrad_y`. Only used with `bkg_source = "slab"`. |

## Gkeyll

Used with `bkg_source = "gkeyll"`. See [Gkeyll
Backgrounds](../user-guide/backgrounds/gkeyll.md).

| Option | Type | Default | Description |
|---|---|---|---|
| `gkyl_dir` | string | `"undefined"` | Directory containing the Gkeyll simulation files. |
| `gkyl_casename` | string | `"undefined"` | Name of the Gkeyll case, i.e., the prefix of its output files. |
| `gkyl_frame_start` | int | `0` | First Gkeyll frame to load. |
| `gkyl_frame_end` | int | `1` | Last Gkeyll frame to load. The range from `gkyl_frame_start` to `gkyl_frame_end` is inclusive. |
| `gkyl_elec_name` | string | `"elc"` | Name of the electron species in the Gkeyll simulation. |
| `gkyl_ion_name` | string | `"ion"` | Name of the main ion species in the Gkeyll simulation. |
| `gkyl_elec_mass_amu` | float | `0.000548` | Electron mass used in the Gkeyll simulation (amu). Also the slab background's electron mass. |
| `gkyl_ion_mass_amu` | float | `2.014` | Main ion mass used in the Gkeyll simulation (amu). Also the slab background's ion mass. |
| `gkyl_file_type` | string | `"binary"` | File format of the Gkeyll output. Valid values: `"binary"`. |
| `gkyl_moment_type` | string | `"bimaxwellian"` | Type of moment files in the Gkeyll output. Collisions need `"bimaxwellian"`, which provides the ion parallel flow and perpendicular velocity used to calculate the background flow. Valid values: `"bimaxwellian"`, `"maxwellian"`, `"m0m1m2"`. |
| `gkyl_heat_flux` | string | `"auto"` | Where the parallel conductive heat fluxes for the thermal force come from. `"moments"`: calculated from the third moments `M3par` and `M3perp`, which Gkeyll saves when `GKYL_F_MOMENT_M3PAR` and `GKYL_F_MOMENT_M3PERP` are in each species' `diag_moments`; every frame must have them for both species, or the run stops. `"conduction"`: calculated as q_par = -kappa_par grad_par T with Braginskii's kappa_par (`gkyl_kappa_*`, `gkyl_nu_frac`), for runs without them. `"auto"`: the moments if the first frame has them, the conduction otherwise. `"off"`: none, so no thermal force. Nothing extra is read when the thermal force or Nanbu collisions are off. Valid values: `"auto"`, `"moments"`, `"conduction"`, `"off"`. See [Thermal force](../physics/thermal-force.md#gkeyll). |
| `gkyl_kappa_coef_e` | float | `3.16` | Electron coefficient of the parallel conductivity for `gkyl_heat_flux = "conduction"`, kappa = coef n T e² / (m_e nu_ei), with Braginskii's electron-ion collision time (whose coefficient already accounts for e-e collisions). The default is Braginskii's. Must be above 0. |
| `gkyl_kappa_coef_i` | float | `3.9` | Ion coefficient of the parallel conductivity, kappa = coef n T e² / (m_i nu_ii) with Braginskii's ion-ion collision time. The default is Braginskii's. Must be above 0. |
| `gkyl_kappa_limit_e` | float | `-1.0` | Electron flux limiter of the conduction: kappa is divided by 1 + \|q_SH / q_fl\|, with q_fl = alpha n T sqrt(T / m). Zero or negative means no limit. In weakly collisional runs the unlimited conduction can be several times the heat flux from the third moments, and values well below the usual 0.2 to 0.5 may be needed to match it. |
| `gkyl_kappa_limit_i` | float | `-1.0` | Ion flux limiter of the conduction, as `gkyl_kappa_limit_e`. |
| `gkyl_nu_frac` | float | `1.0` | Factor on the collision frequencies in the conductivity of `gkyl_heat_flux = "conduction"`. Set it to the Gkeyll run's `nu_frac`, so the conduction uses the run's collisionality; kappa scales as 1 / `gkyl_nu_frac`. Must be above 0. |
| `calc_grad_elec` | string | `"off"` | Whether to calculate the electric field gradient. This is not implemented yet, so turning it on only prints a warning. Valid values: `"off"`, `"on"`. |

## SOLEDGE3X

Used with `bkg_source = "soledge3x"`. See [SOLEDGE3X
Backgrounds](../user-guide/backgrounds/soledge3x.md).

| Option | Type | Default | Description |
|---|---|---|---|
| `s3x_dir` | string | `"undefined"` | Full path to the directory containing the SOLEDGE3X files: the mesh (`s3x_mesh_file`), the reference file (`s3x_ref_file`) and the plasma files `plasma_00000.h5`, `plasma_00001.h5`, etc. (or `s3x_plasma_file`). Must be set when `bkg_source = "soledge3x"`. |
| `s3x_mesh_file` | string | `"mesh_S3X.h5"` | Name of the SOLEDGE3X mesh file within `s3x_dir` (a relative path such as `"../mesh.h5"` works), or its full path. It must be the mesh the plasma was run on. |
| `s3x_ref_file` | string | `"refParam_raptorX.h5"` | Name of the SOLEDGE3X reference file within `s3x_dir` (or its full path, e.g., for a run directory without one, from another run with the same reference values), which holds the values SOLEDGE3X's output is normalized by (n0, T0, c0, tau0, phi0, ...). Its R0, a0 and B0 must agree with the mesh file. |
| `s3x_frame_start` | int | `0` | First SOLEDGE3X plasma frame to load, i.e., the number in `plasma_%05d.h5`. |
| `s3x_frame_end` | int | `1` | Last SOLEDGE3X plasma frame to load. The frames from `s3x_frame_start` to `s3x_frame_end` are loaded, and the background is interpolated in time between them. One frame (`s3x_frame_end = s3x_frame_start`) gives a steady background. |
| `s3x_plasma_file` | string | `"none"` | A single SOLEDGE3X plasma file to load instead of the numbered frames, e.g., `"plasmaFinal.h5"`: its name within `s3x_dir`, or its full path. This gives a steady background (see [Steady backgrounds](../user-guide/backgrounds/soledge3x.md#steady-backgrounds)). With `"none"`, `s3x_frame_start` to `s3x_frame_end` are loaded. |
| `s3x_chi_absorb` | string | `"on"` | SOLEDGE3X marks the cells inside the wall with chi = 1 (its penalization mask). With `"on"`, a particle that ends a time step in a cell with chi = 1 is absorbed, as if it hit the wall. With `"off"`, particles move through the wall cells, which hold SOLEDGE3X's penalized plasma. Valid values: `"on"`, `"off"`. |
| `s3x_heat_flux` | string | `"auto"` | Where the parallel conductive heat fluxes for the thermal force come from. `"faces"`: the fluxes SOLEDGE3X saved through the phi faces, which only 3D runs set up to save face fluxes have; a file without them stops the run. `"conduction"`: calculated as q_par = -kappa_par grad_par T with Braginskii's kappa_par (`s3x_kappa_*`), for files without the face fluxes, such as 2D runs, which have no phi faces. `"auto"`: the faces if the first plasma file has them, the conduction otherwise. `"off"`: none, so no thermal force. See [Heat fluxes](../user-guide/backgrounds/soledge3x.md#heat-fluxes). Valid values: `"auto"`, `"faces"`, `"conduction"`, `"off"`. |
| `s3x_kappa_coef_e` | float | `3.16` | Electron coefficient of the parallel conductivity for `s3x_heat_flux = "conduction"`, kappa = coef n T e² / (m_e nu_ei), with Braginskii's electron-ion collision time (whose coefficient already accounts for e-e collisions). The default is Braginskii's. Must be above 0. |
| `s3x_kappa_coef_i` | float | `3.9` | Ion coefficient of the parallel conductivity, kappa = coef n T e² / (m_i nu_ii) with Braginskii's ion-ion collision time. The default is Braginskii's. Must be above 0. |
| `s3x_kappa_limit_e` | float | `-1.0` | Electron flux limiter of the conduction: kappa is divided by 1 + \|q_SH / q_fl\|, with q_fl = alpha n T sqrt(T / m). Negative: the run's own, the first value of `KappaFluxLimiter` in `param_raptorX.txt` in `s3x_dir`, or no limit if that isn't there. 0: no limit. Above 0: this value. |
| `s3x_kappa_limit_i` | float | `-1.0` | Ion flux limiter of the conduction, as `s3x_kappa_limit_e`, with the second (ion) value of `KappaFluxLimiter`. |

## HERMES

Used with `bkg_source = "hermes"`. See [HERMES
Backgrounds](../user-guide/backgrounds/hermes.md).

| Option | Type | Default | Description |
|---|---|---|---|
| `hermes_format` | string | `"jax"` | Output format of the HERMES run: `"jax"` for JAX-Hermes3 (one `.npz` snapshot per time) or `"bout"` for BOUT++ Hermes-3 (one `BOUT.dmp.N.nc` file per MPI process, each with every output time). Valid values: `"jax"`, `"bout"`. |
| `hermes_grid_file` | string | `"undefined"` | Full path to the run's hypnotoad grid file (netCDF). Must be set. |
| `hermes_snap_dir` | string | `"undefined"` | Full path to the directory with the snapshots (`snap*.npz`) for JAX-Hermes3, or to the run directory with the dump files (`BOUT.dmp.*.nc`) for BOUT++ Hermes-3. Must be set. |
| `hermes_ion_species` | string | `"i"` | Name of the main ion species in the Hermes-3 input, which names the ions' variables in BOUT++ dump files (`Pi`, `Vi`, `NVi` for `"i"`; `Pd+`, `Vd+`, `NVd+` for `"d+"`). Only used with `hermes_format = "bout"`. |
| `hermes_snap_start` | int | `0` | First snapshot to load, as an index (from 0) into the snapshots in `hermes_snap_dir` sorted by name, which for JAX-Hermes3 is time order, or for BOUT++ Hermes-3 into the dumps' output times. Negative values count from the end, so `-50` with `hermes_snap_end = -1` loads the last 50. |
| `hermes_snap_end` | int | `1` | Last snapshot to load (inclusive), as an index like `hermes_snap_start`. Negative values count from the end: -1 is the last snapshot. At least two snapshots must be loaded, since the background is interpolated in time between them. |
| `hermes_snap_stride` | int | `1` | Load every `hermes_snap_stride`-th snapshot from `hermes_snap_start` to `hermes_snap_end`. Each loaded snapshot holds many 3D fields, so this keeps long time windows within memory. |
| `hermes_nnorm` | float | `1e19` | Density (m^-3) the run is normalized by (Nnorm). Not used for BOUT++ Hermes-3, where it's read from the dumps. |
| `hermes_tnorm` | float | `100.0` | Temperature (eV) the run is normalized by (Tnorm). Potentials are in units of Tnorm too, and velocities in units of sqrt(e Tnorm / m_p). Not used for BOUT++ Hermes-3, where it's read from the dumps. |
| `hermes_bnorm` | float | `1.0` | Magnetic field (T) the run is normalized by (Bnorm). Times are in units of m_p / (e Bnorm). Not used for BOUT++ Hermes-3, where it's read from the dumps. |
| `hermes_ion_mass_amu` | float | `2.0` | Mass number (AA) of the main ions. The parallel flow is NVi / (AA Ne), and this is also the ion mass the impurities collide with. |
| `hermes_zperiod` | int | `1` | The run covers 1 / `hermes_zperiod` of the torus in the toroidal direction (zperiod in the HERMES input). Not used for BOUT++ Hermes-3, where it's read from the dumps. |
| `hermes_field_aligned` | string | `"on"` | `"on"` interpolates and differentiates the plasma in y along the field line, using the grid's `zShift`, as the shifted metric intends. `"off"` does it at fixed z, and takes parallel gradients as b·∇. Only meant for comparison: on a turbulent background, `"off"` mixes unrelated structures between y cells. Valid values: `"on"`, `"off"`. |
| `hermes_heat_flux` | string | `"conduction"` | Where the parallel heat fluxes for the thermal force come from. The snapshots don't have them, so `"conduction"` calculates them as Hermes-3 does, q_par = -kappa_par grad_par T with Braginskii's kappa_par and the species' collision times from all of their collisions (e-e and e-i for electrons, i-i and i-e for ions), with one ion species and n_i = n_e. `"off"` leaves them out, and then the thermal force isn't included. Valid values: `"conduction"`, `"off"`. |
| `hermes_inductive_epar` | string | `"on"` | `"on"` adds the inductive parallel electric field, -dApar/dt, to E_par whenever the run has Apar (an electromagnetic BOUT++ Hermes-3 run), so that E_par = -grad_par phi - dApar/dt as in the run. dApar/dt is the centered difference of Apar over the output times just before and after each loaded one (one sided at the first and last output times), whatever `hermes_snap_stride` is, so it needs the dumps' output interval to resolve how fast Apar changes. Runs without Apar (electrostatic BOUT++ runs, JAX-Hermes3) use E_par = -grad_par phi, with a note in the output. `"off"` leaves the inductive part out. The E x B drift doesn't change. Valid values: `"off"`, `"on"`. |
| `hermes_kappa_coef_e` | float | `2.2345` | Electron parallel conduction coefficient (`kappa_coefficient` of the electrons in the HERMES input). The default is Hermes-3's, 3.16 / sqrt(2). |
| `hermes_kappa_coef_i` | float | `3.9` | Ion parallel conduction coefficient (`kappa_coefficient` of the ions in the HERMES input). |
| `hermes_kappa_limit_alpha` | float | `-1.0` | Flux limiter of the parallel conduction (`kappa_limit_alpha` in the HERMES input): kappa is divided by 1 + \|q_SH / q_fl\|, with q_fl = alpha n T sqrt(T / m). Zero or negative means no limit. |

## Boundaries

What happens to a particle at the edges of the background, in space and
time.

| Option | Type | Default | Description |
|---|---|---|---|
| `tbound_type` | string | `"absorbing"` | Boundary condition at the start and end of the background time range. Valid values: `"absorbing"`, `"periodic"`. A background with one time frame is steady and has no time range, so this does nothing there: particles run until they are absorbed or reach `imp_max_time`. |
| `min_xbound_type` | string | `"absorbing"` | Boundary condition at the minimum x boundary. Valid values: `"absorbing"`, `"periodic"`, `"core"`, `"wall"`. `"wall"` is a material wall, such as a divertor target: particles that reach it are absorbed and counted as hitting the wall, and with `imp_source_opt = "sputter"` the plasma sputters it. It is for Gkeyll backgrounds, on a face that field lines end on (the z ends of open field lines); the run stops if the field runs along the face, and notes absorbing faces that field lines end on. The slab sets its wall with `slab_wall` instead. |
| `max_xbound_type` | string | `"absorbing"` | Boundary condition at the maximum x boundary. Valid values: `"absorbing"`, `"periodic"`, `"core"`, `"wall"`. See `min_xbound_type` for `"wall"`. |
| `min_ybound_type` | string | `"absorbing"` | Boundary condition at the minimum y boundary. Valid values: `"absorbing"`, `"periodic"`, `"core"`, `"wall"`. See `min_xbound_type` for `"wall"`. |
| `max_ybound_type` | string | `"absorbing"` | Boundary condition at the maximum y boundary. Valid values: `"absorbing"`, `"periodic"`, `"core"`, `"wall"`. See `min_xbound_type` for `"wall"`. |
| `min_zbound_type` | string | `"absorbing"` | Boundary condition at the minimum z boundary. Valid values: `"absorbing"`, `"periodic"`, `"core"`, `"lcfs"`, `"wall"`. `"lcfs"` is periodic for particles inside the last closed flux surface (`x < lcfs_x`) and absorbing outside it (assumes x increases outward). It must be used on both z sides. See `min_xbound_type` for `"wall"`. |
| `max_zbound_type` | string | `"absorbing"` | Boundary condition at the maximum z boundary. Valid values: `"absorbing"`, `"periodic"`, `"core"`, `"lcfs"`, `"wall"`. See `min_zbound_type`. |
| `lcfs_x` | float | `0.0` | x coordinate of the last closed flux surface. Required (must be inside the background x range) when the z boundaries are `"lcfs"`. |
| `lcfs_y` | float | `0.0` | y coordinate of the last closed flux surface. |
| `lcfs_z` | float | `0.0` | z coordinate of the last closed flux surface. |
| `imp_xbound_buffer` | float | `0.0` | Buffer distance at the x boundaries. With an absorbing boundary, a particle is absorbed once it is within this distance of the boundary. |
| `imp_ybound_buffer` | float | `0.0` | Buffer distance at the y boundaries. With an absorbing boundary, a particle is absorbed once it is within this distance of the boundary. |
| `imp_zbound_buffer` | float | `0.0` | Buffer distance at the z boundaries. With an absorbing boundary, a particle is absorbed once it is within this distance of the boundary. |
| `sep_x_bc_xp_z1` | float | `0.0` | First z value for the separatrix x boundary condition near the X-point. |
| `sep_x_bc_xp_z2` | float | `0.0` | Second z value for the separatrix x boundary condition near the X-point. |

!!! note "Periodic boundaries must be periodic on both sides"
    A periodic boundary wraps a particle around to the other side of the
    domain, so it only makes sense if both the minimum and maximum
    boundaries in that direction are periodic. If only one side of x, y or z
    is set to `"periodic"`, Flan prints a warning and sets both sides to
    `"periodic"`.

## Impurity

| Option | Type | Default | Description |
|---|---|---|---|
| `imp_atom_num` | int | `74` | Atomic number of the impurity. |
| `imp_mass_amu` | float | `183.84` | Mass of the impurity (amu). |

## Source and starting conditions

How many particles are followed and where they start. See [Impurity
Sources](../user-guide/sources.md).

| Option | Type | Default | Description |
|---|---|---|---|
| `imp_num` | int | `1` | Total number of impurity particles to follow. |
| `imp_source_opt` | string | `"manual"` | Where impurities come from. `"manual"` starts them where the `imp_*start_opt` options say. `"sputter"` makes them the atoms the background plasma sputters off the wall of a SOLEDGE3X background, the targets of a HERMES background, the `slab_wall` face of the slab, or the `"wall"` faces of a Gkeyll background: the rate off each part of the wall is calculated and saved to the output file, particles start from it neutral, and its total rate replaces `imp_source_scale_fact` (each particle stands for that rate / `imp_num` atoms/s). The `imp_*start_opt`, `imp_zone_start_val`, `imp_temp_start_opt` and `imp_init_charge` options aren't used then. Valid values: `"manual"`, `"sputter"`. |
| `imp_source_scale_fact` | float | `1.0` | How many impurities the source releases, shared between the `imp_num` particles, so the density comes out in m^-3. For a source spread over time (`imp_tstart_opt = "full_range"` or `"range"`) it's a rate (atoms/s); for a pulse (`"single_value"`) it's a number of atoms. With the default of 1, the density is per atom/s (or per atom) of source. Each time frame's density is the density near that frame's time. Not used with `imp_source_opt = "sputter"`, which uses the sputtered rate instead. |
| `imp_init_charge` | int | `1` | Charge state the impurities start with. |
| `imp_tstart_opt` | string | `"single_value"` | How each impurity's starting time is chosen: a single value (`imp_tstart_val`), uniformly between `imp_trange_min` and `imp_trange_max`, or uniformly over the full background time range. Valid values: `"single_value"`, `"range"`, `"full_range"`. |
| `imp_tstart_val` | float | `0.0` | Starting time of every impurity when `imp_tstart_opt` is `"single_value"` (s). |
| `imp_trange_min` | float | `0.0` | Lower limit of the starting time range when `imp_tstart_opt` is `"range"` (s). |
| `imp_trange_max` | float | `0.0` | Upper limit of the starting time range when `imp_tstart_opt` is `"range"` (s). |
| `imp_xstart_opt` | string | `"single_value"` | How each impurity's starting x coordinate is chosen: a single value (`imp_xstart_val`), uniformly between `imp_xrange_min` and `imp_xrange_max`, or uniformly over the full x range of the background. Valid values: `"single_value"`, `"range"`, `"full_range"`. |
| `imp_xstart_val` | float | `0.0` | Starting x coordinate of every impurity when `imp_xstart_opt` is `"single_value"`. |
| `imp_xrange_min` | float | `0.0` | Lower limit of the starting x range when `imp_xstart_opt` is `"range"`. |
| `imp_xrange_max` | float | `0.0` | Upper limit of the starting x range when `imp_xstart_opt` is `"range"`. |
| `imp_ystart_opt` | string | `"single_value"` | How each impurity's starting y coordinate is chosen: a single value (`imp_ystart_val`), uniformly between `imp_yrange_min` and `imp_yrange_max`, or uniformly over the full y range of the background. Valid values: `"single_value"`, `"range"`, `"full_range"`. |
| `imp_ystart_val` | float | `0.0` | Starting y coordinate of every impurity when `imp_ystart_opt` is `"single_value"`. |
| `imp_yrange_min` | float | `0.0` | Lower limit of the starting y range when `imp_ystart_opt` is `"range"`. |
| `imp_yrange_max` | float | `0.0` | Upper limit of the starting y range when `imp_ystart_opt` is `"range"`. |
| `imp_zstart_opt` | string | `"single_value"` | How each impurity's starting z coordinate is chosen: a single value (`imp_zstart_val`), uniformly between `imp_zrange_min` and `imp_zrange_max`, or uniformly over the full z range of the background. Valid values: `"single_value"`, `"range"`, `"full_range"`. |
| `imp_zstart_val` | float | `0.0` | Starting z coordinate of every impurity when `imp_zstart_opt` is `"single_value"`. |
| `imp_zrange_min` | float | `0.0` | Lower limit of the starting z range when `imp_zstart_opt` is `"range"`. |
| `imp_zrange_max` | float | `0.0` | Upper limit of the starting z range when `imp_zstart_opt` is `"range"`. |
| `imp_zone_start_val` | int | `1` | Zone particles start in, numbered from 1 like the SOLEDGE3X zones. The starting x, y and z (`imp_xstart_opt`, etc.) are in that zone's coordinates. Gkeyll and slab backgrounds have a single zone, so this must be 1 for them. |
| `imp_temp_start_opt` | string | `"main_ion"` | How each impurity's starting temperature is chosen: a single value (`imp_temp_start_val`) or the local main ion temperature. Starting velocities are sampled from an isotropic Maxwellian at this temperature. Valid values: `"single_value"`, `"main_ion"`. |
| `imp_temp_start_val` | float | `0.0` | Starting temperature of every impurity when `imp_temp_start_opt` is `"single_value"` (eV). |
| `imp_vX_start_val` | float | `0.0` | Velocity in Cartesian X that every impurity starts with (m/s), added to the velocity sampled at the starting temperature. With `imp_temp_start_val = 0` every impurity starts with exactly this velocity. Not used for sputtered impurities. |
| `imp_vY_start_val` | float | `0.0` | Same as `imp_vX_start_val`, in Cartesian Y (m/s). |
| `imp_vZ_start_val` | float | `0.0` | Same as `imp_vX_start_val`, in Cartesian Z (m/s). |

## Time step

See [Orbits and the Push](../physics/orbits.md).

| Option | Type | Default | Description |
|---|---|---|---|
| `imp_time_step_opt` | string | `"constant"` | Whether the impurity time step is constant or variable. Valid values: `"constant"`, `"variable"`. `"variable"` is accepted but not implemented yet: the step is always `imp_time_step`. |
| `imp_time_step` | float | `1e-8` | Impurity time step (s). |
| `imp_time_step_min` | float | `1e-12` | Minimum impurity time step when the time step is variable (s). Not used yet (see `imp_time_step_opt`). |
| `imp_max_time` | float | `1e10` | Maximum time a particle is followed for (s). A particle that exceeds it is killed and counted in a warning at the end of the run. |

## Collisions and the thermal force

See [Collisions](../physics/collisions.md) and [Thermal
Force](../physics/thermal-force.md).

| Option | Type | Default | Description |
|---|---|---|---|
| `imp_collisions` | string | `"nanbu"` | Collision model for the impurities, either off or the Nanbu model. Valid values: `"off"`, `"nanbu"`. |
| `imp_thermal_force` | string | `"on"` | Whether the Nanbu collisions include the electron and ion thermal forces, by colliding impurities with background distributions skewed by their parallel heat fluxes. The heat fluxes come from SOLEDGE3X (`s3x_heat_flux`), HERMES (`hermes_heat_flux`), Gkeyll (`gkyl_heat_flux`) or the slab (`slab_heat_flux_i`, `_e`); a background without them gets a warning that the thermal force isn't included. Valid values: `"off"`, `"on"`. |
| `imp_coll_subcycle_target` | float | `0.03` | Collision sub-cycling: when a time step is too collisional for the Nanbu model, the collision is split into sub-steps, each with a newly sampled background particle, so that each has $s_0$ (the Nanbu $s$ for a background particle at its thermal speed) at or below this value. Smaller values bring friction and the thermal force closer to their fluid values and cost more sub-steps. Must be above 0. See [The time step](../physics/thermal-force.md#the-time-step). |
| `imp_coll_subcycle_cap` | int | `128` | Largest number of sub-steps one collision is split into. `1` turns collision sub-cycling off. Must be at least 1. |

## Ionization and recombination

See [Ionization and Recombination](../physics/ionization-recombination.md).

| Option | Type | Default | Description |
|---|---|---|---|
| `imp_iz_recomb` | string | `"on"` | Whether impurity ionization and recombination are on. Valid values: `"off"`, `"on"`. |
| `imp_iz_max_charge` | int | `-1` | Highest charge the impurity can ionize to. For regression cases that compare with models leaving out further ionization (such as Fussmann's prompt redeposition), not for physics runs. Below 0 there is no limit. |
| `openadas_root` | string | `"undefined"` | Directory containing the OpenADAS rate coefficient files. |
| `openadas_year` | int | `50` | Year of the OpenADAS data files to use. |

## Anomalous diffusion

See [Anomalous Diffusion](../physics/anomalous-diffusion.md).

| Option | Type | Default | Description |
|---|---|---|---|
| `imp_anom_diff_rad` | float | `0.0` | Anomalous diffusion coefficient across the flux surfaces (m^2/s), for steady backgrounds, where there is no turbulent transport across the field. Charged impurities are random walked along the radial direction: the part across B of the gradient of the background's flux-surface label (x for Gkeyll, SOLEDGE3X, HERMES and the bent slab; y for the straight slab, whose x is along B). Neutrals aren't moved. 0 turns it off. Must not be negative. See [Anomalous diffusion](../physics/anomalous-diffusion.md#anomalous-diffusion). |
| `imp_anom_diff_binorm` | float | `0.0` | Anomalous diffusion coefficient in the binormal direction, b x r: within the flux surface and across B (m^2/s). See `imp_anom_diff_rad`. 0 turns it off. Must not be negative. |

## Sputtered source

Used with `imp_source_opt = "sputter"`. See
[Sputtering](../physics/plasma-wall/sputtering.md) and [Wall
Surfaces](../physics/plasma-wall/wall-surfaces.md).

| Option | Type | Default | Description |
|---|---|---|---|
| `sput_table_file` | string | `"undefined"` | Path to the sputtering yield table, e.g., `data/sputtering/D_on_W.h5`. Needed with `imp_source_opt = "sputter"`. |
| `sput_flux_opt` | string | `"parallel_exb"` | Which part of the background ion flow carries ions onto the wall. `"parallel_exb"` is the parallel flow plus the E x B drift, `"parallel"` the parallel flow only. Valid values: `"parallel_exb"`, `"parallel"`. |
| `sput_bohm_floor` | string | `"off"` | Whether the parallel flow onto the wall is at least the ion sound speed (the Bohm criterion), for backgrounds whose flow next to the wall is too slow. Valid values: `"off"`, `"on"`. |
| `sput_impact_opt` | string | `"sheath"` | Where the energies and angles the ions hit the wall with come from, for the sputtered source. `"sheath"`: D⁺ test ions pushed through the `sheath_model` field (with `sheath_fd` and `sheath_drop` if set), which gives the energies and angles together and puts about Ti more energy into the ions than the formula; each `sput_proj_*` charge state with more than 1e-3 of its species' ions gets test ions of its own, with about Ti / 2 more than the formula. It needs the sheath on: a run with `sheath_model = "off"` stops unless it sets `"formula"`. `"formula"`: the sheath and presheath energy plus a thermal energy at Ti, at the angle `sput_angle_val`. See [Sputtering](../physics/plasma-wall/sputtering.md#d-impacts-from-the-sheath). The test ions are pushed on the CPU, also for a GPU run. |
| `sput_angle_val` | float | `60` | Angle at which the ions (the background ions and any `sput_proj_*` species) hit the wall, in degrees from the surface normal. Used to look up the sputtering yield with `sput_impact_opt = "formula"`, and with `"sheath"` for impurity charge states too rare to get test ions. |
| `sput_max_wall_dist` | float | `2` | How far, in cell widths, the wall outline can be from a wall face before the face uses its own normal and area instead of the outline's. SOLEDGE3X only: HERMES targets always use their faces' own. |
| `sput_wall_regions` | string | `"none"` | A file of the regions of the wall made of the impurity: polygons in the poloidal plane (R, Z in m; X, Y on the slab), each with a coverage from 0 to 1 and optionally a toroidal range. Each surface element gets the share of it inside them as its coverage, and its sputtered rate and self-sputtering yield are scaled by it. `"none"`: the whole wall is made of the impurity. See [Wall regions](../user-guide/walls.md#wall-regions). |

## Impurity projectiles

Impurity ions in the plasma that sputter the wall besides the background
ions. See [Impurity ions sputtering the
wall](../physics/plasma-wall/sputtering.md#impurity-ions-sputtering-the-wall).

| Option | Type | Default | Description |
|---|---|---|---|
| `sput_proj_atom_nums` | string | `"none"` | Impurity ions that sputter the wall besides the background ions, by atomic number, as a comma-separated list, e.g. `"6, 8"` for C and O. `"none"` for none. Each species has an entry at the same place in `sput_proj_concs`, `sput_proj_tables`, `sput_proj_charges` and `sput_proj_openadas_years`; the run stops if the lists don't agree. Atomic numbers must be at least 2 and not repeat. See [Sputtering](../physics/plasma-wall/sputtering.md#impurity-ions-sputtering-the-wall). |
| `sput_proj_concs` | string | `"none"` | Ion density of each `sput_proj_atom_nums` species as a fraction of ne, e.g. `"0.02, 0.01"`. Its flux onto the wall is this fraction of the background ion flux. Each above 0 and at most 1. |
| `sput_proj_tables` | string | `"none"` | Sputtering yield table of each `sput_proj_atom_nums` species on the wall material (e.g. C on W), made by `python/rustbca_yields.py`, as a comma-separated list of paths. `data/sputtering/` has He, B, C and O on W. The species' mass is taken from its table. |
| `sput_proj_charges` | string | `"coronal"` | Charge state each `sput_proj_atom_nums` species hits the wall in: `coronal` for the coronal-equilibrium charge distribution of its ions at the wall's Te and ne (from its OpenADAS rates), or a fixed charge from 1 to its atomic number. A single `"coronal"` applies to all species, e.g. `"coronal, 6"` otherwise. Coronal equilibrium leaves out transport, which brings ions in from hotter plasma in higher charge states, so a fixed higher charge can be used to bracket it. |
| `sput_proj_openadas_years` | string | `"none"` | OpenADAS year of each `sput_proj_atom_nums` species' ionization and recombination rates, read from `openadas_root`, e.g. `"89, 89"`. Needed for coronal species; an entry is `"none"` for a species with a fixed charge, and `"none"` alone if no species is coronal. |

## Sheath

See [The Sheath](../physics/plasma-wall/sheath.md).

| Option | Type | Default | Description |
|---|---|---|---|
| `sheath_model` | string | `"brooks"` | The electric field of the sheath in front of the walls (magnetic presheath and Debye sheath), added to the push in the plasma cells next to a wall: `"off"`, `"brooks"` (Brooks' two exponentials, as in ERO and GITR) or `"borodkina"` (Borodkina and Tsvetkov's profile). Both split the floating drop between the layers by the field's angle to the wall. Particles that can reach the field in a time step are pushed in sub-steps that resolve it. Only used on backgrounds with wall surfaces (SOLEDGE3X, HERMES, the slab with `slab_wall`, or Gkeyll with `"wall"` faces); others go without. |
| `sheath_fd` | float | `-1` | The share of the sheath drop in the Debye sheath, f_D, in place of the one from the field angle (1 − ln cos θ / λ_w). For comparing with models that fix it (Brooks' reference case uses 0.25) and for sensitivity studies. −1 works it out from the angle. |
| `sheath_drop` | float | `-1` | The sheath drop in units of Te, e\|φ_wall\|/Te, in place of the floating drop (about 2.8 for D at Ti = Te). For comparing with models that fix it (Brooks uses 3) and for checks with a vanishing drop. −1 uses the floating drop. |

## Self-sputtering and reflection

See [Redeposition and
Self-Sputtering](../physics/plasma-wall/redeposition.md) and
[Reflection](../physics/plasma-wall/reflection.md).

| Option | Type | Default | Description |
|---|---|---|---|
| `sput_self` | string | `"off"` | Self-sputtering: impurities landing on a wall element sputter more atoms, with the yield from `sput_self_table_file` at their impact energy and angle. The particle carries on as one of the atoms it sputtered (neutral, Thompson energy, cosine direction, from where it hit) with its weight times the yield, so the tallies stay rates. With the sheath field off, an ion's impact energy gets Z times the floating drop. Needs `imp_source_opt = "sputter"`. Valid values: `"off"`, `"on"`. |
| `sput_self_table_file` | string | `"undefined"` | Table for self-sputtering and reflection: the impurity on the wall material (e.g. `data/sputtering/W_on_W.h5`, made by `python/rustbca_yields.py W W`, with `--reflection` for reflection). Its target has to be the same as `sput_table_file`'s. |
| `sput_self_min_weight` | float | `0.1` | Weight, as a fraction of a source particle's (the D+ source over `imp_num`), below which a self-sputtered or reflected particle plays Russian roulette: it carries on with this weight or ends, keeping the expected weight. 0 turns roulette off. |
| `sput_self_max_gen` | int | `1000` | Most self-sputtering generations a particle can go through. A particle reaching it stops the run as a self-sputtering avalanche (multiplication near or above 1, so there is no steady self-sputtered rate). |
| `sput_reflect` | string | `"off"` | Reflection: impurities landing on a wall element are reflected with the coefficient R_N from `sput_self_table_file` at their impact energy and angle. A landing of weight w carries on with weight w (R_N + Y) (Y the self-sputtering yield, 0 with `sput_self` off), as a reflected atom with probability R_N / (R_N + Y) and a sputtered one otherwise. A reflected atom is neutral, with the energy and direction of one of the table's reflected atoms (its share of the impact energy, its angle from the normal and its azimuth from the impact direction along the wall), and keeps its generation. What's reflected isn't counted as redeposited. Uses `sput_self_table_file`, `sput_self_min_weight` and the sheath settings as `sput_self` does. Needs `imp_source_opt = "sputter"` and a table made with `--reflection`. Valid values: `"off"`, `"on"`. |
| `sput_reflect_max` | int | `1000` | Most times a particle can be reflected. A particle reaching it stops the run: each reflection keeps only part of the energy and roulette ends light particles, so chains this long mean something is wrong. |
