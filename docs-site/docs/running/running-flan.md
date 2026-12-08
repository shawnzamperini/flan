# Running Flan

A Flan simulation is a *case*: a directory with an input file, which is a
small C++ program that sets the options and calls Flan. Running one takes
four steps:

1. Set up a case directory with `flan_setup.sh`.
2. Set the options in the input file.
3. Compile it with `make`.
4. Run it, from the command line or with a job script.

This page assumes Flan is installed (see [Installation](../installation/installation.md)).
Activate the `flan` conda environment before any of these steps:

```bash
conda activate flan
```

The environment has the paths Flan needs to read Gkeyll data. A Gkeyll run
without it stops with an error saying `READ_GKYL_PY` is not set.

## Set up a case

Create a case directory with the setup script, which is made when Flan is
built:

```bash
/path/to/flan/scripts/flan_setup.sh my_case
cd my_case
```

This creates `my_case/` with:

- `my_case.cpp`: the input file, a copy of `regression/blank_input_file.cpp`
  to start from.
- `CMakeLists.txt` and the `Makefile` made from it, which compile the input
  file against the installed Flan library.

The executable is named after the case, and it's built from the `.cpp` file
with the same name, so keep the two names the same.

## The input file

The input file sets the options in `create_inputs` and passes them to Flan:

```cpp
#include "flan.h"
#include "mpi.h"

Inputs create_inputs()
{
	Inputs inpts;

	inpts["case_name"] = "my_case";
	inpts["imp_num"] = 100000;
	inpts["imp_time_step"] = 1e-8;
	inpts["imp_atom_num"] = 74;
	inpts["imp_mass_amu"] = 183.84;
	// ... any other options

	return inpts;
}

int main(int argc, char* argv[])
{
	MPI_Init(&argc, &argv);
	Inputs inpts {create_inputs()};
	flan(inpts);
	MPI_Finalize();
}
```

Every option is listed on the [Input Options](../input-options.md) page, and
any option you don't set uses its default. The value has to have the
option's type: `inpts["imp_num"] = 1e5` is a double, so it stops the run for
an int option, while `inpts["imp_num"] = 100000` works. An option name that
isn't recognized, e.g., from a typo, also stops the run, before the
simulation starts.

The blank input file turns on ionization/recombination, which needs the
OpenADAS rate coefficient files. These aren't installed with Flan. Download
them from [open.adas.ac.uk](https://open.adas.ac.uk) and set `openadas_root`
to the directory they're in (see
[Ionization/Recombination](../physics/ionization-recombination.md) for the
layout Flan expects).

## Compile

```bash
make
```

This builds the executable `my_case`. Run `make` again after every change to
the input file, and after reinstalling Flan.

## Run from the command line

```bash
./my_case
```

This runs on one MPI rank, using as many OpenMP threads as OpenMP chooses,
usually one per core. To set the number of threads, e.g., to 8:

```bash
OMP_NUM_THREADS=8 ./my_case
```

To run on several MPI ranks, e.g., 2, with 8 threads each:

```bash
OMP_NUM_THREADS=8 mpiexec -n 2 ./my_case
```

Your system may use `mpirun` or `srun` instead of `mpiexec`. On a laptop or
workstation, one rank with all the cores as threads is usually best. Several
ranks are for spreading a run across the nodes of a cluster. Every rank
holds its own copy of the background plasma, so more ranks on one machine
use more memory, while more threads don't.

### GPUs

With a GPU build of Flan installed, set `inpts["use_gpu"] = "cuda"` to follow
the particles on the GPUs. Each rank uses every GPU it can see, so run one
rank per node (see [MPI Parallelism](../developer/mpi-parallelism.md)).

Everything in the main loop runs on the GPUs, for every background:
ionization and recombination, Nanbu collisions with the thermal force,
the push with drifts, the sheath field and near-wall sub-steps, the
boundaries, the sputtered source, deposition and self-sputtering. Reading
the background and setting up the tables (the sputtered source's rates,
the D⁺ impacts on the wall) happen on the CPU before the particles are
followed, as on a CPU run. A GPU run gives the same results as a CPU run
within the Monte Carlo error, not bit for bit, since each slot has its
own random number generator and the GPU does its arithmetic in single
precision (the particles' times, positions and velocities, and the
statistics, stay double). Single precision is what makes a consumer GPU
worth using: it runs double precision at a small fraction of the speed.

The GPUs pay off when they have many particles at once. A few thousand
particles leave an A100 mostly idle, so such a run is only a little
faster than on a full CPU node; with a hundred thousand or more on each
GPU, a particle step takes more than ten times less than on the CPU
node. Several GPUs split the particles between them, so give each GPU at
least that many. Each step also takes some fixed time whatever the
number of particles, so the last few particles of a run still cost time.

Every GPU holds a whole copy of the background and of the statistics, so
adding GPUs doesn't let a bigger background fit. The memory needed is about
112 bytes per cell per background frame for the background (128 with the
heat fluxes for the thermal force) plus 76 for the statistics. Before
copying anything, Flan prints how much each GPU needs and has free, and
stops with a message if the run doesn't fit, leaving a tenth of the free
memory (at least 256 MiB) for the smaller tables. Use fewer frames, fewer
slots (`slot_cap`), or run on the CPU.

## What a run does

Flan prints a banner with the version and the number of ranks and threads,
then a section for each stage of the run: the input it read, the
background, the wall and sputtered source if there is one, the atomic data,
progress while the particles are followed (`print_interval` sets how many
lines), the results and the output file. It ends with any warnings and the
total time. [Reading the Output](reading-output.md) goes through it, and
the `verbosity` option sets how much is printed.

The results are saved to `<case_name>.nc`, a netCDF file with four groups:

| Group | Contents |
|---|---|
| `input` | Every input option used in the run. |
| `geometry` | The times, the grid and the geometry of the background. |
| `background` | The background plasma: density, temperatures, fields and flow. |
| `output` | The impurity results: counts, density `nz`, average velocities, average charge and Nanbu `s`. |

The 4D arrays have dimensions (time, x, y, z). The file can be read with any
netCDF reader, e.g., `netCDF4` in Python. The `flan` environment also has
`flan_plots`, with plotting helpers for Flan output:

```python
import flan_plots

fp = flan_plots.FlanPlots("my_case.nc")
fp.plot_frame_xy("nz", frame=0, z0=0.0)  # Impurity density at z = 0
```

### Gkeyll files

A run with a Gkeyll background reads the Gkeyll output files from `gkyl_dir`.
Each file name starts with `gkyl_casename`. In the names below, `<case>` is
`gkyl_casename`, `<elc>` and `<ion>` are `gkyl_elec_name` and
`gkyl_ion_name` (`elc` and `ion` by default), and `<n>` is the frame number,
for every frame from `gkyl_frame_start` to `gkyl_frame_end`.

These files are needed for every frame. Which moment files are needed
depends on `gkyl_moment_type`:

| `gkyl_moment_type` | Files for each frame |
|---|---|
| `"bimaxwellian"` (default) | `<case>-<elc>_BiMaxwellianMoments_<n>.gkyl`<br>`<case>-<ion>_BiMaxwellianMoments_<n>.gkyl` |
| `"maxwellian"` | `<case>-<elc>_MaxwellianMoments_<n>.gkyl`<br>`<case>-<ion>_MaxwellianMoments_<n>.gkyl` |
| `"m0m1m2"` | `<case>-<elc>_M0_<n>.gkyl`<br>`<case>-<elc>_prim_moms_<n>.gkyl`<br>`<case>-<ion>_prim_moms_<n>.gkyl` |

The potential, `<case>-field_<n>.gkyl`, is needed for every frame,
whatever the moment type.

For the thermal force (on by default with Nanbu collisions), Flan
calculates the parallel heat fluxes from the third moments when the run
saved them (`gkyl_heat_flux`, see
[Thermal force](../physics/thermal-force.md#gkeyll)). These files are then
needed for every frame:

| Files for each frame | What Flan uses them for |
|---|---|
| `<case>-<elc>_M3par_<n>.gkyl`<br>`<case>-<ion>_M3par_<n>.gkyl` | $\int v_\parallel^3 f$, for the parallel heat flux |
| `<case>-<elc>_M3perp_<n>.gkyl`<br>`<case>-<ion>_M3perp_<n>.gkyl` | $\int v_\parallel v_\perp^2 f$, for the parallel heat flux |

Gkeyll saves them when `GKYL_F_MOMENT_M3PAR` and `GKYL_F_MOMENT_M3PERP`
are in each species' `diag_moments`, next to `GKYL_F_MOMENT_BIMAXWELLIAN`.
They also need the `"bimaxwellian"` moment type. Without them, the heat
fluxes are calculated from the conduction instead, which needs no more
files but is only an estimate (see the link above).

The geometry files are read once. They have no frame number:

| File | Needed | What Flan uses it for |
|---|---|---|
| `<case>-nodes.gkyl` | yes | Positions (R, Z, φ) of the grid's cell corners. Flan builds the whole geometry from them: the basis vectors, the Jacobian, the direction of the magnetic field and the toroidal angle of each point. |
| `<case>-bmag.gkyl` | yes | Magnetic field strength |
| `<case>-bcart.gkyl` | no | Gkeyll's direction of the magnetic field. Only used for the sign of B along the field line and to check that the geometry is field aligned. Without it B points along +z, Gkeyll's convention. |
| `<case>-b_i.gkyl` | no | Covariant components of the magnetic field direction, saved to the output for post-analysis |
| `<case>-gij.gkyl` | no | Metric coefficients, saved to the output for post-analysis |

Only Gkeyll's tokamak and mirror geometries are supported; a run with
another geometry type stops. Gkeyll's own basis vectors and Jacobian
(`dxdz`, `dzdx`, `jacobgeo`) aren't read: in some tokamak geometries the
poloidal part of the tangent vector along the field line has the wrong
sign past the top of a flux surface, and the nodes give a consistent
geometry everywhere. A missing needed file stops the run, naming it; a
missing optional one is skipped, with a note at `"verbose"`.

With `"verbose"` output, Flan reports how far the toroidal angle turns
over a z cell and across the y period, and how well Gkeyll's field
direction lines up with the field line. It warns if:

- a z cell is much longer than the cells beside it, so the nodes skip part
  of the field line (e.g., a flux surface top cut off by the `zmax` of the
  Gkeyll geometry input). Flan takes a straight line between the nodes
  there; rerunning the Gkeyll geometry with a larger `zmax` fixes it.
- the toroidal angle turns by more than 1.5π over a z cell. A turn of 2π or
  more can't be told from a smaller one, so the geometry may be wrong
  there; a finer Gkeyll grid along z avoids it.
- the grid folds over itself (the Jacobian changes sign) away from such a
  jump.
- Gkeyll's field direction is far from the field line, so the geometry may
  not be field aligned.

Gkeyll's y direction is periodic, and its two ends are a toroidal wedge
apart. A particle that wraps around in y has its velocity turned with the
wedge.

For example, with `gkyl_casename = "d3d"` and the default species names,
frame 5 needs `d3d-elc_BiMaxwellianMoments_5.gkyl`,
`d3d-ion_BiMaxwellianMoments_5.gkyl` and `d3d-field_5.gkyl`.

From the moments, Flan reads the electron density and the electron and ion
temperatures. The ion density isn't used. Only the `"bimaxwellian"` files
have the ion parallel flow and perpendicular thermal velocity. Flan uses
these to calculate the background flow, so collisions need `"bimaxwellian"`
(see [Input Options](../input-options.md)). Only Gkeyll's binary `.gkyl`
format can be read.

Once the `bkg_from_pgkyl_*` files have been saved (see below), Flan doesn't
read the Gkeyll files again.

### Gkeyll targets

Gkeyll's grid is field aligned, so on open field lines the z ends are
where the field lines meet the divertor targets. To treat them as the
targets, set `min_zbound_type` and `max_zbound_type` to `"wall"`.
Impurities that reach them land on the wall, and with
`imp_source_opt = "sputter"` the plasma sputters them, with the sheath,
self-sputtering, reflection and impurity projectiles as on the other
backgrounds. Flan builds the targets from the nodes file, so no other
file is needed. See [Sputtering](../physics/sputtering.md#gkeyll-the-z-ends).

### Gkeyll background files

The first time a case runs with a Gkeyll background, Flan reads the Gkeyll
data with postgkyl and saves it as `bkg_from_pgkyl_*` files in the case
directory. Later runs load those files directly, which is much faster.

!!! note "Delete the background files after changing the background"
    The saved files are reused no matter what the Gkeyll options say. If you
    change `gkyl_dir`, `gkyl_casename`, the frames or the species, delete the
    `bkg_from_pgkyl_*` files so they're made again. Flan stops if the number
    of frames doesn't match, but it can't catch every change.

## Example: the ExB drift test

The test cases in `regression/` are complete input files. To run the ExB
drift test, which follows 100 particles through constant electric and
magnetic fields:

```bash
/path/to/flan/scripts/flan_setup.sh test_exb
cd test_exb
cp /path/to/flan/regression/test_exb.cpp .
make
./test_exb
```

The copy replaces the blank input file, since it has the same name. The
results are in `exb.nc`, named after its `case_name`.

## Running with a job script

On a cluster, compile on a login node as above, then submit the run as a job.
There are example job scripts for:

- [Perlmutter](running-perlmutter.md)
- [Omega](running-omega.md)

## Troubleshooting

If a run stops with an `Error:` message, the message says what's wrong, e.g.,
an option name or value, a missing file or a background that doesn't match
the options. For anything else, contact Shawn Zamperini
([zamperinis@fusion.gat.com](mailto:zamperinis@fusion.gat.com)).
