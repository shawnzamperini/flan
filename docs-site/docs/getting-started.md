# Getting Started

This page takes you from an installed Flan to a first run and its
results, then to a case of your own. It assumes Flan is built and
installed (see [Installation](user-guide/installation.md)) and the `flan`
environment is active:

```bash
conda activate flan
```

## A first run

The [regression cases](verification/index.md) in `regression/` are
complete Flan simulations with known answers, so they make a good first
run. Each is an input file on the [slab background](user-guide/backgrounds/slab.md),
a box of plasma set entirely by input options, so no other code's data
is needed.

Build them in a directory of your own, outside the repository:

```bash
mkdir ~/flan_first && cd ~/flan_first
cmake -S /path/to/flan/regression -B build
cmake --build build -j8
```

Then run the ExB drift case. It follows 100 W⁺ ions, starting at rest,
through a magnetic field of 1 T along X and an electric field of 500 V/m
along Y, without collisions:

```bash
./build/reg_drifts exb
```

It takes about a second. Flan prints what it read and did, section by
section (see [Console Output](user-guide/console-output.md)):

```
-- Input ------------------------------------------------------- 0:00:00
  Case          reg_drifts_exb
  Background    slab, ne = 1e19 m^-3, Te = 10 eV, Ti = 10 eV, B = 1 T
  Impurity      W, Z = 74, 183.84 u, starting as W1+
  Particles     100
  ...
-- Following impurities ---------------------------------------- 0:00:00
  100%    100 / 100   0:00:01 elapsed
...
-- Saving ------------------------------------------------------ 0:00:01
  reg_drifts_exb.nc (11.5 MB)
```

## Looking at the results

The results are in `reg_drifts_exb.nc`, a netCDF file named after the
case (see [Output File](reference/output-file.md)). Each ion should
drift at $E/B$ = 500 m/s, across both fields, along −Z. The case's
checker works that out from the inputs saved in the file and compares:

```bash
python /path/to/flan/regression/check_drifts.py .
```

```
run                      check                     Flan    expected   allowed unit   result
-------------------------------------------------------------------------------------------
reg_drifts_exb           drift along Y           -0.034       0.000    10.000 m/s    pass
reg_drifts_exb           drift along Z         -499.993    -500.000    10.000 m/s    pass
reg_drifts_exb           mean v_X                 0.000       0.000    10.000 m/s    pass
```

The file can be read directly too, e.g., in Python:

```python
import netCDF4
import numpy as np

nc = netCDF4.Dataset("reg_drifts_exb.nc")
nz = nc["output/nz"][:]      # impurity density, (time, x, y, z)
vZ = nc["output/v_Z"][:]     # their mean velocity along Z
print(np.sum(nz * vZ) / np.sum(nz))     # about -500 m/s
print(nc["input/slab_efield_y"][:])     # every input option is saved
```

The density-weighted mean is a little off −500 m/s because the ions'
gyration, at 500 m/s about the drifting center, doesn't average out
exactly over the run.

## A case of your own

A Flan simulation is a *case*: a directory with an input file, a small
C++ program that sets the options and calls Flan. Make one with the setup
script, which the build creates:

```bash
/path/to/flan/scripts/flan_setup.sh my_case
cd my_case
```

This makes `my_case/` with `my_case.cpp`, a blank input file to start
from, and a Makefile that compiles it against the installed Flan. Set the
options in `create_inputs`, then compile and run:

```bash
make
./my_case
```

[Running Flan](user-guide/running.md) explains the input file and how to
run on several cores, MPI ranks or GPUs. What to set depends on the
simulation:

- **The background plasma**: a [Gkeyll](user-guide/backgrounds/gkeyll.md),
  [SOLEDGE3X](user-guide/backgrounds/soledge3x.md) or
  [HERMES](user-guide/backgrounds/hermes.md) simulation, or the
  [slab](user-guide/backgrounds/slab.md). See
  [Backgrounds](user-guide/backgrounds/index.md) for what each provides.
- **Where the impurities come from**: set positions and times, or
  sputtered off the wall by the plasma. See
  [Impurity Sources](user-guide/sources.md).
- **The physics**: collisions, the thermal force, ionization and
  recombination, anomalous diffusion and the sheath are on or off by
  option; see the [Physics](physics/orbits.md) pages. Ionization and
  recombination need the OpenADAS rate files, which aren't installed with
  Flan (see [Ionization and Recombination](physics/ionization-recombination.md)).

Every option is listed in [Input Options](reference/input-options.md).
