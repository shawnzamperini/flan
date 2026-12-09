# Regression cases

Cases that run Flan on a simple plasma and check the result against an
analytic (fluid) result. They show that a piece of physics works, and
catch changes to the code that alter it.

The cases named `reg_*.cpp` are the current ones. Each is a normal Flan
input file, and everything about the case is set in it: the plasma comes
from the slab background (`bkg_source = "slab"`), a box of uniform plasma
in a simple magnetic field with nothing hard-coded. The other input
files in this directory are older and are not part of this set.

The cases, what each checks and against what are described in the
documentation's Verification section
(`docs-site/docs/verification/`, and
https://shawnzamperini.github.io/flan/verification/). This file has
the commands to build, run and check them all.

| Case | Checks |
|---|---|
| `reg_friction`, `reg_thermal_force` | Friction and the thermal force against fluid results |
| `reg_drifts` | Gyration and the guiding-center drifts |
| `reg_anom_diffusion` | Anomalous diffusion against the diffusion equation |
| `reg_prompt_redep`, `reg_sheath_angles`, `reg_sheath_impacts`, `reg_proj_sputter` | Prompt redeposition, the sheath and the sputtered source |
| `reg_self_sputter`, `reg_reflection` | Self-sputtering and reflection |
| `reg_wall_regions` | Sputtering only the parts of the wall in the wall regions |

Each case has variants (other charge states, collision sub-cycling off,
the GPU, one heat flux or one drift at a time), chosen by a command-line
argument and listed at the top of its file.

## Building

Build and install Flan first (`make install` in its build directory),
then:

```
cmake -S <flan>/regression -B <build dir>
cmake --build <build dir>
```

If CMake finds a different MPI than Flan was built with, pass the one Flan
uses, e.g. `-DMPI_CXX_COMPILER=<path to mpicxx>`.

## Running

In the directory where the output should go:

```
for v in z10 z10_nosub z5 z10_gpu c4; do <build dir>/reg_friction $v; done
for v in z10 z10_ions z10_elec z10_nosub z10_off z10_gpu z5 c4_ions; do
    <build dir>/reg_thermal_force $v
done
for v in gyration exb polarization gradb curvature; do
    <build dir>/reg_drifts $v; <build dir>/reg_drifts ${v}_gpu
done
export OPENADAS_ROOT=<directory with scd50/ and acd50/>
for v in p01 p03 p1 p3 p10 b4 full drop0 brooks_ref p01_gpu p1_gpu drop0_gpu; do
    <build dir>/reg_prompt_redep $v
done
for m in brooks borodkina; do for a in 2 5 10 20; do
    <build dir>/reg_prompt_redep ${m}_a$a
done; done
for v in a45 a60 a45_sampler a60_sampler; do <build dir>/reg_sheath_angles $v; done
python <flan>/regression/make_impact_tables.py
for v in const_a60 const_a60_formula lin_a0 lin_a60 lin_a85 lin_a60_ti0.5 \
        lin_a85_ti2 bor_a45 bor_a60; do
    <build dir>/reg_sheath_impacts $v
done
for te in 20 50 100; do for a in 60 85; do
    <build dir>/reg_sheath_impacts dw_te${te}_a$a
    <build dir>/reg_sheath_impacts dw_te${te}_a${a}_formula
done; done
python <flan>/regression/make_self_tables.py
for v in y05 y125 w_te20 w_te50 y05_gpu y125_gpu w_te20_gpu; do
    <build dir>/reg_self_sputter $v
done
python <flan>/regression/make_reflection_tables.py
for v in r05 r05_y03 w_te20 w_te20_noref w_te50 w_te50_noref; do
    <build dir>/reg_reflection $v
    <build dir>/reg_reflection ${v}_gpu
done
for v in rad binorm both wall bent; do for s in "" _gpu; do
    <build dir>/reg_anom_diffusion $v$s
done; done
for v in fixed fixed_te10 fixed_te50 coronal coronal_te10 coronal_te50 \
        fixed_gpu coronal_gpu coronal_te10_gpu; do
    <build dir>/reg_proj_sputter $v
done
for v in cov cov_self cov_gpu cov_self_gpu; do
    <build dir>/reg_wall_regions $v
done
```

Leave out the `_gpu` variants without a GPU. The collision runs
take from seconds to a few minutes each on a laptop, the drift runs about
a second. The prompt redeposition runs take about one (p01) to several
(p10) minutes each on 16 cores. Each writes `<case>_<variant>.nc`.
The sheath angle runs take about 2 (a45) and 4 (a60) minutes on 16
cores, and a few seconds for the `_sampler` variants, and write
`reg_sheath_angles_<variant>.txt`.

`reg_prompt_redep` reads the D on W yield table from `data/sputtering/` in
Flan's directory (set when it's built) and the OpenADAS rates from
`OPENADAS_ROOT`.

`reg_sheath_impacts` needs the tables `impact_const.h5` and
`impact_lin.h5` in the working directory, which `make_impact_tables.py`
writes, and `data/sputtering/D_on_W.h5` for the `dw` variants; not the
OpenADAS rates. Each run takes a few seconds. The `bor` variants are
checked against the `_sampler` outputs of `reg_sheath_angles`, so run
those in the same directory.

`reg_self_sputter` needs the same, plus the constant-yield tables
`self_y05.h5` and `self_y125.h5` in the working directory, which
`make_self_tables.py` writes, and `data/sputtering/W_on_W.h5` for the
`w_te<Te>` variants. y05 takes about 4 minutes on 16 cores.

`reg_reflection` needs the same, with the constant table
`refl_r05_y03.h5` in the working directory, which
`make_reflection_tables.py` writes. Each run takes under a minute on 16
cores or a GPU. The `w_te<Te>` and `w_te<Te>_noref` variants are printed
side by side by the checker, so run them in the same directory.

`reg_wall_regions` needs the D on W table, the OpenADAS rates and, for
`cov_self`, `self_y05.h5` from `make_self_tables.py` in the working
directory. It writes the wall regions file `reg_wall_regions.txt` there
itself. Each run takes a few seconds on 16 cores or a GPU. Its checker
compares the `_gpu` variants with the others when both are in the
directory.

`reg_anom_diffusion` needs nothing else. Each run takes about a minute
on 8 cores, or a few seconds on a GPU.

`reg_proj_sputter` reads the D, C and O on W tables from
`data/sputtering/`, and for the `coronal` variants the C and O rates of
year 89 from `OPENADAS_ROOT`. Each run takes a few seconds and writes,
besides the `.nc` file, `reg_proj_sputter_<variant>_births.txt`: atoms
started from the run's source on the CPU, which the checker needs. The
checker also compares how fast the atoms the run followed (on the CPU,
or the GPU for `_gpu`) leave the wall with those births.

## Checking

```
python <flan>/regression/check_collisions.py <output directory>
python <flan>/regression/check_drifts.py <output directory>
python <flan>/regression/check_redeposition.py <output directory>
python <flan>/regression/check_reflection.py <output directory>
python <flan>/regression/check_sheath_angles.py <output directory>
python <flan>/regression/check_sheath_impacts.py <output directory>
python <flan>/regression/check_self_sputter.py <output directory>
python <flan>/regression/check_anom_diffusion.py <output directory>
python <flan>/regression/check_proj_sputter.py <output directory>
python <flan>/regression/check_wall_regions.py <output directory>
```

Each reads the output files of its cases found there, takes all the
inputs from the files themselves, prints a table and writes plots
(`check_friction.png`, `check_thermal_force.png`, `check_drifts.png`,
`check_redeposition.png`, `check_sheath_angles.png`,
`check_sheath_impacts.png`,
`check_self_sputter.png`, `check_reflection.png`,
`check_anom_diffusion.png`, `check_proj_sputter.png`,
`check_wall_regions.png`). The exit status is 1 if a check failed.
