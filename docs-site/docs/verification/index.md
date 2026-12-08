# Verification

Flan's physics is checked two ways: unit tests of the pieces, and
regression cases that run Flan as a user would and compare the result
with an analytic or fluid answer.

## Regression cases

The regression cases are the input files `regression/reg_*.cpp`. Each
runs on the [slab background](../user-guide/backgrounds/slab.md), a box of
uniform plasma in a simple field, with everything about the case set in
the input file through the `slab_*` options and nothing hard-coded. Each
has a checker script, `regression/check_*.py`, that reads the outputs it
finds in a directory, takes every input from the files themselves, works
out the expected answer, prints a table of checks and writes plots. Its
exit status is 1 if a check failed.

| Case | Checks | Against | Page |
|---|---|---|---|
| `reg_drifts` | Gyration and the E × B, polarization, grad-B and curvature drifts | Single-particle drift formulas | [Orbits and Drifts](drifts.md) |
| `reg_friction` | Friction with a flowing plasma | Spitzer slowing-down time | [Collisions and the Thermal Force](collisions.md) |
| `reg_thermal_force` | Drift against parallel heat fluxes | Fluid force balance, Stangeby's coefficients | [Collisions and the Thermal Force](collisions.md) |
| `reg_anom_diffusion` | The anomalous diffusion random walk | The diffusion equation with absorbing walls | [Anomalous Diffusion](diffusion.md) |
| `reg_prompt_redep` | Prompt redeposition of sputtered tungsten, with and without the sheath | Fussmann's model | [Sputtering and the Sheath](sputtering.md) |
| `reg_sheath_angles` | D⁺ ions falling through the sheath | Energy conservation, Borodkina and Tsvetkov's angles | [Sputtering and the Sheath](sputtering.md) |
| `reg_sheath_impacts` | The sputtered source from the sheath's D⁺ impacts | The formula's source, the mean impact energy | [Sputtering and the Sheath](sputtering.md) |
| `reg_proj_sputter` | C and O ions sputtering the wall | Each projectile's rate, coronal fractions, the atoms' distributions | [Sputtering and the Sheath](sputtering.md) |
| `reg_self_sputter` | Self-sputtering generations | The chain's analytic sum | [Self-Sputtering and Reflection](self-sputtering.md) |
| `reg_reflection` | Reflection, alone and with self-sputtering | The chain's analytic sum, the table's distributions | [Self-Sputtering and Reflection](self-sputtering.md) |

Each case has variants (other charge states, a feature on or off, the
GPU), chosen by a command-line argument and listed at the top of its
file. The `_gpu` variants run the same case on the GPU, so the CPU and
GPU versions are checked against the same answer.

### Building

Build and install Flan first (`make install` in its build directory),
then, in a directory of your own:

```bash
cmake -S <flan>/regression -B <build dir>
cmake --build <build dir> -j8
```

If CMake finds a different MPI than Flan was built with, pass the one
Flan uses, e.g. `-DMPI_CXX_COMPILER=<path to mpicxx>`.

### Running and checking

Run the variants in the directory the output should go to, then the
checker on that directory, e.g.:

```bash
<build dir>/reg_drifts exb
python <flan>/regression/check_drifts.py .
```

Each case's page has the commands for all its variants, what else they
need (yield tables, OpenADAS rates) and how long they take: from about a
second for the drifts to several minutes for collisions and prompt
redeposition. Leave out the `_gpu` variants without a GPU. All the
commands together are in `regression/README.md`.

## Unit tests

The unit tests in `tests/` (GoogleTest) check the pieces: the push,
boundaries and zones, interpolation, the collision angle and the thermal
force's kick, the OpenADAS rates, anomalous diffusion, the sputtering
tables and source, the sheath field, the Gkeyll geometry and heat
fluxes, reading SOLEDGE3X and HERMES backgrounds, GPU memory and
precision, the statistics, saving the output and MPI. They are built with Flan and run with `ctest` (see
[Installation](../user-guide/installation.md#4-build-install-and-test-flan)).
Tests named `*_cpu` always build; `*_cuda` only in a GPU build.

## Adding a case

New physics gets a regression case: an input file on the slab, set
entirely by `slab_*` options, with a checker that compares it with an
analytic or fluid result, and a `_gpu` variant if the physics runs on
the GPU. Add it to the table above and give it a section on the page
for its physics.
