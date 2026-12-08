# Installation

Flan is a C++ library, `libflan.so`, built with CMake. Installing it takes
three steps:

1. Clone the repository.
2. Build the dependencies and create the `flan` conda environment, with the
   script for your machine.
3. Configure, build, install and test Flan with CMake.

The steps are the same everywhere, apart from the dependency script and a few
machine-specific settings. The [Linux]() and
[Perlmutter](machines/perlmutter.md) pages have the exact commands for each.
This page explains the choices and what each step does.

## CPU or GPU build

Flan can be built two ways:

- **CPU build.** Particles are followed in parallel with MPI and OpenMP.
  This works on any Linux machine.
- **GPU build.** Everything in the CPU build, plus CUDA versions of the main
  loop that follow the particles on GPUs. This needs an **NVIDIA GPU** and the
  CUDA Toolkit, so it doesn't work with AMD or Intel GPUs.

A GPU build can still run on the CPU: whether a simulation uses the GPUs is
chosen at run time with the `use_gpu` input option (see
[Input Options](../reference/input-options.md)). So if your machine has an NVIDIA GPU,
the GPU build is the one to use.

!!! note "Supported GPUs"
    The GPU build is compiled for compute capability 8.0 and 8.6, which
    covers the NVIDIA A100 (Perlmutter) and other Ampere GPUs, such as the
    RTX 30 series and RTX A series. For a different GPU, change
    `CMAKE_CUDA_ARCHITECTURES` in the top-level `CMakeLists.txt` to your GPU's
    compute capability, e.g., `90` for an H100. You can find it with
    `nvidia-smi --query-gpu=name,compute_cap --format=csv`.

## Requirements

Your machine needs to provide:

- A C++ compiler that supports C++23 (GCC 11.4 has been tested)
- CMake 3.26 or newer
- MPI (e.g., OpenMPI, MPICH or Cray MPICH)
- OpenMP (included with GCC)
- git
- conda (e.g., Miniconda) or mamba
- An internet connection when building, to download the dependencies and
  GoogleTest
- **GPU build only:** an NVIDIA GPU and the CUDA Toolkit (CUDA 12.8 has been
  tested)

zlib, HDF5 and NetCDF (C and C++) are downloaded and built by the dependency
script, along with postgkyl, which Flan uses to read Gkeyll data, and
RustBCA, which makes the sputtering yield tables.

## Clone the repository

```bash
git clone https://github.com/shawnzamperini/flan.git
cd flan
```

## Build the dependencies

Run the dependency script for your machine from the top-level `flan/`
directory, e.g., for a general Linux machine:

```bash
machines/mkdeps.linux.sh
```

This builds zlib, HDF5 and NetCDF in `$HOME/flansoft` (change `FLANSOFT` in
the script to put them elsewhere). It also creates the `flan` conda
environment, which has postgkyl, RustBCA and the Python packages Flan needs,
and sets
the environment variables Flan uses to find its Python scripts. Finally, it
writes `install-deps/build-opts.cmake`, which tells CMake where the
dependencies are. CMake won't configure without it, so the dependencies
always come first.

Activate the environment before building and before running Flan:

```bash
conda activate flan
```

!!! note "Build and run in the same environment"
    The `flan` environment includes its own MPI. Activate it before running
    CMake, so Flan is built with the same MPI it'll run with. Building with
    one MPI and running with another usually crashes at the first MPI call.

### RustBCA

RustBCA computes the sputtering yields Flan uses
(`python/rustbca_yields.py`). The dependency script installs it into the
`flan` environment, along with a Rust compiler, and building it adds a few
minutes. It's only needed to make new yield tables, and the tables Flan
ships with are in `data/sputtering/`, so a failed RustBCA build only prints
a warning.

To add RustBCA to an existing `flan` environment without rerunning the
dependency script:

```bash
conda activate flan
conda install -y "conda-forge::rust>=1.85" conda-forge::h5py
git clone https://github.com/lcpp-org/RustBCA.git $HOME/flansoft/RustBCA
cd $HOME/flansoft/RustBCA
git checkout 51bee889956147e3287491d0c68957967235a33c
PATH=$CONDA_PREFIX/bin:$PATH pip install .
python -c "import libRustBCA"
```

The `rust>=1.85` is needed: without it, conda can pick a Rust from 2018 that
can't build RustBCA.

## Build Flan

The CPU and GPU builds each go in their own build directory, so you can have
both. From the top-level `flan/` directory:

**1. Make a build directory and configure.** CMake checks the compilers and
dependencies and writes the Makefiles:

For a CPU build:

```bash
mkdir build_cpu && cd build_cpu
cmake ..
```

For a GPU build:

```bash
mkdir build_gpu && cd build_gpu
cmake .. -DENABLE_CUDA=ON
```

The output should end with `-- Build files have been written to: ...`. For a
GPU build, check that it says `NVIDIA GPU support enabled`.

**2. Build.** This compiles the library and the tests, and creates
`flan/scripts/flan_setup.sh`, which sets up new cases (see
[Running Flan](running.md)). `-j8` builds with 8 processes.
Use however many cores you have.

```bash
make -j8
```

**3. Install.**

```bash
make install
```

This copies `libflan.so` to `flan/lib/`, and the CMake files that cases use
to find Flan to `flan/lib/cmake/flan/`.

!!! note "One installed build at a time"
    Both builds install to the same `flan/lib/`, so the last `make install`
    is the one cases use. If you switch between a CPU and GPU build, run
    `make install` in the one you want, then rebuild your case.

**4. Run the tests.**

```bash
ctest
```

All the tests should pass:

```
100% tests passed, 0 tests failed out of 7
```

A CPU build has 7 tests. A GPU build has those plus the GPU tests, 17 in
all, and they need a GPU to run on. One of the tests checks the MPI
communication, so it runs Flan's test program on 3 MPI ranks. If a test
fails, `ctest --output-on-failure` shows what went wrong.

### Build options

These are set with `-D` when configuring, e.g., `cmake .. -DENABLE_CUDA=ON`.

| Option | Default | Description |
|---|---|---|
| `ENABLE_CUDA` | `OFF` | Build the GPU version. Needs the CUDA Toolkit. |
| `CMAKE_BUILD_TYPE` | `Release` | `Release` for normal use. `Debug` turns off optimization and turns on extra checks, e.g., the GPU waits after every kernel and prints any error. `RelWithDebInfo` is optimized but keeps debugging information. |

### Rebuilding

After pulling new changes, rebuild and reinstall from the build directory:

```bash
make -j8 && make install
```

If files were added to or removed from Flan, run `cmake ..` first so CMake
picks them up.

## Troubleshooting

Every machine is a little different, so problems can come up that these
instructions don't cover. A few common ones:

- **CMake can't find `build-opts.cmake`:** the dependency script hasn't been
  run yet, or it failed partway. Run it again and check its output.
- **CMake can't find the CUDA compiler:** the CUDA Toolkit isn't installed or
  `nvcc` isn't on your `PATH`.
- **A crash right at the start of a run, mentioning MPI:** Flan was probably
  built and run with different MPIs. See the note on building and running in
  the same environment above.

For anything else, contact Shawn Zamperini
([zamperinis@fusion.gat.com](mailto:zamperinis@fusion.gat.com)), so the
instructions can be updated too.

## Machine instructions

- [Linux](): any Linux machine, such as a laptop or
  workstation.
- [Perlmutter](machines/perlmutter.md): NERSC's Perlmutter.


## Step by step on Linux


These are the steps for installing Flan on a Linux machine, such as a laptop
or workstation. See the [Installation]() overview for more on
each step and on choosing between a CPU and GPU build.

### 1. Install the requirements

You need a C++23 compiler, CMake 3.26 or newer, MPI, git and conda. On
Ubuntu, for example:

```bash
sudo apt install build-essential cmake git openmpi-bin libopenmpi-dev
```

If your distribution's CMake is older than 3.26, a newer one can be installed
with `pip install cmake` or from [cmake.org](https://cmake.org/download/).
For conda, [Miniconda](https://docs.conda.io/en/latest/miniconda.html) is
enough.

For a GPU build, you also need an NVIDIA GPU with its driver, and the
[CUDA Toolkit](https://developer.nvidia.com/cuda-downloads). Check that both
work with:

```bash
nvidia-smi
nvcc --version
```

### 2. Clone Flan

```bash
git clone https://github.com/shawnzamperini/flan.git
cd flan
```

### 3. Build the dependencies

From the top-level `flan/` directory, run:

```bash
machines/mkdeps.linux.sh
```

This downloads and builds zlib, HDF5 and NetCDF in `$HOME/flansoft`, creates
the `flan` conda environment with postgkyl and RustBCA, and writes the file that tells
CMake where everything is. It takes a while. To put the dependencies
somewhere else, change this line in `machines/mkdeps.linux.sh` before running
it:

```bash
export FLANSOFT=$HOME/flansoft
```

Then activate the environment. Do this before building, and every time
before running Flan:

```bash
conda activate flan
```

### 4. Build, install and test Flan

From the top-level `flan/` directory, with the `flan` environment active:

For a CPU build:

```bash
mkdir build_cpu && cd build_cpu
cmake ..
make -j8
make install
ctest
```

For a GPU build:

```bash
mkdir build_gpu && cd build_gpu
cmake .. -DENABLE_CUDA=ON
make -j8
make install
ctest
```

`make` also creates `flan/scripts/flan_setup.sh`, and `make install` puts
`libflan.so` in `flan/lib/`. `ctest` should end with
`100% tests passed`. If your GPU isn't an A100 or another Ampere GPU (compute
capability 8.0 or 8.6), see
[Supported GPUs](#cpu-or-gpu-build) before building.

You're ready to set up a case, see [Running Flan](running.md).

### Troubleshooting

See [Troubleshooting](#troubleshooting) for common problems.
For anything else, contact Shawn Zamperini
([zamperinis@fusion.gat.com](mailto:zamperinis@fusion.gat.com)).
