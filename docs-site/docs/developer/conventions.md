# Conventions

Rules the code follows, so that the parts written at different times
still fit together. The code is C++23, with comments in Doxygen style
(`/** ... */`, with `@param` and `@return`) that say why as well as
what; the [API Reference](../api/namespaces.md) is generated from them.

## Errors

An error that would give wrong results if the run carried on stops it with
`Errors::fatal_error(msg)` (`src/errors.cpp`). It prints the message on
stderr with the MPI rank, wrapped by `Output::error_text`, and calls
`MPI_Abort`, so every rank stops, not just the one that hit the error.
`Errors::check_cuda` does the same for a failed CUDA call. Device code can't
stop the run itself. A kernel that finds a problem the run can continue past
counts it instead, and the host reports the count at the end.

## Printing output

Everything Flan prints for the user goes through `Output` (`include/output.h`),
so the whole run looks the same; [Console Output](../user-guide/console-output.md)
shows the result. Don't write to `std::cout` or `std::cerr` directly. The
exceptions are `Errors::fatal_error`, and `printf` in GPU kernels and in the
CUDA error checks of debug builds, since device code can't call `Output`.

- **Rank 0 only.** `Output` prints only on rank 0, so a message needs no rank
  check. Data that only rank 0 has after a reduction still needs one around
  the code that computes it.
- **Sections and fields.** Each stage of a run opens with
  `Output::section("Name")`. Inside it, values are `Output::field("Label",
  value)` lines, whose values line up at `Output::value_column`. A label
  longer than 12 characters pushes its value out of line, so keep labels
  short. A field with an empty label continues the one above. Sentences
  are `Output::info`.
- **Width.** No line is wider than `Output::width` (72). `field`, `info`
  and `warn` wrap at word boundaries with a hanging indent. Join words that
  shouldn't be split with `Output::together`. Tables laid out by hand go
  through `Output::raw` and must fit too.
- **Levels.** Each message has a level, and the `verbosity` option sets the
  highest one printed. `normal` is what a user needs to follow and check a
  run. `verbose` (`Output::detail`, or a `Level` argument) adds what helps
  check it, such as file paths, memory and timing. `debug` (`Output::debug`)
  adds what only helps when working on Flan. `quiet` is for warnings, the
  output file and the total time. Silence is fine: a check that passes needs
  at most one line, and an option left at its default usually none.
- **Numbers.** Format them with `Output::num` (three significant figures,
  with a unit), `exact` (an input value as given), `count` (thousands
  separators), `percent`, `duration`, `bytes` and `range`, never with
  `operator<<` defaults.
- **Warnings.** `Output::warn` prints a warning where it happens and keeps
  it for the list at the end of the run. Say what went wrong and what to
  do about it. Something that can happen many times, once per particle or
  per frame, is counted with `Output::count_warning(key, n, text)`, where
  `{n}` in the text becomes the total. `Output::report_counts` (collective)
  then sums the counts over the ranks and prints each as one warning.
- **Progress.** A stage that can take more than a few seconds reports
  progress through `Output::Progress`, which prints one line per step, or
  only the slow steps. The main loop has its own, `RunProgress`
  (`particle_progress.h`), with the time left. Progress is one line per
  update, never a line rewritten in place, so it reads the same in a log
  file. Nothing is printed per particle, per step or per array.

## Building and testing

Flan is built with CMake. Every `src/*.cpp` file is compiled into the library,
and `src/cuda/*.cu` too when CUDA is enabled (`-DENABLE_CUDA=ON`), which also
defines `USE_CUDA`. CPU-only builds get placeholder versions of the GPU
functions in the `.cpp` files, inside `#ifndef USE_CUDA`, that stop the run if
they're ever called.

The unit tests in `tests/` are built with the library. The `*_cpu` tests are
always built, and the `*_cuda` tests only with CUDA. Run them with `ctest`
from the build directory. The regression cases in `regression/`
(`reg_*.cpp`) are full simulations on the slab background, compiled against
the library like any other input file, and checked against analytic results
by the scripts there (see [Verification](../verification/index.md)). Run
them after changes to the collisions, the push or the slab background.

## Adding an input option

An option has to be added in several places, which don't check each other:

1. `include/options.h` and `src/options.cpp`: the member with its default, a
   getter and a setter. A string option also needs its control integer, set in
   the setter, and the setter called in `initialize_control_ints`.
2. `src/load_options.cpp`: the option name in `load_input`, so it can be set
   from an input file.
3. `src/save_results.cpp`: the option in `save_input_options`, so it's saved
   in the output file.
4. If a kernel needs it: a field in `OptionsDevice` (`include/options_device.h`),
   set in `Options::to_device` (`src/cuda/options.cu`). A field that isn't set
   there is zero on the GPU.
5. `docs-site/docs/reference/input-options.md`: the option, its type, default and
   description.

## Writing docs

All documentation lives on this site, in `docs-site/docs/`. Where a page
goes follows what the reader came for:

- **User Guide**: how to do something (install, run, set up a
  background, a source or a wall).
- **Physics**: what a model is and how Flan does it.
- **Verification**: what a regression case checks and against what.
- **Reference**: things to look up: input options, the output file,
  table formats.
- **Developer**: how the code is organized and the rules it follows.

Pages of one kind have the same sections, in this order, leaving out ones
that don't apply:

- **Physics:** what it is and why it matters; the model; how Flan does
  it; options (a short table linking to Input Options); limitations; a
  link to its Verification page; references.
- **Background:** the files read; coordinates and zones; boundaries and
  walls; how the background is built; output; limits.
- **Verification:** what the case checks; what is checked and to what
  tolerance; the commands to run it; how long it takes.

A new input option goes in [Input Options](../reference/input-options.md),
in its group, and a new output variable in
[Output File](../reference/output-file.md). Describe methods in general
terms: no results from particular shots or cases. Write plainly and
directly.

Build the site with `mkdocs build --strict` from `docs-site/` before
committing: it fails on broken links and anchors. `docs-site/README.md`
has how to install MkDocs, preview the site and deploy it.
