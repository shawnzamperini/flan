# Console Output Plan

This page is the development plan for cleaning up what Flan prints while
it runs. The work goes on the branch `output`, from `main`.

Status: written 2026-12-03. Decisions 1 to 5 made. O0 done
(2026-12-04): the inventory and the "before" logs are in the scratch
directory `~/flandir/output`. O1 done (the `Output` module and the
`verbosity` option). O2 done (banner, Input section, option
warnings). O3 done (the Background section: reader progress, the
ghost-cell check, a summary of the grid and frames). O4 done (the
Wall, Sputtered source, Anomalous diffusion and Atomic data sections).
O5 done (Following impurities: progress with the time left, counted
warnings). O6 done (Results and Saving sections). O7 done (Timing at
verbose, the warning list and the total time). Next: O8.

## Why

Flan's output grew one print statement at a time, each written by
whoever needed it then. A run now prints:

- **Developer detail next to user information.** A GPU run lists each
  statistics array as it is copied back (`- counts`, `- weights`,
  `- vX`, ...), then `Adding to host object...`; every slab run prints
  26 lines of `Warning! grid_X is zero-length. Skipping.` when saving;
  the reader prints SOLEDGE3X's reference values and the fitted face flux
  constant; `Slot Capacity = 20000` means nothing to most users.
- **Lines that wrap.** For example
  `Mean impact energy 106.783 eV, angle 60 degrees from the normal, and
  yield 1.95084e-07 (weighted by the ion flux)` (113 characters), the
  self-sputtering and reflection summaries, the HERMES grid line and the
  GPU memory line. Some multi-line warnings are broken by hand at 70
  columns, others not at all.
- **Hard-to-read diagnostics.** The ghost-cell check prints, for each
  of five fields,
  `ne: edges 1.2e-16, corners 3.4e-16, averaged corners 0.021,
  boundaries 0.45`, under a header that names the full path of the
  plasma file. The user can't tell whether this is good or bad: the
  boundary differences are expected (SOLEDGE3X fills them with its
  boundary conditions), the averaged corners are an approximation, and
  only the edges and corners say whether the zones are connected right.
- **No sense of where the run is.** There are no section headings, so a
  reader can't tell reading the background from making the source from
  following particles. Some long steps print nothing (the D+ test ions
  through the sheath, the derived quantities, writing the netCDF file),
  others print each sub-step.
- **A progress counter that misbehaves.** It reports *remaining*
  particles, and when several checkpoints pass between two updates it
  prints one line for each. When every particle fits in the slots
  (`imp_num` up to `slot_cap`, common for short runs) all its lines read
  `Progress: 0% remaining (0 particles left)`, printed together: the
  live count it is given isn't refreshed once nothing is left to
  launch. Otherwise it is right until the last particles are launched,
  then drops to 0%. With more than one
  GPU, each GPU's thread prints its own. It never says how long the run
  has taken or has left.
- **Inconsistent style.** `Warning!` and `Warning:` both appear, on
  stdout and stderr; numbers come out with the stream's default six
  digits (`1e+02%` in the redeposition summary, `0.0000 us` for sections
  that never ran in the timing table); capitalization and punctuation
  vary.
- **Every MPI rank prints.** Only some prints check `rank == 0`; the
  OpenADAS file names, the slot capacity and the end-of-run warnings
  come from every rank.

## Principles

What good scientific-code output does, which this plan follows:

1. **Say what the user needs, in the order they need it.** The input
   they gave back to them (so a mistake shows before the run is
   spent), where the run is, how long it will take, what came out, and
   what went wrong. Detail that only helps when debugging Flan goes to a
   higher verbosity level.
2. **Short lines.** Every line fits in 80 columns. Long text is wrapped
   at word boundaries with a hanging indent, by one function, not by
   hand.
3. **Sections.** A heading for each stage of a run, always in the same
   order, with its time when it ends. Inside a section, aligned
   label/value lines rather than sentences.
4. **Numbers formatted for reading.** Three significant figures by
   default, units always, percentages as fixed-point integers or one
   decimal, large counts with thousands separators.
5. **Warnings stand out and aren't lost.** One prefix (`Warning:`), a
   plain statement of the problem and what to do about it, printed where
   it happens and repeated in a list at the end of the run, since a
   warning printed early has scrolled away by the time the run ends.
   Repeated warnings (per particle, per frame) are counted, not
   repeated.
6. **Progress for anything that takes more than a few seconds,** with
   elapsed time and an estimate of what is left, one line per update in
   a log file. Nothing that interferes with a batch log.
7. **One voice.** Only rank 0 prints, apart from fatal errors; counts
   from all ranks (warnings, fates) are summed before printing. Threads
   don't interleave.
8. **Silence is fine.** A check that passes needs at most one line; a
   value that is the default needs none.
9. **It should look good as a whole.** Consistent indentation, columns
   that line up across sections, the same rule for headings and blank
   lines everywhere, and no ragged mix of sentences and tables. Each
   phase is judged by reading a whole run's output, not each message
   on its own.

## The target

A sputtered-source run on one GPU, at the default verbosity, should look
about like this (numbers illustrative). Each heading carries the time
since the run started, so the time a stage took is the difference
between its heading and the next one's, readable while the run is still
going. Lines are at most 72 characters (`Output::width`), which keeps
them inside 80 with room to spare.

```
========================================================================
 Flan 2026.12.0-21-gd6c4b15                        the code, not the dog
 1 MPI rank, 8 OpenMP threads, 1 GPU
========================================================================

-- Input ------------------------------------------------------- 0:00:00
  Case          reg_prompt_redep_brooks_a5_gpu
  Background    slab, 128 frames, t = 0 to 2.00e-5 s
  Impurity      W, 20,000 particles, sputtered source
  Time step     1.00e-9 s (up to 2.00e-5 s per particle)
  Physics       collisions off, anomalous diffusion off,
                sheath "brooks", self-sputtering off

-- Background -------------------------------------------------- 0:00:00
  Slab, 1 zone, 64 x 1 x 64 cells

-- Wall -------------------------------------------------------- 0:00:00
  Surface       64 elements, 0.00250 m^2 (target faces)
  Sheath drop   56.8 V, 14% of it in the Debye sheath
  B angle       85.0 degrees from the normal

-- Sputtered source -------------------------------------------- 0:00:00
  Ions          1.31e19 ions/s onto the wall
  Impacts       107 eV and 60.0 degrees from the normal on average
  Yield         1.95e-7 per ion (weighted by the flux)
  Source        2.55e12 atoms/s

-- Atomic data ------------------------------------------------- 0:00:00
  Rates         OpenADAS year 50 for W: ionization (scd50_w.dat),
                recombination (acd50_w.dat)
  Table range   Te = 1 to 50000 eV, ne = 1e14 to 1e21 m^-3

-- Following impurities ---------------------------------------- 0:00:01
   10%     2,000 / 20,000   0:00:01 elapsed   ~5 s left
   20%     4,000 / 20,000   0:00:01 elapsed   ~5 s left
   ...
  100%    20,000 / 20,000   0:00:06 elapsed

-- Results ----------------------------------------------------- 0:00:07
  Fates         17,263 on the wall, 2,737 reached imp_max_time
  Redeposition  2.20e12 atoms/s, 86% of the source
                41% within 1 us, 99% within 10 us
                mean charge 1.0, 2.5 us after birth
                49 eV, 17 deg from the normal on impact
  Prompt        2.10e12 atoms/s, 84% of the source

-- Saving ------------------------------------------------------ 0:00:07
  reg_prompt_redep_brooks_a5_gpu.nc (3.40 MB)

-- 1 warning --------------------------------------------------- 0:00:07
  - 2,737 particles reached imp_max_time (2.00e-5 s) before landing
    anywhere. Their histories are cut short.

Finished in 6.23 s.
```

At `verbose`, the same run adds the slot capacity, the GPU memory line,
the OpenADAS file paths, a timing table per routine and the details
listed per phase below. At `quiet`, only the banner, warnings, errors,
the name of the output file and the total time are printed.

The ghost-cell check, at `normal`, becomes one line when it passes:

```
  Ghost cells   agree with SOLEDGE3X's across zone faces
```

and a warning, naming the field and the kind of ghost cell, when edges
or corners differ by more than a tolerance (a sign the zone connections
are read wrong). At `verbose` it prints a table:

```
  Ghost cells vs SOLEDGE3X's, largest |difference| / largest |value|
            edges    corners  X-point   boundaries
    ne      1e-16    3e-16    2.1e-2    0.45
    Te      2e-16    2e-16    1.4e-2    0.31
    ...
  (X-point corners are averaged; boundaries hold SOLEDGE3X's
   boundary conditions, so both are expected to differ.)
```

## Estimating the time left

Particles don't all take the same time. Many are promptly redeposited
within a few gyrations; the few that get into the plasma are followed
for many more steps, some up to `imp_max_time`. The particles that
finish first are the short ones, so an estimate from the time per
finished particle so far (or from elapsed time over the fraction
finished) is too low, and it gets worse toward the end, when the
long-lived ones are all that's left. Particles that reach
`imp_max_time` are not a problem in themselves: they bound the tail.

The work that drives the run time is particle-steps, not particles. The
estimate is the particle-steps still to come, divided by the rate at
which steps are being done:

- **Lifetime distribution.** Every particle's age is known
  (`slots.pt()`). Finished particles give complete lifetimes; the ones
  in the slots give lifetimes known only to be longer than their age
  so far (censored). Using only the finished ones repeats the bias
  above. The Kaplan-Meier estimator uses both and gives the survival
  curve S(a), the fraction of particles that live past age a, without
  that bias. Lifetimes are binned in log-spaced bins of age (in steps,
  up to `imp_max_time`); a finished particle adds one to its bin when
  it dies (one atomic add on the GPU, in the kernel that already marks
  it dead), and the ages of the live slots are binned only at a
  progress print.
- **Steps still to come.** A particle not yet started takes the mean
  lifetime, the area under S. A live particle of age a takes the mean
  remaining lifetime given that it has lived to a, the area under S
  past a, over S(a). The sum over both is the work left. Past the
  oldest age seen so far S is unknown; it is closed off at
  `imp_max_time`, where every particle stops.
- **Rate.** Steps done per second over the last few updates, not the
  whole run, since the rate changes. On the CPU the cost is about
  proportional to the steps done. On the GPU a step of the whole slot
  array costs about the same with 20,000 or 200 particles alive, so
  near the end (the slots draining, no particles left to start) the
  time left is set by the number of loop passes, the remaining lifetime
  of the longest-lived particle, not by the number of steps. The
  estimate takes the larger of the two.
- **Honesty.** Early on, few long-lived particles have finished and the
  tail of S is a guess. Until a set fraction of particles has finished
  (say 10%) the line shows the elapsed time only. Times are printed to
  two significant figures, with `~`.

Progress lines are printed at each `1 / print_interval` of particles
finished, as now, and also when several minutes have passed since the
last line, so a slow tail still shows the run is alive. Those lines
also show how many particles are still in flight and how old the
oldest one is relative to `imp_max_time`:

```
   90%    18,000 / 20,000   0:04:10 elapsed   ~3 min left
   90%    18,212 / 20,000   0:09:10 elapsed   ~2 min left
          1,788 in flight, oldest at 61% of imp_max_time
```

As built in O5 (`lifetimes.h`, `particle_progress.h`), two things
differ from the above, both found by checking against the true time
left:

- **Lifetime model.** A hazard that is constant past the oldest age seen
  ran out the long-lived particles too soon (steps left 2 to 3 times too
  low on the prompt-redeposition case, where a seventh of the particles
  reach `imp_max_time`). The survival curve is instead a mix of
  exponentials with fixed time constants (three per decade up to
  `imp_max_time`, and particles that only stop there), weights by
  maximum likelihood over the finished and the live particles. The
  hazard can then only fall with age, as it does here.
- **Cost of a pass.** On the GPU the kernels run over the live slots
  only, so a pass does get cheaper as the slots drain. The time per pass
  is fitted as a part per pass plus a part per live particle, from the
  last fifth of the run; while the number alive is too steady to tell
  them apart, it is all per particle.

Checked on the prompt-redeposition case, CPU and GPU: the time left is
within about a factor of two from 10% to 80% finished. The mid-run error
is the tail nothing has reached yet; it closes as the particles age.
Unit tests (`test_lifetimes_cpu.cpp`) check the steps left on synthetic
lifetimes: one exponential (within 10% from 20% finished), prompt plus
long-lived (within 60% at 80%, 35% at 95%), and a cap (within 15% from
halfway).

## Decisions

Made 2026-12-03.

1. **Verbosity levels.** An input option `verbosity` with `"quiet"`,
   `"normal"` (default), `"verbose"` and `"debug"`. Debug holds what is
   now behind `#ifdef` debug macros or commented out, where still worth
   keeping. No environment variable: the level is set in the input only.
2. **Warnings on stdout** with the rest, so a warning stays next to the
   section it belongs to (Slurm puts both streams in one file by
   default anyway). Fatal errors stay on stderr.
3. **Timing.** At `normal`, the time since the start in each section
   heading (a stage's time is the difference to the next heading; a
   heading can't show its own section's time, since it is printed
   before the section runs) and the total at the end. The full table, with a percentage column and
   without routines that never ran, at `verbose`.
4. **Progress** is one line per update everywhere, terminal or log
   file; no rewriting a line in place. The default `print_interval`
   stays 10.
5. **Color** on the `Warning:` and `Error` labels only, and only when
   stdout is a terminal and `NO_COLOR` isn't set.

## Approach

A small module, `Output` (`include/output.h`, `src/output.cpp`), that
every print goes through (written in O1):

- `set_rank(rank)` at the start of `flan()` and `set_level(level)` once
  the options are read (`normal` until then). Only rank 0 prints.
- `section(name)`: a blank line and a heading rule the full width, with
  the time since the start at the right.
- `info(text)`, `detail(text)` (verbose), `debug(text)`, or
  `message(level, text)`: wrapped to `Output::width` (72) with a
  hanging indent. A word longer than a line (a file path) gets a line
  of its own rather than being split.
- `field(label, value)`: an aligned label/value line, values starting
  at column 16, wrapped under themselves.
- `raw(level, text)`: lines already laid out (tables).
- `warn(text)`: printed at once at every level and kept for
  `print_warning_list()` at the end; `count_warning(key, n, text)` for
  warnings that repeat, which `report_counts()` sums over the ranks and
  prints once.
- `error_text(msg, rank)`: the wrapped text of a fatal error, used by
  `Errors::fatal_error` (left on one line in the unit tests, which run
  without MPI, so death tests can match phrases of it).
- Number helpers: `num(x, sig = 3)` (`107`, `0.00250`, `1.31e19`),
  `count(n)` (`20,000`), `percent(f)` (`86%`, `<1%`), `duration(s)`
  (`15.9 us`, `4 min 10 s`), `clock(s)` (`0:04:10`), `bytes(n)`
  (`3.40 MB`).
- A mutex, so OpenMP and per-GPU threads don't interleave lines.
- The labels `Warning:` and `Error` are colored when the stream is a
  terminal and `NO_COLOR` isn't set.

The summaries that print to a given `std::ostream` (`Surface`, `Source`,
`Sheath`, `Deposition`, `SelfSource`) keep that interface, since the
tests read them from a string stream, but use the same helpers for
their lines.

GCC 11 (the build here) has no `std::format`, so the helpers are built
on `snprintf`; they can move to `std::format` once every
supported compiler has it.

## Phases

Each phase leaves the code working and is a commit or a few. After each,
rerun the logs saved in O0 and read them side by side with the old ones.

- **O0. Inventory and "before" logs.** List every print in `src/`,
  `src/cuda/` and `include/` (about 260 calls, not counting
  `src/tmp/`) in a scratch table: where, what it says, the level it
  belongs at
  (normal, verbose, debug, warning, remove), and whether it is guarded
  to rank 0. Save the full output of representative runs: slab
  `reg_*` cases on CPU and GPU (friction, prompt redeposition with the
  sheath, self-sputtering with reflection, anomalous diffusion,
  impurity projectiles), a Gkeyll case, a SOLEDGE3X case and a HERMES
  case, and one run on two MPI ranks. `src/tmp/` and `include/tmp/`
  are old code kept for reference and aren't built; they're left
  alone.
- **O1. The `Output` module and the option.** The module above, the
  `verbosity` option through all the files "Adding an input option"
  lists, unit tests:
  wrapping (no line over 80 columns, words not split, hanging indent),
  levels, rank gating, number formats, the warning list and its counts.
- **O2. Start-up and input.** The banner; the `Input` section echoing
  the case, background, impurity, source, time step and physics
  switches; the option checks in `load_options.cpp` and
  `check_thermal_force` as `warn`, shortened. Messages that now run to
  four lines (the thermal-force ones) say the problem in one sentence
  and the fix in a second.
- **O3. Backgrounds.** A `Background` section for each source. Progress
  per frame or file for the readers that take long (SOLEDGE3X plasma
  files, Gkeyll frames, BOUT++ dumps), replacing the per-quantity lists,
  which move to `debug`. One summary line of the grid (zones, cells,
  frames, time range). The ghost-cell check as shown above, with a
  tolerance for the warning. SOLEDGE3X reference values, the face flux
  constant, HERMES normalizations and the conduction coefficients at
  `verbose`; the fitted-constant mismatch stays a warning.
- **O4. Source, sheath, self-sputtering, atomic data.** Each summary as
  a block of `field` lines under 80 columns; per-zone surface rows at
  `verbose`. Progress for the D+ test ions through the sheath if they
  take more than a few seconds. An `Atomic data` section naming the
  OpenADAS year and element, the file paths at `verbose`.
- **O5. Following impurities.** The progress counter rewritten:
  particles *finished* out of the total, elapsed time and an estimate of
  the time left (see "Estimating the time left"), at most one line per
  update, plus a line every few minutes during a slow tail. Unit tests
  for the estimator on synthetic lifetimes (exponential, two
  populations, a cap) against the exact answer. With more than one GPU,
  the device threads add to one shared counter and one thread prints.
  With MPI, rank 0 prints its own progress, labelled as such (a global
  count would need communication in the loop, which isn't worth it).
  The CPU/GPU choice and GPU count go to the `Input` section; the slot
  capacity, GPU memory line and statistics copies to `verbose` or
  `debug`. The end-of-loop counters (max time, ionization and
  recombination probability above 1, too many zone crossings) as
  counted warnings, summed over ranks. The per-particle warning in
  `boundary.cpp` (printed from inside the loop, once per particle)
  becomes a count.
- **O6. Results and saving.** A `Results` section: the boundary fates
  as one line of the non-zero ones (the full table at `verbose`), then
  redeposition and self-sputtering, with the number formats fixed. The
  derived quantities as one step in `Saving` instead of four lines. The
  zero-length warnings in `save_results.cpp` removed: an empty array is
  expected for backgrounds that don't have it, so it is skipped
  silently (`debug` says so). The output file name and size.
- **O7. Timing and the end of the run.** The timing table at `verbose`
  per decision 3, without routines that never ran, with consistent
  units and a percentage of the total. The list of warnings, then
  `Finished in ...`.
- **O8. Docs and tidying.** A page in `running/`, "Reading the output",
  with an annotated run at each level. `verbosity` in
  `input-options.md`. A "Printing output" section in
  `code-structure.md` (use `Output`, which level, 80 columns, no
  per-array or per-step prints, rank 0 only), and a line under
  Conventions in `CLAUDE.md`. A check that no `std::cout` or `printf`
  is left outside `output.cpp`, the GPU kernels' error prints and the
  `ostream` summaries. Then the plan page is removed.

## What doesn't change

- What is computed and saved: the netCDF files are the same, apart from
  the new `verbosity` input entry.
- Fatal errors (`Errors::fatal_error`) keep their stream and behavior,
  but their messages go through the same wrapping.
- The GPU kernels' `printf` on CUDA errors, which only exist in debug
  builds.
