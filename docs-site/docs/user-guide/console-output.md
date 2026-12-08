# Console Output

Flan prints what a run is doing as it goes: the inputs it read, each stage
of setting up, progress while the impurities are followed, and a summary of
the results. This page goes through that output, using a sputtered-source
run on the slab background, followed on one GPU. The numbers are only an
example.

How much is printed is set by the `verbosity` input option: `"quiet"`,
`"normal"` (the default), `"verbose"` or `"debug"` (see
[Input Options](../reference/input-options.md)). The run below is at `"normal"`.

## The layout

The output is split into sections, always in the same order. Each heading
ends with the time since the run started:

```
-- Wall -------------------------------------------------------- 0:00:01
```

A heading is printed before its section runs, so the time a stage took is
the difference between its heading and the next one. That works while the
run is still going, too.

Inside a section, each line is a label and a value, with the values lined
up. A long value wraps under itself. No line is longer than 72 characters,
so the output reads the same in a terminal, a Slurm log or an editor.

Only MPI rank 0 prints. Counts from every rank, such as the particle fates
and the warnings, are summed before they're printed.

## A run at normal verbosity

### Banner and input

```
========================================================================
  Flan 2026.12.0-35-g8178a9a                       the code, not the dog
  1 MPI rank, 8 OpenMP threads per rank              2026-12-05 14:20:13
========================================================================

-- Input ------------------------------------------------------- 0:00:00
  Case          reg_prompt_redep_brooks_a5_gpu
  Background    slab, ne = 3e18 m^-3, Te = 20 eV, Ti = 20 eV, B = 2 T
  Impurity      W, Z = 74, 183.84 u
  Particles     20,000
  Source        sputtered off the wall
  Time step     5e-9 s, at most 1.95033e-5 s per particle
  Collisions    off
  Ionization    on, OpenADAS year 50, up to W1+
  Sheath        brooks
  Device        GPU, 1 per rank
  Seed          from the clock
```

The banner gives the version (from `git describe`; `-dirty` means the
library was built with uncommitted changes), the ranks and threads, and the
date. **Input** repeats the options that matter most, as Flan read them,
so a mistake shows before the run is spent. Options left at their
defaults mostly aren't listed. An option name Flan doesn't know stops the
run with an error. An option that has no effect with the others set is a
warning here.

### Background, wall, source and atomic data

```
-- Background -------------------------------------------------- 0:00:00
  Grid          8 x 8 x 8 cells
  Frames        128 over 1.95e-5 s, from t = 0 s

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
```

**Background** describes the plasma: the grid (or the zones and cells for
SOLEDGE3X) and the time frames. Reading many files prints a line per file
with the time since the start, such as `[1/2] plasma_00000.h5`. For
SOLEDGE3X, Flan fills each zone's ghost cells from its neighbours and checks
them against SOLEDGE3X's own:

```
  Ghost cells   match SOLEDGE3X's across zone faces
```

If they differ, it's a warning naming the field and the kind of ghost
cell, since that means the zone connections were read wrong.

**Wall**, **Sputtered source** and **Anomalous diffusion** only appear
when those features are on. **Atomic data** names the OpenADAS files used
and the range of their tables. Outside that range the rates are held at
the edge values.

### Following impurities

```
-- Following impurities ---------------------------------------- 0:00:00
   10%     2,033 / 20,000   0:00:00 elapsed
   20%     4,023 / 20,000   0:00:00 elapsed
   ...
   50%    10,000 / 20,000   0:00:01 elapsed   ~6.3 s left
   60%    12,004 / 20,000   0:00:02 elapsed   ~3.7 s left
   70%    14,004 / 20,000   0:00:03 elapsed   ~2.9 s left
   80%    16,001 / 20,000   0:00:03 elapsed   ~3 s left
  100%    20,000 / 20,000   0:00:05 elapsed
  Warning: 2,867 particles reached imp_max_time (1.95033e-5 s) before
           landing anywhere, so their histories are cut short.
```

A line is printed each time another tenth of the particles has finished
(`print_interval` sets how many lines). A particle has finished when it
lands somewhere, leaves the grid or reaches `imp_max_time`. If several
tenths finish at once, there is one line for them.

**The time left** appears once a tenth of the particles have finished.
It doesn't come from the time per finished particle, which would be far
too low in a run where many particles are redeposited within a few steps
and a few are followed for a long time. Instead, Flan fits a model to
how long the particles have lived so far, both the finished ones and those
still in flight, and estimates the work left from it. Treat it as good to
about a factor of two until the long-lived particles have been followed
long enough to show how long they live. It gets better as the run goes
on.

When two minutes pass without a line, one is printed anyway, so a long
tail of slow particles still shows the run is alive. Once every particle
has started, it also says how many are still in flight and how old the
oldest is:

```
    0%         0 / 20,000   0:02:00 elapsed
          20,000 in flight, oldest followed for 3.26e-5 s
```

With several MPI ranks, the lines are rank 0's own particles, and a note
says so. Counting over the ranks would need the ranks to communicate
inside the main loop.

Problems that happen to many particles, such as reaching `imp_max_time`
or an ionization probability above one, are counted while the particles
are followed. Each is printed once, as one warning with the total, at the
end of this section.

### Results and saving

```
-- Results ----------------------------------------------------- 0:00:05
  Fates         17,133 on the wall, 2,867 reached imp_max_time
  Redeposition  2.18e12 atoms/s, 86% of the source
                40% within 1 us, 99% within 10 us, 100% within 100 us
                mean charge 1.00, 2.51 us after birth
                48.7 eV, 17.5 degrees from the normal on impact
  Prompt        2.13e12 atoms/s, 84% of the source

-- Saving ------------------------------------------------------ 0:00:05
  reg_prompt_redep_brooks_a5_gpu.nc (12.2 MB)
```

- **Fates**: where the particles ended, listing only those that happened.
  A particle that lands on the wall and carries on as a self-sputtered or
  reflected atom ends again later, so the counts can add up to more than
  the particles followed.
- **Redeposition**: the sputtered atoms that came back to the wall, as a
  rate and a share of the source. Then how soon they came back, their
  mean charge and time since they were sputtered, and how they hit.
- **Prompt**: those back within one gyroperiod (for a singly charged ion)
  of first ionizing, the usual definition of prompt redeposition.
- With self-sputtering or reflection on, there are also **Self-sputter**
  (the rate, its ratio to the D+ source and the multiplication),
  **Reflection**, **Landing** (the mean self-sputtering yield of the
  atoms landing on the wall) and **Chains** (how many generations of
  self-sputtering the run followed, and what Russian roulette ended).

**Saving** writes `<case_name>.nc` and gives its size. The derived
quantities (density, velocity, charge) are computed in this section too.

### Warnings and the end

```
-- 1 warning --------------------------------------------------- 0:00:05
  - 2,867 particles reached imp_max_time (1.95033e-5 s) before landing
    anywhere, so their histories are cut short.

Finished in 5.46 s.
```

Every warning is printed where it happened, then listed again at the end,
since in a long log the early ones have scrolled away by then. A warning
says what went wrong and, where there is one, what to do about it. The
run carries on after a warning.

## Errors

A problem that would make the results wrong stops the run with an error,
on stderr:

```
Error (rank 0): Can't open the OpenADAS file
                undefined/scd50/scd50_w.dat. Check openadas_root and
                that this year has data for Z = 74.
```

It names the rank that hit it, and every rank stops. MPI may add its own
line after it, such as `application called MPI_Abort`.

In a terminal, the `Warning:` and `Error` labels are coloured. In a log
file they aren't, and setting the `NO_COLOR` environment variable turns
the colour off everywhere.

## Other verbosity levels

### quiet

Only the banner, warnings, errors, the output file and the total time:

```
========================================================================
  Flan 2026.12.0-35-g8178a9a                       the code, not the dog
  1 MPI rank, 8 OpenMP threads per rank              2026-12-05 14:20:06
========================================================================
  Warning: 2,730 particles reached imp_max_time (1.95033e-5 s) before
           landing anywhere, so their histories are cut short.
  reg_prompt_redep_brooks_a5_gpu.nc (12.2 MB)

Finished in 7.16 s.
```

The warnings aren't listed again at the end, since nothing has scrolled
away.

### verbose

Adds details that help check a run:

- the verbosity itself, and extra fields in most sections: the net ion
  flux onto the wall, the OpenADAS directory, the number of particles
  followed at once (`slot_cap`), and the GPU memory used;
- every particle fate, including the zone crossings and the particles
  put back in at the core:

```
  Fates         17,295  absorbed at a wall face
                     0    of those, carried on self-sputtered
                     0    of those, carried on reflected
                     0  absorbed at an absorbing face
                     ...
                 2,705  reached imp_max_time
```

- a **Timing** section before the warnings, with the time of each stage
  and routine of the main loop, its share of the total, and the calls and
  time per call:

```
-- Timing ------------------------------------------------------ 0:00:06
  Total                          5.49 s  100.0%
    Read background             6.72 ms    0.1%
    Setup and results            162 ms    3.0%
    Following impurities         5.26 s   95.8%
      Ionization/recombination  18.4 ms    0.3%   3,901 x 4.72 us
      Boris algorithm           49.6 ms    0.9%   3,901 x 12.7 us
      ...
      Filling slots              5.01 s   91.2%   3,901 x 1.28 ms
      ...
    Saving                      63.3 ms    1.2%
  The GPU kernels run asynchronously, so a routine's time is mostly the
  wait for those launched before it.
```

On the GPU, the per-routine times say where the host waited, not where the
GPU worked: the kernels run asynchronously, and a routine that waits for
the GPU is charged for the kernels launched before it. With several GPUs
the routines are the mean over them. On the CPU, the times are the
routines' own.

### debug

Adds what only helps when working on Flan: when data is copied to and from
the GPUs, the arrays left out of the output file because the background
doesn't have them, and the values behind counted problems as they happen
(such as the inputs to a collision that gave NaN). In a debug build
(`-DDEBUG`), it also prints each routine of the main loop as it is called.
