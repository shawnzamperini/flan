# Docs Overhaul Plan

**Status:** decisions settled 2026-12-08; D0 to D7 done (2026-12-08) apart from removing this page and merging, which wait for the user's read-through.

This is a development plan. When it is finished the page is removed and
what is worth keeping (the page templates, the docs conventions) moves to
[Contributing](contributing.md).

## The goal

The site was built one feature at a time, and each feature's docs went
wherever was convenient then. The aim is one site with a clear structure,
where a reader can guess where something is before searching for it, and
where every page of one kind is laid out the same way. Nothing that is
documented now should be lost; most of the work is moving and splitting,
then editing for an even voice and depth.

## What's wrong now

- **No getting-started path.** `getting-started.md` is empty but second
  in the nav. The first-run example (the ExB drift test) is inside
  `running/running-flan.md`.
- **Backgrounds are uneven.** SOLEDGE3X and HERMES have their own pages;
  Gkeyll, the main background, is three sections of
  `running/running-flan.md` ("Gkeyll files", "Gkeyll targets", "Gkeyll
  background files") plus "Gkeyll geometry" in
  `developer/code-structure.md`. The slab background has no page, though
  every regression case uses it.
- **`physics/sputtering.md` is 1474 lines**, a quarter of the site. It
  holds the yields, the table file format, how to make tables, wall
  surfaces for each background, the sputtered source, impurity
  projectiles, redeposition, the sheath, self-sputtering, reflection, a
  how-to for runs, validation and limitations.
- **The output file is barely described.** The netCDF file gets ten lines
  in `running/running-flan.md`; its sputtering, multi-zone and other parts
  are in Output sections on four pages. "Reading the Output" is about the
  console, not the file.
- **Validation is scattered.** Each physics page has its own Tests or
  Validation section, and the regression suite is described only in
  `regression/README.md`.
- **Machine pages are split**: Perlmutter under both Installation and
  Running, Omega only under Running (with its install steps inside).
  `install-linux.md` repeats much of `installation.md`.
- **`developer/code-structure.md` (698 lines)** mixes the architecture,
  CPU/GPU code, GPU precision, field interpolation, Gkeyll geometry,
  errors, console output conventions, building and adding an input
  option. "The main loop" is also on `physics/impurity-transport.md`.
- **Anomalous diffusion** is a section of `physics/impurity-transport.md`
  though it is a model of its own with its own options and regression
  case.
- **Input options** are complete (checked against `load_options.cpp`)
  but on one long page, with no links from the physics pages that use
  them. A "Variance reduction (temporarily removed)" table documents
  options that do nothing.
- **The home page** names a specific shot in its figure caption and
  "What it can simulate" list, against the no-case-specifics rule. Its
  "Site layout" table is out of date (no SOLEDGE3X, HERMES, thermal
  force or sputtering).

## The new structure

```
Home
Getting Started                  tutorial: install, run, look at results
User Guide
  Installation
  Running Flan
  Backgrounds
    Overview                     what each background gives, side by side
    Gkeyll
    SOLEDGE3X
    HERMES
    Slab
  Impurity Sources               where and how particles start
  Walls and Sputtering Runs      how to set up and check a run with walls
  Console Output
  Machines
    Perlmutter
    Omega
Physics
  Orbits and the Push            coordinates, Boris push, neutrals
  Collisions
  Thermal Force
  Ionization and Recombination
  Anomalous Diffusion
  Plasma-Wall Interaction
    Wall Surfaces                how each background's walls are built
    The Sheath
    Sputtering                   yields, the sputtered source, projectiles
    Redeposition and Self-Sputtering
    Reflection
Verification
  Overview                       the regression suite, how to run it
  one page per group of cases    what each checks, against what, results
Reference
  Input Options                  one page, grouped, linked from everywhere
  Output File                    every group and variable of <case>.nc
  Yield and Reflection Tables    file format, the tables in the repo,
                                 making a new one
  API
Developer
  Architecture                   layout, how a run works, the main loop
  CPU and GPU Code               shared code, CUDA, precision
  Parallelism                    MPI, OpenMP
  Conventions                    errors, console output, input options,
                                 building and testing, docs
  Contributing                   versions, releases
Publications
```

The split follows what a reader came for: the User Guide says how to do
something, Physics says what the model is and why, Verification shows
that it works, and Reference is for looking things up.

### Page templates

Every page of a kind gets the same sections, in this order, leaving out
ones that don't apply.

- **Physics:** what it is and why it matters; the model; how Flan does
  it (implementation, time step, CPU/GPU differences); the input options
  (a short table linking to Reference); limitations; a link to its
  Verification page; references.
- **Background:** which files are read; coordinates and zones;
  boundaries and walls; how the background is built (interpolation,
  derived quantities); options; what is different in the output;
  limits.
- **Verification:** what the case checks; the analytic or fluid result;
  how to run it and its checker; what agreement looks like (in general
  terms, as a figure or a tolerance).

## Map from the old site to the new

Paths are under `docs-site/docs/`. "Rewrite" means edited for structure
and voice with the content kept; "new" means written from scratch.

| Old | New |
|---|---|
| `index.md` | `index.md`, rewritten: general caption, up-to-date feature list, layout table replaced by links to the five sections |
| `getting-started.md` (empty) | `getting-started.md`, new: a tutorial built on the ExB drift test from `running-flan.md`, then a pointer to a real background |
| `installation/installation.md` | `user-guide/installation.md` |
| `installation/install-linux.md` | merged into `user-guide/installation.md` (Linux is the general case) |
| `installation/install-perlmutter.md` | `user-guide/machines/perlmutter.md`, with `running/running-perlmutter.md` |
| `running/running-perlmutter.md` | `user-guide/machines/perlmutter.md` |
| `running/running-omega.md` | `user-guide/machines/omega.md` |
| `running/running-flan.md`: set up, input file, compile, run, GPUs, job scripts, troubleshooting | `user-guide/running.md` |
| `running/running-flan.md`: "What a run does" | `user-guide/running.md` (short), details to `developer/architecture.md` |
| `running/running-flan.md`: netCDF groups | `reference/output-file.md` |
| `running/running-flan.md`: Gkeyll files, targets, background files | `user-guide/backgrounds/gkeyll.md` |
| `running/running-flan.md`: ExB drift example | `getting-started.md` |
| `running/soledge3x.md` | `user-guide/backgrounds/soledge3x.md`; its Output section to `reference/output-file.md` |
| `running/hermes.md` | `user-guide/backgrounds/hermes.md`; "Summary for the HERMES-3 developers" per decision 4 |
| (none) | `user-guide/backgrounds/index.md`, new: a table of what each background provides (fields, heat fluxes, walls, time dependence, coordinates) |
| (none) | `user-guide/backgrounds/slab.md`, new: the `slab_*` options, the bent slab, the wall face |
| (none) | `user-guide/sources.md`, new: the `imp_*` start options, from `input-options.md`, with the sputtered source linked |
| `running/reading-output.md` | `user-guide/console-output.md` |
| `input-options.md` | `reference/input-options.md`; variance reduction per decision 7 |
| `physics/impurity-transport.md`: main loop | `physics/orbits.md`, as the user's view of a time step; the code's view stays in `developer/architecture.md` |
| `physics/impurity-transport.md`: coordinates, Boris, neutrals | `physics/orbits.md` |
| `physics/impurity-transport.md`: anomalous diffusion | `physics/anomalous-diffusion.md` |
| `physics/collisions.md` | `physics/collisions.md` |
| `physics/thermal-force.md` | `physics/thermal-force.md`; "Tests" to `verification/` |
| `physics/ionization-recombination.md` | `physics/ionization-recombination.md` |
| `physics/sputtering.md`: yields, angle convention, statistics, near threshold, how Flan uses a table | `physics/plasma-wall/sputtering.md` |
| `physics/sputtering.md`: table files, tables in the repo, remaking a table, making a new table, adding a projectile | `reference/tables.md` |
| `physics/sputtering.md`: wall surfaces (all backgrounds) | `physics/plasma-wall/wall-surfaces.md`, linked from each background page |
| `physics/sputtering.md`: sputtered source, impurity ions, starting the sputtered atoms | `physics/plasma-wall/sputtering.md` |
| `physics/sputtering.md`: the sheath | `physics/plasma-wall/sheath.md` |
| `physics/sputtering.md`: redeposition, self-sputtering | `physics/plasma-wall/redeposition.md` |
| `physics/sputtering.md`: reflection | `physics/plasma-wall/reflection.md` |
| `physics/sputtering.md`: all Output sections | `reference/output-file.md` |
| `physics/sputtering.md`: running a case and what to expect | `user-guide/walls.md` |
| `physics/sputtering.md`: validation | `verification/` |
| `physics/sputtering.md`: limitations, references | split onto the plasma-wall pages they belong to |
| `regression/README.md` | `verification/`, per decision 2 |
| `developer/code-structure.md`: layout, how a run works, main loop, slots, namespaces, data layout | `developer/architecture.md` |
| `developer/code-structure.md`: CPU and GPU code, precision, adding a feature on both | `developer/cpu-gpu.md` |
| `developer/code-structure.md`: fields at a particle, Gkeyll geometry | `developer/architecture.md` ("Fields"), Gkeyll part linked from the Gkeyll page |
| `developer/code-structure.md`: errors, printing output, building and testing, adding an input option | `developer/conventions.md` |
| `developer/mpi-parallelism.md`, `developer/openmp-layout.md` | `developer/parallelism.md`, or kept as two pages under Parallelism |
| `developer/contributing.md` | `developer/contributing.md`, plus how to write and build the docs (from `docs-site/README.md`) and the page templates |
| `developer/gangster-spongebob.md` | per decision 6 |
| `publications.md` | `publications.md` |
| `api/` | Reference, API |

The repo's `CLAUDE.md` names `docs-site/docs/developer/code-structure.md`
and `input-options.md`; it is updated with the new paths in D1.

## Decisions

Settled 2026-12-08. The user asked for the stages to be carried through
without stopping for approval, up to their final read-through.

1. **The structure** is as above.
2. **The regression suite** is described in the site's Verification
   section; `regression/README.md` keeps only how to build and run the
   cases, and links to it.
3. **No redirects.** The old URLs weren't in use.
4. **The HERMES-3 developer summary** comes off the site.
5. **The home page figure** stays, with a general caption.
6. **Gangster Spongebob and the Halloween theme** stay.
7. **The variance reduction options** come out of the docs until the
   feature is back.
8. **Restructure and edit**, keeping existing text where it is good,
   rather than rewriting every page.

### Choices made in the plan (not open unless you say so)

- Work on a branch `docs-overhaul`, one commit per stage.
- `mkdocs build --strict` passes at the end of every stage.
- No content is dropped without saying so in the stage's commit.
- No case specifics anywhere, per the docs rule.
- Deploying to `gh-pages` is yours.

## Stages

### D0: settle decisions and inventory

Settle the decisions above. Make sure `mkdocs build --strict` passes on
the current site so later failures are new ones. List every heading of
every page against its row in the map, so nothing is left behind.

### D1: restructure

Move and split pages to the new paths with the text unchanged, apart
from fixing links and adding one-line stubs where a new page will go.
Set the new nav, with mkdocs' link and anchor validation on so
`--strict` catches broken anchors. Update the paths in `CLAUDE.md`,
source comments and the memory notes. The site after D1 has the new shape and all the old
words.

### D2: Reference

Input options grouped to match the new sections, each group linking to
the page that explains it, and the physics and background pages linking
back. Write the Output File page from the Output sections gathered in
D1 and from `save_results.cpp`, so every group and variable is listed.
Tidy the tables page.

### D3: User Guide

Edit Installation (with the Linux steps merged), Running Flan, the
machine pages and Console Output. Write the Backgrounds overview and the
Slab page, and give the Gkeyll page the background template, with the
same depth as SOLEDGE3X and HERMES. Write Impurity Sources and Walls and
Sputtering Runs.

### D4: Physics

Give every physics page the physics template. Write Orbits and the Push
and Anomalous Diffusion from the old Impurity Transport page. Finish
splitting the plasma-wall pages so each reads on its own, with Wall
Surfaces shared by them and by the background pages.

### D5: Verification

One page per group of regression cases (orbits and drifts; collisions
and thermal force; anomalous diffusion; sputtering, the sheath and
impurity projectiles; self-sputtering and reflection), from `regression/README.md` and the old
Validation and Tests sections. Each with how to run it and what
agreement looks like. Trim `regression/README.md` per decision 2.

### D6: Getting Started, Home and Developer

Write the tutorial and rewrite the home page. Split
`code-structure.md` into Architecture, CPU and GPU Code and
Conventions; add the docs conventions and page templates to
Contributing.

### D7: final pass

Read the whole site in nav order for voice, repetition and missing
links. Check every page against the map. `mkdocs build --strict`. Remove
this plan page, move the leftovers to the roadmap, and merge into
`main`.
