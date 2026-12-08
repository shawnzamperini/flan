# Flan: Turbulent Trace Impurity Transport

Flan follows trace amounts of impurities through turbulent plasmas. It's a
Monte Carlo code that tracks each impurity ion's full gyro-orbit through a
time-dependent background plasma, usually a turbulence simulation from
[Gkeyll](https://gkeyll.readthedocs.io), SOLEDGE3X or HERMES, and records
where the impurities go. The result is the impurity density, flow and
charge state throughout the plasma, as they evolve in time with the
turbulence, and where they erode and land on the wall.

<figure>
  <img src="assets/images/flan_diiid_farsol.png" width="500" alt="Tungsten density in a tokamak far-SOL">
  <figcaption>Tungsten density from a Flan simulation of a tokamak far-SOL, 64 µs into the run.</figcaption>
</figure>

## What Flan does

Impurities, i.e., atoms other than the main plasma species, enter a fusion
plasma from the walls and other plasma-facing components. Even in small
amounts they can radiate away power and dilute the fuel, so where they go is
important. In the scrape-off layer (SOL), the transport is dominated by
turbulence, which existing impurity transport codes typically model with
simple diffusion and pinch coefficients.

Flan instead follows the impurities through the turbulence itself. For a heavy
impurity like tungsten, the gyroradius is comparable to the size of the
turbulent fluctuations, so the usual guiding-center approximation breaks down.
Flan makes no such approximation: every particle is pushed through the
electric and magnetic fields with its full gyromotion resolved.

Flan is a *trace* impurity code. The impurities are assumed to be too few to
change the background plasma, and they don't interact with each other. Each
one is followed independently through the background, which is what lets the
calculation be spread across many CPU cores, nodes and GPUs.

## What it can simulate

- **Impurities in turbulent or steady plasmas.** Backgrounds from Gkeyll,
  SOLEDGE3X (turbulent or a steady transport solution) and HERMES, in
  their own field-aligned or multi-zone geometry, or a slab of plasma set
  by input options. See [Backgrounds](user-guide/backgrounds/index.md).
- **Any impurity species.** With ionization and recombination on,
  OpenADAS data is used for H through Ne, Al, Si, Cl, Ar, Fe, Kr, Mo, Xe
  and W.
- **Impurities from the wall.** The plasma sputters the wall with yields
  from RustBCA, and Flan follows the sputtered atoms, through the sheath,
  back to the wall, and through self-sputtering and reflection, to give
  the gross and net erosion. See
  [Walls and Sputtering Runs](user-guide/walls.md).
- **Or from anywhere.** Particles can start at one place and time, over a
  range, or anywhere in the simulation, in any charge state. See
  [Impurity Sources](user-guide/sources.md).

The output is a netCDF file with the impurity density, flow and charge on
the background's grid at every time frame, and what happened at the wall
(see [Output File](reference/output-file.md)).

## Physics

- **Full-orbit push** with the Boris algorithm, the fields interpolated
  in space and time to each particle. See
  [Orbits and the Push](physics/orbits.md).
- **Coulomb collisions** with the background ions and electrons, with
  the Nanbu model, valid at any collisionality. See
  [Collisions](physics/collisions.md).
- **The thermal force**, from background distributions skewed by their
  parallel heat fluxes. See [Thermal Force](physics/thermal-force.md).
- **Ionization and recombination** from OpenADAS rate coefficients. See
  [Ionization and Recombination](physics/ionization-recombination.md).
- **Anomalous cross-field diffusion**, for steady backgrounds. See
  [Anomalous Diffusion](physics/anomalous-diffusion.md).
- **Plasma-wall interaction**: the sheath, sputtering, redeposition,
  self-sputtering and reflection. See
  [Plasma-Wall Interaction](physics/plasma-wall/wall-surfaces.md).

Each is checked against analytic or fluid results by a regression case
(see [Verification](verification/index.md)).

## Performance

Flan is written in C++ and built for large simulations, up to hundreds of
millions of particles:

- **OpenMP** threads on each node, see [OpenMP](developer/openmp-layout.md).
- **MPI** across nodes, see [MPI](developer/mpi-parallelism.md).
- **NVIDIA GPUs** with CUDA, with every feature of the CPU version. One
  build runs on either, chosen when the simulation starts.

## Using this site

| Section | What's there |
|---|---|
| [Getting Started](getting-started.md) | A first run and a case of your own |
| User Guide | [Installing](user-guide/installation.md), [running](user-guide/running.md), the [backgrounds](user-guide/backgrounds/index.md), [sources](user-guide/sources.md), [walls](user-guide/walls.md) and [machines](user-guide/machines/perlmutter.md) |
| Physics | What each model is and how Flan does it, starting at [Orbits and the Push](physics/orbits.md) |
| [Verification](verification/index.md) | The regression cases and what they check |
| Reference | [Input options](reference/input-options.md), the [output file](reference/output-file.md), the [yield tables](reference/tables.md) and the [API](api/namespaces.md) |
| Developer | How the code is organized, starting at [Architecture](developer/architecture.md), and how to contribute |

## Citing Flan

If you use Flan in your work, please cite:

> S. A. Zamperini, T. N. Bernard, S. Andersen, A. C. D. Hoffmann,
> D. L. Rudakov, and T. Abrams, "Fully generalized, turbulent trace impurity
> transport with Gkeyll and Flan in the DIII-D far-SOL," *Plasma Physics and
> Controlled Fusion* **68**, 075013 (2026).
> [doi:10.1088/1361-6587/ae836b](https://doi.org/10.1088/1361-6587/ae836b)

```bibtex
@article{Zamperini2026,
  author  = {Zamperini, S. A. and Bernard, T. N. and Andersen, S. and
             Hoffmann, A. C. D. and Rudakov, D. L. and Abrams, T.},
  title   = {Fully generalized, turbulent trace impurity transport with
             {Gkeyll} and {Flan} in the {DIII-D} far-{SOL}},
  journal = {Plasma Physics and Controlled Fusion},
  volume  = {68},
  pages   = {075013},
  year    = {2026},
  doi     = {10.1088/1361-6587/ae836b}
}
```

## Contact

Flan is developed by Shawn Zamperini at General Atomics. For questions,
problems or collaborations, contact Shawn at
[zamperinis@fusion.gat.com](mailto:zamperinis@fusion.gat.com). The source
code is on [GitHub](https://github.com/shawnzamperini/flan).

## License

Flan is free for noncommercial use, such as research at universities, national
laboratories and other public research institutions, under the
[PolyForm Noncommercial License 1.0.0](https://polyformproject.org/licenses/noncommercial/1.0.0/)
(see the `LICENSE` file). Commercial use requires a separate license. To
request one, contact Shawn Zamperini
([zamperinis@fusion.gat.com](mailto:zamperinis@fusion.gat.com)).

## About the name

Flan is named after Shawn's dog, Flannery. It doesn't stand for anything.

<figure>
  <img src="assets/images/flannery.jpg" width="250" alt="Flannery, the dog Flan is named after">
  <figcaption>Flannery.</figcaption>
</figure>
