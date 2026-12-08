# Orbits and Drifts

`reg_drifts` follows W⁺ ions (W⁵⁺ for the curvature drift) without
collisions in simple fields on the [slab](../user-guide/backgrounds/slab.md),
and compares their motion with the single-particle results. Every
particle of a run starts at the same place with the same velocity, so
they all do the same thing and the output's mean velocity is that of one
particle. It checks the [push](../physics/orbits.md).

| Variant | Fields | Expected |
|---|---|---|
| `gyration` | B only | Gyration at the cyclotron frequency $qB/m$, at constant speed |
| `exb` | B and a steady E across it | Drift of $E/B$, across both |
| `polarization` | B and an E that grows steadily | Polarization drift of $(m/qB^2)\,dE/dt$ along E, on top of the E × B drift |
| `gradb` | B that gets stronger across the field | Grad-B drift of $m v_\perp^2/(2qB)$ times the relative gradient |
| `curvature` | Toroidal B, falling as 1/R (the bent slab), and a particle moving along it | Curvature drift of $m v_\parallel^2/(qBR)$, vertically |

Each has a GPU variant (`exb_gpu`, etc.), the same case with
`use_gpu = "cuda"`.

## What is checked

Every particle of a drift run starts the same way and there are no
collisions, so the mean velocity in the output is that of one particle: a
steady drift plus the gyration around it. The script separates the two
with a fit and compares the drift with theory to 2% of its size (0.5% for
the cyclotron frequency and speed in the gyration case).

## Running

```bash
for v in gyration exb polarization gradb curvature; do
    <build dir>/reg_drifts $v; <build dir>/reg_drifts ${v}_gpu
done
python <flan>/regression/check_drifts.py .
```

Each run takes about a second. See [Getting Started](../getting-started.md)
for a walk through the `exb` case.
