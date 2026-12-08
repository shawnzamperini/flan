# Anomalous Diffusion

`reg_anom_diffusion` checks the [anomalous diffusion](../physics/anomalous-diffusion.md)
random walk against the diffusion equation with absorbing walls, on the
straight and the bent [slab](../user-guide/backgrounds/slab.md). Its
variants diffuse radially (`rad`), in the binormal direction (`binorm`),
both (`both`), toward a wall (`wall`) and radially on the bent slab
(`bent`), each also on the GPU (`_gpu`).

## What is checked

W⁺ starts at rest at one point, with collisions, atomic physics and the
sheath off, so only the anomalous diffusion moves it (no gyration, no
drifts), and the faces absorb it. Flan counts each particle once per step
in its cell and nearest time frame (`Nz`), so the expected counts are the
probability of each cell summed over the steps of each frame. On the
straight slab the radial direction is y and the binormal z, two
independent 1D diffusions between absorbing walls (sine series). On the
bent slab the radial direction is R, and the diffusion equation
(1/R) d/dR (R D dn/dR) = dn/dt, which a walk along R only matches with
the geometric drift D / R outward, is solved on a fine grid. Since
absorption is only checked at the end of each step, the walls in the
model are moved out by 0.5826 sqrt(2 D dt) (the usual correction for
discretely monitored barriers). The script checks:

- The share of the particles in each cell of each direction, and the
  share surviving, in every frame but the first and last two, to 5
  counting errors (sqrt(p (1 − p) / N), with a floor of 0.001).
- D fitted to each diffusing direction's profiles over all frames, to 2%
  of the input. The deviations alone would let D be a few percent off.
- On the bent slab, the size of the geometric drift fitted to the shape
  of the R profiles (1 expected, 0 for no drift), to 0.15. It also
  prints how far the counts are from the no-drift model.
- Before any particle can reach a wall, the counts are exactly N per
  step, which checks the frame bookkeeping.

## Running

```bash
for v in rad binorm both wall bent; do for s in "" _gpu; do
    <build dir>/reg_anom_diffusion $v$s
done; done
python <flan>/regression/check_anom_diffusion.py .
```

It needs nothing else. Each run takes about a minute on 8 cores, or a
few seconds on a GPU.
