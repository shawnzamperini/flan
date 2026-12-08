# Sputtering and the Sheath

## Prompt redeposition without a sheath

The regression case `reg_prompt_redep` (see `regression/README.md`)
sputters tungsten off a wall of the slab background, in a field parallel
to it, and compares the prompt fraction with Fussmann's
$\langle r\rangle(p)$ for p from about 0.1 to 10. To match the model,
ionization stops at W$^+$ (`imp_iz_max_charge = 1`): W$^+$ would
otherwise ionize again about $2\pi(S_1/S_0)/p$ times per gyration, which
the model leaves out.

## The sheath

- **Energy.** Unit tests release ions of charge 1 and 4 at rest in front
  of the wall, with the field at 30°, and check that they hit it with
  $Ze\Delta\phi$ to $10^{-3}$, for both models and time steps from
  $10^{-10}$ to $10^{-8}$ s.
- **Impact angles.** `reg_sheath_angles` pushes D$^+$ test ions from
  $10\rho_s$ through the `"borodkina"` field, as the main loop does, and
  compares their impact angles with Borodkina and Tsvetkov's PIC-checked
  distributions at 45° and 60°. Energy is conserved to $4\times10^{-4}$ of
  the drop. The distributions agree in shape and width, and their means to
  within a few degrees, which is how much the mean moves with how the ions
  start (the paper doesn't say exactly).
- **Prompt redeposition.** `reg_prompt_redep`'s `drop0` variant has the
  sheath on with almost no drop and recovers Fussmann's model. Its
  variants at field angles from 2° to 20° show how much the sheath raises
  prompt redeposition, and that `"brooks"` and `"borodkina"` give nearly
  the same answer.

## D⁺ impacts

`reg_sheath_impacts` makes the sputtered source on the slab with
synthetic yield tables flat in angle, and checks:

- With a constant yield, the source is the same with both values of
  `sput_impact_opt`.
- With a yield linear in energy, $Y_\text{eff}$ is the slope times the
  mean impact energy, and that is the drop plus the flux-weighted mean
  starting energy, worked out from the shifted Maxwellian, within its
  counting error, at field angles from 0° to 85° and $T_i/T_e$ from 0.5
  to 2.
- With $\mathbf{B}$ along the normal, the field only adds to the speed
  along it, so the distribution of impact angles follows from the
  starting Maxwellian and the drop.
- In Borodkina and Tsvetkov's two cases the mean angle matches the test
  ions at the same plasma (from `reg_sheath_angles`) to within the grid's
  error.

It also prints the source from RustBCA's D on W with both options at a
few $T_e$ and field angles. `reg_sheath_angles` checks the push the test
ions use against the main loop and against the paper.

## Yields

!!! note "To do"
    Compare the D on W yields with Eckstein's tabulated values (Eckstein,
    2007; Eckstein, 2002) and the Bohdansky-Eckstein fit, at normal
    incidence and as a function of angle, and add the plots here. Expected
    features: a threshold of roughly 200 eV at normal incidence, and at
    high energy a yield that rises toward grazing incidence before falling
    near 90°.

<!--
Plots to add, made with `python python/rustbca_yields.py --plot-only
data/sputtering/D_on_W.h5 --save-plots ...` plus the reference data:

![D on W yield vs. energy, RustBCA and Eckstein](../assets/images/sputtering/D_on_W_energy_eckstein.png)

![D on W yield vs. angle, RustBCA and Eckstein](../assets/images/sputtering/D_on_W_angle_eckstein.png)
-->
