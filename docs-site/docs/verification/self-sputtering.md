# Self-Sputtering and Reflection

## Self-sputtering

`reg_self_sputter` runs the prompt redeposition case with self-sputtering
and a constant yield $Y_0$ (0.5 and 1.25), for which the chain can be
worked out from the run's own tallies: each generation carries
$W_{g+1} = Y_0 L_g$, with $L_g$ the rate landing from generation $g$,
exactly without roulette and within its counting error with it; the
self-sputtered atoms come back as often as the D-sputtered ones (prompt
redeposition doesn't depend on an atom's speed); and
$T = S f_0 Y_0/(1 - f_1 Y_0)$, with $f_0$ and $f_1$ the shares of the
first two generations that come back. Variants with the W on W table and
the sheath on at a few $T_e$ are printed beside a rough estimate of the
yield, not checked.

## Reflection

The stored table's $R_N$ and $R_E$ agree with RustBCA's
`reflection_coefficient` within counting error at points from 50 eV to
10 keV and 0° to 89°. `reg_reflection` runs the self-sputtering case
with a constant table ($R_0 = 0.5$, $Y_0 = 0.3$, every reflected atom at
half the impact energy and cos 0.8 from the normal), alone and with
self-sputtering. From the run's own tallies:

- The weight carried by atoms reflected $k + 1$ times is $R_0$ times what
  landed from those reflected $k$ times, exactly without roulette and
  within its counting error with it.
- The reflected rate is $S f_0 R_0/(1 - f_r R_0)$, with $f_0$ and $f_r$
  the shares of the sputtered and the reflected atoms that come back.
- The split between reflected and sputtered atoms is $R_0 : Y_0$.
- The reflected atoms' mean angle and energy are the table's.

Variants with the W on W table are printed beside the same runs without
reflection, not checked.

How far to trust the data is less certain. Against Eckstein's TRIM.SP
values for W on W (Eckstein, 1998; see also Eckstein, 1985), RustBCA's $R_N$ agrees within about
20% above 300 eV (10% at 1 keV). Below 200 eV RustBCA reflects much
less: by a factor of 2 to 3 at 100 eV, and it starts reflecting at about
35 eV at grazing incidence against 20 to 25 eV for TRIM.SP. Its yields
are lower near threshold in the same way. There are no measurements of
W self-reflection to decide between the two, so the factor of 2 to 3
below 100 eV is the uncertainty to keep in mind.
