# Redeposition and Self-Sputtering

Most sputtered atoms come back to the wall: they ionize close to it, and
their gyration, the sheath's field and the flow carry them back. Where
they land, and how much of the wall erodes net, is what a sputtering run
is mostly for. What lands can sputter more of the wall in turn.

## Redeposition

With `imp_source_opt = "sputter"`, Flan also tallies where the sputtered
atoms land back on the wall (`Sputtering::Deposition`). On a SOLEDGE3X
background, an atom that moves into a wall cell (chi = 1) is absorbed and
put on the surface element between that wall cell and the plasma cell it
came from. On the other backgrounds, an atom absorbed at a wall face is put on the
element of the face it crossed. Since every atom's weight is the atoms/s it stands for, adding up the weights landing
on an element gives the rate atoms are redeposited there, and subtracting
that from the element's source (averaged over the run) gives its net
erosion. How long after being sputtered each atom landed, and its charge
then, are tallied too.

Prompt returns are tallied on their own as well. When an atom first
ionizes, Flan notes the time one gyroperiod of the singly charged ion,
$2\pi m/(eB)$ at the field there, later. A return before then is prompt:
the atom came back within its first gyration, as in Fussmann's model of
prompt redeposition. The rest come back later, after more ionization,
drifts or collisions.

The tallies are saved in the `sputtering` group (see
[Output File](../../reference/output-file.md#deposition)), and
a summary is printed at the end of the run: the redeposited rate and its
share of the source, the share back within 1 µs, 10 µs, 100 µs and 1 ms,
the mean charge when they land, and the prompt share of the source.

## Self-sputtering

Tungsten landing on a tungsten wall sputters more tungsten, and more
easily than deuterium does: a W ion can give a W atom all its energy, so
the W on W threshold is about 40 eV against 200 eV for D, and its yield
passes 1 at several hundred eV. A W$^{q+}$ ion falling through the sheath
gains about $3qT_e$, so at a few tens of eV this is a source of its own,
and the atoms it sputters can come back and sputter again.

With `sput_self = "on"`, each impurity atom or ion landing on a wall
element sputters

$$
Y(E, \theta)
$$

atoms, from the yield table `sput_self_table_file` (the impurity on the
wall material, e.g. `data/sputtering/W_on_W.h5`) at its impact energy $E$
and angle $\theta$ from the element's normal (`Sputtering::SelfSource`).
With [wall regions](sputtering.md#only-parts-of-the-wall)
(`sput_wall_regions`) only the part of the element made of the impurity
sputters it, so the yield is $c\,Y(E, \theta)$, $c$ being the element's
coverage; what lands on a part made of something else stays there.
Reflection isn't scaled.
It needs `imp_source_opt = "sputter"`, and the table's projectile must be
the impurity being followed and its target the D table's.

### Impact energy and angle

- **With the sheath on**, both come from the particle's velocity as it
  hits, since the push has carried it through the sheath.
- **With it off**, an ion of charge $q$ hasn't fallen through the drop,
  so $q e\phi_\text{wall}$ is added to its motion along the normal,
  $v_n' = \sqrt{v_n^2 + 2qe\phi_\text{wall}/m}$, and the angle is from
  $v_n'$ and its motion along the wall. $\phi_\text{wall}$ is the
  floating drop alone (or `sheath_drop` $T_e$), the drop the sheath field
  would have, without the $\tfrac{1}{2}T_e$ of the presheath used for the
  D$^+$. Neutrals keep their own energy.

### Carrying on as a sputtered atom

New particles aren't added mid-run. Instead the particle that landed
carries on as one of the atoms it sputtered, standing for all of them by
its weight. Its weight is the real atoms/s it stands for, so a particle
of weight $w$ that lands sputters $wY$ atoms/s, and carries on with
weight $wY$:

1. **Tallies.** $w$ is redeposited on the element (as without
   self-sputtering; less what's reflected, with
   [reflection](reflection.md#reflection)), and $wY$ is self-sputtered off it.
2. **Russian roulette.** If $wY$ is below $w_\text{min}$,
   `sput_self_min_weight` times the weight of a source particle, the
   particle carries on with weight $w_\text{min}$ with probability
   $wY/w_\text{min}$ and ends otherwise. This keeps the expected weight
   and stops long chains of ever lighter particles from taking the run's
   time. With $Y = 0$ (below threshold) it ends.
3. **Where and how.** It starts again as a neutral where it hit, a
   thousandth of a cell into the plasma cell, with a Thompson energy cut
   off at $\Lambda E$ ($\Lambda = 1$ for W on W, so up to its whole
   impact energy) and a cosine direction about the element's normal, as
   for the [sputtered source](sputtering.md#starting-the-sputtered-atoms). Its time
   since birth and prompt-return time are reset; the background time goes
   on.
4. **Generation.** Its generation goes up by one: 0 for an atom
   sputtered by D$^+$, $g$ for one self-sputtered $g$ times.

The sputtered source $S$ and the self-sputtered rate
$T = \sum_{g \ge 1} W_g$, with $W_g$ the weight carried into generation
$g$, add up to the gross erosion. If a share $f$ of the atoms come back,
each sputtering $Y$ on average, then $W_{g+1} = fYW_g$ and
$T = S\,fY/(1 - fY)$. The multiplication $M = T/(S + T)$ is $fY$ in that
case. As $fY$ nears 1 the chains get long, and at 1 or more they don't
end: the self-sputtering avalanche, where the wall erodes faster and
faster. A particle reaching `sput_self_max_gen` generations stops the run
with a message giving the multiplication measured along the chains, the
mean yield and the mean impact energy, rather than running on. With
roulette, a chain survives each generation with probability about
$\min(f, fY)$, so long chains only happen when that's near 1.

While the last chains finish, no new particles start, so the progress
line can stay at the same "% remaining" for a while.

### Output

The tallies are in the `sputtering` group (see
[Output File](../../reference/output-file.md#self-sputtering)).
A summary is printed at the end of the run: $T$ and $T/S$, the
multiplication both ways, what landed with its mean yield, energy and
angle, the deepest generation and what roulette ended.

## Limitations

- **Self-sputtering yields near threshold.** The ions landing on the
  wall have tens of eV, where the W on W yield rises steeply and BCA is
  least reliable, so the multiplication is uncertain at low $T_e$.
- **Mixed walls.** With wall regions, the W on W yield is scaled by the
  coverage, and reflection is that of W on W everywhere.
- **Atoms land where they cross the wall.** There is no sticking
  coefficient other than reflection, and nothing about the surface
  changes as material is deposited or eroded.

## Verification

Prompt redeposition is checked against Fussmann's model, with and
without the sheath, in
[Sputtering and the Sheath](../../verification/sputtering.md), and the
chain of self-sputtering generations against its analytic sum in
[Self-Sputtering and Reflection](../../verification/self-sputtering.md).

## References

- G. Fussmann et al., "High-Z elements as target materials in fusion
  devices", in *Plasma Physics and Controlled Nuclear Fusion Research
  1994*, IAEA, Vol. 2, p. 143 (1995).
- W. Eckstein, "Self-sputtering and reflection", IPP Report 9/54 (1985).
