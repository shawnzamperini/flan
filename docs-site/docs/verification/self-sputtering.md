# Self-Sputtering and Reflection

[Self-sputtering](../physics/plasma-wall/redeposition.md#self-sputtering)
and [reflection](../physics/plasma-wall/reflection.md) are checked by
`reg_self_sputter` and `reg_reflection`, which run the prompt
redeposition case of `reg_prompt_redep` with constant tables. With those,
the chain of generations and reflections can be worked out from the
run's own tallies.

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

### In detail

With `sput_self = "on"`, a W atom or ion landing on the wall sputters Y
atoms and the particle carries on as one of them with its weight times Y.
The output tallies the weight carried into each generation, W_g (W₀ = S,
the D⁺ source), and the weight landing on the wall from it, L_g, so
f_g = L_g / W_g is generation g's return fraction.

`y05` and `y125` are `reg_prompt_redep`'s p1 case (W⁺ only, B at 0.01° to
the wall, no electric field) with a constant yield, 0.5 or 1.25, from
`make_self_tables.py`. With a constant yield every particle of a
generation has the same weight (S / imp_num times Y0^g, or the roulette
weight), so the script can count them, and checks:

- W_{g+1} = Y0 L_g: exactly where no roulette is played (and the counts
  are whole numbers), and within 4 standard deviations of the binomial
  roulette where it is.
- The self-sputtered total, its sum over the elements and the redeposited
  total agree with the generation tallies.
- f₁ (generations 1 and up) equals f₀ within 4 standard errors plus 0.02.
  Prompt redeposition doesn't depend on an atom's speed, so atoms
  sputtered by W, which are faster, should come back as often as those
  sputtered by D⁺.
- The self-sputtered rate is S f₀ Y0 / (1 − f₁ Y0), and the
  multiplication T / (S + T) is f₁ Y0, to 2%.

`w_te<Te>` use the RustBCA W on W table at Te = Ti = 20 or 50 eV with
full ionization and the sheath on, and are printed, not checked: the
self-sputtered rate, the multiplication, the landing ions' mean charge,
energy and yield, and the yield at the energies the charges fall through.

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

### In detail

With `sput_reflect = "on"`, a W atom or ion landing on the wall is
reflected with the coefficient R_N, and with `sput_self` on also
sputters Y atoms: the particle carries on with its weight times R_N + Y,
as a reflected atom with probability R_N / (R_N + Y). The output tallies
the weight carried on as atoms reflected k times, V_k (V₀ = S), and the
weight landing from them, M_k, as the generations are tallied for
self-sputtering. f₀ = M₀ / S and f_r = Σ_{k≥1} M_k / Σ_{k≥1} V_k are the
return fractions of the sputtered and the reflected atoms.

`r05` and `r05_y03` are `reg_self_sputter`'s constant-yield case with the
table from `make_reflection_tables.py`: R0 = 0.5, Y0 = 0.3, and every
reflected atom leaving with half the impact energy at cos 0.8 from the
normal. `r05` has self-sputtering off. The script checks:

- `r05`: V_{k+1} = R0 M_k, exactly or binomially with roulette, as for
  the generations; the reflected rate, the carried weight, the
  redeposited rate ((1 − R0) of what landed) and the count of reflected
  fates against the tallies; and the reflected rate against
  S f₀ R0 / (1 − f_r R0), to 2%. f_r isn't compared with f₀: the
  reflected atoms leave with tens of eV, much faster than sputtered ones,
  so fewer are back by `imp_max_time`.
- `r05_y03`: the reflected and self-sputtered rates are R0 and Y0 times
  the landed one; the reflected share of the particles that carry on is
  R0 / (R0 + Y0) within 4 binomial standard deviations; and the weight
  carried on is (R0 + Y0) times the landed weight, to 2%.
- Both: the reflected atoms' mean angle from the normal is acos(0.8), and
  their mean energy half the landings' mean impact energy, to 2%.

`w_te<Te>` use the RustBCA W on W table with self-sputtering at Te = Ti =
20 or 50 eV, as `reg_self_sputter`'s, and are printed, not checked, beside
`w_te<Te>_noref` (the same without reflection): the mean R_N, the
reflected atoms' mean energy and angle, and the self-sputtered, prompt
and net erosion rates over the source with and without reflection.

## Running

```bash
export OPENADAS_ROOT=<directory with scd50/ and acd50/>
python <flan>/regression/make_self_tables.py
for v in y05 y125 w_te20 w_te50 y05_gpu y125_gpu w_te20_gpu; do
    <build dir>/reg_self_sputter $v
done
python <flan>/regression/make_reflection_tables.py
for v in r05 r05_y03 w_te20 w_te20_noref w_te50 w_te50_noref; do
    <build dir>/reg_reflection $v
    <build dir>/reg_reflection ${v}_gpu
done
python <flan>/regression/check_self_sputter.py .
python <flan>/regression/check_reflection.py .
```

`reg_self_sputter` needs the constant-yield tables `make_self_tables.py`
writes in the working directory, and `data/sputtering/W_on_W.h5` for the
`w_te<Te>` variants; y05 takes about 4 minutes on 16 cores.
`reg_reflection` needs the table `make_reflection_tables.py` writes; each
run takes under a minute on 16 cores or a GPU. The `w_te<Te>` and
`w_te<Te>_noref` variants are printed side by side, so run them in the
same directory.

## References

- W. Eckstein, "Sputtering, reflection and range values for plasma edge
  codes", IPP Report 9/117 (1998).
- W. Eckstein, "Self-sputtering and reflection", IPP Report 9/54 (1985).
