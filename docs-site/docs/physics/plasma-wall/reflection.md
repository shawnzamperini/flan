# Reflection

Tungsten landing on a tungsten wall can also bounce off it. The heavy
projectile on an equally heavy target loses much of its energy in the
first collisions, so at normal incidence fewer than 5% of W atoms come
back. At oblique incidence it's another matter: from about 60° below a
few hundred eV, more W is reflected than sputtered. A reflected atom
leaves neutral, with a fraction of the impact energy, and close to the
mirror direction when it's fast. Whether that matters depends on where the
tungsten lands: where it lands near the normal, reflection hardly changes
anything, and where it comes in at grazing angles, much of it doesn't stay.

With `sput_reflect = "on"`, each impurity atom or ion landing on a wall
element is reflected with the coefficient $R_N(E, \theta)$ from the same
table as self-sputtering (`sput_self_table_file`, which needs the
reflection, made with `--reflection`; `data/sputtering/W_on_W.h5` has it).
It uses the same impact energy and angle as
[self-sputtering](redeposition.md#impact-energy-and-angle), and the same
`sput_self_min_weight` for roulette. It works with `sput_self` on or off:
with self-sputtering off, $Y = 0$. Like self-sputtering it needs
`imp_source_opt = "sputter"`.

## The data

For each point of the table's grid, RustBCA's `compound_bca_list_py` is
run for enough ions to count about 2000 reflected atoms, which gives $R_N$
and $R_E$ to about 2%. The first nR (256) reflected atoms are stored as
they came out, each with its energy over the incident energy, the cosine
of its angle from the normal and its azimuth about the normal. Storing the
atoms rather than separate distributions keeps how they go together: the
fast atoms leave near the mirror direction, the slow ones spread out.

$R_N$ at an impact energy and angle is interpolated as the yield is,
bilinearly in $\log_{10}E$ and $\theta$, and 0 below the lowest energy. A
reflected atom is drawn from the four grid points around the impact: a
point is picked with probability its bilinear weight times its $R_N$
(so a point that hardly reflects hardly contributes), then one of its
stored atoms at random. The 256 atoms give the distributions to about 4%
in the mean energy at each point. These are counting errors, which
average out over the many points a run's landings use.

## What a landing does

A particle of weight $w$ landing on an element with $R_N$ and $Y$ at its
impact:

1. **Tallies.** $wR_N$ is reflected off the element and $wY$
   self-sputtered. What's reflected doesn't stick, so the redeposited rate
   gets $w(1 - R_N)$, and the prompt rate likewise if the particle came
   back promptly.
2. **Russian roulette** on $w(R_N + Y)$, as for self-sputtering.
3. **Which.** If it carries on, it's a reflected atom with probability
   $R_N/(R_N + Y)$ and a sputtered one otherwise. Its weight is
   $w(R_N + Y)$ either way, so the expected reflected and self-sputtered
   rates are both kept with one particle.
4. **A reflected atom** starts as a neutral where it hit, as a sputtered
   one does, with one of the table's reflected atoms:
   - its energy is that atom's share of the impact energy;
   - its direction is at that atom's angle from the element's normal and
     its azimuth about it, measured from the direction the particle was
     moving along the wall (so azimuth 0 is straight on).
   
   Its time since birth and prompt-return time are reset, and the
   background time goes on, as for a sputtered atom. It keeps its
   generation, since it's the same atom. Its reflection count goes up by
   one; a sputtered atom starts with a count of 0.

A particle reflected `sput_reflect_max` times stops the run, with the
mean reflection coefficient, yield and impact energy so far. Each
reflection keeps only part of the energy and roulette ends light
particles, so this means something is wrong with the table or the
settings.


## Output

The tallies are in the `sputtering` group (see
[Output File](../../reference/output-file.md#reflection)).
A summary is printed at the end of the run: the reflected rate and mean
$R_N$, and the reflected atoms' rate, mean energy and angle.

## What to expect

- **Where the tungsten lands near the normal** at up to a hundred eV or
  so, $R_N$ is a few tenths of a percent and reflection barely changes
  the net erosion or prompt redeposition.
- **Where it lands obliquely**, or with a few hundred eV, $R_N$ is tens
  of percent and can be more than $Y$. Then much of what lands doesn't
  stay, and the reflected atoms, leaving with a third or so of the impact
  energy near the mirror direction, are faster than sputtered ones and
  come back less often.
- **Run time.** A reflected atom's time since birth starts again when it
  leaves the wall, as a self-sputtered atom's does, so a few late
  reflections can make the run's slowest chains longer. The cost of each
  step doesn't change.

## Limitations

- **Reflection at low energy.** BCA is least reliable at the tens of eV
  most W lands with, and there RustBCA and TRIM.SP differ by a factor of
  2 to 3 in $R_N$ (see [Verification](../../verification/self-sputtering.md#reflection)).
- **Reflected atoms are neutral** and start where the particle hit. The
  table's atoms are for a flat, fresh surface, and a point's distribution
  is represented by 256 atoms.
- **Only the followed impurity** is reflected, off its own wall material
  (W on W). The background D$^+$ isn't.

## Verification

The chain of reflections and the reflected atoms' start, against a
constant table, are checked in
[Self-Sputtering and Reflection](../../verification/self-sputtering.md).

## References

- W. Eckstein, "Sputtering, reflection and range values for plasma edge
  codes", IPP Report 9/117 (1998).
- W. Eckstein, "Self-sputtering and reflection", IPP Report 9/54 (1985).
