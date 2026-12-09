# Wall Regions Plan

Partial wall coverage: sputter only parts of the wall. Drafted
2026-12-08, branch `wall-regions`, one commit per stage. When it's
finished this page is removed and the leftovers go to the roadmap.

## Goal

Right now every wall surface element is made of the impurity (W), so the
whole wall is sputtered. Add an input option for listing the parts of the
wall that are made of it: polygons in the poloidal plane, each with a
coverage fraction and, if wanted, a toroidal range. Elements outside them
don't sputter anything. With the option unset, nothing changes.

## The idea

Each surface element gets a coverage c in [0, 1]: the share of its area
that is made of the impurity. Coverage is applied in exactly two places:

1. **Primary source** (background ions and sput_proj_* impurity
   projectiles): rate = flux x Y x area x c. The CPU builds the births'
   CDF from m_rate, and the GPU only samples that CDF, so the GPU needs no
   change here.
2. **Self-sputtering**: an impurity landing on element e sputters
   c_e x Y atoms. This is shared host/device code (land in
   sputtering_hd.h), so it runs on the CPU and the GPU.

Everything else stays the same. The ion flux, the sheath and the impact
energies are worked out on every element. Deposition is tallied
everywhere, since W landing on a non-W tile still sticks there.

## Decisions (defaults: change them before C1 if you want otherwise)

- **Option**: `sput_wall_regions`, the path to a text file, default
  `"none"` (c = 1 everywhere).
- **Coordinates**: (R, Z) in m. On the slab these are (X, Y), the same
  convention SurfaceElement already uses (cartesian = true). The optional
  toroidal range is in degrees, and on the slab it is a range in Z (m).
- **Coverage from the element's trace, not its middle**. Each element has
  a segment in the poloidal plane, (R0, Z0)-(R1, Z1), and a toroidal
  extent [phi_min, phi_max]. The coverage is the exact share of the
  rectangle (segment x toroidal extent) inside the regions. So an element
  cut by a polygon edge gets a fractional c, and results don't jump when
  a polygon edge moves across a cell. This costs little compared with
  testing only the middle point, and it is what makes polygons worth
  having.
- **Overlaps**: the last region listed that contains a point wins. This
  allows holes and patches: for example, a large region with c = 1 and,
  after it, a small one with c = 0. Points in no region take the
  `outside` value, default 0.
- **Self-sputtering scales with c, reflection doesn't**. Reflection
  depends on the substrate too, but the reflection tables are W on W.
  Leaving it alone and saying so in the docs is the honest choice.
  Recorded under Limitations.
- **Not modelled**: W building up on uncovered tiles (no evolving surface
  composition), and yields on mixed surfaces (yields stay those of the
  pure-W table, scaled by c).

### File format

```
# Flan wall regions. Lines starting with # are comments.
# Points in no region have coverage "outside" (default 0).
outside 0.0

region outer_target          # name, used only in the output
coverage 1.0                 # optional, default 1
phi -30 30                   # optional toroidal range (deg; slab: Z in m)
1.40 -1.30                   # vertices, R Z (m), 3 or more, in order;
1.60 -1.30                   # closing back to the first is optional
1.60 -1.10
1.40 -1.10
end

region gap_between_tiles
coverage 0.0
1.48 -1.25
1.50 -1.25
1.50 -1.15
1.48 -1.15
end
```

Polygons can be concave. Self-intersecting ones are refused: the
even-odd rule would still give an answer, but it's almost never what was
meant.

## Stages

Each stage ends with `make -j10 && ctest -j8` passing in build_cpu and
build_gpu, then a commit.

### C1: wall regions and coverage geometry (CPU only, nothing using it yet)

Done. As planned, plus `Regions::coverage_at` (the coverage at a point)
is public, and a test checks the exact coverage against a brute-force
mean over a fine grid of points.

- New `include/wall_regions.h`, `src/wall_regions.cpp` (re-run cmake for
  the glob), namespace `WallRegions`:
  - `struct Region {std::string name; double coverage; bool has_phi;
    double phi_lo, phi_hi; std::vector<double> R, Z;}`
  - `class Regions`: `explicit Regions(const std::string& path)` reads and
    checks the file. Each error goes through `Errors::fatal_error` with
    the file and line number: fewer than 3 vertices, coverage outside
    [0, 1], a self-intersecting polygon, phi_lo >= phi_hi, unknown
    keyword, missing `end`.
  - `double coverage(R0, Z0, R1, Z1, phi_lo, phi_hi, bool periodic) const`:
    the share of the element rectangle (segment x toroidal extent)
    covered, region priority as above.
- Algorithm. Along the segment, take as break points s in [0, 1] where
  it crosses each polygon's edges (parametric segment-segment
  intersection, plus the end points). Across the toroidal extent, take
  as break points each region's phi_lo and phi_hi clipped to the extent.
  Toroidal angles are compared modulo 360 deg unless `periodic` is false
  (Cartesian zones). The break points cut the rectangle into
  sub-rectangles. For each one, test its centre: the last region whose
  polygon contains it (even-odd ray cast) and whose phi range contains it
  gives its coverage, otherwise `outside`. Then sum the coverages
  weighted by area. A zero-length segment uses the point test alone.
  This is exact for prisms (polygon x phi range), which is what the
  regions are.
- Unit tests `tests/test_wall_regions_cpu.cpp`: a square with a segment
  fully inside, fully outside and half in. An L-shaped (concave) polygon
  where the segment goes in, out and back in. A segment along an edge
  and through a vertex. A hole made by a later c = 0 region. A phi range
  that wraps through 0 deg. A Cartesian (non-periodic) range. Each bad
  file case from the list above, as a death test or exception test,
  whichever the other option tests use.

### C2: the option, and coverage on the surface elements

Done, with these differences from the plan below:

- On a curvilinear (Gkeyll) face the first in-face axis can run mostly
  toroidally (y on an x face), so R0, Z0 to R1, Z1 can hardly move in
  (R, Z). `SurfaceElement::poloidal_trace` gives the segment the
  coverage uses: R0, Z0 to R1, Z1 off curvilinear zones, and on them the
  pair of opposite edge middles farthest apart in (R, Z)
  (`SurfaceElement::trace`).
- `Surface::set_regions` is called in flan.cpp, where the Surface is
  made, and the Source gets the surface with its coverage.
- Regions with none of the wall in them get one `Output::warn` that
  names them all, not a counted warning: it happens once per run. At
  verbose the wall area in each region is listed
  (`WallRegions::Regions::shares`).
- `sput_wall_regions` without a sputtered source stops the run.
- The option's entry in input-options.md and a "Wall regions" section
  in user-guide/walls.md are written already. C6 checks them against
  what C3 and C4 do.

- `sput_wall_regions` through the usual places
  (docs-site/docs/developer/conventions.md, "Adding an input option"):
  options.h/.cpp, load_options.cpp, save_results.cpp. No device option,
  since kernels get coverage as an array, not as the path.
- `SurfaceElement::coverage` (default 1). `Surface` gets a
  `set_coverage(const WallRegions::Regions&)` that fills it from R0, Z0,
  R1, Z1, phi_min, phi_max (`periodic = !cartesian`), called where the
  Source builds its Surface, only if the option is set. Add `coverage` to
  `Surface::Flat`, but not to `ElementsView`: the sheath copies
  ElementsView and doesn't need it.
- Console output (Output, in the sputtering section, normal level): the
  regions file, the number of regions, and the covered area out of the
  total wall area (m^2 and %). A counted warning for each region that
  covers no element, since it is usually a typo in the coordinates. A
  fatal error if the covered area is 0: nothing could be sputtered, and
  the CDF needs a nonzero total.
- Save per element `coverage` in the `sputtering` group, and the file
  path as an attribute. Also save the regions themselves (name,
  coverage, phi range, vertices as a ragged pair of arrays with offsets),
  so a plot can draw them without the input file.

### C3: the primary source

Done. Besides the rates and the projectile totals, the histograms of
what sputters (`sputtering_ion_energy`, `sputtering_ion_angle` and the
projectiles') take the coverage, and the ions' histograms don't. The
"Yield" in the summary and the projectiles' yield column are averaged
over the ions onto the part made of the impurity, so the source is
those ions times the yield. `Source::sputtering_area(e)` (area x
coverage) is public. With coverage 1 every product is unchanged
(x 1.0), so runs without regions give the same numbers as before.

- In `Source` (src/sputtering.cpp), multiply by coverage at the three
  places m_rate is set (about lines 1882, 2043, 2080). Use a small helper
  `sputtering_area(e) = area x coverage` so the three can't drift apart.
  Also scale the projectile totals: `ions` in the m_proj_source_rate /
  sputter-weighted-charge loop (about line 2219) is used for sputtering,
  so it takes coverage too. The flux-weighted charge fractions
  (ions_frame, frac_frame) describe the ions hitting the wall, so they
  stay unscaled.
- m_yield stays the material's yield, which is what the docs say "yield"
  means. m_rate, m_mean_rate, the CDF and source_rate scale with
  coverage.
- Check that the summary and the saved `yield` and `rate` read
  sensibly with partial coverage (rate = flux x yield x area x
  coverage), and say so in the variables' descriptions.

### C4: self-sputtering, CPU and GPU

Done as planned. The CPU test lands W on a partly covered and an
uncovered slab element. The GPU test (test_self_sputter_cuda) runs the
CPU/GPU comparison once more on each background with half the wall
covered at 0.7 and the rest at 0, with reflection on.

- `SelfView` (sputtering_hd.h) gets `const double* coverage {}` (nullptr
  means 1 everywhere, which keeps views built by tests without it valid).
  Set it in `SelfSource::view` (about src/sputtering.cpp:3405). Copy it
  to the GPU beside cell_bounds at both copy sites (about lines 3804 and
  4078), and free it with them.
- In the landing routine: `y = coverage_e x get_yield(...)`. The
  `self_num_below` count should still mean "below threshold", so test
  the table yield before scaling. A landing on a c = 0 element then ends
  as redeposited, as it should.

### C5: regression case and checker

Done, with these differences from the plan below:

- The regions are an arch (concave, the wall going in and out of it), a
  later patch at coverage 0.4 overlapping it, and a band limited in Z.
  Variants `cov` and `cov_self` (constant Y0 = 0.5), and their `_gpu`.
- No shapely: the checker works out the coverage itself by a scanline
  along the wall, independently of the C++ code.
- No per-element birth tally: the plan's check 4 (births against rate
  shares) is left out. The births come from the CDF of the rates, which
  check 2 checks exactly, and the C3 unit test checks that the sampler
  starts nothing off uncovered elements; the GPU uses the same sampler.
  Instead the checker checks the rate per covered area is the same on
  every covered element, and 0 off them.
- The existing proj_sputter, self_sputter and reflection cases (fixed,
  fixed_gpu, coronal_gpu, y05_gpu, y125_gpu, r05_gpu, r05_y03_gpu) were
  rerun and still pass.

`regression/reg_wall_regions.cpp` and `check_wall_regions.py`, set up
entirely by `slab_*` options plus a regions file the case writes itself.
The setup is that of reg_self_sputter's y05 (slab_wall ymin, uniform
plasma, constant yield table self_y05.h5), so the flux on every element
is the same and known.

- Regions file: an L-shaped polygon in (X, Y) whose edges cut through
  the middle of wall cells, with c = 1. A later rectangle with c = 0.4
  overlapping part of it. An outer rectangle with a `phi` (Z) range
  covering half of the slab's z extent.
- Variants `cov`, `cov_self` (sput_self on) and `<variant>_gpu`.
  Register them in regression/CMakeLists.txt and regression/README.md.
- Checks:
  1. The checker recomputes every element's coverage on its own from the
     saved element corners and regions (shapely, if it's installed,
     otherwise a small Python clip), and compares it with the saved
     `coverage`. Exact to 1e-12.
  2. Per element, mean rate / (flux x Y0 x area) = coverage. Exact.
  3. source_rate = sum of flux x Y0 x area x c. Exact.
  4. Births: the elements' share of births matches their rate share
     (chi^2). With c = 0, no births at all. This needs the element index
     of each birth, or a per-element birth count; add a tally if there
     isn't one already.
  5. cov_self: per element, self-sputtered = Y0 x c_e x landed_e. Exact
     when nothing is reflected. Zero on uncovered elements.
  6. The _gpu variants agree with the CPU ones within statistics, and
     checks 1-3 and 5 are exact on both.

### C6: docs, plotting, wrap-up

Docs and plotting done: "Only parts of the wall" in
physics/plasma-wall/sputtering.md, the coverage in redeposition.md's
self-sputtering, `coverage` and the `wall_regions` group in
output-file.md, a "Wall regions" section in verification/sputtering.md,
and walls.md checked against what C3 and C4 do. `plot_sputtering.py`
prints the area made of the impurity, draws the regions over the erosion
maps and adds a coverage map (`{save}_coverage.png`); tried on a
multi-zone output with regions added to a copy of it. Left: removing
this page, the roadmap and merging, after the user's read-through.

- `docs-site/docs/reference/input-options.md`: `sput_wall_regions`.
- `user-guide/walls.md`: a "Wall regions" section covering the file
  format, the example above, overlaps, the toroidal range, the slab
  convention, and how to check the regions with the plot.
- `physics/plasma-wall/sputtering.md`: how coverage enters the source
  and self-sputtering. Limitations: reflection unchanged, no evolving
  composition, pure-W yields. On a SOLEDGE3X staircase the element trace
  is the staircase face, which can be up to about a cell off the real
  wall outline, so draw polygons a cell or so past the wall.
- `reference/output-file.md`: `coverage`, the saved regions.
- `verification/sputtering.md`: the new case.
- `python/plot_sputtering.py`: draw the regions over the elements,
  coloured by coverage.
- Roadmap and memory: move this to Finished, leftovers to the backlog,
  remove the plan page, merge (up to the user).

## Possible later work (not in this plan)

- Different yield tables per region (e.g. Mo tiles, W-coated C): the same
  regions file with a `table` keyword, and a Source with several targets.
  The region machinery built here is the hard part of that, so it's worth
  keeping the format open to new keywords.
- Coverage that changes with time (erosion or deposition of the coating).
