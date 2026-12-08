# Gkeyll Targets Plan

**Status:** W0 (investigation) done and decisions settled 2026-12-08;
W1 to W5 done; next: W6.

This is a development plan. When it is finished the page is removed and
what is worth keeping moves to the user and developer docs.

## The goal

A Gkeyll run should be able to treat the faces where field lines end on
a material surface as walls: absorbing impurities onto surface elements,
and sputtered by the plasma, with every sputtering feature (RustBCA
yields, the sputtered source, deposition, prompt redeposition, the
sheath, self-sputtering, reflection and impurity-projectile sputtering),
on the CPU and the GPU.

Today a Gkeyll background has none of this. Its faces come from the
`*bound_type` options through `Zones::face_from_bound_type`, which knows
only absorbing, periodic, core and LCFS faces. `Sputtering::Surface`
finds wall elements in two ways: the staircase of a wall mask
(SOLEDGE3X), and `find_wall_faces`, which turns x or y faces of a zone
into elements when the zone's z is the toroidal angle (HERMES) or the
zone is Cartesian (the straight slab, `slab_wall`). Neither fits a
Gkeyll grid, and the run stops with "Sputtering surfaces need...".

## What W0 found

Scripts and numbers are in the scratch directory named in the roadmap;
what follows is what they showed.

### Which faces are targets

- In field-aligned coordinates $\mathbf{b}\cdot\nabla x =
  \mathbf{b}\cdot\nabla y = 0$, so field lines run along the x and y
  faces and cross only the z faces. From the nodes alone, $|\mathbf{b}
  \cdot\mathbf{n}|$ on the x and y faces is zero to rounding and clearly
  nonzero on the z faces, so the faces where field lines end can be
  found from the geometry, with no tie to what x, y and z mean. On the
  test run they are the z ends, as expected, and not the y faces the
  roadmap item named (y is periodic).
- The geometry can't tell a material surface from a cut through the
  plasma (a domain that stops short of the plate), and the Gkeyll output
  files don't record the boundary conditions: the sheath condition is
  only in the run's input. So which faces are walls has to be said by the
  user (see decision 1), and the geometry can check it.
- On the test run the target faces are clean: right-handed, regular end
  cells, far from the clipped flux-surface top. Its plates are flat
  horizontal lines (the input's tilted plate functions are commented
  out), so the field meets them at well under a degree.

### Geometry of the elements

- A target face is a toroidal strip, periodic in y: (R, Z) of its nodes
  don't depend on y, and the toroidal angle changes across y (the wedge)
  and across x (the field line's shear). Its normal lies in the
  poloidal plane. The area of a face cell is $|\mathbf{e}_x\times
  \mathbf{e}_y|\,\Delta x\,\Delta y$, which matches the
  (length × R × Δφ) of an axisymmetric strip.
- On the face, $\mathbf{b}\cdot\mathbf{n} = 1/(|\mathbf{e}_z||\nabla z|)$
  exactly, from the tangent basis alone.
- The toroidal angle turns by radians along the end z cell, so Flan's
  end point is a large fraction of a radian away from the face. The
  Cartesian b, u and E stored there can't be dotted with the face's
  normal without being turned to the face's angle first (on the test
  run this happens not to matter, since its normal is vertical).
- The Gkeyll reader has no cell-corner positions (`grid_X`, `grid_Y`,
  `grid_Z` are declared but never filled). The face geometry has to come
  from the node splines (`GkylGeometry::basis_from_nodes`, evaluated on
  the face), not from the Background's arrays as `find_wall_faces` does.
- `find_wall_faces` handles x and y faces only, and the per-particle
  code shares that assumption: `sample_birth` places atoms on an x or y
  face with z taken as the toroidal angle, `add_at_wall_face` keys
  elements by the cell along the face and k, `rebirth` clamps z to the
  element's toroidal range, and `element_normal` and
  `Sheath::field_at` turn (n_R, n_Z) with `pos[2]` as the angle.
  `Sheath::distance` already works for any face axis.

### Plasma at the targets

- Flan's grid edges in z coincide with Gkeyll's domain ends, so Flan's
  end faces are Gkeyll's sheath boundaries. Gkeyll's DG data give the
  values on the face itself; Flan's end point is a quarter of a Gkeyll
  cell in. The flux there differs from the face's by tens of percent
  (see decision 2).
- Gkeyll's ions reach the boundary supersonic (Mach somewhat above 1 on
  most of the face), with the collisional presheath resolved: the
  presheath energy is in its $u_\parallel$.
- Gkeyll's potential at the boundary, relative to its wall (0 unless the
  run biases it), is the sheath drop its boundary condition uses. It is
  somewhat below Flan's floating drop where Ti > Te, and falls toward 0
  near the x ends, where the Poisson solve holds φ = 0.
- Flan's sheath model already assumes the collisional presheath is in
  the background's potential and adds only the magnetic presheath and
  Debye drop, which is what Gkeyll's boundary condition stands for and
  doesn't resolve. So nothing is double counted as long as the drop Flan
  uses is the one from the boundary to the wall, and the 0.5 Te
  presheath term of the formula isn't added on top of Gkeyll's flow
  energy (see decision 3).
- Summed into mean impact energies, Flan's formula and Gkeyll's own
  drop + flow + thermal energy agree in the median but differ by tens of
  percent across the profile.
- At the grazing angles of the test run the E × B drift through the
  plate is as large as the parallel flux, and largest near the x ends,
  where φ = 0 is imposed (see decision 4).

## Decisions

Settled 2026-12-08. The rule for 2 to 4: a Gkeyll target is treated the
same way as a target on the other backgrounds.

1. **The targets are named by a `"wall"` value for the `*bound_type`
   options**, giving `Zones::face_wall`. The run checks it against the
   geometry: a `"wall"` face that field lines don't cross stops the run,
   and an absorbing face that they do cross gets a note suggesting
   `"wall"`. The slab keeps `slab_wall`.
2. **The plasma at an element comes from the plasma cell next to the
   wall**, as on SOLEDGE3X and HERMES. On a Gkeyll grid the end cell is
   long along the field line, so its values differ from the face's by
   more than on a grid packed toward the targets; physics/sputtering.md
   says so.
3. **The sheath drop and impact energies are Flan's floating drop and
   formula**, as on the other backgrounds; Gkeyll's potential at the
   boundary isn't used for them. No new physics, so no slab regression case is needed.
   Since D impacts on W are near the sputtering threshold at
   SOL temperatures, W5 compares offline (a scratch script, no code)
   the source from Flan's energies with one from Gkeyll's drop and flow,
   to show how much this choice moves the result.
4. **`sput_flux_opt` keeps its default, `"parallel_exb"`.** The docs say
   that on grazing targets the E × B part can be as large as the
   parallel one, and that near Gkeyll's x boundaries it is set by
   Gkeyll's Poisson boundary condition. W5 reports both flux parts.

### Choices made in the plan (not open unless you say so)

- **Elements on any face, in a third frame.** Besides "toroidal" (z is
  the angle) and "Cartesian", an element can be "curvilinear": its
  normal is kept in cylindrical components (n_R, n_φ, n_Z), and the
  toroidal angle at a point on it is interpolated from its corners'
  angles in the face's two computational coordinates. That is what
  `element_normal`, `sample_birth`, `rebirth` and `Sheath::field_at`
  use in place of `pos[2]`. A single Cartesian normal per element would
  be simpler, but on a tilted plate its error would tilt the sheath
  field toward b by more than b's own small angle to the wall.
- **The Gkeyll reader builds the face geometry.** For each wall face it
  evaluates the node splines on Flan's face grid: corner positions and
  angles, the normal into the plasma from $\nabla$(face coordinate), the
  area from $J|\nabla c|$, and $\mathbf{b}\cdot\mathbf{n}$. It stores
  them on the Background as a plain list of face cells, which
  `Surface::find_wall_faces` turns into elements. Sputtering stays free
  of Gkeyll code.
- **Vectors at the cell are turned to the element.** Where the source
  dots b, u or E from the plasma cell with an element's normal, they are
  turned about Z to the element's angle first (with
  `Background::get_tor_angle`). On SOLEDGE3X and HERMES the turn is
  about zero, so their results don't change.

## Steps

### W0: investigate

Done 2026-12-08: see above.

### W1: the option

Per decision 1: the `"wall"` bound type (options.cpp,
`face_from_bound_type`), the geometric check, input-options.md. Face
code only; with nothing else done a `"wall"` face absorbs as an
absorbing face does, counted as hitting the wall.

Done 2026-12-08:

- `"wall"` is a value of all six face `*bound_type` options (control
  integer 4), turned into `Zones::face_wall`. The bound types reach the
  GPU as face codes in the zones, so `OptionsDevice` didn't change, and
  `save_results` saves the strings as they are.
- `Background::field_line_crossing` gives the smallest and largest
  $|\mathbf{b}\cdot\mathbf{n}|$ over each face's cells, from B and the
  reciprocal basis at the same points (no turn needed).
  `Background::check_wall_faces`, run for Gkeyll backgrounds after the
  summary, stops the run on a `"wall"` face the field runs along, prints
  the walls with the range of angles between B and them, and notes
  absorbing faces that field lines end on.
- The slab stops on a `"wall"` bound type, pointing to `slab_wall`.
- Tests: `WallBoundType.*` (the option, the crossing on the slab at
  three field angles against cos a and sin a, the check) and a case in
  `SlabWall.Checks`; `face_from_bound_type(4)` in `ZonesCPU`. ctest CPU
  (36) and GPU (58, without MPI) pass; reg_drifts 42/42, CPU and GPU.
- On the test run, both z ends as walls are accepted and an x face as a
  wall stops the run; impurities absorbed there count as wall hits on
  the CPU and the GPU.

### W2: face geometry and the element builder

- `GkylGeometry`: the face geometry from the node splines.
- `SurfaceElement`, `ElementsView`, `build_flat`: the curvilinear frame
  (n_φ, corner angles, the face axis), and z faces in
  `find_wall_faces`.
- Unit tests in `tests/test_gkyl_geometry_cpu.cpp` style on the analytic
  torus and helix geometries, with straight and tilted end plates:
  normals, areas (summed against the analytic strip),
  $\mathbf{b}\cdot\mathbf{n}$, corner angles across the y period.

Done 2026-12-08:

- `Background::WallFace` (`include/wall_face.h`): a wall face of a
  curvilinear zone, cell by cell (corners, centres, normal in
  cylindrical components, area, b . n). Stored on the Background and
  broadcast with it.
- `GkylGeometry::face_geometry` evaluates the node splines on a face:
  normal $\pm\nabla c/|\nabla c|$, area $|J||\nabla c|\Delta a_1
  \Delta a_2$, b . n from $\mathbf{e}_z$. The Gkeyll reader builds one
  per `"wall"` face, with the field's direction along $\mathbf{e}_z$.
- b . n from the flux along the field lines
  (`flux_tube_constant`, `flux_tube_b_n`). Found while checking the
  test run against its equilibrium file: b . n from $\mathbf{e}_z$ at
  the face (the splines' end derivative over long end cells) was off by
  a few to tens of percent at the plates, and Gkeyll's own `bcart` there
  is worse; the flux-tube value agrees with the equilibrium to well
  under a percent in the median and a few percent at worst. Numbers in
  the scratch directory.
- `SurfaceElement` gained `curvilinear`, `n_phi`, `phi_mid`,
  `corner_phi` and `b_n`; `normal_xyz` turns a normal with a toroidal
  part. `Surface::find_curvilinear_faces` makes the elements. The
  output saves the new fields.
- `check_wall_faces` reports the angles on the faces themselves.
- `ElementsView` and `build_flat` are left for W3, with the per-particle
  code that reads them.
- Until W3 and W4, a run that would sputter or put the sheath on a
  Gkeyll wall stops with a message (`flan.cpp`), and `has_surfaces`
  still says no for Gkeyll.
- Tests (`test_gkyl_geometry_cpu.cpp`): `FaceGeometryTiltedPlate` (all
  six faces of a tilted, sheared plate geometry, exact),
  `FaceGeometryTorusEnds`, `FluxTubeBn` (coarse torus, |B| with
  $\nabla\cdot\mathbf{B} = 0$), `SurfaceFromWallFaces`,
  `CurvilinearNormalTurns`. ctest CPU (36) and GPU (58) pass.

### W3: per-particle code, CPU and GPU together

In `sputtering_hd.h` and `sheath_hd.h`: the angle at a point on an
element, births on any face (inset along the face's axis), deposition
keys on any face with the y wrap, `rebirth`, `Sheath::field_at`. The
Sheath's per-element thickness along the normal for z faces. Device
copies of the new arrays. Tests: the existing `*_cpu` and `*_cuda`
sputtering and sheath tests unchanged, plus a z-face case each. The
regression suite (slab wall cases, drifts) and a SOLEDGE3X/HERMES
unchanged-default check.

Done 2026-12-08:

- `include/wall_element_hd.h`: `ElementsView` (moved from
  `sputtering_hd.h`, with the curvilinear fields) and `element_normal`
  at a point, read by both the sputtering and the sheath code. On a
  curvilinear zone the normal is turned to the angle the push gives the
  point (`element_angle`), not the face's own angle: the push turns the
  background's vectors to that angle, so the velocity, the field and the
  normal stay in one frame. Each element keeps the push's angle at the
  3 x 3 cell centers about it. Near a z face the push holds the angle at
  the end cells' centers; on the test run that is about 0.75 rad from the
  face's angle, which only matters for a normal with an R or phi part.
- `SurfaceElement::normal_at_cell`: the normal at the plasma cell's
  angle, for the source's and the sheath's dot products with the cell's
  vectors (this was the "vectors turned" item of W4).
- Births, `rebirth` and the deposition keys work on any face axis; the
  cell bounds carry z. Landings wrap y as well as z where the zone is
  periodic, and so does the boundary check before self-sputtering (CPU
  and GPU).
- The sheath: extent across z faces, and the thickness along the normal
  in 3D on curvilinear zones; `SheathView` carries an `ElementsView`.
  `Sputtering::elements_to_gpu` is shared by all the device copies.
- Tests: `tests/zwall_cases.h`, a slab whose z ends are curvilinear
  walls, with a toroidal angle at its points and normals that can be
  tilted. CPU: `ZWall.Surface`, `ZWall.ElementNormal` (against the push's
  own interpolation), `ZWallBirths`, `ZWall.Deposition` (with the y
  wrap), `ZWallRebirth`, `SheathField.CurvilinearZFaces`. GPU against
  CPU: births, deposition, self-sputtering with reflection, and the
  sheath push. ctest CPU 36/36, GPU 58/58.
- Unchanged elsewhere: on the HERMES and SOLEDGE3X test backgrounds the
  births, landings, rebirths and tallies are bit-identical to W2's;
  sheath fields agree to the last bit or so (the product is formed in a
  different order). Regression: drifts (42/42), sheath angles and
  impacts, prompt redeposition, self-sputtering, reflection and
  impurity projectiles, CPU and GPU variants, all pass.

### W4: the plasma at the targets

The vectors from the plasma cell are turned already (W3,
`normal_at_cell`). Remove the guard in `flan.cpp` and let
`has_surfaces` say yes for Gkeyll walls. Open (for the user): whether the source's b . n on a Gkeyll
element is the element's own (`SurfaceElement::b_n`, on the face, from
the flux tube) or the plasma cell's b dotted with the normal, as on the
other backgrounds. The cell's b is a quarter of a Gkeyll cell up the
field line, where the angle to the plate differs by tens of percent on
the test run. Check in Gkeyll's source whether its z-boundary flux includes
E × B (for the docs). Console output: the surface summary and the
source summary for Gkeyll targets through `Output`.

Done 2026-12-08:

- b . n on a curvilinear element is the element's own, on the face
  (`SurfaceElement::b_n`, from the flux along the field line), in the
  source's flux and the sheath's theta. Decided with the user: the end
  cell's center can be far up the field line from the plate where the
  angle is different; with finer Gkeyll grids the cell's b . n would do,
  but this doesn't wait for them. The rest of the plasma (n, T, the
  flow, E) is still the end cell's.
- `has_surfaces` says yes for Gkeyll walls, so the sheath model
  (default `"brooks"`) is on for them as on the other backgrounds; the
  guard in `flan.cpp` is gone.
- The Gkeyll reader now fills the cells' Cartesian centers (X, Y, Z)
  from the node geometry's R, Z and phi. They were left empty, which
  nothing read before the sheath ran on Gkeyll.
- Gkeyll's z-boundary flux: the phase-space flux through a z surface in
  its gyrokinetic solver has, besides the v_par B^3/B and curvature
  parts, a term from b x grad H . grad z / (q B), with the x and y
  derivatives of H (which holds q phi and mu B). So its flux through the
  ends includes the E x B and grad B drifts across them, which fits
  `parallel_exb` as the default.
- Console output: the existing "Wall" and "Sputtered source" sections
  read well for Gkeyll targets (surface, sheath drop, B angle from the
  normal, ions, impacts, yield, source).
- Test: `ZWallElementBn` (halving the faces' b . n halves the parallel
  flux and moves theta). ctest CPU 36/36, GPU 58/58.
- Real case, both z ends walls, defaults otherwise: runs on CPU and GPU
  with matching results (numbers in the scratch notes). Sampling the
  sheath impacts takes most of the CPU run (B meets the plates at under
  a degree, so the test ions travel far through the magnetic presheath);
  W5 should time it and compare with `sput_impact_opt = "formula"`.

### W5: the real case

Before (absorbing z faces) and after (`"wall"`), CPU and GPU: compare
the deposition on each target with the impurity flux Flan reports at the
faces, and the sputtered source with flux × yield × area from the
moments (the W0 scripts give the fluxes independently). Self-sputtering
and reflection on, then a projectile case. The offline comparison of
decision 3, and the parallel and E × B flux parts of decision 4. Numbers in the scratch
directory.

Done 2026-12-08 (GPU runs unless noted, 2,000 W unless noted; scripts
and numbers in the scratch directory):

- **The ion flux.** Flan's parallel flux on each element against one
  worked out apart from Flan (n_e and u_par from the DG moments at
  Flan's end points, |b . n| as the sine of B's angle to the plate from
  the geqdsk): median ratio 1.001 and 1.003 on the two targets, totals
  within 0.2% and 1.5%. The flux-tube b . n agrees with the geqdsk angle
  within 3%. Elements where the flow leaves the plate get no parallel
  flux, as they should.
- **Before and after.** The same W start, z ends absorbing and then
  `"wall"`, no sputtered source, 10,000 W: 6,073 and 5,985 end on the z
  faces, within the noise (GPU runs aren't bitwise repeatable: the same
  input gave 1,192 and 1,184 of 2,000). Run times are the same; with
  blocking kernel launches every stage takes the same time.
- **Flux parts (decision 4).** With `"parallel_exb"` 1.18e21 ions/s
  reach the plates and the source is 2.86e17 atoms/s; with `"parallel"`
  7.8e20 and 1.54e17. The E x B part of each element's flux is large and
  changes sign across the plate: summed over a target it is negative,
  but since an element's flux is max(0, parallel + E x B), it adds
  where it points in and is cut off where it points out. It shifts the
  source toward the inner target (four times the outer's), where it
  falls on elements with high impact energies.
- **Impact energies (decision 3).** With the run's fluxes held fixed and
  the D on W table: test ions through the Brooks sheath (the default)
  give 2.86e17 atoms/s at a flux-weighted mean of 190 and 250 eV on the
  two targets; Flan's formula 1.97e17 (152, 195 eV; the run with
  `sput_impact_opt = "formula"` gave 2.03e17); Gkeyll's own energy at the
  face (e phi + m u_par^2 / 2 + T_par / 2 + T_perp, 135 and 141 eV) gives
  nothing without a spread, since that's under the threshold, and about
  2.5e16 with a Gamma(2) thermal spread: a tenth of Flan's. Near the
  threshold the source depends strongly on the energy model.
- **Self-sputtering and reflection** on: 1.35e16 atoms/s self-sputtered
  (0.047 of the D source), reflection 1.1e15, chains to generation 3.
  **C at 2% of n_e, coronal**: 2.84e18 atoms/s, 91% of the source, mean
  charge 4.0.
- **Time.** The test ions through the sheath take most of a CPU run
  (8.7 of 9 minutes here: B meets the plates at under a degree); on the
  GPU 1.5 minutes, and with `"formula"` 7 s.

### W6: docs and wrap-up

input-options.md, the Gkeyll files section of running/running-flan.md,
physics/sputtering.md (targets on a Gkeyll background, the drop and
energies), code-structure.md (the curvilinear frame in "Code shared by
the CPU and GPU"). Roadmap and memory updated; this page removed.
