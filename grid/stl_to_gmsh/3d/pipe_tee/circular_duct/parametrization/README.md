# Circular T-junction intersecting-cylinder wall series

This experiment belongs to **STL Surface Reparameterization & Remeshing**. It
compares Gmsh surface-reparameterization strategies on analytically generated
wall-only STL files. It does not modify the production Manual STL route or the
Mesh-to-CFD Validation workflow.

## Two geometry baselines — do not conflate them

The series deliberately keeps the historical reference geometry separate from
the current pipe-tee geometry.

### Historical known-good reference

This uses the preserved `generate_circular_tee_reference.py` generator and
the geometry and parameter set from the original passing `18e4e95`
reparametrization experiment:

- equal main and branch radii: 0.5 m;
- main half-length: 2.0 m;
- branch length from the main axis: 2.5 m;
- source STL maximum edge length: 0.12 m;
- target wall mesh size: 0.03 m;
- method: Gmsh `classifySurfaces(..., forReparametrization=True)`,
  `createGeometry()`, then 2-D remeshing.

It is retained as a separate, directly runnable historical reference. Its
settings are fixed in the GUI entry so that a user can reproduce the reference
without accidentally changing its geometry or mesh scales.

### Current unequal-radius geometry

The current circular-duct T-junction uses:

- main cylinder axis: +X; radius: 10 mm; half-length: 30 mm;
- branch cylinder axis: +Z; radius: 8 mm; length from the main axis: 40 mm;
- source STL maximum edge length: 1.5 mm by default;
- target wall mesh size: 0.75 mm by default;
- exactly three open port boundary loops on the wall-only source STL.

The current geometry has its own protected baseline using the same forced
parametrizable-patches method. The historical 0.5/0.5 reference is not used as
a geometric substitute for the 10/8 mm production-like geometry.

### OECD/NEA–Vattenfall engineering-scale wall study

The engineering-scale study uses the OECD/NEA–Vattenfall pipe dimensions but
intentionally does **not** reproduce that case's original SDF / Marching
Tetrahedra surface generator. It loads the same
`generate_circular_tee_manual.py` analytic parametric generator used by the
10/8 mm study and changes only its geometry constants:

- main radius: 70 mm; main half-length: 1220 mm;
- branch radius: 50 mm; branch length from the main axis: 693 mm;
- main axis: +X; branch axis: +Z;
- only the exposed cylindrical wall is exported to the remeshing input STL;
  all three terminal end caps are excluded;
- the wall remains open at the two main-pipe ends and the branch end, giving
  exactly three closed boundary loops.

The GUI provides three independent source/target density studies:

| Study | Source maximum edge | Gmsh target wall size |
|---|---:|---:|
| Coarse | 30 mm | 15 mm |
| Baseline | 20 mm | 10 mm |
| Fine | 15 mm | 7.5 mm |

All three Gmsh methods receive the same analytically generated source wall for
each density. Results are stored under
`.oneflow/mesh-generation/surface-remeshing/oecd_nea_vattenfall_circular_tee_wall/`
so they cannot overwrite the 10/8 mm or historical study outputs. The
Unlike the closed-shell production generator, wall-only mode skips construction of all three terminal caps entirely, rather than generating cap triangles and discarding them afterward.

The original 10/5 mm coarse setting was too dense for the 2.44 m main-pipe length: the analytic generator subdivides each direction to keep triangle edges below the requested maximum, so a 10 mm maximum creates several hundred axial intervals. The revised 30/15, 20/10 and 15/7.5 mm levels retain the same 2:1 source-to-target ratio while making the coarse input substantially smaller. Actual triangle counts and elapsed times are recorded per run and should guide further density calibration.

engineering-scale study is a wall-surface research fixture; it does not alter
the OECD/NEA–Vattenfall Mesh-to-CFD Validation route.

## Protected baseline correctness contract

The protected route is `force_parametrizable_patches`. It is not considered
correct merely because Gmsh writes a mesh. Its regression contract requires:

- at least two parametrizable surface patches;
- more remeshed triangles than source wall triangles;
- positive minimum triangle quality;
- detected nodes on the analytic cylinder-intersection curve;
- one connected wall with exactly three closed port-boundary loops;
- no non-manifold edges or duplicate triangles.

The historical equal-radius baseline and current 10/8 mm baseline are both
individually selectable. Candidate methods cannot overwrite either baseline's
output directory or weaken its acceptance checks.

## Candidate methods on the current geometry

1. **`classifier_default`** — Gmsh `classifySurfaces` with
   `forReparametrization=False`.
2. **`make_simply_connected_topology`** — Gmsh
   `createTopology(makeSimplyConnected=True, exportDiscrete=True)`, then
   `createGeometry()` and 2-D remeshing.

These are experiments, not pre-approved replacements. Each route writes its
own STL and MSH 4.1 output, and receives the same wall-topology audit. A
candidate's PASS/FAIL result is recorded independently of the protected
baseline result.

## Run from the command line

Run the historical known-good reference with its original geometry and scales:

~~~bash
python grid/stl_to_gmsh/3d/pipe_tee/circular_duct/parametrization/compare_cylinder_intersection.py \
  --output-directory "$HOME/.oneflow/mesh-generation/circular-tee-remeshing/historical-baseline" \
  --geometry-variant historical_equal_radius \
  --routes force_parametrizable_patches
~~~

Run the current 10/8 mm baseline:

~~~bash
python grid/stl_to_gmsh/3d/pipe_tee/circular_duct/parametrization/compare_cylinder_intersection.py \
  --output-directory "$HOME/.oneflow/mesh-generation/circular-tee-remeshing/current-baseline" \
  --geometry-variant current_unequal_radius \
  --routes force_parametrizable_patches
~~~

Compare all current-geometry methods on identical source STL inputs:

~~~bash
python grid/stl_to_gmsh/3d/pipe_tee/circular_duct/parametrization/compare_cylinder_intersection.py \
  --output-directory "$HOME/.oneflow/mesh-generation/circular-tee-remeshing/current-comparison" \
  --geometry-variant current_unequal_radius \
  --source-edge-lengths 1.5 \
  --target-mesh-size 0.75 \
  --routes force_parametrizable_patches classifier_default make_simply_connected_topology
~~~

For the historical variant, the default source and target sizes are 0.12 m
and 0.03 m. For the current variant, they are 1.5 mm and 0.75 mm. Explicit
`--source-edge-lengths` and `--target-mesh-size` values override these defaults.
Change one parameter at a time for controlled parameter sweeps.

## Run from the GUI

Open **Mesh Generation → STL Surface Reparameterization & Remeshing**. The
**Circular T-junction intersecting-cylinder wall series** contains:

- **Known-good historical baseline — equal-radius 0.5 / 0.5** (selected by
  default, with the original reference parameters fixed);
- **Current geometry baseline — 10 / 8 mm**;
- **Candidate — default surface classifier (10 / 8 mm)**;
- **Candidate — simply-connected topology (10 / 8 mm)**;
- **Compare all current-geometry methods**.

The current geometry's source STL maximum edge length and target mesh size are
editable in the dialog. Each selected item runs independently and writes to a
stable, method-specific output directory. Selecting **Compare all** suppresses
separate duplicate runs of the other current-series checkboxes.

## Evidence and interpretation

Each route report records the source STL, geometry variant, method parameters,
Gmsh log, triangle count, surface-patch count, edge-length distribution and
coefficient of variation (CV), triangle quality, analytic wall residuals,
analytic intersection-curve residuals and wall topology. The same STL
statistics reader is used before and after remeshing for every method. The comparison writes both
`comparison.report.json` and a human-readable `comparison.summary.md` table.

Do not rank methods by triangle count alone. Compare edge-length uniformity,
triangle quality, analytic geometry residuals, boundary-loop preservation,
manifold topology and repeatability. A finer mesh is not automatically a
better mesh. No current-geometry candidate should replace its protected
baseline until its correctness contract passes consistently in the dedicated
Gmsh test.
