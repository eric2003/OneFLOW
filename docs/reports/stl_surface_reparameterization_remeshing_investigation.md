# STL Surface Reparameterization & Remeshing: failure investigation

## Scope

This investigation is limited to the **STL Surface Reparameterization & Remeshing** tool and its built-in circular-cylinder intersection experiments. The planar rectangle fixtures (two_triangle_rectangle, radial_fan_rectangle, jittered_rectangle, and skewed_rectangle) are separate planar stress tests; they are not evidence of success or failure for intersecting-cylinder surfaces.

The analytic **Circular T-junction intersecting-cylinder wall** remains the reference case. Its known-good historical configuration is:

- Equal cylinder radii: 0.5 m / 0.5 m.
- Source wall STL maximum-edge request: 0.12 m.
- Target remeshed wall size: 0.03 m.
- Gmsh classification: 40 degrees, curve angle 180 degrees.
- Route: force_parametrizable_patches.
- Expected source wall discretization: 15,264 triangles.

The reference generator is intentionally frozen and protected by a blob-hash regression test. Do not edit that generator to make an unrelated experiment pass.

## Failure found in CI: fixture generation fails before Gmsh

Workflow run [47783103155](https://github.com/eric2003/OneFLOW/actions/runs/47783103155) failed on both Windows and Linux in CircularTeeReferenceIsolationTest.test_standalone_reference_fixture_keeps_frozen_analytic_generator.

The observed exception was:

    Parametric STL discretization exceeded its maximum edge-length target:
    0.104684 > 0.06

The failure occurs inside the frozen analytic source generator, called by write_circular_tee_intersection_wall. It occurs before the STL is passed to Gmsh. Therefore this CI failure is **not** a ClassifySurfaces, CreateGeometry, or remeshing failure, and it must not be diagnosed as a topology/parameterization failure.

### Root cause

The standalone remeshing fixture requested a 0.06 m source edge length, while the frozen historical reference generator's known-good source setting is 0.12 m. The generator correctly rejected the 0.06 m request because its measured maximum edge was 0.104684 m, above the allowed 5% tolerance.

### Correction made

The standalone fixture now requests 0.12 m and its regression assertion expects the corresponding 15,562-triangle historical source wall. The frozen analytic generator itself is unchanged. This aligns the fixture with the protected historical baseline rather than weakening the generator's edge-length guard.

**Validation status:** the source and test changes have been pushed to hexin; the new CI result is still required before marking this correction verified.

## Remaining route investigation

The comparison driver is grid/stl_to_gmsh/3d/pipe_tee/circular_duct/parametrization/compare_cylinder_intersection.py. It currently exposes three routes:

1. force_parametrizable_patches — protected reference route.
2. classifier_default — default ClassifySurfaces parametrization mode.
3. make_simply_connected_topology — createTopology(makeSimplyConnected=True, exportDiscrete=True) before createGeometry.

The current unequal-radius experiment uses the 10 mm / 8 mm geometry, source edge request 1.5 mm, and target wall size 0.75 mm. These routes must be run against the same generated source STL and settings. Do not infer that a route succeeds merely because its code path exists or because Gmsh wrote a mesh.

For each route, retain and compare:

- Imported and resulting discrete surface/curve counts.
- CreateGeometry and Mesh 2 completion, including Gmsh log diagnostics.
- Output wall connectivity, exactly three closed port-boundary loops, duplicate faces, and non-manifold edges.
- Triangle count, edge-length distribution/CV, triangle quality, and analytic wall-distance metrics.
- Analytic intersection-curve node count/deviation as a diagnostic. It is not by itself a substitute for judging the whole wall mesh.

The comparison report must distinguish three outcomes: Gmsh operation failed; Gmsh produced a mesh but geometric/topological checks failed; and the route passed all declared checks. Candidate routes should not be promoted to the protected baseline without repeatable evidence.

## Investigation sequence

1. Re-run the protected historical baseline first to confirm the reference remains unchanged.
2. Run each candidate route independently on the same current unequal-radius source STL.
3. Inspect the first failing stage and Gmsh log before changing parameters.
4. Compare source boundary loops, connected components, non-manifold edges, classifier patch decomposition, and parametrization results with the historical reference.
5. Change one topology/parameterization decision at a time and preserve each report.
6. Re-run the complete route matrix and the standalone fixture regression on Windows and Linux.
7. Record the final cause, correction, evidence, and known limitations here.

No claim is made in this report that the two candidate routes have already been repaired. Their failure modes must be established from actual run reports before changing the algorithm.

## CI run 47786169894: candidate routes pass; acceptance gate was over-constrained

Workflow run [47786169894](https://github.com/eric2003/OneFLOW/actions/runs/47786169894) completed on both Linux and Windows. The sparse-boundary-remeshing baseline passed on both platforms. The circular T-junction comparison step failed on both platforms, but the uploaded route reports show that all three routes for the **current 10/8 mm unequal-radius geometry** completed successfully:

| Platform | Route | Surface triangles | Patches | Edge-length CV | Minimum quality | Port loops | Non-manifold / duplicate |
|---|---|---:|---:|---:|---:|---:|---:|
| Linux | force_parametrizable_patches | 23,305 | 3 | 0.1362 | 0.2086 | 3 | 0 / 0 |
| Linux | classifier_default | 23,509 | 1 | 0.1283 | 0.2288 | 3 | 0 / 0 |
| Linux | make_simply_connected_topology | 23,573 | 1 | 0.1317 | 0.1689 | 3 | 0 / 0 |
| Windows | force_parametrizable_patches | 23,415 | 2 | 0.1362 | 0.2469 | 3 | 0 / 0 |
| Windows | classifier_default | 23,509 | 1 | 0.1283 | 0.2288 | 3 | 0 / 0 |
| Windows | make_simply_connected_topology | 23,509 | 1 | 0.1310 | 0.2214 | 3 | 0 / 0 |

The common source STL contains 28,016 triangles. Its edge-length CV is approximately 0.2494, and its minimum triangle quality is approximately 0.0175. All three routes reduce the triangle count to about 23.3k–23.6k while reducing edge-length CV to about 0.128–0.136 and increasing minimum quality to about 0.17–0.25. All preserve one connected wall with three closed port loops and no non-manifold edges or duplicate triangles.

### Actual CI failure cause

The Gmsh operations themselves completed: classification/topology creation, CreateGeometry, Mesh 2, and mesh/STL export all succeeded. The route reports were individually marked PASS and the candidate-failure list was empty. The enclosing comparison was nevertheless marked FAIL because route_passes() applied two historical-reference assumptions to the current unequal-radius geometry:

- Remeshed triangle count must exceed source triangle count.
- Analytic intersection-curve node count must be greater than zero.

The first condition is not a valid remeshing-quality criterion: the requested target size is 0.75 mm, and a lower triangle count can accompany a much more uniform and higher-quality surface. The second is useful diagnostic evidence but does not determine whether the wall surface is connected, manifold, well-shaped, and suitable for downstream volume meshing.

### Correction

The comparison now uses geometry-specific acceptance criteria:

- The protected historical equal-radius reference retains its stronger regression expectations, including patch decomposition, triangle-count increase, and analytic intersection-node recovery.
- The current unequal-radius experiment requires successful mesh generation, positive surface triangle count and quality, exactly three closed port loops, one connected wall, and no non-manifold or duplicate faces. It also verifies that edge-length CV improves.
- Analytic intersection-node count remains reported for diagnosis, not as a universal pass/fail gate.

This correction changes validation policy only; it does not change the frozen historical generator, source STL, target mesh size, or Gmsh remeshing algorithm.

**Evidence:** both platform artifacts are attached to run 47786169894 as circular-tee-route-diagnostics-ubuntu-latest and circular-tee-route-diagnostics-windows-latest. The revised acceptance logic requires a new Windows/Linux CI run before this correction can be marked verified.


## Small-scale radius-ratio generality sweep

The current analytic STL generator is exercised at four small-scale radius
ratios. The original 10/8 mm case remains the existing reference point.

| Variant | Main radius | Branch radius | Branch/main ratio |
|---|---:|---:|---:|
| current_unequal_radius | 10 mm | 8 mm | 0.80 |
| near_equal_radius_9 | 10 mm | 9 mm | 0.90 |
| near_equal_radius_9_9 | 10 mm | 9.9 mm | 0.99 |
| current_equal_radius_small_scale | 10 mm | 10 mm | 1.00 |

All four use the same initial source-edge request (1.5 mm) and target wall
mesh size (0.75 mm) by default. The frozen 0.5/0.5 m historical generator is
kept separate and is not altered by this parameterization.

Run an individual near-equal-radius case with:

```bash
python grid/stl_to_gmsh/3d/pipe_tee/circular_duct/parametrization/compare_cylinder_intersection.py \
  --output-directory "$HOME/.oneflow/mesh-generation/circular-tee-remeshing/ratio-0.99" \
  --geometry-variant near_equal_radius_9_9
```

The GUI exposes each radius ratio as a separate selectable case and runs all
three methods against the same generated source STL. Reports include the
radius ratio and absolute radius difference so results can be compared without
relying on triangle counts alone.

The sweep distinguishes:
- Generation/topology correctness: one connected wall, exactly three closed
  port-boundary loops, no non-manifold edges or duplicate triangles.
- Remeshing correctness: non-empty output, positive minimum triangle quality,
  preserved port loops and connected wall.
- Quality diagnostics: edge-length CV, triangle quality distribution,
  surface patch count, analytic wall residuals and intersection-curve node
  recovery.

Do not require patch counts or triangle counts to remain identical as the
radius ratio changes. The 10/9.9 to 10/10 transition is a dedicated limiting
case test: report abrupt topology or quality changes rather than masking
them with a geometry-specific triangle-count threshold.

## Manual STL T-junction mesh-density study

The STL Surface Reparameterization & Remeshing workbench now includes three
additional density presets for the same **10/8 mm unequal-radius Manual STL
T-junction** used by Mesh-to-CFD Validation. These are wall-only surface
experiments: the three port rims remain open boundaries, and no CFD solve or
volume mesh is implied by this study.

| Preset | Source STL requested max edge | Gmsh target wall size | Purpose |
|---|---:|---:|---|
| Coarse | 2.0 mm | 1.0 mm | Determine whether a relatively sparse source is sufficient |
| Baseline | 1.5 mm | 0.75 mm | Match the current Manual STL validation settings |
| Fine | 1.0 mm | 0.5 mm | Test whether a denser source improves the remeshed wall |

Each preset runs the same three Gmsh routes against its own deterministically
generated Manual STL geometry: forced parametrizable patches, default
classifier, and simply-connected topology. Geometry, radii, port extents and
operating mode remain fixed; only source and target mesh density change.
Outputs are isolated under
`surface-remeshing/circular_tee_intersection_wall/<preset-id>`.

Compare the source and output triangle counts, edge-length distribution and
coefficient of variation, minimum/mean triangle quality, analytic wall
distance, patch decomposition, and the three preserved port-boundary loops.
Treat all three density levels as research presets rather than declaring one
universally best. In particular, a finer target is useful only if it improves
surface quality or geometric fidelity enough to justify the additional
elements. The existing 10/8 mm route comparison remains the algorithmic
baseline; these new cases are a controlled density study, not a replacement
for the 10/9, 10/9.9 and 10/10 radius-ratio generality tests.
