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
