# S-bend: Gmsh-native wall parametrization comparison

## Purpose

Compare two Gmsh-native ways of parametrizing the S-bend boundary. Do not implement a OneFLOW surface parametrization or patch-splitting algorithm.

Both routes use the same closed S-bend STL, the same named source-region manifest (wall, inflow, outflow), the same fixed mesh size, and the same Gmsh version/options.

## Route A: whole-wall parametrization (comparison)

Use the existing region-aware STL path with the wall supplied as one semantic region. Apply the current Gmsh discrete-topology/geometry creation path (CreateTopology; CreateGeometry) and attempt volume meshing.

This is a comparison experiment, not a required-success route. Preserve the generated GEO/MSH, Gmsh log and stage report when it fails. Do not make this route a CI success gate.

## Route B: Gmsh-classified, parametrizable wall patches (required route)

Use Gmsh's own surface classifier with its parametrization-oriented option:

```geo
ClassifySurfaces{angle * Pi / 180, 1, 1, curveAngle * Pi / 180};
CreateGeometry;
```

The third argument (forReparametrization = 1) asks Gmsh to split the classified surface mesh into patches that can be parametrized with a single map. Use the same fixed mesh size as Route A.

Important API constraint: ClassifySurfaces classifies the current surface mesh as a whole; it does not accept a list of selected surface entities or a Physical Group filter. Therefore, do not assume it can be applied to only the Wall entity while leaving Inflow and Outflow untouched.

The implementation must preserve the semantic boundary labels from the existing region manifest. The safe experiment is to classify the closed surface with Gmsh, then associate each resulting discrete surface with its source triangles/region using the original triangle provenance. Assign every resulting surface entity to exactly one of wall, inflow, or outflow. Reject ambiguous/mixed-region entities instead of guessing. The expected S-bend outcome is multiple parametrizable Wall patches and correctly retained Inflow and Outflow groups.

This mapping is bookkeeping only: all geometric classification and parametrizable patch generation must remain Gmsh functionality. OneFLOW must not implement its own curvature segmentation, patch construction or surface parameter mapping.

## Required checks for Route B

1. Gmsh classification and CreateGeometry complete successfully.
2. Wall is represented by one or more discrete surface entities; record the number of Wall patches.
3. Every classified surface is assigned to exactly one source region.
4. Inflow, Outflow and Wall are non-empty and mutually disjoint.
5. Their triangle provenance covers the original closed STL exactly once.
6. The resulting surfaces form a closed Surface Loop and a valid Volume.
7. Gmsh generates non-empty boundary triangles and tetrahedra.
8. Physical Groups are exactly wall, inflow, outflow, and fluid_domain, all non-empty.
9. Existing mesh topology, exterior-face coverage and fluid-domain checks pass; then run the existing CGNS, OneFLOW and CFD smoke handoff.

Route B is the required-success route and enters CI only after the complete test passes. Route A remains a non-blocking experiment.

## Comparison report

Record for both routes:

- Gmsh version and complete command/options;
- source STL and region-manifest SHA-256 values;
- classification angle, curve angle and forReparametrization setting;
- number of resulting discrete surfaces, including Wall patch count;
- parameterization/classification and meshing status with failure stage;
- node, surface-triangle and tetrahedron counts;
- Physical Group counts and topology-validation results;
- elapsed time and Gmsh stdout/stderr.

Do not require bitwise-identical meshes or equal element counts. Both runs use the same fixed target mesh size; this stage does not introduce adaptive sizing, curvature-based size fields or local mesh-size controls.

## References

- Gmsh 4.15.2 manual, ClassifySurfaces, CreateGeometry, and tutorial t13: https://gmsh.info/doc/texinfo/gmsh.html
- Gmsh Python tutorial t13.py: demonstrates gmsh.model.mesh.classifySurfaces(angle, boundary, forceParametrizablePatches, curveAngle), followed by createGeometry() and volume meshing.
