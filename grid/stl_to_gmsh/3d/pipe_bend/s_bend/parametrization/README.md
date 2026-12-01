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


## Experiment implementation

The isolated runner is `compare_parametrization.py`. It invokes both routes with
the same STL, unified region manifest, fixed mesh size and Gmsh executable:

- `whole_wall`: existing region-aware `CreateTopology;` / `CreateGeometry;`
  path with `region_surface_topology="reparametrize"`;
- `gmsh_wall_patches`: `run_gmsh_patch_experiment.py`, which calls the Gmsh
  Python API classifier and creates the volume from the classified surfaces.

Example (keep generated files outside the source tree):

```bash
python grid/stl_to_gmsh/3d/pipe_bend/s_bend/geometry/python/generate_s_bend.py \
  --output "$HOME/.oneflow/mesh-validation/pipe_bend/s_bend/parametrization/input/s_bend.stl"

python grid/stl_to_gmsh/3d/pipe_bend/s_bend/parametrization/compare_parametrization.py \
  --stl "$HOME/.oneflow/mesh-validation/pipe_bend/s_bend/parametrization/input/s_bend.stl" \
  --region-manifest "$HOME/.oneflow/mesh-validation/pipe_bend/s_bend/parametrization/input/region_manifest_unified.json" \
  --output-directory "$HOME/.oneflow/mesh-validation/pipe_bend/s_bend/parametrization/comparison" \
  --gmsh gmsh --mesh-size 0.30 --timeout-seconds 120 --mode compare
```

The comparison writes independent GEO/MSH/report artifacts for both routes and
a `comparison.report.json`. A failed whole-wall route is retained as evidence
and does not prevent the classified-patch route from running. The command exits
successfully only when the classified-patch route passes.

The Python API experiment uses the unified manifest's triangle indices. It
matches every Gmsh classified TRI_3 element to one source STL triangle using
orientation-independent vertex-coordinate keys, then assigns each classified
surface entity to one semantic region. It fails closed on duplicate source
triangles, missing or repeated provenance, mixed-region entities, empty
regions, non-TRI_3 surface elements, missing tetrahedra, invalid tetrahedral
boundary coverage, or missing/empty Physical Groups. The Gmsh worker runs in a
separate process so the configured timeout also bounds Python API calls.


## Adaptive whole-region-first comparison policy

The comparison utility also retains an **adaptive whole-region-first**
mode for studying the two approaches independently. This is a comparison
mode only; the production S-bend Generic Circular Cut route does not use it.
Production Generic Circular Cut always runs Gmsh's classified-patch
parametrization so Wall, Inflow and Outflow are independently represented.

```bash
python grid/stl_to_gmsh/3d/pipe_bend/s_bend/parametrization/compare_parametrization.py \
  --stl "$HOME/.oneflow/mesh-validation/pipe_bend/s_bend/parametrization/input/s_bend.stl" \
  --region-manifest "$HOME/.oneflow/mesh-validation/pipe_bend/s_bend/parametrization/input/region_manifest_unified.json" \
  --output-directory "$HOME/.oneflow/mesh-validation/pipe_bend/s_bend/parametrization/adaptive" \
  --gmsh gmsh --mesh-size 0.30 --timeout-seconds 120 --mode adaptive
```

The adaptive runner first invokes the existing region-aware
`CreateTopology;` / `CreateGeometry;` route. If it passes the existing mesh
and Physical Group checks, that MSH is selected and the explicit
`ClassifySurfaces(..., forReparametrization=True)` route is not run. This
preserves the simpler successful route and avoids gratuitous classifier-driven
patching.

Fallback is deliberately narrow: it is attempted only when the Gmsh stage
fails and its captured diagnostics contain a recognized parametrization /
geometry-creation failure. Input validation, region-manifest errors, generic
3-D meshing failures, missing tetrahedra, and Physical Group failures do not
trigger fallback. This prevents a second route from hiding unrelated defects.
The recognized diagnostic phrases are centralized in
`_is_parametrization_failure()`; extend that list only when a real Gmsh log
demonstrates another parametrization-specific failure signature.

The adaptive result is written to `adaptive.report.json`. It records every
attempt, its report and mesh path, the selected route, and why fallback was or
was not attempted. The explicit default `--mode compare` remains available
for research: it runs both methods regardless of the first result and writes
`comparison.report.json`. Thus comparison evidence and production selection
remain separate concepts.

For the current S-bend, the whole-region route passed on both tested platforms.
Accordingly, the expected adaptive decision for this geometry is to select
`whole_wall_reparametrization` and not invoke the classifier. The classified
patch route remains an independently tested comparison/fallback capability;
its downstream CFD smoke result must be reported separately and must not be
assumed from the adaptive selection alone.

## Initial Gmsh 4.15.2 comparison result

The bounded integration comparison passed on both Ubuntu and Windows with the
same generated S-bend shell and fixed target size (h=0.30). Gmsh's
`forReparametrization=True` route produced exactly four classified surfaces:

| Semantic region | Classified patch entities |
| --- | ---: |
| Wall | 2 |
| Inflow | 1 |
| Outflow | 1 |

This confirms the intended topology for this S-bend: the inlet and outlet each
remain one parameterizable patch, while Gmsh splits the continuous Wall into
two parameterizable patches. All 7,008 source triangles were mapped exactly
once to the classified entities. Both routes passed MSH4 tetrahedral topology
and non-empty Physical Group validation on both operating systems.

| Platform / route | Nodes | Surface triangles | Tetrahedra | Minimum mean-ratio quality | Mean quality |
| --- | ---: | ---: | ---: | ---: | ---: |
| Ubuntu — whole-wall | 729 | 1,268 | 2,211 | 0.1776 | 0.7359 |
| Ubuntu — Gmsh wall patches | 772 | 1,346 | 2,360 | 0.2802 | 0.7307 |
| Windows — whole-wall | 746 | 1,306 | 2,254 | 0.0631 | 0.7292 |
| Windows — Gmsh wall patches | 776 | 1,344 | 2,380 | 0.1514 | 0.7271 |

No degenerate tetrahedra were reported in these four meshes. Mesh counts and
quality statistics vary across platforms and are observations, not equality
requirements or newly imposed quality thresholds.

The source STL signed volume for this generated geometry was approximately
8.7992. The tetrahedral mesh volumes in this comparison were approximately
8.4844–8.5250 (about 3.1–3.6% lower). This difference is recorded for
follow-up geometry/CFD observation; it is not hidden by the successful
topology checks and no new pass/fail volume tolerance is introduced here.

The comparison itself is now a cross-platform Gmsh integration test. The
optional extended Linux and Windows workflow-dispatch validation also runs
the classified-patch MSH through the existing-mesh handoff, CGNS conversion,
OneFLOW ingestion and two-step CFD smoke. That downstream CFD run has not yet
been executed as part of this initial comparison result.
