# Pipe-Tee Cross-Over Investigation Memo

**Status:** Investigation design and source-code inspection; root cause not yet established.  
**Branch inspected:** `hexin`  
**Inspected HEAD:** `024528cbfd253591cf17e6ae97eaf2ba1adf84a0`

## Purpose

Determine why an OCC-to-STL T-junction route can produce a volume mesh that appears to lie outside the intended fluid domain. Do not assume either geometry family or generation route is correct. Use controlled cross-over experiments to isolate the responsible stage, then record evidence-backed fixes and regression tests.

The goal is not merely to make one benchmark pass. The goal is a reusable, extensible procedure for diagnosing future T-junctions, bends, S-bends, and other internal-flow geometries.

## Geometry invariants

The two geometry families are intentionally different and must not be scaled into one another:

- **Circular comparison geometry:** 4.0 m main duct, 1.0 m diameter, 1.0 m branch diameter, main axis +X, branch axis +Z.
- **OECD/NEA–Vattenfall geometry:** 0.14 m main-pipe inner diameter, 0.10 m branch inner diameter, 1.22 m main inlet/outlet extents, and 0.693 m branch inlet extent.

Keep each geometry's dimensions, origin, port planes, port identities, and fluid-domain definition fixed while changing only the generation strategy under test. Preserve each geometry's own mesh-size scale; do not compare raw element counts across geometries as if their scales were equal.

## Required 2 x 2 experiment

| Geometry input (fixed) | Circular surface strategy | OECD/NEA surface strategy |
| --- | --- | --- |
| Circular comparison geometry | Baseline: Circular on Circular | Cross-over: OECD strategy on Circular |
| OECD/NEA geometry | Cross-over: Circular strategy on OECD/NEA | Baseline: OECD on OECD/NEA |

Each cell must use an isolated output directory and record:
- geometry ID, immutable geometry parameters, geometry-source hash;
- strategy ID and strategy-source hash;
- Gmsh version and executable identity;
- surface mesh size and volume mesh size separately;
- generated GEO/MSH/STL paths and SHA-256 hashes;
- surface topology, connected components, orientation, signed volume, and bounding box;
- port-plane, port-area, port-radius, wall-surface and internal-interface checks;
- final volume-mesh bounding box, tetrahedron count, physical groups and region counts;
- stage-by-stage result and failure message.

A result is not a pass merely because Gmsh exits with code zero or tetrahedra exist.

## Source inspection: facts established so far

### Circular OCC-to-STL route

The Circular route is implemented in:
- `circular_duct/automatic_tetrahedra/run_circular_tee_occ_case.py`
- `circular_duct/geometry/python/circular_tee_occ.py`

For the STL route, its runner:
1. chooses a surface-mesh size of `min(volume_mesh_size, 0.25)`;
2. creates the OCC surface mesh;
3. exports the surface through `export_surface()`;
4. subdivides every surface triangle by two levels while sharing edge midpoints;
5. orients the triangles consistently and checks a single closed shell with positive signed volume;
6. maps port faces into aggregate wall/inflow/outflow regions and checksum-bound port subregions;
7. calls the generic `generate_volume_mesh()`.

### OECD/NEA OCC-to-STL route

The OECD/NEA route is implemented in:
- `oecd_nea_vattenfall/automatic_tetrahedra/run_pipe_tee_case.py`
- `oecd_nea_vattenfall/geometry/python/generate_pipe_tee.py`

Its STL route:
1. generates the benchmark-specific OCC BooleanUnion geometry and surface mesh;
2. assigns the main and branch port Physical Surfaces;
3. exports the MSH2 surface to a closed STL and region patches;
4. validates the source surface's port planes, areas, centroids, radii, cylindrical wall membership, and absence of internal overlap-wall triangles when geometry validation is enabled;
5. calls the same generic `generate_volume_mesh()`.

The OECD exporter does not use the Circular exporter's two-level triangle subdivision step. This is a confirmed implementation difference, not yet a confirmed defect.

### Shared final volume-meshing stage

Both OCC-to-STL paths call `grid/stl_to_gmsh/generate_volume_mesh.py`. That routine detects a neighboring `region_manifest.json`, selects the region-aware STL conversion path, invokes Gmsh for 3-D meshing, inspects MSH4, and checks the expected Physical Groups.

Therefore, if both surface strategies produce valid equivalent closed fluid shells but the final tetrahedra still occupy the wrong side, the shared STL-to-volume reconstruction stage becomes a primary investigation target. This is a hypothesis to test, not a conclusion.

## Experiment order: change one stage at a time

1. **Freeze and validate each geometry input.** Generate the source OCC geometry and source surface mesh independently. Check dimensions, port planes, wall location, connectedness, orientation and enclosed volume before cross-over.
2. **Cross-over surface strategy.** Apply Circular surface meshing/export settings to both geometry inputs, and OECD surface meshing/export settings to both geometry inputs. Keep the geometry provider fixed for each row.
3. **Compare exported STL evidence.** Do not proceed based only on visual inspection. Compare bounding boxes, signed volume, topology, normals, surface-to-analytic residuals, port areas and region manifests.
4. **Run the same volume strategy.** Feed each validated STL through the same generic volume mesher with geometry-appropriate size controls. Inspect the tetrahedron coordinates and centroids against the intended fluid domain, not only the mesh bounding box.
5. **If needed, cross-over volume reconstruction separately.** Only after the surface stage is understood, vary the STL-to-Gmsh volume reconstruction options independently. Do not combine surface and volume strategy changes in one experiment.
6. **Repeat the successful diagnosis as a regression test.** A fix is accepted only when the failing matrix cell changes as predicted and the other baseline cells remain valid.

## Interpretation guide

- OECD strategy fails on both geometries while Circular strategy succeeds on both: evidence points to the OECD surface strategy.
- Both strategies work on Circular but fail on OECD: evidence points to an OECD geometry-specific interaction or a geometry contract/scale assumption.
- Both strategies fail on OECD: inspect OECD geometry construction, source STL and shared volume reconstruction separately.
- All four work: inspect the original runner arguments, generated inputs, environment and output-directory contamination.
- Mixed or inconsistent results: do not force a binary conclusion; inspect intermediate artifacts and repeat with controlled parameters.

These patterns guide investigation. They are not substitutes for inspecting the intermediate artifacts.

## Current cautions and lessons

- **Do not equate a successful process exit with a valid fluid-domain mesh.** Check where the tetrahedra are located.
- **Do not infer fluid-domain correctness from a closed, genus-zero STL alone.** A closed shell can still enclose the wrong region or represent the wrong side of a surface.
- **Do not confuse surface mesh size with volume mesh size.** Record and validate both independently.
- **Do not silently change benchmark geometry to make a mesher succeed.** Geometry dimensions and physical conditions are invariants in this experiment.
- **Do not exchange only runner filenames.** Exchange the actual strategy stages and identify them explicitly in the report.
- **Do not claim a root cause from a single successful run.** Require the full matrix or a minimal controlled subset with decisive intermediate evidence.
- **Do not duplicate geometry-specific implementations just to add a new strategy.** Extract reusable strategy interfaces and register supported combinations through metadata only after the behavior is understood.
- **Keep naming truthful.** A module or test named for one geometry family must not silently generate another family; tests should assert both geometry identity and dimensional parameters.

## Architecture direction after the experiment

After the experiment establishes which stages are genuinely reusable, represent geometry providers and generation strategies as separate contracts:

- Geometry provider: immutable dimensions, coordinate system, fluid-domain definition, ports and analytic validation.
- Surface strategy: OCC surface-mesh controls, surface extraction/refinement/orientation and region mapping.
- Volume strategy: STL reconstruction controls, volume meshing and physical-group assignment.
- Validation profile: geometry-aware acceptance checks and report schema.

A Catalog entry should declare supported geometry/strategy combinations and parameter profiles. The runner should resolve those declarations rather than maintain geometry IDs or strategy choices in scattered conditionals. Strategy reports must include stable IDs and source hashes.

Do not prematurely build a large framework before the cross-over proves which boundaries are real. Start with the smallest shared interface that allows the four cells to run without copying the geometry definitions.

## Completion criteria

This memo can be promoted from investigation design to a root-cause record only when:
1. all four cells have reproducible artifacts and stage reports;
2. the failing stage is isolated by changing one strategy dimension at a time;
3. the fix passes a regression test that would have caught the original failure;
4. the relevant user-facing documentation, Catalog metadata and CI inventory are updated;
5. remaining limitations are stated explicitly.


## 2026-11-29 run evidence and source re-inspection

**Run evidence supplied by the developer:** local Windows run started at 2026-11-29 01:22 UTC. The following are observed results from that run, not results of the cross-over matrix.

| OECD/NEA geometry route | Input surface evidence | Final tetrahedra | Total tetrahedron volume (m³) | Minimum mean ratio |
| --- | ---: | ---: | ---: | ---: |
| OCC Native | 777 nodes in MSH; 1,438 boundary triangles | 2,016 | 0.03992984775 | 0.4033426 |
| OCC → STL | 721 STL-surface nodes; 1,438 STL triangles | 67 | 0.10420429866 | 0.00767768 |
| Manual STL | 23 STL-surface nodes; 32 STL triangles | 60 | 0.04828389603 | 0.00756641 |

The OCC → STL result has approximately 2.61 times the direct-OCC tetrahedron volume, but only 67 tetrahedra versus 2,016. All 67 tetrahedra have mean ratio below 0.1. The Manual STL result is also poor: 27 of 60 tetrahedra have mean ratio below 0.1 and all 60 are below 0.3. These differences are strong rejection evidence; they do not, by themselves, prove which side of the surface Gmsh filled. A centroid/inside-domain test and inspection of the generated GEO/MSH are still required.

The log also demonstrates a validation gap: the pipeline reported overall PASS and completed two CFD iterations even though mesh quality was explicitly NOT CHECKED and the tetrahedron volume/quality metrics were unacceptable. Mesh-generation PASS must therefore be separated from geometric acceptance and mesh-quality acceptance.

### Additional source facts confirmed on current `hexin` HEAD

The branch HEAD at re-inspection is `7288c2b3ed81eff40dae8e5c0cfbae9144d625b0`; the earlier HEAD recorded at the top of this memo was stale.

- Both OCC-to-STL routes ultimately call the same `generate_volume_mesh()` and the region-aware path in `converter.py`.
- The Circular OCC-to-STL route exports its OCC surface through `circular_tee_occ.export_surface()`, which subdivides the surface triangles by two levels before orienting and writing the STL.
- The OECD/NEA OCC-to-STL route exports the MSH2 triangles through `generate_pipe_tee.export_surface()` without that two-level subdivision. It has additional benchmark-specific port-plane, area, centroid, radius and wall-membership checks.
- The shared region-aware converter imports wall/inflow/outflow patches, applies `Coherence Mesh`, `CreateTopology`, `CreateGeometry`, then creates `Surface Loop(1)` and `Volume(1)`. This is a critical common stage to instrument, but no defect in it has yet been proven.
- The OECD manual-STL implementation currently writes geometry metadata with `geometry_variant: circular_duct` even though its dimensions are 0.14 m and 0.10 m and its geometry name includes the OECD/NEA identifier. Its legacy module/file naming is also misleading. This is a metadata/traceability defect to correct separately; it is not evidence that the OCC-to-STL failure is caused by the same issue.
- Existing validation checks that tetrahedra and boundary triangles exist and that Physical Groups are populated. It does not yet prove tetrahedron centroids lie inside the intended pipe union, does not compare the final volume against an independent geometry volume, and does not enforce a tetrahedron-quality threshold.

### Updated decision

Do not change the benchmark dimensions, port definitions, or fluid-domain definition to make the result look better. Do not yet change the shared volume mesher based only on the observed volume ratio. First capture the exact GEO generated for each route, compare the imported surface entities and their orientation after Gmsh topology creation, and run the four-cell method/geometry cross-over with the same downstream volume-meshing implementation.

For every matrix cell, add independent geometric acceptance:
1. tetrahedron centroid inside the intended analytic fluid-domain union (with a documented boundary tolerance);
2. tetrahedron signed-volume sum compared with the analytic or independently integrated fluid-domain volume;
3. boundary triangle coverage and port-cap area compared with each geometry's own contract;
4. no tetrahedron outside the fluid domain and no uncovered internal voids;
5. quality distribution thresholds reported separately from geometric correctness.

A Gmsh exit code, nonempty TETRA_4 section, populated Physical Groups, successful CGNS conversion, or short CFD run must never override a failed geometric acceptance check.
