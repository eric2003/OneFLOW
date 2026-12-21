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

### Circular four-route implementation

The Circular comparison now uses one shared route orchestrator:
- `circular_duct/automatic_tetrahedra/run_routes.py`
- `circular_duct/geometry/python/circular_tee_occ.py`
- `circular_duct/geometry/python/generate_circular_tee_manual.py`
- `circular_duct/geometry/python/cut_planes.py`

Each route has a thin `<route>/run_case.py` adapter. The historical
`run_circular_tee_*.py` entry points remain compatibility shims and delegate
to the shared orchestrator.

- `occ_native`: direct OCC volume meshing, retaining mode-specific port
  Physical Groups in MSH4.
- `occ_to_stl`: OCC surface mesh at `min(volume_mesh_size, 0.25)`, two
  consistent triangle-subdivision levels, closed-shell orientation checks,
  named-port region export, then the shared STL volume mesher.
- `manual_stl`: independent signed-distance/marching-tetrahedra surface,
  followed by the same `reparametrize` STL volume-meshing policy.
- `generic_planar_cut`: an independently generated source STL is extended
  beyond its terminals, then passed as blind input to the shared multi-plane
  cutter. Three planes cut at the nominal main-left, main-right and branch
  port planes. The cutter reads neither geometry sidecars nor source region
  manifests, and the output preserves mode-specific port subregions.

All four routes emit a common route-validation report. The three STL routes
use `reparametrize` and require aggregate `wall`, `inflow`, `outflow` and
`fluid_domain` groups; the OCC-native route keeps its explicit per-port MSH
groups.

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



## 2026-11-29 cross-over matrix interpretation and corrective action

The developer reported the completed 2×2 matrix:

| Target geometry | Surface strategy | Nodes | Total elements | Surface triangles | Tetrahedra |
| --- | --- | ---: | ---: | ---: | ---: |
| Circular | Circular | 275 | 1,206 | 520 | 686 |
| Circular | OECD | 268 | 1,194 | 506 | 688 |
| OECD/NEA | Circular | 35 | 139 | 64 | 75 |
| OECD/NEA | OECD | 36 | 139 | 64 | 75 |

The geometry-dependent pattern is clear: both methods produce similarly tiny OECD meshes, while both produce substantially more resolved circular meshes. This is not evidence that both surface strategies independently fail. The two OECD cells share the same target-size rule and the same generated OCC cylinder-union geometry and downstream STL-to-volume mesher.

Source inspection identified a concrete resolution defect in the cross-over driver:

- It assigned mesh_size = 0.35 * main_diameter for both geometry families.
- For OECD/NEA this gives 0.049 m, or 49% of the 0.10 m branch diameter.
- The native OECD generator's default surface mesh size is 0.030 m; the cross-over was therefore coarser than the native default.
- The circular geometry has equal 1.0 m main and branch diameters, so scaling only by the main diameter does not hide a smaller branch feature. OECD has a 0.10 m branch, so it does.
- The two strategies also used different size rules on the circular row (the Circular route was capped at 0.25 m, while OECD used 0.35 m). That made the original 2×2 comparison less controlled.

The experiment driver has now been corrected on hexin:

1. Use one geometry-specific target size for both strategies in each row: 20% of the smaller port diameter. For OECD this is 0.020 m, rather than 0.049 m. This is a controlled smoke-mesh starting profile, not a physical-validation resolution claim.
2. Apply the same target surface and volume size to both strategies within a geometry row. The strategies still retain their own surface refinement/orientation/export behavior.
3. After volume generation, call the existing inspect_msh4(..., geometry_contract=...) validation. It samples every tetrahedron's vertices, edge midpoints and centroid against the analytic Boolean-union fluid domain. A mesh that falls outside the intended fluid domain is rejected before CFD is started.
4. Re-run the same geometric containment validation when reusing an existing cross-over mesh. A previous generic validated=true structural report is no longer sufficient.

The experiment scope is now recorded honestly: both strategies share the target OCC geometry construction and the downstream volume mesher; this matrix compares their surface-strategy export/refinement behavior. It must not be described as a comparison of every stage of the two original case generators.

### What remains to prove

- The revised OECD meshes must be regenerated and inspected. The old 35/36-node, 64-triangle, 75-tetrahedron meshes are superseded and should not be reused as accepted results.
- The analytic containment check proves sampled tetrahedron points lie in the pipe union; it does not yet compare total tetrahedron volume against an independent exact/integrated volume or impose a quality threshold.
- The next evidence must include per-cell node/triangle/tetrahedron counts, total tetrahedron volume, quality distribution, containment status, CGNS handoff, and bounded CFD smoke outputs.
- If the finer meshes still fail containment, stop before CFD and inspect the exact STL/region manifest and Gmsh reconstruction. If containment passes but CFD behavior is still wrong, inspect port-area coverage, port orientation/normal direction, region-to-BC mapping, and the solver's actual boundary-condition report.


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


## 2026-11-29 cross-over containment failures and diagnostic improvement

The next local Windows run disproved the expectation that the revised mesh-size rule alone would clear the analytic containment gate. The first three reported cells all generated structurally readable MSH 4.1 meshes, but failed the same analytic union test:

| Geometry | Surface strategy | Nodes | Surface triangles | Tetrahedra | First reported failing tetrahedron |
| --- | --- | ---: | ---: | ---: | ---: |
| Circular comparison | Circular | 980 | 1,528 | 3,384 | 1,729 |
| Circular comparison | OECD | 998 | 1,556 | 3,482 | 2,142 |
| OECD/NEA–Vattenfall | Circular | 1,063 | 336 | 5,974 | 338 |

The fourth cell's full result was not present in the captured output. The three failures already establish that this is not an OECD-only resolution issue and that both surface-strategy variants can reach the same failing downstream gate. They do **not** yet establish whether the generated volume is wrong or the analytic containment contract is mismatched.

The mesh-generation report's SUCCESS means Gmsh completed and the MSH structure/physical groups passed their current checks. It is not geometric acceptance. CFD must remain blocked when analytic containment fails.

The containment check samples four tetrahedron vertices, six edge midpoints and the centroid. Its previous exception named only the tetrahedron tag, which was insufficient to distinguish an axial-range mismatch, a radial mismatch, or a near-boundary discrepancy. The checker now reports:
- the sample type (vertex, edge midpoint or centroid);
- the sample's exact XYZ coordinates;
- the distance outside each finite cylinder's axial and radial limits;
- the geometry tolerance used.

This is diagnostic instrumentation only. It does not relax or bypass the containment gate. The next run must use the regenerated artifacts and the detailed first-failure diagnostics to decide whether the issue is in the finite-cylinder contract or in the STL-region reconstruction / Gmsh volume. Do not alter the tolerance or proceed to CFD until that distinction is established.


## 2026-11-29 Windows CI: OCC-to-STL region-aware remeshing failure

Windows run [46225374166](https://github.com/eric2003/OneFLOW/actions/runs/46225374166) completed build and unit tests successfully, and its existing OECD/NEA–Vattenfall MSH passed CGNS conversion, OneFLOW ingestion and a two-step CFD smoke. The job then failed in the separate OCC-exported-STL re-import path while Gmsh attempted to create the tetrahedral volume:

`Warning: 53 elements remain invalid in surface 1`
`Error: Invalid boundary mesh (overlapping facets) on surface 1 surface 4`
`Warning: No elements in volume 1`

The uploaded CI artifact was inspected. It provides useful separation of concerns:

- The source closed STL has 3,626 triangles, 1,815 vertices, Euler characteristic 2, and signed volume 0.041462924876 m³.
- The region partition is exact: wall (3,487), inflow (114) and outflow (25) reproduce the source triangle set exactly, with no missing, extra or duplicated triangles.
- The merged source shell is a closed, consistently oriented, single connected genus-zero surface. The wall and port STL patches have exactly matching shared boundary edges.
- The generated volume-mesh GEO imports the wall and each port as separate discrete surfaces, runs `Coherence Mesh; CreateTopology; CreateGeometry;`, then constructs a surface loop from those imported surface arrays.
- Gmsh identifies the conflict between surface 1 (wall patch) and surface 4 (branch-port patch). The direct OCC-generated MSH used earlier in the same job remains valid and completes the two-step smoke.

This evidence makes a missing/duplicated region-triangle partition unlikely. It also shows that the failure is specific to the discrete-surface re-import / topology / geometry reconstruction and volume meshing stage, rather than the source OCC fluid-volume construction or the downstream CGNS/OneFLOW path.

A leading hypothesis is that the wall is being treated as one large discrete surface spanning the two intersecting cylindrical wall sheets. Reparameterizing that sharp T-junction as one surface may produce invalid facets or an overlapping parametrization near the branch intersection. This is not yet proven; the next controlled experiment should split the wall into feature-connected surface patches (without geometry-specific hard-coded names), retain source-region provenance for every patch, and compare Gmsh's classified surfaces and failing element locations. Do not bypass the boundary-mesh validity check or reduce the mesh quality gate.

The log also confirms that the currently selected operating mode is `main_inlets`: the two main end ports are grouped as inflow and the branch port as outflow. The earlier separate validation's successful two-step CFD smoke is a pipeline smoke only, not physical validation.


## 2026-11-29 follow-up: distinguish connected subregions from feature patches

A re-inspection of the current region-aware converter found an important distinction in the existing implementation:

- The manifest's optional `subregions` are imported independently, but the converter does not calculate their geometric feature boundaries. Its comment and behavior treat them as connected subregions; a connected wall STL is still imported as one discrete surface.
- The current `region_surface_patches.py` helper groups **coplanar connected** triangles. It is suitable for planar faces, but cannot separate two intersecting curved wall sheets such as the main and branch bores.
- Consequently, the earlier proposed “feature-connected wall patch” experiment is not implemented by the current code. Merely adding another connected-component entry to the manifest would not test that hypothesis.

Gmsh 4.15.2 provides a documented mesh-classification operation for this exact class of reconstruction problem: `ClassifySurfaces` classifies the imported triangle mesh using a dihedral-angle threshold and creates discrete surfaces, curves and points; its reparametrization option attempts to create surfaces suitable for `CreateGeometry`. See the [Gmsh 4.15.2 reference](https://gmsh.info/doc/texinfo/) and the official [t13 tutorial](https://gmsh.info/doc/texinfo/gmsh.html#t13).

### Next controlled experiment (not yet a production fix)

1. Start from the same checksum-verified wall/inflow/outflow patch STLs and exact region manifest. Do not alter the source mesh or region triangle membership.
2. Import and classify the wall patch using Gmsh's feature-angle classification before the port patches are added. Record the angle threshold, number of generated wall surfaces/curves, and whether `CreateGeometry` succeeds.
3. Add the inflow/outflow caps, construct the volume and run the same meshing command and mesh-size controls as the baseline.
4. Compare the baseline and classified variants using identical inputs. Capture Gmsh stdout/stderr, generated GEO, MSH entity counts, boundary-mesh validity, tetrahedron volume, quality distribution, and analytic-domain containment.
5. Repeat on at least one smooth single-bore shell and one sharp-featured non-tee shell. This is necessary to show that the classification setting is generic and does not fragment ordinary curved walls excessively.

The experiment must retain region provenance: every classified wall entity remains part of the wall Physical Group, and port entities remain in their original inflow/outflow groups. If Gmsh's classification changes or loses the intended region entity membership, the variant is rejected even if volume meshing succeeds.

The first threshold should be an explicit experiment parameter (not a pipe-tee-specific constant hidden in the converter). Compare a small controlled set of thresholds, e.g. 30, 40 and 50 degrees, while holding all other inputs fixed. These values are experiment candidates, not universal defaults. Do not promote a threshold or change the production path until the generated entity topology and mesh acceptance evidence support it.

**Current status:** this is a better-defined next experiment, not a confirmed root cause or a committed meshing fix. The docs-only CI for the preceding evidence update completed successfully: Sphinx HTML build and documentation path-reference checks both passed in run [46234526527](https://github.com/eric2003/OneFLOW/actions/runs/46234526527).


## 2026-11-29 follow-up: cross-over analytic-containment output

The latest local cross-over log changes the interpretation of the earlier failures. All four Gmsh invocations completed and produced readable volume meshes with populated physical groups, but the cross-over wrapper then rejected the meshes during its separate analytic containment check. The printed `STL -> Gmsh: SUCCESS` stage summary does **not** include that cross-over geometry-contract gate, and must not be read as an overall cross-over pass.

### Distinguish the two failure scales

**Circular-duct target (both methods):**

- Circular method: tetrahedron 1647, edge sample `edge_02`, at (0.324237415766, 0.416015088448, 0.308259169155) m. Main-cylinder radial excess is 0.017776233293 m; branch-cylinder radial excess is 0.027445175733 m.
- OECD method: tetrahedron 1662, edge sample `edge_02`, at (0.388914814573, 0.355454492760, 0.406042324746) m. Main-cylinder radial excess is 0.039646386754 m; branch-cylinder radial excess is 0.026880050170 m.

Both samples are outside **both** analytic cylinders by centimetre-scale margins. This is not explained by the tiny endpoint tolerance discrepancy seen in the OECD-sized geometry. It is a genuine disagreement between the generated tetrahedral mesh and the analytic Boolean-union contract, subject to confirming the exact MSH and generated GEO files. Do not waive it by increasing the geometry tolerance.

**OECD/NEA target (both methods):**

- Both methods fail at tetrahedron 335 near the main inlet plane x=-1.22 m.
- The reported main axial excess is 4.21e-9 m while the applied geometry tolerance is 2.44e-8 m. This means the sample is only 4.21 nm beyond the already-expanded allowed axial bound (approximately 28.6 nm beyond the nominal plane). The large branch radial excess (about 1.17 m) is not the controlling margin: the sample is near the main inlet end cap and is naturally nowhere near the branch cylinder's radial footprint.
- This is a tolerance-boundary case, not evidence that the branch-axis definition is wrong. The benchmark contract explicitly defines the main axis +X and branch axis +Z, and the cross-over OCC construction uses those same axes.

The OECD failure therefore calls for a scale-aware, kernel-aware endpoint tolerance investigation, with a strict upper bound and dedicated tests—not a blanket tolerance increase. In particular, distinguish nominal-boundary distance, allowed tolerance, and residual excess in diagnostics. A candidate tolerance change must be validated against deliberately out-of-domain points at materially larger distances so real geometry errors remain rejected.

### Consequence for the next debugging step

Do not start by changing the feature-angle classification threshold. First preserve and inspect the four exact generated `.geo` and `.msh` files and compare their coordinates with the analytic cylinders. For the circular target, inspect the reported tetrahedra and adjacent boundary triangles to determine whether the OCC Boolean surface/mesh is outside the analytic cylinders or whether the cross-over contract dimensions are not the same as the generated geometry. For OECD, separately determine why Gmsh places the end-cap node about 28.6 nm beyond the nominal plane and whether that is within the documented OCC modeling tolerance.

Only after these two distinct issues are understood should the feature-classification experiment be used to investigate the separate Windows discrete-STL re-import/overlapping-facets failure. These are three different validation questions and should not be conflated:

1. Gmsh OCC Boolean mesh versus analytic cylinder-union containment (this cross-over log);
2. STL region-surface reconstruction and Gmsh invalid/overlapping facets (the Windows OCC-to-STL CI failure);
3. physical mesh quality and CFD behavior (which remains downstream of geometry acceptance).

**Status:** the log establishes that the four meshes are not accepted by the current analytic gate. It does not establish that all four have the same root cause. No tolerance relaxation or mesh acceptance bypass is justified by this evidence.


## 2026-11-29 priority correction: solve the OECD/NEA internal-fluid-domain failure first

The engineering priority is the correctness and practical usability of the generated fluid mesh, not passing an analytic detector for its own sake. The circular-duct route has previously completed a bounded OneFLOW CFD smoke run. Its current analytic-containment rejection is still useful diagnostic information, but it must not be treated as equivalent to the OECD/NEA failure or used to divert the main effort away from the latter. Keep the known CFD-smoke-capable circular route as a positive control and avoid destabilizing it while repairing the OECD route.

### Primary blocker: OECD/NEA OCC-to-STL volume reconstruction

The local 2026-11-29 comparison recorded:

| OECD/NEA route | Tetrahedra | Total tetrahedron volume (m³) | Minimum mean ratio |
| --- | ---: | ---: | ---: |
| OCC Native | 2,016 | 0.03992984775 | 0.4033426 |
| OCC → STL | 67 | 0.10420429866 | 0.00767768 |
| Manual STL | 60 | 0.04828389603 | 0.00756641 |

The OCC→STL volume is about 2.61 times the OCC Native result, with only 67 tetrahedra and all tetrahedra below mean ratio 0.1. Manual STL is also poor. These are not small analytic-boundary tolerance discrepancies. They indicate that the generated volume mesh is not a credible representation of the intended internal pipe domain. The OCC Native result is the geometry/volume reference for this investigation, not an automatic proof that its own mesh is physically validated.

A separate Windows CI artifact (run 46225374166) provides evidence from an earlier failed STL reconstruction attempt. The exported source shell had 3,626 triangles, Euler characteristic 2, and positive signed volume 0.041462924876 m³. The region-aware converter accepted its closed-shell topology and exact region partition, but Gmsh failed after `Coherence Mesh; CreateTopology; CreateGeometry;` with:

```text
Warning: 53 elements remain invalid in surface 1
Error: Invalid boundary mesh (overlapping facets) on surface 1 surface 4
Warning: No elements in volume 1
```

Independent inspection of that artifact found the main-left, main-right and branch cap normals pointing in the expected outward directions. This narrows the investigation toward the discrete-surface reconstruction/parameterization and the resulting volume definition; it does not yet prove one specific Gmsh defect. The later 67-tetrahedron result and this earlier overlapping-facets failure are different observed outcomes of the same broad OCC-to-STL reconstruction route and must not be conflated.

### Work order

1. **Repair the OECD/NEA STL-to-volume path.** Preserve the benchmark dimensions, +X main axis, +Z branch axis, port identities and intended Boolean-union fluid domain. Compare the reconstructed shell and resulting tetrahedra against the working OCC Native route. Inspect the generated GEO, classified surface entities, surface-loop orientation, tetrahedron centroids, total volume and quality distribution. Focus first on why the STL-derived route creates a volume far larger than the internal fluid domain or fails with overlapping facets.
2. **Use feature-angle surface classification as a targeted reconstruction experiment.** The tee wall contains intersecting curved cylinder sheets. Test classification on the wall while preserving the port caps and region provenance. A successful Gmsh exit code is not sufficient: the result must represent the internal fluid volume, retain the three port regions, and produce a usable tetrahedral quality distribution. Compare a controlled set of angle thresholds; do not promote a threshold without evidence.
3. **Run OECD/NEA CFD smoke only after the fluid-domain mesh is credible.** Verify CGNS handoff, port-to-BC mapping, actual solver boundary-condition report, finite residuals and a plausible internal flow field. The current flat-plate template is only a process smoke and cannot establish tee-flow correctness.
4. **Retain circular_duct as a regression/CFD positive control.** Record its prior smoke-pass evidence and preserve its current generation behavior during the OECD repair. Its analytic-containment discrepancy remains an open diagnostic item, but is lower priority than the OECD mesh that appears to occupy the wrong volume and is not computationally credible.

### Acceptance principle

The objective is not to make the containment checker pass by changing tolerances, nor to reject a useful mesh solely because a strict sampled analytic test has a marginal discrepancy. The objective is to generate the intended internal fluid domain and demonstrate that with independent geometric evidence and a bounded CFD run. Geometry/volume checks are supporting engineering evidence and regression guards; they are not the deliverable by themselves.

**Status:** this priority correction records the user's engineering direction and the current evidence. It is not a source-code fix. The OECD/NEA OCC-to-STL volume-reconstruction defect remains open.


## 2026-11-29: Windows run 46237801329 artifact proves the OECD/NEA STL volume is outside the pipe

The uploaded Windows artifact was inspected directly, including the generated GEO/MSH files. This is stronger evidence than the earlier sampled cross-over failure.

### Same source shell, two very different volume meshes

The source closed STL has 3,626 triangles, 1,815 vertices, Euler characteristic 2, and signed volume 0.041462924876 m³. Its wall region contains 3,487 triangles; the two main-port caps contain 57 triangles each and the branch cap 25 triangles. The region partition is checksum-bound and exact.

The direct OCC Boolean route in the same artifact produced 8,008 tetrahedra with total volume 0.041462923781 m³. Every tetrahedron centroid was inside the analytic union of the two finite cylindrical bores (main axis +X, radius 0.07 m, x=-1.22..1.22 m; branch axis +Z, radius 0.05 m, z=0..0.693 m). This is a positive geometric control for the source dimensions and the analytic membership test.

The region-aware OCC-to-STL route produced 27,013 tetrahedra with total volume 0.134688255625 m³. An independent parser of the archived MSH 4.1 file found:
- 18,048 of 27,013 tetrahedron centroids outside the analytic union (66.81% of cells);
- those outside-centroid tetrahedra account for 0.092858328070 m³, or 68.94% of the generated tetrahedron volume;
- output boundary contains only 43 wall triangles, versus 3,487 triangles in the input wall STL; the port caps remain 114 inflow and 25 outflow triangles.
- the output bounding box remains close to the intended pipe bounds, so a bounding-box check alone would not catch the failure.

The OCC-to-STL volume is 3.25 times the source-shell signed volume and 3.37 times the previously recorded OCC Native tetrahedron volume. This is a real wrong-volume reconstruction, not a marginal analytic tolerance discrepancy. The centroid test is a decisive rejection signal: a large majority of cells are centered outside both cylindrical bores.

### What the artifact says about the failing stage

The generated region-aware GEO is:

```geo
Coherence Mesh;
CreateTopology;
CreateGeometry;
Surface Loop(1) = {wall[], inflow[], outflow[]};
Volume(1) = {1};
```

There is no feature-angle classification or wall-patch splitting in this region-aware path. It imports the entire connected curved tee wall as one region surface, while the planar port caps remain separate. This is consistent with the earlier hypothesis that the intersecting curved wall is not being reconstructed into suitable discrete surface patches. The dramatic collapse from 3,487 source wall facets to 43 output wall triangles is a key diagnostic signature. It does not, by itself, prove the precise Gmsh internal failure mechanism.

The next controlled experiment should split only the wall region into connected feature-angle patches, preserve the three cap subregions and exact triangle partition, then compare the resulting surface entities, boundary mesh, total volume and analytic-union centroid containment. Test multiple documented angle thresholds and retain the direct OCC route as the positive control. Do not change the port geometry or weaken the containment tolerance.

### Important distinction about CFD smoke in this run

The log reports that the generic Mesh-to-CFD smoke command exited successfully, but the archived `oneflow_cfd_solve/grid/plate20182d.ofl` and flat-plate result files show that this stage ran the generic flat-plate smoke template. It did not solve the OECD/NEA tee mesh. Therefore this run provides no evidence that the incorrect OECD tetrahedral volume is usable for tee CFD. Keep the user's earlier circular_duct CFD smoke evidence separate; it remains a positive control for that distinct case.

### Unrelated Windows job failure

After the OECD/NEA STL mesh, CGNS conversion and generic flat-plate smoke stages completed, the Windows job later failed on the separate square T-junction case with:
`Mesh-to-CFD Validation failed: T-junction STL project must preserve all three named port subregions.`
This is a separate region-manifest/port-subregion regression and is not the cause of the OECD/NEA wrong-volume mesh. Track it separately so it does not distract from the primary OECD fluid-domain reconstruction defect.

**Conclusion:** the OECD/NEA STL-to-Gmsh route is currently generating a volume that is mostly outside the intended internal fluid domain. The first production fix should target wall feature decomposition and discrete-surface reconstruction, with a mesh-domain acceptance check that compares tetrahedron centroids and total volume against the declared geometry before reporting success.
