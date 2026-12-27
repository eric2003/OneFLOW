# Implementation status

Case: `pipe_y_junction/crawford_2005`

| Route | Python | Hybrid | Native C++ |
|---|---|---|---|
| `occ_native` | Implemented; Linux and Windows Gmsh verified | Scaffold | Scaffold |
| `occ_to_stl` | Implemented; focused tests pass, real Gmsh acceptance pending | Scaffold | Scaffold |
| `manual_stl` | Implemented; standalone source generator and full Mesh-to-CFD lifecycle contract registered; runtime acceptance pending | Scaffold | Scaffold |
| `generic_planar_cut` | Implemented; focused tests pass, real Gmsh acceptance pending | Scaffold | Scaffold |

The four routes are registered in `grid/case_catalog.json`. Registration is not equivalent to verification. Python `manual_stl` is now selectable as Not Verified; its source generator is independent of OCC-to-STL. Only Python `occ_native` is currently verified in the GUI.

Python `manual_stl` polygonizes the benchmark's analytic cylinder-union occupancy on a Cartesian grid, emits a closed STL plus wall/port region patches, validates the shell, and uses the shared region-aware volume mesher. The default source grid is 2.54 mm. This is a faceted geometric approximation; source-grid sensitivity and mesh quality must be accepted with real Gmsh runs before the route is considered verified.

Python `occ_native` has an independent benchmark-driven OCC geometry model, MSH 4.1 Physical Group and element validation, and stage-level events. Real Gmsh runs verified both dividing and combining configurations on Linux and Windows.

Python `occ_to_stl` has a distinct surface-mesh export, named-region STL export/reimport, shared region-aware volume meshing, MSH 4.1 validation, and focused orchestration/event tests. Real Gmsh acceptance for both flow configurations remains pending.

Python `generic_planar_cut` has an independently generated source surface, blind-input three-plane cutting, independent cut-surface validation, shared volume meshing, MSH 4.1 checks, and focused contract tests. Real Gmsh acceptance for both flow configurations remains pending.

## Computational domain baseline

Crawford (2005), Chapter 4, Section 4.6, specifies 50D for upstream junction legs and 70D for downstream junction legs. With D = 25.4 mm, these are 1270 mm and 1778 mm respectively. The assignment is flow-configuration specific: dividing flow uses leg 3 as upstream and legs 1/2 as downstream; combining flow uses legs 1/2 as upstream and leg 3 as downstream. These are CFD domain lengths, not the experimental rig's 100D/120D straight-pipe lengths. The values and source provenance are recorded in `automatic_tetrahedra/benchmark.json`.

## Geometry and boundary naming

The geometric core uses stable port identities `leg_1`, `leg_2`, and `leg_3`. The included 60-degree angle is between legs 1 and 2, which are symmetric about the leg-3 axis. Dividing/combining flow roles are separate benchmark mappings. The generated MSH keeps `wall` separate and emits one Physical Surface per geometric port. Port names carry their role, such as `leg_3_inflow` and `leg_1_outflow`. Dividing therefore produces one `BCInflow` region and two independently named `BCOutflow` regions; Combining produces two independently named `BCInflow` regions and one `BCOutflow` region.

## Completion requirements

- [x] Independent Python OCC-native geometry and MSH 4.1 route implementation.
- [x] Real Linux and Windows Gmsh runs verify dividing/combining OCC-native meshes, expected Physical Groups, and non-empty TETRA_4/TRI_3 elements.
- [x] Python OCC-to-STL route runner and focused orchestration/event tests.
- [x] Python Generic Planar Cut runner and focused three-plane contract tests.
- [x] Independent Python Manual STL source generator and route runner; no OCC-to-STL alias.
- [ ] Focused Manual STL generator, region-manifest, topology, and flow-role tests.
- [ ] Real Gmsh acceptance for Python Manual STL in both configurations, including source-grid sensitivity and mesh quality.
- [ ] Real Gmsh acceptance for Python OCC-to-STL and Generic Planar Cut in both dividing and combining configurations.
- [ ] Hybrid implementations where Python and C++ both perform substantive CORE work; a Python launcher alone does not qualify.
- [ ] Independent Native C++ CORE for all four routes.
- [ ] Stage-level event evidence and failure/interruption tests for every route.
- [ ] Mesh-quality acceptance, CGNS handoff, OneFLOW ingestion, and CFD smoke verification for every implemented route/language.
- [ ] Digitized experimental pressure data with figure/table provenance.


## Manual STL verification scope

The Manual STL route is explicitly wired to the shared
`stl_to_gmsh → gmsh_to_cgns → cgns_to_oneflow → oneflow_cfd_solve`
workflow for both dividing and combining configurations. Its lifecycle
contract starts from the generated closed STL and treats the exact MSH 4.1
output as the input to the shared conversion stages. This registers the
complete verification path; it does not claim that CGNS handoff, OneFLOW
ingestion, or CFD smoke has already passed. Those remain runtime acceptance
items and must be evidenced by an end-to-end run.
