# 3-D STL-to-Gmsh Shared CORE Adoption Audit

Date: 2026-12-22  
Branch: `hexin`  
Scope: static repository inventory of `grid/stl_to_gmsh/3d`, shared C++ geometry/mesh interfaces, and the existing C++ route adapters.

## Purpose and acceptance rule

The goal is not to make one named example report `CPP`. The goal is to reuse the existing shared C++ geometry and meshing CORE across applicable 3-D examples, with only case-specific request/configuration adapters, while keeping the Python Reference independently runnable and comparable.

A route is not considered fully migrated merely because its launcher is Python and starts a C++ executable, or because its directory is named `cpp`. Stage-level implementation evidence must continue to determine whether the actual CORE work is CPP, PYTHON, HYBRID, or INCOMPLETE.

## Shared C++ capabilities already present

The current `hexin` tree contains a substantial shared implementation. The following are existing interfaces, not proposed new modules:

| Capability | Existing shared interface / implementation |
|---|---|
| STL I/O and format conversion | `StlMeshIO` |
| Surface topology and shell checks | `StlSurfaceTopology` |
| STL inspection / diagnostics | `StlMeshInspector` |
| Generic multi-plane surface cutting | `StlSurfaceCut` (`StlCutRequest`, `StlCutPlane`, `ExecuteStlCutRequest`) |
| Cut-result export | `StlSurfaceCutExport` |
| Region manifests and semantic partitions | `StlSurfaceRegionManifest` |
| Surface sweep / loft | `StlSurfaceSweep` |
| Vertex welding and topology helpers | `StlVertexWelding`, `StlSurfaceTopology` |
| T-junction region-aware surface export | `TjunctionSurfaceExporter` |
| STL-to-volume reconstruction | `NativeStlVolumeMeshPipeline` |
| Native Gmsh execution, MSH parsing and validation | `NativeVolumeMeshPipeline`, `GmshMeshReader`, `NativeMeshValidation` |
| CFD boundary-name adaptation | `CfdBoundaryAdapter` |
| Case geometry construction primitives | `codes/geometry/constructors` |

## Region-provenance reconstruction extension

The default `NativeStlVolumeMeshPipeline` route continues to identify planar
ports with axis-aligned bounds for compatibility. A separate
`useTriangleProvenance` option now stages Gmsh surface classification to MSH
4.1, maps classified surface entities to manifest regions by orientation-
independent triangle coordinates, and writes a second GEO input with semantic
Physical Surfaces before calling `NativeVolumeMeshPipeline`. This design is
intended to support arbitrary port orientations without the Gmsh C++ API.

All four S-bend CPP routes now use the existing C++ volume pipeline.
`occ_native` calls `mesh-volume` with exact Physical Group requirements; the
three STL routes call `mesh-stl-volume` with their region manifests and
triangle-provenance mapping. Each route consumes the C++ validation report
before writing the route report. The OCC-to-STL surface export now calls the
shared `ExportNamedSurfaceMesh` implementation through the generic
`export-named-surface-msh` CLI command. Python writes only the geometry metadata
sidecar after that export. Python Reference and Hybrid routes retain their
Python mesh paths.
The opt-in real-Gmsh S-bend integration test passes for all four CPP routes.
An independently rotated oblique-port fixture and OECD regression coverage with
the legacy option disabled remain to be verified before declaring
arbitrary-orientation support fully accepted across cases.

The unified executable `tools/geometry_cli/OneFLOW_Geometry_CLI.cpp` already includes and calls several of these shared modules. Therefore the first question for each case should be whether its inputs can be projected into these requests/options—not whether another algorithm should be written.

## Static case and adapter inventory

The inventory below distinguishes route adapters from the actual implementation behind them. A Python file under a `cpp` directory is an adapter/launcher, not proof that all CORE stages are C++.

| 3-D family | Existing route coverage in tree | CPP adapter entrypoints found | Initial interpretation |
|---|---|---:|---|
| Pipe bend: 90-degree and S-bend | Generic Planar Cut, Manual STL, OCC Native, OCC-to-STL; Manual STL routes share a top-level CPP runner | 6 | Both 90-degree and S-bend Manual STL catalog entries use the shared native runner; S-bend enables triangle provenance. All four S-bend CPP routes use the shared native volume pipeline. |
| Pipe tee: Circular and OECD/NEA–Vattenfall | Generic Planar Cut, Manual STL, OCC Native, OCC-to-STL | 13 | Strongest existing multi-route C++ adoption. Verify each route's actual stage events and remove remaining duplicated orchestration/serialization. |
| Straight duct: rectangular and hexagonal | Generic Planar Cut, Manual STL, OCC Native, OCC-to-STL | 8 | Geometry constructors exist. Compare route implementations against common sweep, manifest, and native volume-mesh interfaces. |
| Variable-section duct: rectangular C-bend diffuser, rectangular straight diffuser, straight circular diffuser | Generic Planar Cut, Manual STL, OCC Native, OCC-to-STL | 12 | Several C++ adapters exist. The straight rectangular diffuser route still contains Python export/volume-meshing calls in at least some paths; it is not end-to-end CPP. |
| Circular pipe | Shared CPP and Hybrid runner entrypoints | 2 top-level shared runners | Already routed through `run_pipe_geometry_case.py`; inspect the per-stage event evidence rather than adding a new case-specific pipeline. |
| Cylinder internal flow | Automatic tetrahedra and oblique-cut assets | No `cpp` route adapter found in the 3-D subtree | Candidate for direct adapter to native STL volume-mesh pipeline; first compare its geometry manifest, boundary semantics, and cut request with existing interfaces. |
| Cube fixtures | Automatic tetrahedra, single-hex, six-tetrahedra | No route adapter found | Primarily mesh/format regression fixtures; assess separately from generated geometry cases. |
| Sphere, prolate spheroid, generic surface mesh, basic pipe | Geometry/mesh fixtures or generation inputs | No route adapter found in this subtree | Do not force these into the four route pattern without confirming their intended lifecycle and acceptance scope. |

The tree contains 39 Python entrypoint files below case-specific `cpp/` directories across the pipe-bend, pipe-tee, straight-duct, and variable-section-duct families. These are adapter counts only; they are not counts of fully native C++ routes.

## Confirmed adapter observations

1. `grid/stl_to_gmsh/run_pipe_geometry_case.py` is already a shared orchestration service. It invokes `OneFLOW_Geometry_CLI` for native geometry, then currently invokes `generate_volume_mesh.py` for volume meshing. This is a real shared C++ geometry + Python meshing path, i.e. stage classification must remain HYBRID.
2. The 90-degree pipe-bend CPP route adapter delegates to `run_pipe_bend_route.py`; the generic pipe-bend CPP entrypoint delegates to the shared `run_pipe_geometry_case.py`. These are suitable places to consolidate route behavior rather than duplicate case implementations.
3. The C-bend diffuser route adapters delegate to `run_cpp_route.py` and the shared route runner. Its case geometry constructor is already in `codes/geometry/constructors`; do not recreate the sweep or plane-cut kernel in the case directory.
4. The straight rectangular diffuser CPP adapter delegates to `run_rectangular_diffuser_cpp_case.py`. Its inspected implementation uses the C++ CLI for geometry in some routes, but still calls Python `generate_volume_mesh` and, for OCC-to-STL, Python `occ_surface_export`. These are explicit remaining stage boundaries, not reasons to rewrite the geometry constructor.
5. The shared `StlCutRequest` supports a variable number of named planes and boundary assignments. Cases that still implement their own plane clipping should first be adapted to this request contract.

## Adoption states to use in the next pass

Each case-route-stage should be assigned exactly one state:

- **DIRECT** — existing shared C++ API already accepts the data; only call wiring is missing.
- **ADAPTER** — shared C++ API is suitable, but a small case-specific mapping is required (parameters, units, plane definitions, region names, or manifest).
- **CORE-GAP** — a required reusable algorithm or validation capability is genuinely absent.
- **SPECIAL-GEOMETRY** — the difference is a geometry-specific construction/constraint, not a generic mesh algorithm.
- **PYTHON-REFERENCE** — intentionally remains the independent reference implementation.
- **NOT-IN-SCOPE** — fixture or lifecycle not intended to use the full 3-D route.

For every ADAPTER or CORE-GAP item, record the exact input/output contract and the blocking mismatch. Do not infer a gap from the absence of a CPP-named file.

## Next implementation order

1. **Direct wiring first:** identify routes already producing the shared CORE's required STL/manifest/cut-request inputs and switch only their call sites to the existing native APIs.
2. **Small adapters second:** normalize case geometry parameters, cut planes, region/subregion names, and CFD boundary aliases into the existing request structs.
3. **Shared service boundary third:** move remaining common volume meshing and MSH validation from Python orchestration to `NativeStlVolumeMeshPipeline` / `NativeVolumeMeshPipeline` where their contracts match. Keep Python reference calls separate.
4. **Special cases last:** implement a shared CORE extension only when multiple cases expose the same missing capability; otherwise keep a narrowly scoped geometry adapter.
5. **Cross-case acceptance:** select geometrically distinct examples (e.g. pipe bend, straight duct, variable-section diffuser, and tee) and prove they call the same shared modules. Compare each independently against its Python Reference using semantic outputs, not byte-identical STL/MSH files.

## Verification boundary

This document is a static source-tree and adapter inspection. It does not claim that every route was executed, that every stage is already native C++, or that CI passed. Runtime classification must be confirmed from the implementation START/END events and route reports after each adapter change.
