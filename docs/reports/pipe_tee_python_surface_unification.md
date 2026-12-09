# Python T-Junction Surface Pipeline Unification

**Status:** First shared implementation primitive added on `hexin`.  
**Scope:** Circular Duct, OECD/NEA–Vattenfall Circular Duct, and Square Duct.

## Goal

Build one Python surface-processing pipeline that can support the three
T-junction geometries without merging their geometry construction algorithms.
The common implementation must be useful beyond these three examples: geometry
providers supply wall triangles, three stable port-face collections and
geometry-specific evidence; shared code handles only the genuinely common
surface-region contract.

This work does not change C++ or introduce a STEP/BREP exchange layer.

## Separation of responsibilities

| Responsibility | Shared or geometry-specific | Rule |
|---|---|---|
| Geometry construction | Geometry-specific | Keep OCC cylinder union, explicit square facets and each geometry's dimensions in their own provider. |
| Source surface triangulation | Geometry-specific | Do not force square planar facets through cylindrical reparameterization. |
| Circular wall reparameterization | Circular-specific | Keep boundary-loop extraction, loop-to-port matching, cap reconstruction and seam orientation in the Circular workflow. |
| OECD analytic checks | OECD-specific | Keep port-plane, area, centroid, radius, cylinder-wall and internal-overlap checks with the OECD geometry contract. |
| Square shell checks | Square-specific | Keep planar construction, signed volume and closed-edge checks with the Square provider. |
| Port role mapping | Shared | Map `main_left`, `main_right`, and `branch` through the three common operating modes. |
| STL region artifacts | Shared | Write closed STL, `wall/inflow/outflow`, three named port subregions and checksum-bound `region_manifest.json`. |
| Wall planar annotations | Provider-supplied extension | Square may add `wall_planar_*` subregions without changing the common aggregate regions. |
| Volume meshing | Existing shared stage | Continue using the existing region-aware STL-to-Gmsh path; this task does not change its algorithm. |

## First code increment

Added `grid/stl_to_gmsh/pipe_tee_surface_regions.py` with two public operations:

- `map_port_regions(...)`: validates the three stable port identities and maps them to aggregate roles and mode-specific named subregions.
- `export_pipe_tee_surface_regions(...)`: writes the closed STL, aggregate region STLs, named port STLs, optional provider-owned wall subregions, and the existing version-1 region manifest.

The module accepts triangle coordinates, not geometry names, file paths to per-case runners, OCC entities or Gmsh entity tags. It therefore has no Circular/OECD/Square conditionals.

The first regression tests cover all operating modes, manifest checksums, additive Square-style wall annotations, missing ports and degenerate triangles.

## Function-level consolidation inventory

| Existing implementation | Keep local | Candidate for shared pipeline |
|---|---|---|
| `circular_tee_occ.py` | MSH2/OCC extraction, uniform subdivision, shell orientation and Circular geometry sidecar | Convert oriented node-index faces to triangle coordinates, then delegate region/STL writing. |
| `generate_pipe_tee.py` (OECD) | MSH2 extraction and OECD analytic geometry validation | Convert physical groups to stable port identities, then delegate region/STL writing. Keep OECD geometry sidecar and its extra validation evidence local. |
| `generate_square_tee.py` | Explicit planar facet construction, signed-volume and shell-edge checks, coplanar wall-patch discovery | Delegate operating-mode mapping and STL/manifest serialization; pass `wall_planar_*` as additional subregions. |
| `run_routes.py` (Circular) | Remeshed-wall boundary loops, cap triangulation, seam winding and remeshing evidence | After Circular-specific reconstruction, delegate final region artifacts where the result has the same stable wall/port inputs. |

## Acceptance sequence

1. Integrate the shared exporter into Square first. It is the geometry-independent test: no OCC, cylinder logic or reparameterization is allowed in this path.
2. Integrate OECD/NEA next. Verify the benchmark geometry values and all existing analytic validation remain unchanged.
3. Integrate Circular OCC-to-STL and the Circular remeshed-wall integration last. Preserve the currently validated Circular reparameterization and cap-reconstruction behavior.
4. Run focused Python tests after each integration, then the complete T-junction Python suite and coarse-mesh three-geometry smoke validation.
5. Update this document with exact test commands, observed results and any remaining geometry-specific exceptions.

## Invariants

- Do not change geometry dimensions, terminal locations, source mesh size or volume mesh size as part of this refactor.
- Keep `source_surface_mesh_size` distinct from `volume_mesh_size`.
- Do not introduce `preserve` as a surface-topology fallback; retain the validated `reparametrize` policy where it is currently used.
- Preserve the three stable port identities independently of operating mode.
- Keep generated files outside the source tree, under the existing `.oneflow` workspaces.
- A shared exporter pass is not a full T-junction pass: acceptance also requires each geometry's own analytic and topological validation plus the common TETRA_4/Physical Group checks.
