# Python T-Junction Surface Pipeline Unification

**Status:** Shared exporter implemented; Square Duct integrated first on `hexin`; test execution registry updated.  
**Scope:** Circular Duct, OECD/NEA–Vattenfall Circular Duct, and Square Duct.

## Goal

Build one Python surface-processing pipeline that supports the three
T-junction geometries without merging their geometry construction algorithms.
Geometry providers supply wall triangles, three stable port-face collections
and geometry-specific evidence; shared code handles the common surface-region
contract.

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

## Shared implementation

Added `grid/stl_to_gmsh/pipe_tee_surface_regions.py`:

- `map_port_regions(...)` validates the stable port identities and maps them to aggregate roles and mode-specific subregions.
- `export_pipe_tee_surface_regions(...)` writes the closed STL, aggregate region STLs, named port STLs, optional provider-owned wall subregions and the existing version-1 region manifest.
- The module consumes triangle coordinates and contains no geometry-family conditionals.

The Square Duct generator now uses this shared exporter. Its geometry construction,
signed-volume check, closed-edge check and coplanar wall-patch detection remain
local. Its `wall_planar_*` files are passed as additive annotations; they do
not alter the common aggregate regions.

## Function-level consolidation inventory

| Existing implementation | Keep local | Shared pipeline responsibility |
|---|---|---|
| `generate_square_tee.py` | Explicit planar facet construction, signed-volume and shell-edge checks, coplanar wall-patch discovery | Integrated: operating-mode mapping and STL/manifest serialization. |
| `generate_pipe_tee.py` (OECD) | MSH2 extraction and OECD analytic geometry validation | Convert physical groups to stable port identities, then delegate region/STL writing. Keep OECD geometry sidecar and validation evidence local. |
| `circular_tee_occ.py` | MSH2/OCC extraction, uniform subdivision, shell orientation and Circular geometry sidecar | Convert oriented node-index faces to triangle coordinates, then delegate region/STL writing. |
| `run_routes.py` (Circular) | Remeshed-wall boundary loops, cap triangulation, seam winding and remeshing evidence | After Circular-specific reconstruction, delegate final region artifacts where the result has the same stable wall/port inputs. |

## Acceptance sequence

1. **Square Duct:** integrate and test the common exporter first. This checks that the shared code does not depend on OCC, cylinders or reparameterization.
2. **OECD/NEA–Vattenfall:** integrate next. Verify benchmark dimensions and all existing analytic validation remain unchanged.
3. **Circular Duct:** integrate OCC-to-STL and remeshed-wall integration last. Preserve the validated Circular reparameterization and cap-reconstruction behavior.
4. Run focused tests after each integration, then the complete T-junction Python suite and coarse-mesh three-geometry smoke validation.
5. Record exact commands, observed results and remaining exceptions here.

## Invariants

- Do not change geometry dimensions, terminal locations, source mesh size or volume mesh size as part of this refactor.
- Keep `source_surface_mesh_size` distinct from `volume_mesh_size`.
- Do not introduce `preserve` as a surface-topology fallback; retain the validated `reparametrize` policy where it is currently used.
- Preserve the three stable port identities independently of operating mode.
- Keep generated files outside the source tree, under the existing `.oneflow` workspaces.
- A shared exporter pass is not a full T-junction pass: acceptance also requires each geometry's own analytic and topological validation plus the common TETRA_4/Physical Group checks.
