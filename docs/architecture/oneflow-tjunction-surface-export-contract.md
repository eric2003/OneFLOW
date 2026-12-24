# T-Junction Surface Export Contract

## Purpose

The T-junction surface-region exporter is a geometry-independent boundary shared
by Square, Circular, and OECD/NEA geometry providers. Geometry providers remain
responsible for constructing and validating their surfaces. The exporter owns
the common port-role mapping and the STL/region artifacts.

The Python reference exporter remains independent so it can serve as a
comparison implementation. The native C++ exporter is also implemented and
uses the same versioned request/result semantics. Provider adapters may build
Request v1 directly or translate a native MSH mesh into that request; both
paths converge on the same C++ request processor and artifact writer.

## Ownership

| Responsibility | Geometry provider | Common exporter |
|---|---:|---:|
| Geometry construction and triangulation | Yes | No |
| Analytic and topology validation | Yes | No |
| Stable port identities (main_left, main_right, branch) | Supplies | Validates |
| Common ASCII MSH 4.1/2.2 node/physical-surface parsing | Supplies file | Shared MSH reader |
| Operating-mode role mapping | No | Yes |
| Closed STL serialization | No | Yes |
| wall, inflow, outflow aggregation | No | Yes |
| Port subregion serialization | No | Yes |
| Optional geometry-specific wall_* annotations | Supplies | Serializes |
| Region manifest and SHA256 records | No | Yes |

There must not be a second C++ implementation of common STL serialization,
region aggregation, port mapping, or manifest generation. Geometry providers
may retain geometry construction, source-mesh parsing, and geometry-specific
validation.

## Wire contract, version 1

The JSON request has this shape:

```json
{
  "schema": "oneflow.tjunction-surface-export-request",
  "version": 1,
  "output": "absolute-or-working-directory-relative/path/to/surface.stl",
  "operating_mode": "main_left_branch_inlets",
  "wall_faces": [[[0, 0, 0], [1, 0, 0], [0, 1, 0]]],
  "port_faces": {
    "main_left": [[[0, 0, 1], [1, 0, 1], [0, 1, 1]]],
    "main_right": [[[0, 0, 2], [1, 0, 2], [0, 1, 2]]],
    "branch": [[[0, 0, 3], [1, 0, 3], [0, 1, 3]]]
  },
  "additional_subregions": {}
}
```

All three stable port identities are required. wall_faces and each port face
array must be non-empty, and each triangle must contain three finite 3D points.
The exporter validates triangle degeneracy and operating mode. Geometry-specific
closed-shell, orientation, and analytic checks remain the provider's
responsibility.

additional_subregions is optional. Names must be unique and use the wall_
prefix. These annotations do not change the aggregate wall/inflow/outflow
partition.

The result has schema oneflow.tjunction-surface-export-result, version 1,
and contains status, STL and manifest paths, closed-surface SHA256, region
and subregion records, and surface triangle counts. Each region record carries
its file name, SHA256, and triangle count. Each subregion additionally carries
its parent region.

## Current implementation and migration

The Python reference reader and exporter remain independent. The native C++
reader and exporter implement the corresponding C++ route. Both readers
support ASCII MSH 4.1 and MSH 2.2; MSH 4.1 is the default and MSH 2.2 is an
explicit compatibility format. Provider-specific geometry construction,
analytic checks, and topology/orientation validation remain at the case
boundary.

The C++ exporter has two provider-facing entry points:

- `ExportTjunctionSurfaceRequest(requestFile, resultFile)` reads and validates
  Request v1, then writes the closed STL, aggregate regions, named subregions,
  checksums, manifest, and Result v1.
- `ExportTjunctionSurfaceMesh(mesh, output, operatingMode, resultFile)`
  translates MSH Physical Surface groups to the stable port identities,
  builds the same Request v1 document, and delegates to
  `ExportTjunctionSurfaceRequest()`. This is an MSH adapter, not a second
  serializer or a separate export implementation.

Geometry providers that already own triangle faces may construct Request v1
directly. Providers that own a Gmsh mesh may use the MSH adapter. The two
front-end forms deliberately converge before artifact generation.

| Provider / route | Geometry and validation owner | Native C++ export boundary |
|---|---|---|
| OECD/NEA Python reference | Python OCC, shared Python MSH reader, OECD analytic port/wall checks | Independent Python Request v1 reference adapter |
| OECD/NEA native C++ OCC routes | Native C++ OCC driver, native MSH 4.1/2.2 reader, OECD analytic port/wall checks | Native C++ provider constructs Request v1 and calls `ExportTjunctionSurfaceRequest` |
| Circular Python reference | Python OCC/manual reference geometry, Python MSH reader, Circular topology/orientation checks | Independent Python reference exporter |
| Circular native C++ OCC → STL | Native C++ OCC surface CLI and C++ MSH reader | `ExportTjunctionSurfaceMesh` adapts Physical Groups to Request v1; native C++ volume mesher follows |
| Circular native C++ Generic Planar Cut | Native C++ OCC source shell, common multi-plane cut implementation, native C++ volume mesher | Source shell uses the same MSH-to-Request-v1 adapter; cutting uses the separate `oneflow.generic-multi-plane-cut-request` contract |
| Circular native C++ Manual STL | Explicit native C++ alias/reuse of the OCC → STL route | Same C++ exporter path; this is not an independent Manual STL geometry algorithm |
| Square native C++ Manual STL | Square-specific named analytic triangle patches and closed-shell/orientation checks | Provider constructs Request v1 directly and calls `ExportTjunctionSurfaceRequest` |
| Square native C++ OCC → STL | Square OCC geometry, native MSH reader, shell orientation checks | `ExportTjunctionSurfaceMesh` adapts Physical Groups to Request v1 |
| Square / Circular / OECD OCC Native | Direct OCC volume meshing | Surface exporter is intentionally bypassed because these routes do not create an STL-reimport surface |

For the OECD/NEA native C++ provider, the executable reads the generated
surface mesh through `ReadGmsh22AsciiMesh` or `ReadGmsh41AsciiMesh`, selected
from its file header, performs the OECD-specific analytic port and wall
checks, constructs Request v1, and calls the native
`ExportTjunctionSurfaceRequest` implementation. Both MSH formats map to the
same node/group data contract; neither implementation silently downgrades a
mesh or takes over the independent Python reference route.

For Circular and Square, `ExportTjunctionSurfaceMesh` is the shared MSH
adapter. It maps operating-mode-specific physical names to stable
`main_left`, `main_right`, and `branch` identities, serializes the
normalized Request v1, and delegates to the same request processor. The
Square Manual STL front end supplies its named triangles directly. The
Circular native C++ Manual STL route is explicitly an OCC → STL alias; the
Python reference remains independently implemented.

Generic Planar Cut is not another T-junction exporter. Its
`oneflow.generic-multi-plane-cut-request` contract describes geometric
cutting planes and region assignments. The source surface is first exported
through the shared T-junction contract; the blind-input cutter then consumes
only the STL and the multi-plane request. Two, three, or more planes must use
the same generic cutting implementation, with the plane set supplied as data.

The common adapter and writer are now integrated into the native C++ provider
paths described above. This is code integration, not a blanket claim that all
routes have passed full geometry and Mesh-to-CFD acceptance. Route-level
runtime evidence, artifact integrity, downstream CGNS conversion, OneFLOW
mesh ingestion, and bounded CFD smoke results must be recorded separately.
A smoke run checks execution and handoff; it does not establish physical
accuracy.

The current Python reference adapter is
`grid/stl_to_gmsh/pipe_tee_surface_export_contract.py`.

### MSH format policy

- **Default and production policy:** MSH 4.1 is used for all normal surface and volume mesh generation. Production route adapters must not select MSH 2.2.
- **Backup compatibility:** MSH 2.2 readers and explicit `--msh-version 2.2` switches remain available for legacy-file recovery and external interoperability. They are not part of the normal OneFLOW route workflow; do not add new MSH 2.2 dependencies.
- **Parsing contract:** Python and native C++ readers dispatch from the file header and map both ASCII formats into the same physical-group/triangle contract. Neither parser silently downgrades a mesh.
- **Verification:** CI must exercise both formats, including sparse/non-contiguous entity tags in MSH 4.1 and explicit MSH 2.2 compatibility.

```text
Native C++ MSH-backed provider:
  case geometry + case validation
  -> Gmsh MSH 4.1/2.2 -> native C++ MSH reader
  -> ExportTjunctionSurfaceMesh adapter
  -> Request v1 -> ExportTjunctionSurfaceRequest
  -> common STL / regions / subregions / manifest -> Result v1

Native C++ triangle-backed provider:
  case geometry + case validation
  -> Request v1 -> ExportTjunctionSurfaceRequest
  -> common STL / regions / subregions / manifest -> Result v1

Generic Planar Cut:
  shared T-junction source export -> closed STL + region manifest
  -> oneflow.generic-multi-plane-cut-request
  -> shared blind-input multi-plane cutter -> cut STL + fresh manifest
```

The native C++ and Python reference paths must continue to produce equivalent
logical region/port semantics without sharing implementation code. Any
case-specific discrepancy must be diagnosed against the independent Python
reference and the provider's geometry checks, not hidden by weakening the
common exporter contract.
## Verification

Run the focused tests from the repository root:

```bash
python -m unittest grid.tests.python.stl_to_gmsh.test_gmsh_mesh_reader
python -m unittest grid.tests.python.stl_to_gmsh.test_pipe_tee_surface_export_contract
python -m unittest grid.tests.python.stl_to_gmsh.test_pipe_tee_geometry
python -m unittest grid.tests.python.stl_to_gmsh.test_circular_tee_comparison
python -m unittest grid.tests.python.stl_to_gmsh.test_square_pipe_tee
```
