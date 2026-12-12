# T-Junction Surface Export Contract

## Purpose

The T-junction surface-region exporter is a geometry-independent boundary shared
by Square, Circular, and OECD/NEA geometry providers. Geometry providers remain
responsible for constructing and validating their surfaces. The exporter owns
the common port-role mapping and the STL/region artifacts.

The current Python implementation is an intentional transition layer. It is
not the target language architecture. The request/result contract is designed
to remain usable when the exporter is reimplemented in native C++.

## Ownership

| Responsibility | Geometry provider | Common exporter |
|---|---:|---:|
| Geometry construction and triangulation | Yes | No |
| Analytic and topology validation | Yes | No |
| Stable port identities (main_left, main_right, branch) | Supplies | Validates |
| Common ASCII MSH2.2 node/physical-surface parsing | Supplies file | Shared MSH reader |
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

The current transition has provider-specific geometry front ends and a
shared logical surface-reader contract. The Python
`grid/stl_to_gmsh/gmsh_mesh_reader.py` and native C++ mesh reader both expose
ASCII MSH 2.2 and MSH 4.1 parsing into physical-surface groups. OECD/NEA
currently opts into either format explicitly; MSH 2.2 remains the default so
this addition does not take over the established workflow. OECD/NEA and
Circular retain their own validation algorithms after the read.

| Provider | Geometry driver | MSH reader and geometry checks | Contract adapter |
|---|---|---|---|
| OECD/NEA Python reference | Python OCC route creates MSH 2.2 or 4.1 when explicitly selected | Shared Python reader dispatches by MSH header; OECD analytic checks | Python constructs Request v1 and calls the Python reference adapter |
| OECD/NEA native C++ | Native C++ driver creates OCC GEO and invokes Gmsh for MSH 2.2 or 4.1 when explicitly selected | Native C++ reader dispatches to the matching MSH parser; equivalent OECD analytic checks | Native C++ constructs Request v1 and calls `ExportTjunctionSurfaceRequest` |
| Circular | Python OCC route creates MSH2.2 | Shared Python MSH2.2 reader; Circular provider orients the shell and checks topology | Python provider constructs Request v1 and calls this adapter |
| Square | Python/C++ geometry routes | Provider-specific | Migration remains pending |

For OECD/NEA, the native C++ executable reads the generated surface mesh
through `ReadGmsh22AsciiMesh` or `ReadGmsh41AsciiMesh`, selected from its
file header, performs the OECD-specific analytic port and wall checks,
constructs Request v1, and calls the native
`ExportTjunctionSurfaceRequest` implementation. The Python reference exposes
the same version selector and maps both formats into the same node/group data
contract. These interfaces are additive: selecting MSH 4.1 is opt-in, and
neither implementation changes its default or takes over the other's route.

Circular still uses its Python OCC provider and Python reference exporter.
The common request/result contract is available to the C++ implementation,
but a native Circular T-junction geometry CLI and independent C++ parity tests
remain pending. Square migration also remains pending.

The current contract adapter is
grid/stl_to_gmsh/pipe_tee_surface_export_contract.py.

### MSH format migration policy

- **Available now:** OECD/NEA Python and native C++ interfaces accept
  `--msh-version 2.2` or `--msh-version 4.1`. The readers dispatch from the
  file header and preserve the same physical-group/triangle contract.
- **Current default:** MSH 2.2 remains selected when the option is omitted.
  This deliberately preserves existing output behavior and does not switch
  the production route to MSH 4.1.
- **Next step (separate change):** exercise both versions end-to-end on Linux
  and Windows, compare physical-group mappings and geometry validation, then
  decide when to promote MSH 4.1 to the default. Circular and Square providers
  are not migrated by this additive OECD/NEA interface change.

```text
OECD/NEA Python reference:
  Python OCC driver -> Gmsh MSH 2.2 (default) or 4.1 (opt-in)
  -> shared Python MSH reader -> OECD analytic validation
  -> Request v1 -> Python reference exporter -> Result v1

OECD/NEA native C++:
  C++ OCC driver -> Gmsh MSH 2.2 (default) or 4.1 (opt-in)
  -> native C++ MSH reader -> OECD analytic validation
  -> Request v1 -> native C++ exporter -> Result v1

Circular (unchanged):
  Python OCC driver -> Gmsh MSH2.2 -> Python MSH2.2 reader
  -> Circular topology/orientation checks -> Request v1 -> Python reference exporter -> Result v1
```

The current integration must not change verified OECD/NEA output behavior.
The future native C++ exporter must consume and produce the same logical
request/result schema and pass the same contract tests. Square-specific
failures remain separate defects and must be diagnosed against the Python
reference rather than hidden by changing the common exporter.
## Verification

Run the focused tests from the repository root:

```bash
python -m unittest grid.tests.python.stl_to_gmsh.test_gmsh_mesh_reader
python -m unittest grid.tests.python.stl_to_gmsh.test_pipe_tee_surface_export_contract
python -m unittest grid.tests.python.stl_to_gmsh.test_pipe_tee_geometry
python -m unittest grid.tests.python.stl_to_gmsh.test_circular_tee_comparison
python -m unittest grid.tests.python.stl_to_gmsh.test_square_pipe_tee
```
