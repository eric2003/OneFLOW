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

The current transition has provider-specific geometry front ends and one shared MSH reader. `grid/stl_to_gmsh/gmsh_mesh_reader.py` currently reads ASCII Gmsh MSH 2.2 and returns a common node map plus named TRI_3 physical-surface groups. OECD/NEA and Circular keep their own validation algorithms after this shared read.

| Provider | Geometry driver | MSH reader and geometry checks | Contract adapter |
|---|---|---|---|
| OECD/NEA | Native C++ driver creates OCC GEO and invokes Gmsh for MSH2.2 | Shared Python MSH2.2 reader; OECD provider runs analytic T-junction checks | Python extractor constructs Request v1 and calls this adapter |
| Circular | Python OCC route creates MSH2.2 | Shared Python MSH2.2 reader; Circular provider orients the shell and checks topology | Python provider constructs Request v1 and calls this adapter |
| Square | Python/C++ geometry routes | Provider-specific | Migration remains pending |

For OECD/NEA, the native C++ executable currently delegates MSH2.2 parsing
and OECD-specific analytic validation to its Python extraction command. The
parser call now uses the same shared MSH reader as Circular; the providers only
supply their required physical-group names and retain their own geometry checks.
The shared reader does not perform geometry validation or STL export. The
Circular provider uses the same request/result contract, but there is not yet
a native Circular T-junction C++ geometry CLI. It must be implemented and
tested before claiming Circular C++ parity.

The current contract adapter is
grid/stl_to_gmsh/pipe_tee_surface_export_contract.py.

### MSH format migration policy

- **Current:** generate and read ASCII Gmsh MSH 2.2 so the existing provider
  workflows remain stable during this refactor. The shared reader rejects
  other versions and binary MSH2 files explicitly.
- **Next:** add MSH 4.1 support through the same reader API and common data
  model. Its Entity-to-Physical-Group associations must be parsed correctly;
  MSH2 tag-position assumptions must not be reused.
- **Target default:** after both readers and providers are verified, make MSH
  4.1 the default and retain MSH 2.2 as a compatibility/fallback format.

```text
OECD/NEA:
  C++ OCC driver -> Gmsh MSH2.2 -> shared Python MSH2.2 reader
  -> OECD analytic validation -> Request v1 -> contract adapter -> exporter -> Result v1

Circular (current):
  Python OCC driver -> Gmsh MSH2.2 -> shared Python MSH2.2 reader
  -> Circular topology/orientation checks -> Request v1 -> contract adapter -> exporter -> Result v1

Future native implementation:
  C++ geometry provider + MSH reader/validator -> the same logical Request/Result
  -> native C++ exporter implementation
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
