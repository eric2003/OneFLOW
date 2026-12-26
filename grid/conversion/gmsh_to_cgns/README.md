# Gmsh-to-CGNS conversion template

This reusable conversion template is consumed by the Mesh-to-CFD Validation
Workbench and by the automated reader/conversion integration tests. It is
not a standalone manual GUI test Case.
The primary sample is ASCII MSH 4.1; the C++ reader also retains the legacy
ASCII MSH 2.x path. Binary MSH and MSH 4.0 are not currently supported.

MSH 4.1 ASCII conversion writes a real CGNS unstructured Zone for supported
first-order top-dimensional cells. It also maps first-order elements from
the immediately lower dimension through Gmsh Entities and Physical Names
into CGNS boundary element sections and BC_t point lists. The conversion recognizes
explicit Physical Group names such as `inflow`, `main_inflow`, `branch_inflow`, `outflow`, `wall`, `symmetry`, and `farfield`,
as well as directional cube patch names such as `xmin_inflow`, `ymin_wall`,
and `zmax_symmetry`, and port-specific names such as `leg_1_inflow` and
`port_b_outflow`, mapping them to the corresponding CGNS `BCType_t` values
while preserving the individual Physical Group names.
Unrecognized names remain
`BCTypeUserDefined`; names are never guessed from geometry or position. The writer reuses
OneFLOW's shared UnstructuredMeshData and UnstructuredCgnsZoneWriter, followed by the CgnsFactory / CgnsZbase file writer.
The bundled square sample writes four nodes, two TRI_3 cells, four BAR_2
boundary elements, and four named BC_t records. The
`grid/cube_single_hex.msh` fixture exercises the 3D hexahedral path with eight
nodes, one HEXA_8 cell, six QUAD_4 boundary elements, and six named BC_t
records. The `grid/two_tetrahedra_regions.msh` fixture exercises the
multi-cell tetrahedral path with five nodes, two TETRA_4 cells, six TRI_3
boundary elements, and wall/inflow/outflow BC_t patches. Its `fluid_domain`
Physical Volume identifies the top-dimensional cells; it is not emitted as a
boundary BC_t. For unstructured meshes, the writer assigns `EdgeCenter` to
2D boundary elements and `FaceCenter` to 3D boundary elements.

## Parameters

The Case parameters are in `script/grid.txt`:

```cpp
string sourceGridType = "gmsh";
string targetGridType = "cgns";
```

## Current reader contract

- MSH 4.1 ASCII: entity-block node and element sections; sparse node tags;
  parametric node coordinates; common element types 1-31.
- MSH 2.x ASCII: legacy line-oriented nodes and elements.
- Reject binary input, unsupported MSH revisions, unsupported element types,
  duplicate/non-positive tags, and element references to unknown nodes.
- Node coordinates, ordered connectivity, sparse source tags, entity ownership,
  `$Entities`, and quoted `$PhysicalNames` are parsed into the GmshMesh value model.
- Entity-to-physical-group membership is retained and used for lower-dimensional
  boundary elements. Periodicity, partition and ghost metadata are not yet mapped.

## Workbench execution

The Mesh-to-CFD Validation Workbench stages this template in an isolated
workspace after the selected STL-to-Gmsh producer has generated its MSH
artifact. The stage consumes that artifact through the normal OneFLOW Grid
task and writes the CGNS interchange file for the following CGNS-to-OneFLOW
stage. The checked-in template and fixtures are never used as runtime output
directories. Focused reader and conversion behavior is covered by automated
C++ integration tests; the full artifact handoff is covered by Workbench tests
and the external-tool integration workflow.

The current milestone is a first-order unstructured conversion path built
around a shared staging model and CGNS writer. The Gmsh reader does not pass
through SU2: it maps its GmshMesh value data into UnstructuredMeshData and
calls UnstructuredCgnsZoneWriter. The next engineering steps are to evolve
this limited staging model toward the fuller Mesh Core value contract, extend
three-dimensional and higher-order conversion coverage, and validate
round-trip semantics against additional real-world meshes. No Gmsh API is
used; the reader depends only on the MSH file format.


## MSH 4.1 reader progress

The C++ reader materializes node coordinates, source node and element IDs,
geometric entity ownership, physical names, entity-to-physical-group membership,
element types, and ordered connectivity. Quoted physical names may contain
spaces. The conversion path maps top-dimensional cells and first-order
codimension-one physical-group elements into UnstructuredMeshData and writes
the CGNS Unstructured Zone through UnstructuredCgnsZoneWriter. SU2 uses the
same writer through its own adapter; Gmsh does not use the SU2 parser or
Su2Grid as an intermediate mesh container. MSH 2.x remains on the validation-only
path; high-order cells and periodic/partition metadata are not yet converted.


## Read diagnostics

For MSH 4.1 ASCII input, the conversion entry point writes two companion
reports under the Case `results/` directory: `*.gmsh-read-report.json` for
machine-readable diagnostics and `*.gmsh-report.md` for a human-readable
English inspection report. Both reports are written to the Case-local `results/` directory, independently of the CGNS target filename. The Markdown report includes the overall summary,
physical groups, geometric entities, element-type counts, node and element
previews, coordinate bounds, TRI_3 area and XY orientation statistics, CGNS
output status, and current limitations. Markdown is the reviewable source
artifact; PDF can be generated from it when an archival or publication copy
is needed.

`READ_SUCCESS` means the reader accepted the file structure, preserved the
source node tags and ordered connectivity, and passed its structural checks.
It does not by itself guarantee that conversion succeeded. The companion
CGNS conversion test independently reopens the output and checks zone,
coordinate, cell-section, boundary-section and BC_t data.


## Current CGNS conversion scope

- Writes a standards-based unstructured CGNS Base and Zone for MSH 4.1 ASCII.
- Maps first-order LINE_2, TRI_3, QUAD_4, TETRA_4, HEXA_8, PENTA_6 and PYRA_5 top-dimensional cells.
- Preserves source node ordering and maps sparse node tags before CGNS one-based numbering.
- Writes coordinates, top-dimensional cell sections, supported codimension-one boundary sections, BC_t point lists, and a read-report sidecar.
- Uses CGNS `EdgeCenter` for 2D boundary elements and `FaceCenter` for 3D boundary elements; boundary point lists reference the corresponding boundary-element section.
- Maps explicit common names and role-suffixed port names (for example `leg_1_inflow`, `port_b_outflow`) to CGNS BCInflow/BCOutflow while preserving each Physical Group name. Unknown names remain BCTypeUserDefined.
- MSH 2.x is parsed but not yet materialized for CGNS output. High-order cells, periodicity, and partition metadata are not yet mapped.


## Boundary semantic mapping

The current two-dimensional square fixture defines four separate curve
Physical Groups. Their names are the explicit semantic contract consumed by
the conversion adapter:

| Physical Group | Geometric edge | CGNS BCType_t |
|---|---|---|
| `inflow` | Left | `BCInflow` |
| `outflow` | Right | `BCOutflow` |
| `symmetry` | Bottom | `BCSymmetryPlane` |
| `farfield` | Top | `BCFarfield` |

The converter does not infer these labels from coordinates. If a group has an
unrecognized name, its CGNS type remains `BCTypeUserDefined`. The original
Physical Group name is retained as the BC_t name. This is a format conversion
mapping only; flow values and solver-specific boundary state data are not
created by this mapping.



The 3D `cube_single_hex.msh` conversion fixture exercises six quadrilateral
boundary faces around one hexahedral cell:

| Physical Group | Geometric face(s) | CGNS BCType_t |
|---|---|---|
| `xmin_inflow` | XMin | `BCInflow` |
| `xmax_outflow` | XMax | `BCOutflow` |
| `ymin_wall` | YMin | `BCWall` |
| `ymax_farfield` | YMax | `BCFarfield` |
| `zmin_symmetry` | ZMin | `BCSymmetryPlane` |
| `zmax_symmetry` | ZMax | `BCSymmetryPlane` |

This is a deterministic conversion fixture, not yet a general STL-to-hex
algorithm or a standalone CFD Case. Its automated test checks the CGNS Base
and Zone dimensions, HEXA_8 and QUAD_4 sections, FaceCenter BC_t locations,
boundary-element references, and OneFLOW's reconstructed 3D unstructured
grid.

The `two_tetrahedra_regions.msh` fixture exercises the first multi-cell
TETRA_4 round trip. It contains two tetrahedra sharing one internal face and
six exterior TRI_3 faces:

| Physical Group | Exterior faces | CGNS BCType_t |
|---|---:|---|
| `wall` | 4 | `BCWall` |
| `inflow` | 1 | `BCInflow` |
| `outflow` | 1 | `BCOutflow` |
| `fluid_domain` | Top-dimensional volume | TETRA_4 section, not BC_t |

The conversion test reopens CGNS independently and compares the unordered
node sets of both TETRA_4 cells and all six TRI_3 faces. It resolves every
BC_t PointList element ID back to the corresponding TRI_3 connectivity and
checks the exact named face membership and `FaceCenter` location. This is a
small deterministic topology fixture; the generated pipe-bend MSH still
requires a separate real-case CGNS read-back run.


## Small-mesh fixture and test strategy

Keep this directory focused on the Gmsh-to-CGNS route template and its
route-owned input fixtures. The `grid/` subdirectory contains compact MSH
files used by reader and conversion integration tests. These fixtures are
not independent GUI Cases and do not need separate catalog entries.
Fixture-level coverage belongs in
`grid/interoperability/conversion_matrix.json`.

Use the smallest topology that proves each contract: one triangle for a basic
read, a four-node square for 2-D boundary semantics, one tetrahedron with four
triangular faces for 3-D boundary handling, and one cell per additional volume
family. High-order fixtures should initially verify parsing and ordered node
connectivity only; conversion tests must expect a clear unsupported-element
diagnostic until high-order CGNS mapping is implemented.

Separate the automated checks into three layers:

1. **Reader tests**: format/version, sparse node tags, entity ownership,
   Physical Group membership, element type and node count, ordered
   connectivity, and malformed-input diagnostics. These tests do not require
   CGNS.
2. **Conversion round-trip tests**: write a temporary CGNS file, reopen it
   through the CGNS API, and compare Base/Zone dimensions, coordinates,
   element sections, connectivity, BC_t names, BCType_t values, and point lists.
   Keep fixtures tiny and deterministic so these tests are suitable for CI.
3. **Workflow integration tests**: exercise the conversion template through
   an isolated Workbench stage, verify the generated CGNS artifact, and pass
   it to the CGNS-to-OneFLOW consumer. Keep this end-to-end path separate from
   fast parser unit tests.

Each fixture should state the exact capability it proves and its expected
node/element/section counts. Avoid one oversized mesh that mixes many
features: separate tiny fixtures make failures local and diagnostics clear.
## Interoperability route

The generic `GridConfig` conversion entry now supports both:

- `gmsh -> cgns`: write a CGNS interchange file.
- `gmsh -> oneflow`: compose the same CGNS writer with the CGNS reader and
  OneFLOW unstructured-grid construction. The intermediate file is retained
  as `results/<source-stem>.gmsh-to-oneflow.cgns`.

The composed route is intentionally not a second direct Gmsh runtime
converter. It exercises the CGNS serialization boundary and keeps one
authoritative Gmsh-to-CGNS mapping. It retains
`results/<source-stem>.gmsh-to-oneflow.cgns` as the interchange artifact and
writes the native OneFLOW grid to the configured `targetFile`; when no
native target is configured, the default is
`results/<source-stem>.oneflow.grid`. These outputs must remain separate:
the OneFLOW binary writer must never overwrite the CGNS input. The automated
test checks both files and independently inspects the OneFLOW unstructured
grid (nodes, cells, faces and coordinates). Its current input scope remains
MSH 4.1 ASCII and the first-order element families listed above. The
conversion matrix in `grid/interoperability/conversion_matrix.json` is the
central inventory of supported routes.


## Two-cell topology fixture

The generic STL pipeline runs Gmsh 4.15.2 on both Linux and Windows. The
Windows Mesh-to-CFD validation workflow consumes its generated MSH through
Gmsh-to-CGNS conversion, CGNS-to-OneFLOW ingestion and the configured
`oneflow_cfd_solve` smoke stage. The solver stage reuses the existing laminar
flat-plate controls with a 3-D runtime dimension override; it verifies pipeline
execution only, not internal-flow physical accuracy, convergence or grid
independence.

The `grid/two_quads.msh` fixture contains two adjacent QUAD_4 cells and
verifies that the shared internal interface is not exported as an external
boundary condition. It also checks that named Physical Groups may span
multiple geometric curve entities.

The fixture is consumed by the automated
`GmshTwoQuadsOneFlowTest`, which writes its CGNS interchange file and native
OneFLOW grid into a temporary directory. It is not exposed as a separate GUI
Case. See `docs/source/grid_conversion_cases.rst` for its topology and
acceptance criteria.


## Run-result reports

A successful Gmsh-to-CGNS conversion writes <stem>.run-report.json using
the shared oneflow.run-report version 1 envelope. The concise terminal
summary gives an explicit SUCCESS verdict and marks MSH reading and CGNS
writing as PASS. CGNS read-back and mesh-quality acceptance are
NOT_CHECKED; CFD validation is NOT_RUN. The detailed
.gmsh-read-report.json and .gmsh-report.md inspection files remain
available alongside it.

The Mesh-to-CFD Validation consumer writes a checksum-bound
``<output.cgns>.geometry-lineage.json`` companion after successful conversion.
It carries the verified source STL and Gmsh MSH lineage without modifying the
CGNS file format. See ``docs/source/mesh_to_cfd_validation.rst``.


## Crawford Y-junction boundary conversion fixtures

Two compact MSH 4.1 topology fixtures exercise the shared Gmsh-to-CGNS
conversion contract for the Crawford flow-role patterns. The dividing fixture
contains one inflow face and two outflow faces; the combining fixture contains
two inflow faces and one outflow face. Both retain three wall faces and two
tetrahedral fluid cells. These fixtures are topology-only and are not substitutes
for converting the actual OCC-generated Y-junction meshes.

The Python OCC geometry tests independently verify the stable
`leg_1`/`leg_2`/`leg_3` to `inflow`/`outflow` assignments. Together,
the tests cover geometry-role mapping and downstream CGNS BCType_t / FaceCenter
point-list mapping without claiming that CGNS group names preserve port identity.
