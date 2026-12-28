# STL import and surface diagnostics

This package owns STL file-format handling, non-destructive surface inspection,
and blind-input planar cutting of closed triangle shells. It does not own CAD
reconstruction, analytic geometry generation, or volume meshing.

## Import and inspection layers

- `reader.py`: ASCII and binary STL parsing. Facet coordinates are preserved;
  parsing does not weld vertices or infer topology.
- `validation.py`: scale-aware diagnostics after temporary tolerance-based
  vertex welding. It reports degenerate/duplicate facets, boundary and
  non-manifold edges, orientation conflicts, connected components, closedness,
  Euler characteristic/genus where applicable, and signed volume.
- `surface.py`: shared topology operations and vertex welding.
- `surface_cut.py`: blind-input triangle/plane clipping and simple cap triangulation.
- `surface_regions.py`: STL artifact writing and named-region manifest serialization.
- The region-aware Gmsh converter welds vertices across all imported region patches with the configured tolerance, then rewrites every patch as binary STL using the same canonical coordinates and float32 serialization. This prevents mixed ASCII/binary-float32 inputs from leaving near-coincident, disconnected region boundaries.
- `inspect.py`: standalone JSON report command. It never repairs the source,
  assigns inlet/outlet/wall semantics, or generates a mesh.
- `run_case.py`: Python reference runner for focused STL reader Cases.

## Inspect an arbitrary STL

```sh
python grid/stl_import/inspect.py --input path/to/model.stl --output path/to/stl_report.json
```

The default weld tolerance is 1e-9 times the bounding-box diagonal, with a
1e-12 numerical floor. Override it with `--weld-tolerance` in model units.
STL does not encode units; the report marks units as unknown and never silently
converts coordinates.

Report status:
- `valid`: no detected degenerate/duplicate facets, non-manifold edges or
  orientation conflicts; one connected component.
- `warning`: readable and inspectable, but open or multi-component. Open
  surfaces may be intentional and are not import failures.
- `invalid`: detected degenerate/duplicate facets, non-manifold edges or
  inconsistent edge orientation need attention.

`volume_mesh_ready` is stricter than readable: it requires one closed,
edge-manifold, consistently oriented component with positive signed volume.
Genus is reported, not restricted to zero. Self-intersection testing is not
performed in this stage. No repair or CFD boundary inference is performed.


## Shared open-surface remeshing primitives

`surface_remesh.py` contains geometry-neutral operations for workflows that
remesh an open wall surface before rebuilding its planar cut caps:

- `extract_boundary_loops` welds triangle vertices with an explicit,
  scale-aware tolerance and rejects branched or non-manifold boundaries.
- `match_boundary_loops_to_planes` assigns each remeshed boundary loop to
  exactly one original plane using point-to-plane residuals. It supports
  oblique planes and does not infer a plane from axis-aligned bounding boxes.
- `validate_planar_loop` checks planarity and non-zero projected area in a
  local basis derived from the supplied plane normal.
- `rebuild_planar_caps` uses Gmsh's 2-D surface mesher to triangulate each
  cap while retaining every remeshed wall-boundary vertex as a seam vertex.
  The caller owns Gmsh initialization, wall remeshing, cap/wall orientation,
  artifact serialization and final closed-shell validation.

Run the focused regression with:

```sh
python -m unittest grid.tests.python.stl_import.test_surface_remesh
```

These are deliberately lower-level shared primitives, not a case-specific
pipeline. A complete cut-surface remeshing workflow must also preserve the
original plane request and named subregion mapping, orient each cap opposite
to its wall seam, verify exact seam-edge coverage, rewrite all STL manifests
and hashes, and independently validate the resulting closed shell before
volume meshing. The Circular Tee route now uses the shared boundary-loop
extractor; subsequent integration will move its cap reconstruction and the
Y-Junction route onto the same generic pipeline after their plane metadata and
artifact contracts are aligned.

## Stage A: inspect the canonical cylinder without patch metadata

The generic inspector is also used as a deliberately blind baseline for the
internal-flow cylinder. It receives only the checked-in binary STL; it does
not open the sibling `model.geometry.json`, use patch indices, infer inlet or
outlet semantics, call Gmsh, or modify the source geometry.

On Windows PowerShell:

```powershell
python grid/stl_import/inspect.py --input grid/stl_to_gmsh/3d/fixtures/cylinder_internal_flow/automatic_tetrahedra/python/input/model.stl --output "$env:USERPROFILE/.oneflow/grid-development/stl-inspection/cylinder_internal_flow/stage_a_report.json"
```

On Linux:

```sh
python grid/stl_import/inspect.py --input grid/stl_to_gmsh/3d/fixtures/cylinder_internal_flow/automatic_tetrahedra/python/input/model.stl --output "$HOME/.oneflow/grid-development/stl-inspection/cylinder_internal_flow/stage_a_report.json"
```

The regression test runs this same CLI against the checked-in STL and checks
that the surface is one closed, consistently oriented, genus-zero component
with no boundary or non-manifold edges. The report is independent of CFD patch
classification; Stage B uses explicit user-specified cutting planes, as described below.


## Generic plane cutting and artifact serialization

The blind-input workflow separates three responsibilities:

- `surface_cut.py` performs geometric clipping, boundary-loop extraction and
  cap triangulation. It accepts triangles and explicit planes; it does not
  read files, write reports, or assign CFD region names.
- `surface_regions.py` writes the wall, inlet, outlet and closed-surface STL
  artifacts and the hash-bearing `region_manifest.json`. It maps inlet/outlet
  to the downstream `inflow`/`outflow` vocabulary.
- `cut_surface_cli.py` handles command-line arguments, STL input and the
  operation report. Case runners can reuse the geometry and serialization
  layers without duplicating file-writing or manifest rules.

The cutter is tested against four plane/topology relationships: triangle
interior intersections, existing-vertex coincidence, existing-edge
coincidence, and complete sampled-station-ring coincidence. A station-aligned
cut must preserve the original ring coordinates and cap area; it must not be
moved to an interval midpoint. If a cut plane coincides with a complete,
correctly oriented source end cap, the cutter reuses that cap and does not
append a duplicate. A coplanar patch is reused only when its complete perimeter
matches the retained side surface; partial, branched, multiply connected or
wrongly oriented patches are rejected rather than silently relabelled.

The source STL is an immutable input; the cutter writes a derived result and
does not move or overwrite the original inlet/outlet geometry. Case-defined
port positions and cut-plane positions remain separate inputs. The cutter
consumes the exact cut-plane coordinates supplied by the case runner and
never snaps a new cut to a nearby source port. For example, a source inlet at
`x = 0.0` can remain unchanged in the input asset while a new cut at `x = 0.1`
becomes the generated `inflow` region. If a cut exactly coincides with a source
cap, that cap may be reused as geometry, but the resulting region name still
comes from the configured cut role. `inflow`/`outflow` are provisional mesh
region labels; the CFD case may assign its actual boundary conditions later.

The current cap triangulator supports exactly one simple closed boundary loop
per cutting plane. Non-circular loops (including oblique elliptical sections)
and different inlet/outlet sizes are supported. Holes, multiple loops on one
plane and self-intersecting loops are not supported and are rejected.

## Python reference tests

```sh
python -m unittest grid.tests.python.stl_import.test_surface_validation
python -m unittest grid.tests.python.stl_import.test_surface_cut_topology_cases
```

Do not run a checked-in Case in place; generated results must remain outside
the repository.


## Stage B1-B3: cut the analytic cylinder

The first cutting implementation deliberately starts from an explicit
analytic definition rather than the STL manifest or patch indices. The axis
is X, the centerline is y=z=0, and the lateral surface satisfies:

    y^2 + z^2 = R^2

A plane x=c intersects the cylinder in the circle:

    (x,y,z) = (c, R cos(theta), R sin(theta))

For the standard example, choose x=-1.5 and x=+1.5. Retain only the lateral
surface between those planes. Do not create end caps. This produces one
connected open surface with exactly two boundary loops.

On Windows PowerShell, run:

    python grid/stl_import/analytic_cylinder.py --cut-start -1.5 --cut-end 1.5 --output-stl "$env:USERPROFILE/.oneflow/grid-development/stl-cutting/cylinder_internal_flow/cylinder_cut.stl" --report "$env:USERPROFILE/.oneflow/grid-development/stl-cutting/cylinder_internal_flow/cut_report.json"

Then run the generic Stage A inspector independently:

    python grid/stl_import/inspect.py --input "$env:USERPROFILE/.oneflow/grid-development/stl-cutting/cylinder_internal_flow/cylinder_cut.stl" --output "$env:USERPROFILE/.oneflow/grid-development/stl-cutting/cylinder_internal_flow/stage_a_report.json"

On Linux, replace the output root with
$HOME/.oneflow/grid-development/stl-cutting/cylinder_internal_flow/.

The default discretization is 48 circumferential by 12 axial divisions. The
cut report records the analytic parameters. The separate Stage A report
re-reads only the generated STL and verifies two boundary loops, 48 edges per
loop, one connected surface component, and no non-manifold edges. The open
surface is intentionally not volume-mesh-ready.

This analytic cylinder workflow remains a separate, geometry-aware
reference path. The blind-input generic plane cutter is implemented in
`surface_cut.py` and documented above; it accepts arbitrary closed STL
shells subject to the one-simple-loop-per-plane limitation. The two workflows
must not be conflated: the analytic path knows the cylinder equation, while
the generic path knows only triangles and explicit cutting planes.


## Analytic cylinder cut-to-CFD workflow

The Mesh Generation Workbench exposes a dedicated **Cylinder Cutting & CFD** entry for the `geometry.cylinder.internal_flow` asset. The user selects two axial planes and the surface discretization. The generated open lateral STL is inspected by the standalone Stage A inspector; it must contain two simple boundary loops and no non-manifold edges.

The volume mesh is not generated from that open STL. Instead, the same explicit analytic cylinder parameters are used to construct the truncated OpenCASCADE cylinder volume in Gmsh. Gmsh assigns `wall`, `inflow`, `outflow` and `fluid_domain` Physical Groups, and the MSH4 output is checked before it can be handed to OneFLOW. This separation is deliberate: an open lateral surface is not itself a closed fluid volume.

All generated artifacts are stored under `.oneflow/mesh-generation/cylinder_internal_flow/cut_workflow` by default. The **Run OneFLOW** action opens the existing Mesh-to-CFD Validation path for the current MSH: MSH staging, CGNS conversion, OneFLOW grid ingestion and a short solver smoke test. The currently registered CFD consumer is a smoke template only; it is not a cylinder-specific physical-accuracy validation.


## Plane-cut geometry contract

The normative geometry, tolerance, short-edge, minimum/maximum edge, and
failure rules for blind-input plane cutting are maintained in
[PLANAR_CUT_GEOMETRY_RULES.md](PLANAR_CUT_GEOMETRY_RULES.md). Read this contract
before changing plane classification or clipping tolerances. The document
separates case-defined plane placement from numerical classification
tolerance and records the staged implementation/verification sequence.


## Why STL import fixtures are not Geometry Assets

The cases in this directory are format and parser tests. ASCII versus binary encoding, CRLF line endings, scientific notation, truncated binary records, degenerate facets, weld tolerance and non-planar triangle coordinates exercise reader/validator behavior. Their fixture meshes are deliberately small inputs, not reusable application geometry definitions. They therefore remain owned by the STL import test suite and are not registered as Geometry Assets. If a future test uses a real reusable geometry, it should reference that existing asset rather than create a duplicate fixture asset.
