Generic STL Surface Cutting
=============================

Purpose
-------

This stage starts with the canonical internal-flow cylinder STL, but treats it
as an unknown triangulated surface. The cutter must not read the neighboring
.geometry.json manifest, use cylinder parameters, or evaluate an analytic
cylinder equation. The cylinder is a convenient first fixture, not a special
geometry type.

The implementation is in grid/stl_import/surface_cut.py. It is a geometry
operation over STL triangles and one or more user-supplied cutting planes. The C++/Python target interfaces, data contracts, and migration sequence are defined in :doc:`stl_geometry_processing_framework`.

Input contract
--------------

The source is one connected, closed, consistently oriented, two-manifold
triangle shell. It may come from OCC, another mesher, a scan, or an external
STL authoring tool. The cutter reads only the STL triangles: it does not read
the geometry manifest, analytic primitive parameters, source region manifest,
or source patch-triangle indices. The source file is immutable.

The Python reference API supports a named list of two or more cutting planes.
Each plane supplies:

* a unique, stable `name`;
* a point on the plane and a non-zero normal direction;
* `keep_positive`, selecting the retained signed-distance half-space;
* at the CLI/region-export layer, an optional unique `subregion` name and a
  configured `parent_region`. The multi-port writer creates aggregate
  region groups from those configured names; `wall` is reserved for the
  retained side surface.

The number of planes is not fixed at two. Multiple named ports can map to
aggregate parent regions; the current CFD example maps inlet ports to
`inflow` and outlet ports to `outflow`. The `wall` group is the retained
surface in the current CFD export convention. Boundary roles are explicit
configuration; they are not inferred from STL shape or triangle winding.
The cutter itself must not restrict the number or names of boundary roles.

Canonical request format
------------------------

The version-1 JSON request stores geometry and boundary meaning together in
each plane record. A minimal three-port request has this shape:

.. code-block:: json

   {
     "schema": "oneflow.generic-multi-plane-cut-request",
     "version": 1,
     "planes": [
       {
         "name": "main_left",
         "point": [-1.15, 0.0, 0.0],
         "normal": [1.0, 0.0, 0.0],
         "keep_positive": true,
         "boundary": {
           "subregion_name": "main_left_inflow",
           "parent_region": "inflow"
         }
       },
       {
         "name": "main_right",
         "point": [1.15, 0.0, 0.0],
         "normal": [1.0, 0.0, 0.0],
         "keep_positive": false,
         "boundary": {
           "subregion_name": "main_right_outflow",
           "parent_region": "outflow"
         }
       },
       {
         "name": "branch",
         "point": [0.0, 0.0, 0.643],
         "normal": [0.0, 0.0, 1.0],
         "keep_positive": false,
         "boundary": {
           "subregion_name": "branch_inflow",
           "parent_region": "inflow"
         }
       }
     ],
     "tolerance": 1.0e-7,
     "generate_caps": true
   }

Each plane owns zero or one boundary record. Geometry-only JSON requests may
omit boundary records on every plane; region-aware volume-mesh requests require
one boundary record per plane. Partial mappings and mixed old/new
representations are rejected. A geometry-only export writes the wall, named
plane caps and closed surface, but deliberately omits the CFD
``region_manifest.json``. The former top-level `region_assignments` array
and legacy per-plane `subregion` / `parent_region` fields remain readable for
compatibility, but new Python and C++ writers emit only the nested form.

Two optional request-level numerical controls are also supported:
`source_vertex_policy` accepts `preserve` (default) or `snap`. In
`snap` mode, vertices within the configured plane tolerance are projected
onto each cutting plane; generated intersection vertices are projected in
either mode to maintain a consistent plane boundary.
`regenerate_coincident_caps` defaults to false. When true, a complete
coplanar source cap is removed from the retained surface but its perimeter is
kept, and a new cap is triangulated from that perimeter. This is useful when
the cut plane must define the exact output end face rather than reuse the
source cap triangulation.

The C++ `cut-request` command reads this format directly.
`cut-three` is a T-junction compatibility adapter that accepts the same
request format while retaining its case-specific three-port checks.
The old two-plane `cut` flags and old three-plane point/normal flags remain
adapters; they do not define separate cutting algorithms. The shared C++
exporter writes arbitrary configured parent-region groups. A downstream
volume-meshing or CFD contract may still require particular names such as
`wall`, `inflow`, and `outflow`.

Separate numerical policies are required for global vertex identity, plane
classification, edge-intersection consistency and post-cut quality checks.
These are not one interchangeable tolerance. End-cap generation is enabled
by default for CFD volume meshing. It can be disabled explicitly for
downstream workflows that reconstruct boundaries separately.

Cutting algorithm
-----------------

For each source triangle, the Python multi-plane implementation clips its
polygon successively against every configured retained half-space.
Intersections are computed from signed point-to-plane distances; no
primitive-specific formula is used. Resulting polygons are triangulated
without changing their source winding.

The one-use edges of the retained side surface are classified against the
configured planes. Each plane must currently produce exactly one closed,
non-branching boundary loop. A complete source cap coincident with a plane is
reused only when its full perimeter and outward orientation match the retained
surface. Otherwise the loop is projected into a local two-dimensional basis
and triangulated with boundary coordinates preserved.

The output contains the retained wall, one cap patch per named plane, the
combined closed surface, and a report for every plane. Named cap subregions are mapped by the workflow to configured parent
regions. Current CFD cases use `inflow` and `outflow`; other workflows may
define additional region roles.
Open output is explicitly reported as unsuitable for tetrahedral volume
meshing. A closed result is validated as a connected, outward-oriented shell
before Gmsh volume meshing.

Plane/topology coincidence is an explicit part of the cutter contract. A
plane may cross triangle interiors, pass through an existing vertex, coincide
with an existing mesh edge, or coincide with a complete sampled station ring.
For the latter cases the cutter must reuse the existing boundary coordinates;
it must not shift the plane to a nearby interval midpoint. The cap perimeter
must match the original station ring, and the resulting shell must remain a
closed, consistently oriented two-manifold with no duplicate facets.

Global vertex identity and numerical policy
-------------------------------------------

The cutter operates on a global mesh, not on independent STL facets. STL files
commonly repeat the coordinates of a shared vertex in each facet record, so
the input is first interpreted as a global vertex/edge/face structure. Every
triangle references global vertex identifiers; adjacent triangles that share
an edge must use the same global edge and the same cut-intersection record.

Vertex identity is not determined by one unrestricted distance threshold.
The following cases are treated differently:

* **Exactly coincident coordinates:** canonicalize and reuse one vertex
  identity. This is the ordinary STL facet de-duplication case.
* **Nearly coincident coordinates:** treat them as candidate matches, not
  automatic welds. A merge must be supported by mesh connectivity evidence
  and must preserve valid edge incidence, local surface orientation and
  manifoldness. If the evidence is ambiguous, retain the vertices and report
  the ambiguity rather than joining unrelated geometry.
* **Nearby but distinct features:** preserve them even when their separation
  is small. Examples include narrow gaps, thin walls, sharp feature junctions
  and intentionally short edges. Distance alone is not proof of identity.

A coordinate-only STL does not always contain enough information to infer
whether two near points were intended to be connected. The implementation must
not claim to recover missing authoring topology from distance alone. It should
use exact coordinate identity where available, test candidate near matches
against edge/face incidence and geometric consistency, and reject ambiguous
repairs rather than silently changing the model.

The numerical controls have distinct responsibilities:

* **Vertex merge tolerance** applies only when considering whether separate
  vertex records represent one mesh vertex. It must not be reused as the
  plane-classification tolerance. A candidate merge must also pass topology
  and feature-preservation checks.
* **Plane-classification tolerance** determines whether a vertex is on,
  positive to, or negative to a cutting plane. It accounts for the input
  coordinate representation and model scale. It does not merge vertices and
  does not move the configured cutting plane.
* **Intersection consistency** is primarily topological: compute an
  intersection once per global edge and cutting plane, then reuse that result
  for every incident triangle. It should not depend on repeatedly comparing
  independently computed floating-point coordinates.
* **Post-cut quality thresholds** detect short/long edges, poor triangles and
  degeneracies. They are quality criteria, not welding instructions.

No universal absolute value such as 1e-7 or 1e-8 is prescribed for all STL
models. Tolerances must be selected from documented input precision, model
scale and the smallest feature that must be preserved. Any case-specific
value must state its purpose and evidence; it must not silently become a
global default. Robust or adaptive geometric predicates should be preferred
for sidedness and coincidence decisions where practical. Exact predicates
cannot restore precision already lost when the source STL was written.

Cut planes are immutable geometric inputs. A tolerance may classify a source
vertex as numerically coincident with a plane, but it must not shift the
requested plane or extend the source geometry. If snapping is required to
represent a classified intersection, it is limited to the exact configured
plane and must be followed by local topology and quality checks.

Mesh-size and short-edge policy
-------------------------------

The cutter must assess edge lengths both before and after cutting. Reports
should include at least the minimum, lower-percentile, median, upper-percentile
and maximum edge lengths, together with counts of edges below and above the
case's declared quality bounds. A single minimum value without its local
context is not sufficient: a true geometric feature may legitimately be
smaller than the typical surface element.

The target edge-size range is a quality objective, not permission to alter
geometry indiscriminately:

* The **minimum edge target** is used to detect numerical slivers and
  unexpectedly small cut fragments. It is not a blanket rule to collapse
  every shorter edge. First determine whether the edge is a duplicate/
  near-duplicate intersection, a cut-through-near-vertex degeneracy, or a
  genuine input feature.
* The **maximum edge target** detects under-resolved regions. If refinement is
  needed, use local subdivision or remeshing while respecting the source
  surface and cut boundary. Do not infer quality from maximum edge length
  alone; triangle angles, aspect ratio and surface approximation error also
  matter.
* The target size may vary spatially with local curvature and feature
  constraints. The allowed range should be related to the declared target
  surface size and geometry, not to arbitrary universal absolute numbers.
* A cut that creates a tiny segment near an existing vertex should preferably
  be handled during classification: recognize the vertex/edge coincidence
  and reuse its global identity rather than constructing two almost identical
  intersections.
* If a genuine short edge remains, local constrained edge collapse or local
  retriangulation may be considered only when boundary constraints, feature
  preservation, orientation and manifoldness remain valid. If no safe repair
  exists, report the cut as not quality-qualified. Never delete a triangle
  merely to make the minimum-edge statistic pass.
* Long edges may be locally split or remeshed when required, but the original
  cut plane, boundary loop and intended geometry must remain unchanged.

The preferred operation order is therefore: build global mesh connectivity;
classify vertices and edges against the plane; compute each global edge
intersection once; construct the clipped polygons and boundary loops;
triangulate caps with boundary constraints; perform only topology-safe local
quality repair; then validate the complete shell. Cutting geometry and
improving mesh density are related but separate responsibilities.

The minimum acceptance checks after cutting include no zero-area or
near-degenerate facets under the declared quality policy, no duplicate
facets, consistent orientation, valid edge incidence, the expected boundary
loops/caps, closed two-manifold topology when caps are requested, and
preservation of the requested plane coordinates. Edge-length and triangle
quality distributions must be recorded so that a successful file write or
Gmsh exit code is not mistaken for a qualified surface.

For the OECD/NEA Generic Planar Cut experiment, the current 1e-7 m value is a
case-specific plane-classification setting intended to account for float32
coordinate quantization near the 1.22 m terminal. It is not the global vertex
welding tolerance, not a general minimum-edge threshold, and not a universal
OneFLOW default. The configured benchmark planes remain exact. The experiment
must still pass the topology and output-quality checks above before the value
can be considered validated.


Mandatory cutter qualification
--------------------------------

Plane/topology coincidence tests are a permanent qualification requirement for
the shared STL cutting algorithm. They are not optional examples, temporary
debug tests, or tests that may be omitted when a particular geometry case does
not currently exercise the condition.

Every change to the Python cutter, native C++ cutter, shared vertex welding,
STL serialization used by cutting, or cut-result topology validation must
preserve this qualification suite. The required cases include:

* a plane crossing triangle interiors;
* a plane passing through an existing mesh vertex;
* a plane coinciding with an existing mesh edge;
* a plane coinciding with a complete sampled station ring;
* each of the vertex and edge cases at both inlet and outlet;
* original terminal-cap reuse, generated caps, and mixed reuse/generation;
* exact cut-plane coordinates, closed two-manifold topology, orientation,
  non-duplicate facets, and expected geometric measures.

The Python qualification suite is
``grid.tests.python.stl_import.test_surface_cut_topology_cases``. It is
registered in the repository Python test inventory and runs as a named
cross-platform Python Tooling CI step. The native qualification suite is
``StlSurfaceCutTest`` in ``tests/geometry/StlSurfaceCutTest.cpp`` and is built
and discovered through CMake/CTest in the native test workflow. A test source
file that is not registered in its normal test runner is not considered
qualified.

Passing only the cap-reuse cases is insufficient: the tests that generate a
new cap from an exact vertex-, edge-, or station-coincident cut must also pass.
Moving a configured plane away from an existing mesh feature is not an
acceptable way to satisfy this requirement. Any new degeneracy discovered in
production geometry must be added to this permanent suite before its fix is
considered complete.

The source STL is an immutable input: cutting writes derived artifacts to the
output directory and never edits or relocates the source end caps. A cut at
``x = 0.1`` therefore remains at ``x = 0.1`` even when the original inlet cap
is at ``x = 0.0``. The newly created cut face receives the role configured for
that cut (``inflow`` for the inlet cut, ``outflow`` for the outlet cut); this
role is a convenient mesh-region label, not a claim about the original STL
boundary or a final CFD boundary-condition assignment. If a cut exactly
coincides with a complete source cap, its triangles may be reused geometrically,
but its output region is still determined by the configured cut role.

Current scope and limitations
-----------------------------

* The primary generic reference input is a blind three-port rectangular
  T-junction STL fixture under `tests/fixtures/geometry`; the canonical
  cylinder STL under
  grid/stl_to_gmsh/3d/fixtures/cylinder_internal_flow/automatic_tetrahedra/python/input
  remains the oblique two-plane reference.
* The test deliberately reads only model.stl. It does not read the analytic
  geometry manifest or patch-triangle indices.
* The Python multi-plane cutter and native C++ plane-set cutter are
  designed for configured non-intersecting port cuts, with one simple loop
  per plane. Multiple loops on one plane, holes in a cross-section,
  self-intersecting cuts, and cut-plane intersection edges shared by two
  planes are rejected explicitly.
* Native C++ provides `PlaneSetStlCutter` /
  `CutStlSurfaceByPlanes()` for a configured plane list, plus the retained
  `LegacyTwoPlaneStlCutter` compatibility path. Native qualification now
  includes source-cap reuse, a three-port T-shaped closed-shell
  fixture, and rejection of intersecting cut-boundary edges. The Python and
  C++ tests consume the same blind STL fixture and compare the named port
  loops, cap counts, side surface and closed-surface geometry. These tests do
  not yet expose multi-port execution through the GUI or native Case workflow.
  The current GUI and native Case integration remain two-plane adapters;
  multi-port execution is available through the Python reference CLI and the
  new native cutter API, but is not yet exposed as an end-to-end GUI workflow.
* The plane points and normals are explicit GUI inputs. Automatic local
  direction estimation and picking endpoints directly on a 3-D model are not
  included.
* The cutter produces geometry only. The generic STL-to-Gmsh volume-mesh
  path is exercised by an opt-in integration test on Linux and Windows using
  Gmsh 4.15.2. CGNS conversion and the OneFLOW CFD smoke run remain downstream
  Mesh-to-CFD Validation stages.
* The current CFD export convention writes wall/inflow/outflow surface
  artifacts. The project importer carries their checksummed manifest and patch
  files into the mesh project, where the region-aware converter assigns
  distinct Gmsh Physical Surface groups.

Verification
------------

Run the pure geometry regression tests without Gmsh:

.. code-block:: console

   python -m unittest grid.tests.python.stl_import.test_generic_stl_surface_cut
   python -m unittest grid.tests.python.stl_import.test_surface_cut_topology_cases

Run the same suite with the Gmsh integration test enabled (Gmsh 4.15.2 must
be available on ``PATH``):

.. code-block:: console

   ONEFLOW_RUN_GMSH_TESTS=1 python -m unittest grid.tests.python.stl_import.test_generic_stl_surface_cut

The current CLI and GUI write the cut-and-capped STL and configured
surface-region files to the user's .oneflow workspace. For current CFD Cases,
the configured groups are ``wall``, ``inflow`` and ``outflow``; a
generic export may define other parent-region names. The downstream
region-aware Gmsh/CGNS workflow must validate that its selected CFD Case's
required groups are present before assigning solver boundary names. Mesh generation, CGNS conversion,
OneFLOW ingestion and CFD smoke remain separate validation stages.


Workbench operation
-------------------

The Mesh Generation hub exposes **Generic STL Surface Cutting** separately
from the analytic-cylinder demonstration. Select any input STL and enter the
inlet/outlet plane points and normals. This GUI form currently exposes two
planes. The Python CLI additionally accepts `--planes-json` with the
`oneflow.generic-multi-plane-cut-request` v1 schema for multiple named ports;
the command preview shows the exact invocation. Generated artifacts are written under the user's
`.oneflow/mesh-generation/generic_surface_cut` workspace by default:

* `wall.stl`: clipped lateral surface;
* `inlet.stl` and `outlet.stl`: generated end caps;
* `closed_surface.stl`: combined closed shell for the existing STL-to-Gmsh
  workflow;
* `cut_report.json`: inputs, counts, output paths and explicit confirmation
  that analytic geometry metadata was not read.
* With **Generate end caps** disabled, the tool instead writes `cut_surface.stl`
  and omits the closed-shell manifest; the GUI prevents this open surface from
  being handed to tetrahedral volume meshing.

The GUI can open the closed surface in the existing STL-to-Gmsh page. The
project importer carries the checksum-verified region manifest and patch STL
files into the mesh project. Before Gmsh import, the region-aware
converter stitches the named patches onto one shared canonical vertex set and
rewrites every patch as binary STL from those same canonical vertices. This is
a patch-boundary consistency operation, not the generic cutter's plane
classification tolerance. Binary STL stores coordinates as float32; using one
shared canonical representative and one serialization format is necessary
because Gmsh's `Coherence Mesh` merges exact coordinate duplicates.
Independently serialized ASCII and binary float32 patches can otherwise leave
near-coincident but disconnected edges.
The converter then reconstructs shared discrete topology with
`CreateTopology`, creates geometric surfaces with `CreateGeometry`, and
builds a closed surface loop and volume with distinct `wall`, `inflow` and
`outflow` Physical Surface groups plus the `fluid_domain` Physical Volume.
The end-to-end Gmsh path is covered by the dedicated Linux and Windows
integration job.


Boundary identity handoff
-------------------------

The cut CLI writes `region_manifest.json` alongside the closed surface and
configured region artifacts. The manifest uses the schema
`oneflow.stl-surface-regions` and records each aggregate region and named
subregion file, triangle count and SHA-256 hash, together with the closed-shell
hash. The analytic geometry manifest is not consulted.

When a user opens `closed_surface.stl` in STL to Gmsh, the mesh-project
importer copies the region manifest and its patch STL files beside the
project's `input/model.stl`. The generic region-aware meshing path imports
the patches separately and creates Physical Surface groups from the
manifest's region identities. The current CFD path expects `wall`,
`inflow` and `outflow` and maps them to `BCWall`, `BCInflow` and
`BCOutflow`; other parent-region names require an appropriate downstream
Case/converter mapping before they can be used for CFD.

The pure Python regression verifies the manifest and generated Gmsh geometry
text. A separate opt-in integration test invokes Gmsh 4.15.2 on both the blind
cylinder cut and a non-cylindrical prolate shell cut at two planes. The latter
has a curved wall with two boundary loops. Both tests check TETRA_4 volume
cells and exterior TRI_3 facets, verify the four Physical Groups, and require
every exterior triangle to belong to exactly one of `wall`, `inflow` or
`outflow`. The test runs on both Linux and Windows
in GitHub Actions. CGNS inspection and OneFLOW CFD boundary verification
remain downstream checks; a successful solver launch alone is not accepted
as evidence that the three physical boundary conditions are correct.


Oblique cylinder inlet reference case
-------------------------------------

The standard reference case is stored under
``grid/stl_to_gmsh/3d/fixtures/cylinder_internal_flow/oblique_cut/python``.
It reuses the canonical closed cylinder STL as a blind triangle-shell input;
there is deliberately no geometry sidecar for the cutting operation.

The cylinder axis is X and its reference radius is ``R = 1``. The inlet
plane passes through ``(-1.2, 0, 0)`` with unit normal
``(cos(30 deg), sin(30 deg), 0)``. The outlet remains at ``x = 1.5``
with normal ``(1, 0, 0)``.

For the inlet plane,

``cos(theta) (x - x0) + sin(theta) y = 0``

and the cylinder satisfies ``y^2 + z^2 = R^2``. In plane-local
coordinates, the ellipse semi-axes are ``R / cos(theta)`` and ``R``.
At 30 degrees the expected major/minor ratio is approximately 1.1547. The
outlet remains circular. These analytic values are used only by verification;
the cutter receives only STL triangles and plane points/normals.

Run the complete cut and Gmsh volume-mesh example from the repository root:

.. code-block:: console

   python grid/stl_to_gmsh/3d/fixtures/cylinder_internal_flow/oblique_cut/python/run_cylinder_oblique_cut.py --gmsh gmsh

The runner writes generated geometry and mesh artifacts below the user's
``.oneflow/mesh-generation/cylinder_oblique_cut`` directory. It retains
``wall``, ``inflow`` and ``outflow`` as separate named surface regions
and requires the ``fluid_domain`` volume group. The pure geometry test checks
the measured inlet ellipse and circular outlet; the opt-in Gmsh integration
checks non-empty Physical Groups and complete exterior-facet assignment.

The Mesh Generation GUI now offers **Convert + Run OneFLOW** after this MSH is
generated. It hands the existing mesh to the shared Mesh-to-CFD Validation
pipeline, which stages the mesh, converts Gmsh MSH to CGNS, converts CGNS to
the native OneFLOW grid, and runs a short 3-D solver smoke test. Validation
artifacts and the run report are written below the mesh project's ``validation``
directory. The smoke test confirms workflow execution and mesh ingestion only;
it is not a claim of physically validated oblique-inlet CFD accuracy.


Native C++ surface-cut entry
----------------------------

The native geometry operation is implemented under ``codes/geometry/stl``. STL cutting is opt-in through the grid control parameters: ``stlSurfaceCutEnabled = 1`` enables the operation, ``stlSurfaceCutConfigFile`` identifies a JSON file relative to the case, and ``stlSurfaceCutTolerance`` supplies the fallback geometric tolerance. The JSON uses ``cutting_planes.inlet/outlet.point`` and ``normal``, with ``keep_positive`` selecting the retained half-space. The default is disabled, so existing STL workflows are unchanged. The current native implementation requires one connected, closed, outward-oriented input shell and one simple loop at each cut plane.


Native Case Execution
---------------------

The native case is registered as
``stl_to_gmsh_cylinder_internal_flow_oblique_cut`` in
``grid/case_catalog.json``. It is a normal OneFLOW C++ Case under
``grid/stl_to_gmsh/3d/fixtures/cylinder_internal_flow/oblique_cut/cpp``, not a
standalone utility. It can be selected in Run Development Cases or directly
in Mesh-to-CFD Validation. The validation workflow stages the Case in the
user's OneFLOW workspace, stages the shared parent-level cut configuration,
runs the native mesh producer, checks the four Physical Groups, then continues
through MSH → CGNS → OneFLOW grid → CFD smoke test.

The Python reference entry is separately registered as
``stl_to_gmsh_python_cylinder_internal_flow_oblique_cut``. Its runner is
``grid/stl_to_gmsh/3d/fixtures/cylinder_internal_flow/oblique_cut/python/run_cylinder_oblique_cut.py``.
Both implementations read the common
``grid/stl_to_gmsh/3d/fixtures/cylinder_internal_flow/oblique_cut/script/cutting.json``.

The native OneFLOW parameters are:

* ``stlSurfaceCutEnabled`` (default ``0``): set to 1 to enable native
  plane cutting.
* ``stlSurfaceCutConfigFile`` (default empty): Case-relative path to the
  shared cutting JSON.
* ``stlSurfaceCutTolerance`` (default ``1e-8``): fallback tolerance;
  an explicit JSON tolerance takes precedence.

When disabled, the existing STL conversion behavior is unchanged. When
enabled, the current native cutter requires a single connected, closed,
outward-oriented shell and one simple boundary loop at each cutting plane.
The native operation requires a 3-D layout with
``volume_mesh = closed_surface_automatic_tetrahedra``. The current Gmsh volume
converter additionally requires genus-zero input and rejects zero-area or
near-degenerate triangles.


Region-aware reconstruction experiment
--------------------------------------

A trial that classified and parameterized each named region independently was
reverted after Gmsh 4.15.2 demonstrated that later classification operations
invalidate entity tags captured for earlier regions. The resulting Surface Loop
referenced deleted surfaces and Gmsh could not create the volume. Do not use
per-region `ClassifySurfaces` calls in one shared Gmsh model.

The currently supported path imports all region patches first, merges their
coincident mesh nodes, then creates the shared discrete topology and geometry.
This restores the previous cross-platform behavior while a separate,
element-provenance-based region reconstruction is investigated. A successful
Gmsh exit alone is not sufficient evidence: inspect each Physical Surface
element count and the generated volume before using the mesh for CFD.

GUI regression procedure
------------------------

1. Open **Mesh Generation & Conversion**.
2. Select **STL to Gmsh**.
3. Set **Geometry preset** to **OECD/NEA–Vattenfall T-Junction STL**.
4. Keep the default **Two main-pipe inlets → branch outlet** operating mode for
   the reference case, or choose another mode explicitly.
5. Select a coarse density for the first diagnostic run and click
   **Generate Mesh**. The command preview and execution output remain visible.
6. Inspect the generated `.report.json` and `.msh` in the project output
   directory. Confirm the named `wall`, `inflow`, `outflow` and
   `fluid_domain` groups contain elements.
7. Click **Mesh-to-CFD Validation** only after the mesh checks are satisfactory.
   That downstream action converts to CGNS, ingests the mesh in OneFLOW and
   runs the configured short CFD smoke test; it is not a physical-accuracy
   validation.

The GUI must show the actual reconstruction strategy and report its input
region triangle counts alongside output Physical Surface element counts. Do
not present this experimental route as passed until those diagnostics and
the downstream smoke test have succeeded.


Shared C++ execution boundary
-----------------------------

All native C++ case adapters must stop at the data boundary: they derive the
case-specific plane points, normals, retained half-spaces, region assignments,
and numerically justified tolerance, then construct one `StlCutRequest`.
They must not implement their own polygon clipping, cap generation, or
independent closed-shell acceptance logic.

The canonical entry point is `ONEFLOW::ExecuteStlCutRequest` in
`StlSurfaceCut.h`. It validates the typed request, dispatches to the single
`PlaneSetStlCutter` implementation, and, when caps are requested, requires a
closed genus-zero shell with consistent outward orientation. The number of
planes is request data: two-plane, three-port, and larger requests all follow
the same execution path. `LegacyTwoPlaneStlCutter`,
`CutStlSurfaceBetweenPlanes`, and legacy CLI flags are compatibility adapters,
not alternate algorithms.

Case adapters may retain genuinely different geometry calculations (for
example, a bend centerline or a tee branch location). Those calculations
produce plane data and their nested `boundary` records. Artifact
naming/report metadata remains in `StlCutExportOptions`; neither changes the
cutter. The shared
`ExportStlCutResult` remains the artifact writer. New and migrated C++ routes
must use the canonical execution entry point before invoking that writer.

The native C++ regression `UsesOnePlaneSetKernelForTwoThreeAndFourDisjointPorts`
exercises the canonical entry point with increasing plane counts and verifies
the same closed-shell and orientation contract. A case is not considered
migrated merely because it links the shared library: its actual C++ execution
path must call the common entry point and preserve its expected region
assignments and exported artifacts.


GridConversion uses the same request and execution contract
-----------------------------------------------------------

The native GridConversion STL-to-volume-mesh adapter accepts the versioned
multi-plane request without a two-plane limit. It requires one region
assignment per configured plane and at least one assigned `inflow` and one
assigned `outflow` cap, because those are the downstream physical groups
required by this conversion route. Multiple inlet or outlet ports are
aggregated into their parent region by the shared exporter. The adapter calls
`ExecuteStlCutRequest`; it does not select a cutter based on the plane count.


The two-plane C++ compatibility API `CutStlSurfaceBetweenPlanes` and the
`LegacyTwoPlaneStlCutter` now delegate through the same
`ExecuteStlCutRequest` entry point as generic and multi-port case routes.
Their two-plane input shape is retained only for source compatibility; it does
not select a separate clipping or topology-validation implementation.


Version-1 report compatibility
-------------------------------

For the legacy one-inlet/one-outlet request shape, GridConversion continues to
emit the established summary keys (``inlet_plane_name``,
``outlet_plane_name``, cap triangle counts, and loop vertex counts) alongside
the generalized ``cutting_planes`` map and aggregate plane counts. This keeps
existing report consumers working while the request is migrated.

For multi-port requests, those singular inlet/outlet fields are intentionally
omitted because they would be ambiguous. Consumers should use each named entry
in ``cutting_planes`` and the ``inflow_plane_count`` /
``outflow_plane_count`` values instead. The report schema remains version 1;
no consumer needs to infer a single inlet or outlet from an arbitrary plane
list.


Canonical per-plane boundary records
------------------------------------

The canonical v1 JSON writer places boundary identity directly on each plane:

.. code-block:: json

   {
     "name": "main_left",
     "point": [-2.0, 0.0, 0.0],
     "normal": [1.0, 0.0, 0.0],
     "keep_positive": true,
     "boundary": {
       "subregion_name": "main_left_inflow",
       "parent_region": "inflow"
     }
   }

Every plane in a volume-mesh request must contain exactly one ``boundary``
record. The canonical writer does not emit a parallel ``region_assignments``
array. This keeps geometric plane data and its associated boundary identity
together through request serialization and validation. The C++ JSON reader
retains legacy input compatibility, but new case adapters, tests, and generated
request files must use the nested form.


Source-to-cut surface diagnostics
----------------------------------

The Python reference cutter has a non-mutating diagnostic layer in
``grid/stl_import/surface_cut_diagnostics.py``. It deliberately assigns node
IDs by exact coordinate identity and does not weld near-coincident points.
The near-point threshold is scale-aware: the default is ``1e-6`` times the
surface bounding-box diagonal (an optional absolute floor can be supplied for
targeted investigations). This threshold is diagnostic only; it does not
change the cutter's geometric or welding tolerance.

The report separates the original source surface from the cut surface. For
each near-coincident output node it retains its coordinate, deterministic node
ID, adjacent cut-triangle IDs, source-vertex candidates, and candidate source
edge/plane intersections with their source triangle IDs. Near-pair records are
classified as pre-existing in the source, pre-existing but changed in spacing, or introduced/changed by cutting.
The diagnostic does not automatically merge or repair any point.

The report also inventories unique undirected output edges. Each edge records
its endpoint coordinates, length, incident triangle IDs, incident triangle
coordinates, and use count. Edges are classified as exact source edges,
new edges lying on a configured cutting plane, or unmatched non-cut-plane
edges. The latter are deliberately not called new: coordinate-only evidence
cannot distinguish a clipped fragment of a source edge from a triangulation
diagonal. The summary reports the exact count of new cut-plane edges, while
the complete edge neighbourhood is retained in
``surface_cut_diagnostics.json``. These diagnostics do not alter the cut
geometry or move the configured planes.

The unit tests are run with:

.. code-block:: console

   python -m unittest grid.tests.python.stl_import.test_surface_cut_diagnostics

The Y-Junction single-port regression also records source and cut quality
reports for each port in both dividing and combining configurations. In
GitHub Actions they are retained under the ``oneflow-gmsh-diagnostics``
artifact, in ``y_junction_single_plane_diagnostics``. Each configuration has a
``source_surface_quality_report.json``; each port has a separate
``cut_surface_quality_report/<port>.json`` and a combined ``<port>.json``
containing the source-versus-cut provenance and geometric comparison. The
regression compares the regenerated cap with the original Physical Surface by
area and bidirectional boundary distance, and compares each independent
single-plane result with the corresponding three-plane cap.
