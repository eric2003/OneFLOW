# STL to Gmsh: native OneFLOW Cases

## Direct 3-D STL volume mesh command

Generate a tetrahedral volume mesh from a closed STL surface:

```powershell
python grid/stl_to_gmsh/generate_volume_mesh.py --stl path/to/surface.stl --output "$HOME/.oneflow/mesh-generation/surface/volume.msh" --mesh-size 0.20
```

To allow a size interval, specify both bounds:

```powershell
python grid/stl_to_gmsh/generate_volume_mesh.py --stl path/to/surface.stl --output "$HOME/.oneflow/mesh-generation/surface/volume.msh" --mesh-size-min 0.10 --mesh-size-max 0.20
```

Use the same STL and vary `--mesh-size` (for example 0.40, 0.20, 0.10)
to compare coarse, medium and fine meshes. The command writes MSH, GEO and
JSON validation-report files. The terminal ends with a concise SUCCESS/FAILED
summary; the JSON report records stage-level PASS/FAIL/NOT_RUN/NOT_CHECKED
states and the process exit code. See [the run-result contract](../../docs/source/run_result_reporting.rst)
and
[`stl_to_gmsh_commands`](../../docs/source/stl_to_gmsh_commands.rst).

### Native STL format conversion and T-junction export

The shared C++ geometry kernel reads ASCII and Binary STL and can convert in
either direction without changing triangle vertex order:

```powershell
OneFLOW_Geometry_CLI.exe convert-stl --input source_ascii.stl --output converted_binary.stl --format binary
OneFLOW_Geometry_CLI.exe convert-stl --input source_binary.stl --output converted_ascii.stl --format ascii
```

Input format is detected from the STL structure. The destination format is
explicit. Binary STL facet attributes are preserved in Binary output; because
ASCII STL has no facet-attribute field, Binary-to-ASCII conversion rejects
nonzero attributes rather than silently discarding them. Conversion preserves
the stored facet normals and vertex ordering; it does not remesh or repair the
surface.

The native C++ T-junction exporter consumes the version-1
`oneflow.tjunction-surface-export-request` JSON contract and writes the closed
Binary STL, aggregate `wall`/`inflow`/`outflow` STL files, named port and
additional `wall_*` subregions, checksum-bound `region_manifest.json`, and
version-1 result JSON:

```powershell
OneFLOW_Geometry_CLI.exe export-tjunction --request surface_export_request.json --result surface_export_result.json
```

The native C++ Circular T-junction routes use this exporter for both their OCC
source surface and Generic Planar Cut result. Python keeps the reference
exporter for independent comparison; the C++ route no longer delegates final
STL/region serialization to Python. The exporter preserves the stable port
identities `main_left`, `main_right`, and `branch`, and maps them according
to the selected operating mode.

### Standalone Gmsh surface remeshing

The independent surface-remeshing workbench and CLI are implemented in
`remesh_sparse_surface.py`. This path uses Gmsh
`ClassifySurfaces -> CreateGeometry -> Mesh 2` to regenerate the surface
triangulation; it does not subdivide the input triangles in the application.
For example:

```powershell
python grid/stl_to_gmsh/remesh_sparse_surface.py --input path/to/source.stl --output-dir "$HOME/.oneflow/mesh-generation/surface-remeshing" --mesh-size 0.25
```

The source STL is read-only. The remeshed STL, MSH, generated GEO, Gmsh log
and JSON report are separate output artifacts. A successful run now also
checks the exported STL against the MSH surface: triangle counts must match
and relative surface-area disagreement must be at most 1e-5. The report
records input and output mesh statistics plus this round-trip consistency
evidence. This validates the two exported representations; input-to-output
area change and triangle-quality change remain diagnostics rather than
universal acceptance thresholds, since curved discrete surfaces require
geometry-specific approximation tolerances.

The built-in radial-fan, jittered and skewed rectangles are deterministic
stress fixtures for uneven source triangulations. They are algorithm
verification fixtures, not substitutes for region-aware 3-D surface
reconstruction. For CFD volume meshing, use the region-aware path below so
that `wall`, `inflow` and `outflow` identities are explicitly carried
into Gmsh Physical Surfaces.

The standalone workbench also includes `circular_tee_intersection_wall`, a
3-D wall-only fixture generated from the analytic perpendicular-cylinder
intersection used by the circular pipe-tee Case. It uses a 0.06 m source
maximum-edge target, shares the intersection-curve nodes between the two
cylindrical wall portions, and excludes all three port caps. Run it with:

```powershell
python grid/stl_to_gmsh/remesh_sparse_surface.py --case circular_tee_intersection_wall --output-dir "$HOME/.oneflow/mesh-validation/pipe_tee/circular_duct/surface-remeshing" --mesh-size 0.03
```

This case intentionally exercises only `ClassifySurfaces -> CreateGeometry ->
Mesh 2`; it does not build a shell, create a volume, or generate tetrahedra.
The fixture metadata retains the source geometry/region manifests and source
surface discretization. A successful generic remesh still needs geometry-
specific checks of the shared cylinder intersection and the three open port
boundaries; the planar fixtures' success is not evidence that this difficult
3-D patch is supported.

### Region-aware surface reconstruction

For a unified or partitioned STL region manifest without explicit subregions,
the shared converter validates that
`wall`, `inflow` and `outflow` partition the closed shell exactly, then
automatically divides each region into edge-connected smooth patches. Adjacent
triangles remain together when their dihedral angle is at or below
`surface_angle_degrees` (40 degrees by default); sharp feature edges and
disconnected components form separate patches. The resulting patches retain
their parent semantic region and are combined into the original Physical
Groups after reconstruction. This is geometry-independent: no box dimensions,
face names, or fixed patch counts are encoded in the converter.

Explicit manifest subregions take precedence for their own parent region.
Other regions in the same manifest are still automatically decomposed. Both
unified manifests (which reference indexed facets) and partitioned manifests
(which reference checksum-verified region STL files) use the same automatic
feature decomposition. The threshold is a meshing control,
not a universal
definition of geometric sharpness: curved or intersecting surfaces still
require geometry-specific validation and may need a different topology
strategy.

The sparse rectangular-box regression uses only 12 input triangles and a
unified region manifest. On both Linux and Windows, the production converter
reconstructs a valid region-aware volume mesh with 706 boundary triangles and
1,675 tetrahedra; the independently summed tetrahedron volume is 3.2 for the
4 x 1 x 0.8 box. This verifies actual boundary remeshing, not preservation of
the original 12 facets.

Generate parameterized geometry from the Mesh Generation GUI or CLI before
meshing:

.. code-block:: powershell

   python grid/stl_to_gmsh/generate_stl_geometry.py --geometry sphere --radius 1 --subdivisions 3 --output "$HOME/.oneflow/mesh-generation/generated_stl/sphere/sphere.stl"
   python grid/stl_to_gmsh/generate_stl_geometry.py --geometry prolate_spheroid --semi-axis-a 3 --semi-axis-b 0.5 --semi-axis-c 0.5 --output "$HOME/.oneflow/mesh-generation/generated_stl/prolate_spheroid/prolate_spheroid.stl"
   python grid/stl_to_gmsh/generate_stl_geometry.py --geometry cylinder_internal_flow --radius 0.5 --length 4 --circumferential-divisions 48 --axial-divisions 16 --output "$HOME/.oneflow/mesh-generation/generated_stl/cylinder_internal_flow/cylinder_internal_flow.stl"

Each command also writes a .geometry.json manifest. For
`cylinder_internal_flow`, the STL and checksum-bound manifest are imported as
one mesh project. The Gmsh adapter validates the closed STL topology and patch
indices, then creates an analytic OpenCASCADE cylinder with separate
`wall`, `inflow`, and `outflow` Physical Surfaces plus the
`fluid_domain` Physical Volume. This preserves the intended CFD boundary
semantics instead of treating the end caps as solid walls. See
docs/source/stl_geometry_generation.rst.

## Incremental Case lifecycle contracts

New geometry and mesh Cases are delivered through explicit lifecycle contracts,
not an assumed all-at-once pipeline. The contract records which geometry,
surface-region, volume-mesh, conversion, OneFLOW-ingestion, CFD-smoke, and
physical-validation stages are planned, implemented, and actually verified.
A future stage being planned does not fail the acceptance checks for the
current delivery scope.

The common contract and stage-state rules are documented in
[OneFLOW Case Lifecycle and Incremental Verification](../../docs/architecture/oneflow-case-lifecycle-contract.md);
the machine-readable schema is
[case-lifecycle-v1.schema.json](../../tools/schemas/case-lifecycle-v1.schema.json).

The 90-degree pipe bend is the first staged example:
`3d/pipe_bend/90_degree/automatic_tetrahedra/case-lifecycle.json`.
Its lifecycle contract records Python and native C++ geometry/region
implementations independently. The native C++ producer is executable through
`run_pipe_bend_cpp_case.py`; it compiles into the staged Case workspace,
writes the same STL, checksum-bound region manifest and geometry manifest,
then delegates volume meshing to the shared
`grid/stl_to_gmsh/generate_volume_mesh.py` service. For example:

```powershell
python grid/stl_to_gmsh/3d/pipe_bend/90_degree/automatic_tetrahedra/run_pipe_bend_cpp_case.py --case-directory "$HOME/.oneflow/grid-development/pipe-bend-cpp" --gmsh gmsh
```

This is a native C++ geometry implementation driven by a Python workflow
adapter; it is not a native OneFLOW solver Case. In the OneFLOW Tests dialog,
enable the Python / mesh producer Cases, select the pipe bend, and choose
`Native C++ geometry` in its Implementation column. The Python reference
remains the default. The selected implementation is remembered by the dialog
and both variants run through the same staged Case workspace and Gmsh service.
The current lifecycle verification scope remains the Python reference
milestone until the native runner and its generated MSH4 output have passed
the complete declared acceptance checks. Downstream CGNS conversion, OneFLOW
ingestion and CFD stages remain separate milestones.

This directory contains native C++ STL-to-Gmsh Cases and independent Python
reference Cases. The native Cases run through the standard OneFLOW Grid task
and the C++ Geometry conversion pipeline. The geometric definitions and STL
construction rules for the sphere, prolate spheroid and internal-flow
cylinder are documented in [STL geometry generation](../../docs/source/stl_geometry_generation.rst).

| Implementation | Case | Layout | Nodes | Cells | Boundary elements |
|---|---|---:|---:|---:|---:|
| Native C++ | 2d/square/single_quad/cpp | 1 x 1 | 4 | 1 QUAD_4 | 4 |
| Native C++ | 2d/square/two_triangles/cpp | 1 x 1 | 4 | 2 TRI_3 | 4 |
| Native C++ | 2d/square/automatic_triangles/cpp | Automatic | Gmsh-generated | TRI_3 | Subdivided boundary |
| Native C++ | 2d/square_2x2/cpp | 2 x 2 | 9 | 4 QUAD_4 | 8 |
| Native C++ | 2d/two_square_cells/cpp | 2 x 1 | 6 | 2 QUAD_4 | 6 |
| Native C++ | 2d/circle_external_flow/cpp | Unstructured | Gmsh-generated | TRI_3 | Boundary groups |
| Native C++ | 3d/fixtures/cube/single_hex/cpp | 1 x 1 x 1 | 8 | 1 HEXA_8 | 6 QUAD_4 |
| Native C++ | 3d/fixtures/cube/six_tetrahedra/cpp | Fixed | 8 | 6 TETRA_4 | 12 TRI_3 |
| Native C++ | 3d/fixtures/cube/automatic_tetrahedra/cpp | Automatic | Gmsh-generated | TETRA_4 | Triangular boundary |
| Native C++ | 3d/fixtures/sphere/automatic_tetrahedra/cpp | Automatic | Gmsh-generated | TETRA_4 | Closed wall surface |
| Native C++ | 3d/fixtures/prolate_spheroid/automatic_tetrahedra/cpp | Automatic | Gmsh-generated | TETRA_4 | Closed wall surface |
| Native C++ | 3d/fixtures/cylinder_internal_flow/automatic_tetrahedra/cpp | Automatic | Gmsh OCC cylinder | TETRA_4 | Wall, inflow and outflow |
| Python | 2d/square/single_quad/python | 1 x 1 | 4 | 1 QUAD_4 | 4 |
| Python | 2d/square/two_triangles/python | 1 x 1 | 4 | 2 TRI_3 | 4 |
| Python | 2d/square/automatic_triangles/python | Automatic | Gmsh-generated | TRI_3 | Subdivided boundary |
| Python | 2d/two_square_cells/python | 2 x 1 | 6 | 2 QUAD_4 | 6 |
| Python | 2d/circle_external_flow/python | Unstructured | Gmsh-generated | TRI_3 | Boundary groups |
| Python | 2d/channel_internal_flow/python | 20 x 5 | 126 | 100 QUAD_4 | 50 |
| Python | 3d/fixtures/cube/single_hex/python | 1 x 1 x 1 | 8 | 1 HEXA_8 | 6 QUAD_4 |
| Python | 3d/fixtures/cube/six_tetrahedra/python | Fixed | 8 | 6 TETRA_4 | 12 TRI_3 |
| Python | 3d/fixtures/cube/automatic_tetrahedra/python | Automatic | Gmsh-generated | TETRA_4 | Triangular boundary |
| Python | 3d/fixtures/sphere/automatic_tetrahedra/python | Automatic | Gmsh-generated | TETRA_4 | Closed wall surface |
| Python | 3d/fixtures/prolate_spheroid/automatic_tetrahedra/python | Automatic | Gmsh-generated | TETRA_4 | Closed wall surface |
| Python | 3d/fixtures/cylinder_internal_flow/automatic_tetrahedra/python | Automatic | Gmsh-generated | TETRA_4 | Wall, inflow and outflow |

For the square Cases, the STL describes the outer domain boundary. The
single-quad and two-triangle variants use the same STL and 1 x 1 transfinite
boundary layout: the former recombines the surface into one QUAD_4, while the
latter leaves it un-recombined and produces two TRI_3 cells.
For the 2D circle external-flow Case, the STL describes the inner body boundary and the
rectangular outer domain is supplied by the layout. In every case, STL
triangle diagonals are triangulation edges, not CFD cell interfaces. The
square and square_2x2 Cases use byte-identical STL geometry: only
transfinite_cells changes from 1 x 1 to 2 x 2. The two_square_cells Case
deliberately uses a different, 2 x 1 rectangle; its split comes from
transfinite_cells.x = 2, not from STL triangles.

## Boundary contract

The square mesh Cases use four outer Physical Curves: inflow (left), outflow
(right), symmetry (bottom), and farfield (top). Their 2-D region is
fluid_domain.

The circle external-flow Cases use Inlet (left), Outlet (right), Farfield
(top and bottom, combined into one Physical Group), and Wall (the STL body).
The channel Case uses Inlet, Outlet, LowerWall and UpperWall. These names
identify patches; the Gmsh-to-CGNS adapter maps common aliases to CGNS
`BCType_t` values, and the CGNS-to-OneFLOW reader maps those broad categories
to OneFLOW boundary IDs. The original patch names remain intact. This is a
type-level mapping only: inlet/outlet state values and solver-specific wall
treatment require separate configuration.

The unit-sphere and 6:1 prolate-spheroid Cases also run the complete Mesh-to-CFD
smoke chain. Their closed volumes have a wall-only exterior (no inlet or
outlet); the workflow reuses the laminar-flat-plate CFD template for common
solver settings and overrides the staged dimension to 3. This deliberately
exercises the 3-D OneFLOW runtime after mesh handoff. It is a pipeline smoke
test, not a physically representative external-flow calculation or an
accuracy benchmark.

## Native C++ execution

Make Gmsh available on PATH, or change gmshExecutable in script/grid.txt.

    python grid/stl_to_gmsh/run_cases.py --oneflow-executable build/bin/Debug/OneFLOW.exe --gmsh gmsh

The runner copies each Case to the external staging root before execution. Do
not execute a checked-in Case directly: relative output paths would create
runtime files in the source tree.

Linux uses the same Case paths with build/bin/OneFLOW. The C++ path reads STL,
recovers its planar boundary, writes .geo, invokes Gmsh, reads MSH 4.1 through
the existing Gmsh reader, and validates node/element counts and Physical
Group names. Outputs are written only under each Case results/ directory.

## Shared output contract

Each implementation writes its mesh using the Case-specific canonical name: `square.msh`, `two_square_cells.msh`, `circle_external_flow.msh`, or `channel_internal_flow.msh`. Python declares this name in `expected.json` under `artifact.mesh_file`; its geometry and validation report use the same basename. In particular, the fixed square outputs are `results/square.msh`, while the automatic pair uses `results/square_automatic_triangles.msh`; each report shares its mesh basename. The producer language does not change the artifact naming contract, so downstream conversion and validation stages can consume either implementation without filename-specific branching.

## Python reference

Run the Python reference Cases through the staging orchestrator below. Do not
pass checked-in source Case directories to the Python runner directly, because
that would place generated files in the repository.

The Python Cases use `grid/stl_to_gmsh/converter.py`, built on the shared STL reader (`grid/stl_import/reader.py`) and surface-topology utilities (`grid/stl_import/surface.py`). They emit the same Case-specific mesh and report filenames as their native counterparts. The native C++ and Python `2d/square/automatic_triangles` Cases use byte-identical STL input and the same automatic layout. They omit transfinite constraints and rely on mesh_size for Gmsh refinement. The native C++ and Python `2d/circle_external_flow` Cases use byte-identical STL input and the same domain, mesh-size and Physical Group settings. The native Case exercises OneFLOW's C++ STL reader, outer-domain/hole construction, Gmsh invocation and MSH validation; the Python Case is an independent implementation reference. The `2d/circle_external_flow` Case treats a polygonal STL obstacle as an internal Wall loop and subtracts it from a rectangular outer domain. The `2d/channel_internal_flow` Case treats the STL loop itself as the fluid domain, with inlet, outlet and wall groups; a transfinite 20 x 5 layout produces a reproducible quadrilateral channel mesh. The external case validates minimum mesh counts rather than exact counts because unstructured meshing can vary slightly between Gmsh versions. Both implementations also validate the generated coordinate bounds against the configured planar domain, reject degenerate triangles, and enforce the shared minimum normalized triangle quality (0.01) and minimum angle (1 degree). Python reports the measured minimum area, normalized quality, and minimum angle; native C++ reports the same quality thresholds alongside its MSH topology report. The two triangulations are not expected to have identical element counts or connectivity.

## Run all registered STL-to-Gmsh Cases

After building OneFLOW and installing Gmsh, run the orchestrator from the
repository root:

    python grid/stl_to_gmsh/run_cases.py

If the executable is not in the standard build/bin locations:

    python grid/stl_to_gmsh/run_cases.py --oneflow-executable build/bin/Debug/OneFLOW.exe --gmsh gmsh

The standalone producer-check runner stages the 22 fixed Cases plus six sphere mesh-size variants under
%USERPROFILE%/.oneflow/grid-development/stl-to-gmsh on Windows or
$HOME/.oneflow/grid-development/stl-to-gmsh on Linux. Staging paths mirror
the Case layout, for example 2d/square/single_quad/cpp and 2d/square/single_quad/python; each has its own
results directory. It recreates only the 27 named Case staging directories
and leaves generated meshes, reports, and logs outside the repository source tree.

## Mesh-to-CFD validation

End-to-end validation is provided by the shared Mesh-to-CFD Validation
Workbench in `tools/oneflow_gui/mesh_validation.py`, not by a second
STL-specific pipeline runner. Select any supported native C++ or Python
STL-to-Gmsh Case; the Workbench builds the same artifact-bound chain:

1. STL -> Gmsh: execute the selected producer and inspect its MSH 4.1 output.
2. Gmsh -> CGNS: use the shared `grid/conversion/gmsh_to_cgns` conversion Case.
3. CGNS -> OneFLOW: use the shared `grid/conversion/cgns_to_oneflow` conversion-stage
   template, binding native-grid, boundary-region-map and grid-info outputs
   to the selected mesh stem.
4. CFD Solve: stage the existing `test/cfd/plateuns2dslau2` consumer and
   apply runtime overrides for a short smoke test. No STL-specific duplicate
   solver template is maintained.

The unit-sphere native and Python Cases are also selectable. Both run the
complete Mesh-to-CFD smoke chain, including the 3-D OneFLOW runtime. Because
the closed sphere has only one `wall` Physical Group (no inlet, outlet or
farfield), this is a runtime-pipeline smoke test, not an external-flow model or
a CFD accuracy benchmark. The staged flat-plate template supplies common
solver parameters only; the mesh dimension is overridden to 3.

From the repository root, run one selected Case after building OneFLOW and
making Gmsh available on PATH. For the native unit sphere:

    python -m tools.oneflow_gui.mesh_validation --oneflow-executable build/bin/Debug/OneFLOW.exe --gmsh gmsh --mesh-case-id stl_to_gmsh_sphere_automatic_tetrahedra --max-steps 2

For the Python reference, use `stl_to_gmsh_python_sphere_automatic_tetrahedra`
as the `--mesh-case-id`. For the prolate spheroid, use either
`stl_to_gmsh_prolate_spheroid_automatic_tetrahedra` or
`stl_to_gmsh_python_prolate_spheroid_automatic_tetrahedra`. These commands
execute the selected mesh through the complete Mesh-to-CFD smoke chain.

The default validation workspace is under
`%USERPROFILE%/.oneflow/mesh-validation/` on Windows or
`$HOME/.oneflow/mesh-validation/` on Linux. Each stage has its own directory,
logs and outputs. The source Cases are copied to the external workspace and
are never used as runtime directories.

The dedicated `grid/stl_to_gmsh/pipeline/` tree and its fixed Square workflow
have been retired. The STL Case runner below now runs only the
standalone STL-to-Gmsh producer Cases.

## Development tests

    python -m unittest grid.tests.python.stl_to_gmsh.test_stl_to_gmsh_cases
    python tools/mesh_cases.py validate stl_to_gmsh_square
    python tools/mesh_cases.py validate stl_to_gmsh_square_two_triangles
    python tools/mesh_cases.py validate stl_to_gmsh_square_2x2
    python tools/mesh_cases.py validate stl_to_gmsh_two_square_cells
    python tools/mesh_cases.py validate 2d/circle_external_flow/cpp

When Gmsh is available, the Python test suite executes the circle reference
Case, all three cube reference Cases, the prolate-spheroid reference Case and
the internal-flow cylinder reference Case in
temporary directories, validating their MSH 4.1 element families, fixed or
minimum topology contracts, coordinate bounds and Physical Groups. The native C++ integration suite separately exercises the
single-hex, six-tetrahedron, and automatic-tetrahedron cube strategies. The native C++ circle integration test is enabled
by `ONEFLOW_ENABLE_GMSH_INTEGRATION_TESTS` and is exercised by the
`OneFLOW External Tool Integration` workflow.

Tests use temporary output directories. The structured native Cases support
one connected, axis-aligned rectangular XY boundary and QUAD_4 layouts. The
native circle external-flow Case additionally supports one closed planar STL
body loop inside a rectangular outer domain, producing a triangular fluid
region with a hole. The three 3d/fixtures/cube/* pairs remain the structured 3-D volume prototypes and are
restricted to the same axis-aligned cube STL. They progress from one HEXA_8
cell, to a fixed six-TETRA_4 decomposition, to an automatic tetrahedral mesh.
The separate 6:1 prolate-spheroid pair exercises the generic closed, connected,
consistently oriented genus-zero STL volume-meshing path. This does not claim
support for disconnected shells, non-zero genus surfaces, self-intersections,
or arbitrary invalid STL input.

## Retired legacy entry point

The former root-level `script/run.py` workflow was removed because it wrote generated files into the source Case tree. Use the registered `2d/circle_external_flow/cpp` and `2d/circle_external_flow/python` Cases through the isolated Case runner instead.

## 3D cube volume-mesh progression

The `3d/fixtures/cube/` family holds one axis-aligned cube STL and six semantic boundary
patches constant while changing only the volume-mesh strategy. Start with
`single_hex` for one HEXA_8 cell, continue to `six_tetrahedra` for an exact
six-cell tetrahedral decomposition, and then use `automatic_tetrahedra` to
let Gmsh choose an unstructured tetrahedral volume mesh. See
[`3d/fixtures/cube/README.md`](3d/fixtures/cube/README.md) for each Case's acceptance contract.


## 3D unit-sphere volume-mesh progression

The `3d/fixtures/sphere/automatic_tetrahedra` native and Python Cases use one byte-identical,
watertight unit-sphere STL (center `(0, 0, 0)`, radius `1`). Gmsh classifies
the curved STL facets, reconstructs parametrizable patches, creates one closed
surface loop and meshes its interior with first-order tetrahedra. The runner
reuses this exact STL at coarse (0.40), medium (0.20) and fine (0.10) target
characteristic lengths for both implementations. These are mesh-size controls,
not requested element counts. The sphere surface is one `wall` Physical
Group and the interior is `fluid_domain`. See the 3D volume cases in
`../../docs/source/stl_to_gmsh_3d.rst` for the geometric contract and validation scope.


## 3D internal-flow cylinder asset

The `3d/fixtures/cylinder_internal_flow/automatic_tetrahedra` Case pair is the
canonical internal-flow cylinder entry in the grid database. Native C++ and
Python reference Cases use the same analytic definition, radius/length and
48 x 16 surface discretization. Each representation carries its own checked-in
STL serialization and companion `.geometry.json` manifest.
The analytic definition is radius 1.0 m, length 4.0 m, axis X, centered at the
origin. Its region-aware Gmsh adapter creates separate `wall`, `inflow` and
`outflow` Physical Surfaces and the `fluid_domain` Physical Volume. The end
caps close the geometric shell; they are not wall patches.

The Mesh Generation preset references this same checked-in STL. The Geometry
Library may still generate custom cylinder variants into the user's
`.oneflow` workspace, but the canonical asset is never generated into or
modified in the source checkout. Both implementations are registered in the normal Case catalog and staged
externally by `run_cases.py`. The C++ implementation validates the closed
surface topology and manifest patch partition before constructing the OCC
cylinder; its validation is intentionally independent of the Python adapter.


## 3D curved pipe-bend geometry

The first curved-pipe asset is registered as `geometry.pipe_bend.90_degree`
in `grid/stl/geometry/catalog.json`. Its independent Python and C++17 geometry
generators live under `3d/pipe_bend/90_degree/geometry/`. The Python generator
writes a checksum-bound closed STL, wall/inflow/outflow patch STL files and a
`region_manifest.json`; the existing generic region-aware volume-mesh route
consumes those files without pipe-bend-specific geometry logic. The GUI can
import the generated STL into a user mesh project and open the Gmsh workflow.
The C++17 generator writes the same named wall/inflow/outflow patch
STLs and checksum-bound `region_manifest.json` used by the Python path. The
native Case adapter compiles that generator in the external workspace and
hands its assets to the shared region-aware Gmsh volume mesher. See
`../../docs/source/stl_pipe_bend.rst` and the geometry README for equations,
defaults, commands and verification scope.


## Related standard case: OECD/NEA–Vattenfall T-junction

The T-junction benchmark is registered as
`stl_to_gmsh_pipe_tee_oecd_nea_vattenfall`. It uses the published 140 mm
main pipe, 100 mm branch, 1070 mm straight extensions beyond the junction
block, and 470 mm branch extension above the block. The resulting centreline-to-
end distances are 1220 mm on the main pipe and 693 mm on the branch. The reference operating point is 9 L/s at 19 °C in
the main inlet and 6 L/s at 36 °C in the branch inlet.

The Python reference and native C++17 geometry driver both use
Gmsh/OpenCASCADE to form the Boolean-union fluid domain. Both providers now
expose an explicit `--msh-version 2.2|4.1` selector and understand ASCII MSH
2.2 and 4.1 surface meshes through equivalent physical-group contracts.
**This is an additive capability only:** both interfaces continue to default
to MSH 2.2, preserving the established workflow. No route is switched to MSH
4.1 by this change.

The OECD analytic validator checks the three port planes, circular
areas/radii, wall-cylinder membership and removal of internal overlap faces.
The producer then converts those physical groups to the stable geometric port
identities `main_left`, `main_right` and `branch`, and writes the closed
STL, `wall`/`inflow`/`outflow` patches, named port subregions and
`region_manifest.json`. Python retains its reference implementation and
native C++ retains its independent reader, analytic validation and STL
exporter. The two implementations expose the same MSH-version choice without
changing which implementation owns or executes either route.

The OCC → STL runner is
`automatic_tetrahedra/occ_to_stl/run_case.py`, which delegates to
`run_pipe_tee_stl_case.py` and then
`run_pipe_tee_case.run_case(..., meshing_route="stl")`. The runner passes the
exported STL and region manifest to the shared generic volume mesher and
retains the analytic union-of-cylinders containment validation. The separate
direct OCC route continues to mesh the original Boolean volume directly.
Select the STL-derived route with `--meshing-route stl`; select either
symmetric flow assignment with `--operating-mode main_inlets` or
`--operating-mode branch_inlet`.

The unified **STL to Gmsh** Geometry preset now also exposes this benchmark as
a genuine STL-derived volume-mesh path. It generates the fluid-domain STL and
its checksum-bound region manifest in the user's `.oneflow` workspace, then
passes that STL to the geometry-independent region-aware volume mesher. This
is intentionally separate from the benchmark runner's direct OpenCASCADE
volume-mesh route: both paths remain available and can be compared.

The STL preset offers two symmetric flow assignments: **two main-pipe inlets
and one branch outlet**, or **one branch inlet and two main-pipe outlets**.
The two main-pipe end patches always share the same boundary type. The
`region_manifest.json` retains each of the three port patches as a named
subregion while the volume mesher assigns the broader `wall`, `inflow` and
`outflow` Physical Groups. This preserves port identity without introducing
T-junction-specific logic into the generic STL mesher. For sharp-edged planar
geometries, a manifest may provide explicit connected coplanar subregions.
When explicit subregions are absent, the shared converter derives smooth
patches from triangle adjacency and dihedral-angle feature edges for both
unified and partitioned manifests, then retains their parent `wall`,
`inflow` or `outflow` identity.
Each patch is imported independently before `CreateGeometry`; otherwise a
single discrete surface spanning perpendicular faces can be reparameterized
across the crease and create a beveled boundary. Both approaches derive patch
boundaries from mesh geometry and connectivity, not from fixed face counts or
hard-coded port coordinates. The closed STL is
the internal fluid volume boundary, not an external solid-body shell.

The Python and native C++ STL-derived routes can also be run independently:

```powershell
python grid/stl_to_gmsh/3d/pipe_tee/oecd_nea_vattenfall/automatic_tetrahedra/run_pipe_tee_stl_case.py --case-directory "$HOME/.oneflow/grid-development/pipe-tee-stl-python" --gmsh gmsh --operating-mode main_inlets
python grid/stl_to_gmsh/3d/pipe_tee/oecd_nea_vattenfall/automatic_tetrahedra/run_pipe_tee_cpp_stl_case.py --case-directory "$HOME/.oneflow/grid-development/pipe-tee-stl-cpp" --gmsh gmsh --operating-mode branch_inlet
```

The Mesh-to-CFD selector exposes the STL-derived route separately as
`stl_to_gmsh_pipe_tee_stl_regions`, with the generic Physical Group contract.
The original `stl_to_gmsh_pipe_tee_oecd_nea_vattenfall` entry remains the
direct OpenCASCADE route with its port-specific Physical Groups.

See
[`3d/pipe_tee/oecd_nea_vattenfall/automatic_tetrahedra/README.md`](3d/pipe_tee/oecd_nea_vattenfall/automatic_tetrahedra/README.md)
and its `benchmark.json` for geometry, equations, operating conditions,
measurement stations, literature and future comparison targets. Current
Mesh-to-CFD use is a short runtime smoke test only; no benchmark physical
validation is claimed.

## 3D case organization: physics first, generation method second

The 3-D case tree is organized by the physical flow problem, not by the
benchmark name or by the implementation language. Internal-flow geometries
such as straight pipes, pipes with side openings, bends and T-junctions belong
to one internal-flow family. A T-junction is one benchmark series within that
family; it must not become the parent directory for straight-pipe or generic
side-opening cases.

The target organization for new internal-flow cases is:

```text
3d/
  internal_flow/
    straight_pipe/
    pipe_with_side_opening/
    pipe_bend/
    pipe_tee/
    pipe_s_bend/                 # future extension
  external_flow/
    sphere/
    prolate_spheroid/
  cube/                          # topology and element-family prototypes
  generic_surface_mesh/
```

Within a geometry family, keep geometry definition and meshing strategy
separate. A case may provide independent `python/` and `cpp/` producers
where both are meaningful; geometry-generation routes such as STL-derived
fluid shells and analytic OpenCASCADE construction are named explicitly in
the case contract rather than encoded as unrelated top-level geometries.
For example, the future straight-pipe STL benchmark should distinguish
`stl_surface_to_volume` from `analytic_occ_reference`. A side-opening case
should identify the opening patch as an inlet or outlet independently of the
wall patch.

The checked-in tree is currently transitional: the established cylinder is
at `3d/fixtures/cylinder_internal_flow/`, while the bend and T-junction are at
`3d/pipe_bend/` and `3d/pipe_tee/`. Do not add more internal-flow cases at
the 3-D root. These existing paths are retained temporarily because they are
referenced by the case catalog, GUI presets, tests, lifecycle contracts and
documentation. Moving them is a separate path-migration change that must
update all those references atomically and preserve stable case IDs and
external staging names. Until that migration is complete, new internal-flow
benchmark cases should use the target `3d/internal_flow/` family and the
catalog must register their canonical paths explicitly.

The T-junction progression is a benchmark sequence, not a directory taxonomy:
T0 straight internal pipe, T1 straight pipe with a side opening, T2 pipe with
a short branch, and T3 the full OECD/NEA-Vattenfall T-junction. T0 and T1 are
general internal-flow cases and must remain reusable outside the T-junction
series. All stages share the same boundary-region and mesh-validation
contracts, while each geometry and meshing route retains its own lifecycle
evidence.

## Reusable variable-section surface sweep

`grid/stl_to_gmsh/swept_surface.py` provides a geometry-independent surface
sweep primitive. A caller supplies ordered centerline stations, each with a
center point, unit tangent, section-plane normal and positive circular radius.
The kernel constructs the local binormal, samples each circular section,
connects adjacent rings, and closes the two ends with `inflow` and `outflow`
caps. It returns indexed triangles and aligned `wall`/`inflow`/`outflow`
labels; the binary STL writer is shared by downstream geometry producers.

The kernel deliberately does not define a centerline, interpolate radii, or
choose a frame-transport method. Those are geometry-specific responsibilities.
For example, a straight circular diffuser can provide stations whose radii
follow a cosine law, while a curved variable-section duct can provide its own
parallel-transported frames. This keeps the sweep independent of S-bend and
diffuser parameters and avoids embedding shape-specific branches in the
generic STL cutter.

The current contract checks finite station data, positive radii, non-degenerate
frames, closed edge incidence, consistent orientation and positive enclosed
volume. These checks do not prove that a highly curved or rapidly expanding
sweep is free of self-intersection; geometry producers must additionally
validate their centerline spacing and generated shell before volume meshing.
The unit tests cover constant-radius and variable-radius straight ducts,
curved frames, invalid inputs and binary STL serialization. This is a
geometry-kernel milestone, not yet a complete straight-diffuser Case or a
claim of Gmsh/CGNS/CFD validation.


## Sparse STL surface reparameterization and remeshing

The **STL Surface Reparameterization & Remeshing** tool in Mesh Generation
accepts sparse planar STL surfaces, including a rectangle represented by only
two triangles. It delegates surface classification, discrete-geometry
parameterization and 2-D mesh generation to Gmsh using
`ClassifySurfaces`, `CreateGeometry` and `Mesh 2`. The application does not
subdivide the input STL triangles itself.

The GUI presents a selectable test-case tree, similar to Mesh-to-CFD
Validation. The built-in planar fixtures are:

- `two_triangle_rectangle`: a 10 x 4 rectangle with exactly two facets.
- `radial_fan_rectangle`: a centre fan with strongly non-uniform boundary
  sampling.
- `jittered_rectangle`: deterministic irregular interior vertices with a
  fixed rectangular outer boundary.
- `skewed_rectangle`: strongly graded row/column spacing that creates
  stretched triangles.

Select any combination, set one target characteristic length, and run the
cases. Each case receives its own output directory below
`~/.oneflow/mesh-generation/surface-remeshing/`; the generated input STL,
`.geo`, `.msh`, `.stl`, execution log and JSON report are retained. A
custom STL can be selected after clearing the built-in case selection. The
Gmsh `.geo` explicitly disables mesh-size inheritance from discrete points and
boundary extension when applying the uniform target size. The ASCII MSH 2.2
result is also inspected to report node/triangle counts, total surface area,
edge-length percentiles and coefficient of variation (CV), plus normalized
triangle-quality statistics for both the original STL and the Gmsh output.
The reader supports ASCII MSH 4.x and legacy MSH 2.x. MSH 2.2 is an explicit\ncompatibility fallback (`--msh-version 2.2`), not the default. The default\noutput is MSH 4.1 (`--msh-version 4.1`). The report compares surface-area deviation, edge-length CV change and mean
triangle-quality change. These are measurements, not yet universal pass/fail
thresholds: compare them across fixtures and inspect the boundary before
declaring a remeshing strategy suitable.

The application only constructs the input fixtures. Surface classification,
discrete-geometry parameterization and 2-D remeshing remain Gmsh operations;
the application does not subdivide input facets. This is a planar surface
remeshing experiment, not a closed-shell volume-meshing workflow. Gmsh's
discrete-surface parameterization assumes each patch can be represented by a
single map, so success on these fixtures does not establish support for
arbitrary open, curved, disconnected or poor-quality STL surfaces. Boundary
preservation, geometric deviation, element-size distribution and triangle
quality must be measured separately.

Run one fixture from the repository root:

```sh
python grid/stl_to_gmsh/remesh_sparse_surface.py --case radial_fan_rectangle \
  --output-dir "$HOME/.oneflow/mesh-generation/surface-remeshing/radial_fan_rectangle" \
  --gmsh gmsh --mesh-size 0.5
```

GUI contract test:

```sh
python -m unittest tools.oneflow_gui.test_stl_surface_remesh
```

For the circular-cylinder failure matrix, root-cause notes, and validation status, see [STL Surface Reparameterization & Remeshing investigation](../../docs/reports/stl_surface_reparameterization_remeshing_investigation.md).


#### Output format handling

The generated GEO script explicitly saves both the ASCII MSH 4.1 mesh (default) and the
remeshed STL. Do not pass Gmsh's global `-format stl` option: it can affect
the format used by the GEO `Save` commands, including a file named with an
`.msh` extension. The application invokes Gmsh with the GEO file only, so
each output format is selected from its own filename. The statistics reader
supports ASCII MSH 4.x and legacy MSH 2.x. Request MSH 2.2 only when a legacy
downstream consumer requires it, using `--msh-version 2.2`; the default is
`--msh-version 4.1`. Built-in ASCII STL fixtures are written with real line
breaks and checked by the same STL statistics reader before remeshing.
