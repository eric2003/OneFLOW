# 90-degree circular pipe bend — geometry asset

This is the first reusable pipe-geometry family in the 3-D STL database. It contains
a curved bend and a straight circular pipe. The bend is a controlled analytic reference for the generic region-aware STL-to-Gmsh
volume-mesh route. Its generated MSH is registered as an existing-mesh input
for the Mesh-to-CFD Validation workflow.

## Canonical geometry

| Parameter | Default | Meaning |
|---|---:|---|
| Pipe radius (r) | 0.5 m | Circular cross-section radius |
| Bend centreline radius (R_c) | 1.0 m | Radius of the centreline arc |
| Bend angle (theta) | 90 deg | Direction change |
| Inlet straight length | 1.5 m | Straight upstream extension |
| Outlet straight length | 1.5 m | Straight downstream extension |
| Circumferential divisions | 48 | Points per cross-section ring |
| Bend divisions | 24 | Intervals along the circular arc |
| Inlet / outlet divisions | 12 / 12 | Axial intervals on straight sections |

The default dimensionless ratios are `Rc/D = 2` and
`Lin/D = Lout/D = 3`, where `D = 2r`.

The inlet centreline is parallel to +X. The centreline bends in the X-Y plane
and the outlet is tangent to the arc. The circular section is transported
with the centreline; it is not an extruded circle or a rotated straight STL.

For `0 <= phi <= theta`, the arc centreline is:

```text
C(phi) = (Rc sin(phi), Rc (1 - cos(phi)), 0)
T(phi) = (cos(phi), sin(phi), 0)
N(phi) = (-sin(phi), cos(phi), 0)
B    = (0, 0, 1)
```

The swept circular surface is:

```text
P(phi, alpha) = C(phi) + r cos(alpha) N(phi) + r sin(alpha) B
```

The inlet and outlet straight sections use the arc's endpoint tangent frames.
The theoretical enclosed fluid volume is:

```text
V = pi r^2 (Lin + Lout + Rc theta)
```

where `theta` is in radians. The triangulated STL volume is an approximation
and is checked against this analytic value.

## Boundary semantics

The shell has exactly three triangle patches:

- `wall`: swept lateral pipe wall;
- `inflow`: inlet disk that closes the fluid volume;
- `outflow`: outlet disk that closes the fluid volume.

The inlet and outlet disks are closure surfaces, not solid walls. The intended
Gmsh groups are dimension-2 `wall`, `inflow`, `outflow` and dimension-3
`fluid_domain`. The patch-to-triangle indices are stored in the Python
manifest. STL itself does not encode Gmsh Physical Groups. The current
mesh-project importer discovers the shared `region_manifest.json` beside the
STL, so keep one region-aware generated asset per output directory; the GUI's
default output directory already follows this rule.

## Generate outside the source tree

Python (binary STL plus checksum-bound JSON manifest with definition and generator hashes):

```powershell
python grid/stl_to_gmsh/3d/pipe_bend/90_degree/geometry/python/generate_pipe_bend.py --output "$env:USERPROFILE/.oneflow/mesh-generation/generated_stl/pipe_bend_90_degree/pipe_bend_90_degree.stl"
```

Native C++ geometry is built once with the project CMake build. From the repository root:

```powershell
cmake --build build --config Debug --target OneFLOWGeometry
& ".\\build\\bin\\Debug\\OneFLOWGeometry.exe" pipe-bend --output "$env:USERPROFILE/.oneflow/mesh-generation/generated_stl/pipe_bend_90_degree/pipe_bend_90_degree_cpp.stl"
```

The general-purpose `run_pipe_geometry_case.py` adapter remains Python-backed for
generic mesh-generation workflows and the existing Hybrid route. The
90-degree Manual STL native C++ catalog implementation uses the dedicated
`run_pipe_geometry_native_cpp_case.py` adapter, which passes the generated
region manifest to the native C++ `mesh-stl-volume` command.

The Python adapters only locate and invoke this prebuilt executable; they
never invoke a compiler. Set `ONEFLOW_GEOMETRY_EXECUTABLE` when the executable
is outside the standard CMake build locations.

`OneFLOWGeometry list` reports registered geometry commands (`pipe-bend`, `s-bend` and `circular-pipe`) and `OneFLOWGeometry --help` displays command usage. The S-bend constructor is part of the same shared `OneFLOW_Geometry` kernel; see [`../s_bend/geometry/README.md`](../../s_bend/geometry/README.md).

A straight circular pipe uses the same constructor family and sweep kernel:

```powershell
& ".\\build\\bin\\Debug\\OneFLOWGeometry.exe" circular-pipe --radius 0.5 --length 3.0 --circumferential-divisions 48 --axial-divisions 24 --output "$env:USERPROFILE/.oneflow/mesh-generation/generated_stl/circular_pipe/circular_pipe.stl"
```

Both constructors emit the same `wall`, `inflow` and `outflow` semantic patches and the same checksum-bound region-manifest contract.

`pipe-bend` accepts `--radius`, `--bend-radius`, `--inlet-length`,
`--outlet-length`, `--angle-degrees`, `--circumferential-divisions`,
`--bend-divisions`, `--inlet-divisions`, `--outlet-divisions` and `--units`
(`m`, `mm`, `cm`, `in`). `circular-pipe` accepts `--radius`, `--length`,
`--circumferential-divisions`, `--axial-divisions` and `--units`. STL
serialization differs (binary Python reference, ASCII native C++), so byte
equality is not expected. Geometry, triangle counts, boundary-patch counts
and analytic dimensions are the comparison contract.

## OCC generation routes

The 90-degree bend now has two independent OpenCASCADE routes, matching the
S-bend route taxonomy:

- **OCC Native** writes an inspectable `.geo` file, asks Gmsh's OpenCASCADE
  kernel to sweep the circular profile, and meshes the volume directly to
  MSH4. It does not create or consume an STL file.
- **OCC → STL** builds the same OCC solid, creates a classified MSH 4.1 surface
  mesh, exports `closed_surface.stl` plus the `wall`, `inflow` and
  `outflow` patch files and checksum-bound region manifest, then invokes
  the shared region-aware STL volume mesher.

Both routes use the canonical 90-degree parameters above and preserve the
same four Physical Groups. Their project artifacts are written under the
selected Case workspace's `input/` and `results/` directories. The route
runner is shared at
`grid/stl_to_gmsh/3d/pipe_bend/90_degree/automatic_tetrahedra/run_pipe_bend_route.py`;
the route-specific Python entry points are thin adapters.

The current OCC routes use Gmsh's OpenCASCADE implementation through the
Python workflow adapter. They are not registered as C++ implementations:
the existing `OneFLOWGeometry` C++ STL constructor does not itself provide
an OCC-native volume route. This distinction is intentional; no placeholder
C++ option is exposed in the GUI.

## Mesh-to-CFD Validation registration

The generated-MSH profile is registered separately at
`../automatic_tetrahedra/`. It appears in the standalone 3-D Mesh-to-CFD
Validation tree after a project has produced its MSH. The profile discovers
completed projects by the `pipe_bend_90_degree` geometry identifier and
requires all four Physical Groups before conversion. This is intentionally an
existing-mesh consumer profile: geometry generation and volume meshing are
performed through the Geometry Library and STL-to-Gmsh workbench, while the
validation graph owns the MSH-to-CGNS-to-OneFLOW-to-CFD handoff.

## Verification

```powershell
python -m unittest grid.tests.python.stl_to_gmsh.test_pipe_bend_geometry
```

The tests check one connected watertight shell, manifold edge incidence,
consistent orientation, positive signed volume, analytic-volume agreement,
and complete non-overlapping patch assignment. The default Python mesh has
2,354 vertices and 4,704 triangles (2,304 wall, 48 inlet and 48 outlet
triangles).

## Scope boundary

The Python reference generator and the native `OneFLOWGeometry` CLI both write
the three patch STL files and the `oneflow.stl-surface-regions`
`region_manifest.json` contract beside the closed STL. `generate_volume_mesh.py`
detects that manifest and dispatches to the existing geometry-independent
`_region_aware_closed_surface_volume_geo` route. It merges the three patch files,
coheres shared nodes, creates discrete geometry, constructs one surface loop
and one fluid volume, and assigns the four required Physical Groups. Before
meshing, the converter compares the patch triangle geometry against the closed
STL to verify an exact partition. The adapter does not read bend equations,
angle or radius. Mesh-project import copies the region manifest and all three
patch files into the user's project.

This is a generic STL-to-Gmsh route, not a pipe-bend-specific mesher. A real
Gmsh volume-mesh integration test is part of the existing Linux/Windows Gmsh
4.15.2 CI matrix. The generated-MSH profile is registered in Mesh-to-CFD
Validation and exercises CGNS and OneFLOW CFD smoke handoff after the user
creates the mesh in the GUI. Keep MSH 4.1 element/quality evidence with the
project; future work should promote the generation steps into a reproducible
mesh-producer Case only if the Case model can express the geometry parameters
and region-manifest handoff without duplicating the generic mesher. The C++20 `OneFLOWGeometry` executable writes an ASCII STL, three semantic
patch STL files, a region manifest and a geometry manifest. The Python geometry
generator remains an independent reference implementation.


## Mesh-to-CFD validation implementations

The shared Mesh-to-CFD Validation GUI exposes both the Python reference and native C++ geometry producer for this Case. Select **Native C++ geometry** to invoke the CMake-built `OneFLOWGeometry` executable, then continue through the same Gmsh MSH4 checks, CGNS conversion, OneFLOW ingestion and bounded CFD smoke workflow. The Python script is only the process/workflow adapter; it does not compile C++ or duplicate the geometry algorithm.

## Shared native geometry Case runner

The general-purpose process adapter
`grid/stl_to_gmsh/run_pipe_geometry_case.py` remains available for Python-
backed volume-meshing workflows. The native C++ Manual STL route uses the
separate `grid/stl_to_gmsh/run_pipe_geometry_native_cpp_case.py` adapter:

```powershell
python grid/stl_to_gmsh/run_pipe_geometry_case.py --geometry pipe-bend --case-directory "$env:USERPROFILE/.oneflow/mesh-generation/pipe_bend" --gmsh "C:/software/gmsh-4.15.2/gmsh.EXE"
python grid/stl_to_gmsh/run_pipe_geometry_case.py --geometry circular-pipe --case-directory "$env:USERPROFILE/.oneflow/mesh-generation/circular_pipe" --gmsh "C:/software/gmsh-4.15.2/gmsh.EXE"
```

The legacy `automatic_tetrahedra/run_pipe_bend_cpp_case.py` path remains as a
compatibility entry point for existing Case and GUI registrations; its
functions are imported directly from the shared runner. New pipe geometries
should use the shared runner rather than adding another geometry-specific
Python process adapter. The runner validates geometry selection and mesh size,
locates the prebuilt executable, and never invokes CMake or a compiler.
