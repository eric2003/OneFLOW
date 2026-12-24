# Straight Rectangular Diffuser

This case models a straight duct with a rectangular cross-section that expands
along X. Width and height are independent parameters and either may remain
constant while the other changes.

## Shared geometry contract

The configuration in `geometry/configs/generic.json` is the source of truth
for the station locations and rectangular bounds. Each station contains
`x`, `y_min`, `y_max`, `z_min`, `z_max` and an optional
`divisions_to_next`. The current interpolation is linear between stations:

\[
w(\xi)=w_i+\xi(w_o-w_i),\qquad
h(\xi)=h_i+\xi(h_o-h_i),\quad 0\leq\xi\leq1.
\]

The exact volume integral is evaluated segment by segment. The polygonal
surface is checked for watertightness and its signed volume is compared with
the analytic result. Units are recorded as configuration metadata; coordinates
are not silently converted between units.

The common geometric kernel is
`geometry/python/rectangular_diffuser.py`. It validates and samples the
configuration, calculates analytic volume, writes inspectable OCC GEO and
generates independent polygonal STL surfaces. The lower-level sweep,
triangulation, topology inspection and binary STL writer remain in
`grid/stl_to_gmsh/swept_surface.py`.

## Four independent mesh routes

All four routes are registered in `grid/case_catalog.json` and use the same
four required Gmsh Physical Groups:

- 2D `wall`
- 2D `inflow`
- 2D `outflow`
- 3D `fluid_domain`

| Route | Geometry path | STL relationship |
|---|---|---|
| `occ_native` | Configured sections are lofted directly by OpenCASCADE and volume-meshed | No STL intermediary |
| `occ_to_stl` | The OCC surface mesh is exported as named-region STL and remeshed | STL is the OCC boundary representation |
| `manual_stl` | The shared station configuration is independently triangulated without OCC | Creates its own closed STL |
| `generic_planar_cut` | This route independently generates an untrimmed closed source STL, then calls the public blind-input two-plane cutter | Does not read or reuse Manual STL route outputs or manifests |

## Native C++ implementation coverage

The Case Catalog exposes Python Reference and Native C++ independently for
all four routes. The C++ adapters use the already-built `OneFLOWGeometry`
executable; they do not compile geometry source files on every run.

| Route | Native C++ geometry/cutting work | Shared pipeline work |
|---|---|---|
| `occ_native` | Reads the station configuration and writes the OCC loft GEO | Gmsh creates and validates the MSH4 volume mesh |
| `occ_to_stl` | Writes the same OCC loft GEO | Gmsh creates the OCC surface mesh; the shared region-aware exporter writes STL; the shared volume mesher creates MSH4 |
| `manual_stl` | Builds the independent closed rectangular sweep and named STL patches | Native C++ `mesh-stl-volume` creates and validates MSH4; Hybrid retains the Python region-aware mesher |
| `generic_planar_cut` | Builds an independent untrimmed source STL and calls the shared C++ blind-input plane-cut kernel | The shared volume mesher creates MSH4 from the cut shell |

The C++ route runner validates the same four non-empty Physical Groups as the
Python route and writes a route-validation report. The Manual STL C++ adapter
records source generation and volume-mesh stages under `events/`; both stages
are reported as C++. The Hybrid adapter continues to use the Python volume
mesher. Geometry construction and surface cutting are shared pipeline services
rather than duplicated per-case implementations.

The generic planar cutter receives only the source STL and the two plane
definitions. It does not read the analytic configuration or geometry sidecar.
The route-specific adapter places the two cut planes on the first and last
interior sampled station rings of the configured terminal intervals. This is
intentional: the cap polygons must reuse those exact discrete cross-sections,
not move to nearby interval midpoints. The public cutter remains
geometry-agnostic and is regression-tested for triangle-interior, vertex,
edge and full-station-ring coincidence.

## Six surface patches

The polygonal STL generator retains six named patches:
`wall_bottom`, `wall_right`, `wall_top`, `wall_left`, `inflow` and
`outflow`. The four wall patches remain distinct in
`surface_patch_manifest.json`, while they map to the single Physical Surface
`wall`. The end caps map to `inflow` and `outflow`.

The OCC-to-STL route exports the standard three region STL groups. The Manual
STL route additionally writes the six-patch manifest. Generic Planar Cut
produces its own blind-input `wall`, `inflow` and `outflow` region manifest.
Before Gmsh import, the shared region-aware converter welds patch coordinates
across region boundaries and rewrites every imported patch in a common
binary-float32 representation from shared canonical vertices.

## Mesh Generation and Mesh-to-CFD Validation

Open **Mesh Generation & Conversion → Straight Rectangular Diffuser (Four
Routes)** to select the geometry profile and one of the four independent
routes. The generated mesh and intermediate files are written to the selected
case directory; the GUI default is under the user's `.oneflow/mesh-generation`
workspace, not in the source tree.

Each route can be handed to **Mesh-to-CFD Validation**. The Case Catalog declares
the same Physical Group contract and the expected MSH4 artifact for every
route. The shared validation workflow then plans:

1. Gmsh MSH4 and Physical Group validation.
2. Gmsh-to-CGNS conversion.
3. CGNS-to-OneFLOW ingestion.
4. The configured laminar flat-plate CFD smoke workflow.

The route reports use the common
`oneflow.rectangular-straight-diffuser.route-validation` schema and retain
the geometry source, configuration identity, generated artifacts, Gmsh output,
mesh summary and validation result. Mesh-quality metrics are diagnostic
evidence; they are not a gate that blocks the smoke workflow.

## Standalone generation

From the repository root, generate the generic STL and manifests with:

```bash
python grid/stl_to_gmsh/3d/variable_section_duct/rectangular_straight_diffuser/geometry/python/rectangular_diffuser.py \
  --config grid/stl_to_gmsh/3d/variable_section_duct/rectangular_straight_diffuser/geometry/configs/generic.json \
  --output "$HOME/.oneflow/mesh-generation/rectangular_straight_diffuser/generic/rectangular_diffuser.stl"
```

A route can also be run directly. For example:

```bash
python grid/stl_to_gmsh/3d/variable_section_duct/rectangular_straight_diffuser/occ_native/automatic_tetrahedra/run_case.py \
  --case-directory "$HOME/.oneflow/mesh-generation/rectangular_straight_diffuser/generic/occ_native" \
  --gmsh gmsh \
  --config grid/stl_to_gmsh/3d/variable_section_duct/rectangular_straight_diffuser/geometry/configs/generic.json
```

## Native C++ route execution

Build the shared `OneFLOWGeometry` target once, then select the corresponding
route adapter. The adapters reuse that executable and accept the same
configuration profile as the Python reference:

```bash
python grid/stl_to_gmsh/3d/variable_section_duct/rectangular_straight_diffuser/occ_native/automatic_tetrahedra/cpp/run_case.py \
  --case-directory "$HOME/.oneflow/mesh-validation/rectangular_straight_diffuser/occ_native" \
  --gmsh gmsh \
  --config grid/stl_to_gmsh/3d/variable_section_duct/rectangular_straight_diffuser/geometry/configs/generic.json
```

The same shared runner is used by the `occ_to_stl`, `manual_stl` and
`generic_planar_cut` C++ adapters. The runner writes directly beneath the
`--case-directory` supplied by its caller: intermediate files go to
`input/` and the volume mesh plus route report go to `results/`. During
Mesh-to-CFD validation this is the orchestrator-owned `stl_to_gmsh` stage
directory, so the producer and the next validation stage consume the same
declared artifact path. The runner does not create a second hidden workspace.

The selected mesh size is stored in an execution-only
`input/rectangular_diffuser_runtime.json` overlay. The original geometry
profile remains unchanged and its checksum is recorded separately from the
runtime configuration checksum. OCC GEO generation reads the mesh size from
that overlay, so the runner also remains compatible with an already-built
`OneFLOWGeometry` executable whose CLI predates the optional
`--mesh-size` argument.

## Experimental configurations

`cherry_2008_diffuser_1.json` records a provisional interpretation of the
reported inlet/outlet dimensions and diffuser length. The source paper's exact
wall orientation, corner transitions, insert geometry and test-section
extensions still require confirmation. It must not be described as a faithful
experimental reconstruction or CFD validation benchmark until that review is
complete.

The generic profile is intentionally independent of that experiment. Future
profiles such as piecewise-linear, cosine or spline transitions, curved
centrelines and mixed cross-section segments are not implied to be implemented.
