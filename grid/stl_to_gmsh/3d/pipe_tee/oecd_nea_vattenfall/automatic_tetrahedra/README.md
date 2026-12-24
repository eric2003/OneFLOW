# OECD/NEA–Vattenfall T-junction: automatic tetrahedral mesh

This Case adds a literature-backed three-dimensional T-junction to the existing
STL-to-Gmsh and Mesh-to-CFD workflow. It follows the same staged Case pattern as
the 90-degree pipe bend; it does not introduce a second meshing or validation
framework.

Case ID: `stl_to_gmsh_pipe_tee_oecd_nea_vattenfall`

## Benchmark identity and geometry

The geometry and operating point are based on the OECD/NEA–Vattenfall T-junction
benchmark (NEA/CSNI/R(2011)5, 2011):

- Main pipe inner diameter: 140 mm.
- Branch pipe inner diameter: 100 mm.
- Main straight-pipe extensions beyond the junction block: 1070 mm each.
- Figure A2 gives 1220 mm from the junction midpoint to each main pipe end
  (1070 mm straight-pipe length plus the 150 mm centreline-to-extension
  reference shown in that drawing). Table A1 separately records the Plexiglas
  block dimensions as 220 x 285 x 325 mm.
- Branch straight-pipe extension above the junction block: 470 mm. Figure A2
  places the block top 223 mm above the main centreline, giving 693 mm from the
  centreline to the branch inlet.
- Main inlet: 9.0 L/s at 19 °C.
- Branch inlet: 6.0 L/s at 36 °C.
- Temperature difference: 17 K.
- The intersection edge is reported as very slightly rounded, with an
  unmeasured radius below 0.2 mm. The baseline geometry deliberately uses a
  sharp intersection rather than inventing a fillet radius.

The fluid domain is the Boolean union of the two cylindrical bores. The
main pipe axis is +X, the branch inlet axis is +Z, and the origin is at the
centreline intersection. The source surface MSH 4.1 and final MSH 4.1 preserve
dimension-2 `wall` plus three mode-specific port groups (for example
`main_left_inflow`, `branch_inflow` and `main_right_outflow` in
`main_left_branch_inlets` mode), plus the dimension-3 `fluid_domain` group.

The geometry producer uses Gmsh/OpenCASCADE to form one BooleanUnion volume.
It still exports a closed STL and checksum-bound region patches as portable
surface evidence, but the final TETRA_4 mesh is generated directly from the
same OpenCASCADE geometry script. A machine-readable
`*.geometry-validation.json` report is written beside the MSH4, recording the
mesh checksum, Physical Group counts, tetrahedral topology and analytic-domain
sample checks. The volume mesh is deliberately not reconstructed from the STL
patches: this avoids a second discrete-surface topology build and prevents the
mesher from accidentally treating internal overlap interfaces as exterior
walls.

## Current delivery scope

- Reuse the shared STL region manifest and MSH4 inspector, while generating
  the final volume mesh directly from the original OpenCASCADE BooleanUnion.
- Reuse the Gmsh-to-CGNS converter, CGNS-to-OneFLOW converter and CFD smoke consumer.
- Preserve `wall` and all three mode-specific port identities as separate
  OpenCASCADE Physical Surfaces in the final MSH4; the operating mode assigns
  inlet/outlet roles without collapsing distinct ports.
- Run only a bounded CFD smoke test through the existing Mesh-to-CFD
  Validation Workbench. The current smoke configuration is not a benchmark
  calculation.
- Keep generated STL, intermediate surface MSH, final volume MSH, reports and
  validation artifacts in the external Case workspace, never in the source tree.

## Reference data and future physical validation

The machine-readable reference contract is
[`benchmark.json`](benchmark.json). It records the dimensions, flow rates,
temperatures, derived bulk velocities, estimated Reynolds numbers derived from linearly interpolated Table A2 properties, formulas,
measurement stations, reference quantities, source documents and future
comparison plan.

Important benchmark details:

- The main inlet profile is fully developed and measured at x = -3D.
- The branch inlet profile is developing and measured 3.1 branch diameters upstream (z = +0.31 m in the OneFLOW coordinate convention).
- The published benchmark inlet profiles came from an earlier flow-ratio-2
  test; the branch flow remained 6 L/s while the main flow was 9 L/s for the
  benchmark test. This detail must not be lost when future inlet profiles are
  reconstructed.
- Downstream LDV stations are at 2.6D and 6.6D. Downstream PIV velocity
  measurements are isothermal at 1.6D, 2.6D, 3.6D and 4.6D. Thermocouple data
  cover 2D through 20D downstream.
- The report describes a comparison metric
  `M = (1/N) sum_i |C_i - D_i|`.

The benchmark report states that the working fluid is de-ionized tap water and
references the 1967 ASME Steam Tables for properties, with thermal expansion
data from Incropera and DeWitt. The actual selected property values and
interpolation states must be recorded in a future physical-validation run.

The experimental data are owned by Vattenfall Research and Development AB.
The report documents the measurement quantities and locations and notes that
tabular data files were distributed to benchmark participants. Original
tabular data are not copied into this repository until their source and
redistribution permissions are confirmed. The report and journal reference are
recorded in `benchmark.json`.

## Verification status

The lifecycle contract deliberately separates implementation from evidence:

- Geometry generation and named surface regions: implementation target.
- Final MSH4 tetrahedral mesh and Physical Groups: implementation target.
- CGNS conversion, OneFLOW ingestion and bounded CFD smoke: shared workflow
  stages, to be marked verified only after actual run evidence.
- Mesh-quality acceptance and physical validation: not completed.
- Experimental comparison, thermal statistics and spectra: reserved for
  future work.

A successful short smoke run does not demonstrate convergence, correct
turbulence statistics, thermal mixing accuracy, or agreement with the
Vattenfall experiment.

## References

1. B. L. Smith, J. H. Mahaffy and K. Angele, *Report of the OECD/NEA-Vattenfall
   T-Junction Benchmark exercise*, NEA/CSNI/R(2011)5, 2011.
   https://www.oecd-nea.org/upload/docs/application/pdf/2021-03/csni-r2011-5.pdf
2. B. L. Smith, J. H. Mahaffy and K. Angele, “A CFD benchmarking exercise based
   on flow mixing in a T-junction,” *Nuclear Engineering and Design*, 264,
   80–88 (2013). DOI: 10.1016/j.nucengdes.2013.02.030.


### Preserved inlet subregions

The source surface mesh has separate Physical Surfaces for the left main,
right main and branch ports, named according to the selected operating mode.
Before exporting the STL, the shared Python exporter
validates the three port planes, circular areas, area centroids, and wall-node
distances against the two perpendicular cylinder axes. The measured results
are stored in the `geometry_validation` section of the geometry manifest. The
native C++ driver passes its geometry parameters through the same validator,
so both generation paths enforce the same geometric contract. The generator
also writes separate checksum-bound `main_inflow.stl` and
`branch_inflow.stl` patches. The shared volume-mesher
contract currently accepts the three-region `wall`/`inflow`/`outflow`
partition, so it combines the two inlet patches into the compatibility
`inflow` group for the current smoke-test MSH4. Their separate source patches
remain available for future benchmark-specific inlet profiles and temperatures.


## Mesh Generation workbench: T-junction operating modes

The Mesh Generation workbench exposes the three-port T-junction as a dedicated
internal-flow operation. It uses the existing OECD/NEA–Vattenfall geometry and
direct OpenCASCADE Boolean-union volume-mesh route. The selected operating mode
changes only the Gmsh Physical Surface assignment; it does not alter the
geometry or generate a different topology.

Three modes are available:

| Mode | Main-pipe left end | Main-pipe right end | Vertical branch |
|---|---|---|---|
| `main_left_branch_inlets` | Inlet | Outlet | Inlet |
| `main_inlets` | Inlet | Inlet | Outlet |
| `branch_inlet` | Outlet | Outlet | Inlet |

All three ports retain separate Physical Surface identities in OCC-native
meshes. The selected mode determines each port name, for example
`main_left_inflow`, `branch_inflow`, and `main_right_outflow` in
`main_left_branch_inlets` mode. The OneFLOW Gmsh-to-CGNS adapter maps each named Physical Surface to its
corresponding CGNS boundary type. This preserves port identity for later
independent flow-rate or pressure settings. Wall and fluid-volume groups are
unchanged. Output is written under the user's OneFLOW mesh-generation
directory, with separate folders for all three modes.

This is a geometry/mesh and boundary-ingestion smoke-test facility. It does
not claim physical validation against the OECD/NEA–Vattenfall measurements.

## Geometry-source route organization

The OECD/NEA–Vattenfall geometry is kept separate from the canonical unequal-
radius `circular_duct` numerical comparison geometry. Its four routes have independent
entry points and workspaces under this directory:

- `occ_native/run_case.py`: direct OCC volume meshing.
- `occ_to_stl/run_case.py`: OCC surface export followed by generic STL volume meshing.
- `manual_stl/run_case.py`: temporary alias of the exact `occ_to_stl` route for this OECD/NEA–Vattenfall geometry only; it uses the same OCC surface export, parameters and generic STL volume mesher. This avoids introducing a second, approximate surface for this difficult benchmark. Other Manual STL cases are unchanged.
- `generic_planar_cut/run_case.py`: OCC source shell, blind-input three-plane cut at the OECD terminal planes, then shared region-aware STL volume meshing.

Each Mesh-to-CFD implementation workspace uses the language directory name
`python/` or `cpp/` beneath the operating-mode directory. The catalog keeps
stable implementation IDs for selection and reporting, while the explicit
`workspace_component` controls only the on-disk directory name.

The standalone native C++ geometry producer is exposed by the
`oecd-nea-vattenfall-tee` command in the prebuilt
`OneFLOW_Geometry_CLI`. Mesh-to-CFD Validation selects four
benchmark-specific C++ commands from the same executable:
`oecd-nea-vattenfall-occ-native-case`,
`oecd-nea-vattenfall-occ-to-stl-case`,
`oecd-nea-vattenfall-manual-stl-alias-case`, and
`oecd-nea-vattenfall-generic-planar-cut-case`. These commands load the
geometry dimensions from this benchmark file and orchestrate the existing
native C++ geometry producer, cutter, and volume-mesh pipeline directly. The
GUI does not invoke a Python runner or compile a case-specific executable for
these C++ choices. The Python and Hybrid selections continue to use their
existing runners. The compatibility Python entry points under the route-specific
`cpp/` workspaces also delegate to these same composite C++ route commands;
they do not separately launch geometry and volume-meshing subcommands. This
keeps direct CLI use and GUI use on the same route lifecycle and prevents
per-stage C++ evidence from being written into `results/`. The benchmark-specific Manual STL C++ command deliberately
delegates to the same C++ OCC-to-STL producer, matching the documented
temporary Manual STL alias; it is not an independent hand-built STL
implementation.

The OCC-to-STL C++ entry point uses the prebuilt native C++ geometry
CLI for both source-surface generation and volume meshing. Its
`mesh-stl-volume` operation reads the checksum-bound region manifest,
validates the closed shell, derives each named port's axis-aligned bounding
box from the port-patch STL, and reconstructs the whole shell with
`CreateTopology`, `ClassifySurfaces{40 * Pi / 180, 1, 1, 180 * Pi / 180}`
and `CreateGeometry`. It recovers `inflow` and `outflow` groups from those
measured patch bounds rather than reusing entity tags invalidated by
classification. It applies the reference mesh-size controls, disables
curvature/point/boundary-extension sizing, uses 2-D Algorithm 6 and 3-D HXT
Algorithm 10, then delegates execution, MSH parsing, Physical Group checks,
TETRA_4 topology and analytic containment to `NativeVolumeMeshPipeline`.
The C++ manifest comparison uses the same 1e-10 coordinate tolerance as the
Python converter. The Manual STL C++ entry point is intentionally an alias of
that same C++ OCC-to-STL route for this benchmark only. The Generic Planar Cut
C++ entry point generates its source OCC shell with the same native C++ CLI
and performs one blind-input `cut-three` operation with the native C++
STL surface cutter. The CLI submits all three terminal planes in one canonical
multi-plane cut request to the same shared native C++ cutting implementation
used for other plane counts. The number and coordinates of planes are request
data; two-plane, three-plane and larger requests do not select separate
geometry algorithms. The final wall, aggregate CFD regions and three named
port patches are assembled natively; no Python surface-cut or patch-assembly
algorithm is invoked. Its cut-inset factor is exposed identically to Python
(default 0.5; zero for exact end-face tests). The C++ OCC-to-STL and Manual
STL aliases use the native classified STL pipeline. Generic Planar Cut also
uses the native classified STL volume-meshing pipeline after its native
multi-plane cut and independent surface validation; it no longer waits for a
separate volume-meshing integration. All four C++ route commands are composed
by one shared native route orchestrator. Their differences are the selected
stage sequence and parameters, not separate case-specific implementations.

The runtime event directory is created under each route's external case
workspace. The shared C++ orchestrator records a route-level lifecycle and
per-stage JSONL evidence. OCC Native records source geometry production and
native OCC volume meshing. OCC-to-STL records source geometry production and
native STL volume meshing. The OECD Manual STL command is an explicit alias of
OCC-to-STL and must be reported as such, not as an independent STL algorithm.
Generic Planar Cut records source production, the common native multi-plane
cut, cut-surface export, blind-input surface validation, independent shell
inspection, and native STL volume meshing. These records describe actual CORE
work; the Python GUI/launcher layer does not change the implementation
language classification. A CPP classification requires valid C++ CORE events
for all expected stages. It is not by itself evidence that the downstream
Gmsh-to-CGNS, CGNS-to-OneFLOW, or CFD stages have passed.



## Generic Planar Cut Python route

`generic_planar_cut/run_case.py` follows the
circular-comparison T-junction's geometry-neutral three-plane workflow while
retaining the OECD/NEA–Vattenfall dimensions from `benchmark.json`:

1. Build an OCC BooleanUnion source shell with the benchmark diameters and
   the original benchmark terminal coordinates (no artificial terminal
   extension).
2. Export the source shell as STL with the existing OECD port identities.
3. Invoke `grid.stl_import.cut_surface_cli` with three blind-input planes.
   By default the case places them half a local pipe diameter inside the
   source terminals: x = -1.150 m, x = +1.150 m and z = +0.643 m. The
   `--cut-inset-diameter-factor 0` option restores exact terminal-plane cuts
   for deliberate end-face tests. The cutter does not read the source geometry
   sidecar or region manifest.
4. Reconstruct the complete closed cut STL as one shell using
   `CreateTopology`, `ClassifySurfaces{3e-4, 1, 1, 1e-3}` and
   `CreateGeometry`. The classification angles are in radians. Recover the
   inlet/outlet Physical Groups from the cutter's named planar port patches
   using their measured STL bounds; do not reuse entity tags that classification
   may split or replace.
5. Generate the volume with Gmsh HXT (`Mesh.Algorithm3D = 10`) and the
   active coarse target of 0.060 m. Independently check each
   tetrahedron's vertices, edge midpoints and centroid against the Boolean
   union of the actual 0.14 m main bore and 0.10 m branch bore, with a
   documented 1 micrometre geometric tolerance. A non-empty TETRA_4 section
   or populated Physical Groups alone is not sufficient. A containment
   violation is deterministic for the generated MSH and fails immediately;
   it is not retried with the same mesh-generation command.
6. Validate non-empty `wall`, `inflow`, `outflow` and
   `fluid_domain` Physical Groups, boundary triangles and TETRA_4 elements.

The source-terminal extension is removed by the cutter and is not a change to
the benchmark geometry. All geometric lengths and mesh sizes are in metres.
The route has an independent workspace and report; it does not reuse another
route's STL or mesh. This route is a mesh-pipeline smoke test, not a physical
validation of the OECD/NEA–Vattenfall experiment.


## Independent source and volume mesh sizes

The OCC-to-STL and Generic Planar Cut validation routes use two independent
length scales (metres):

- `source_surface_mesh_size`: target surface size when OCC generates the
  source STL. It controls how much geometric detail is captured before STL
  reconstruction.
- `volume_mesh_size`: target size used by the later STL surface
  reconstruction and tetrahedral volume mesher.

The source surface can therefore be finer than the requested volume mesh.
These settings are independent inputs, not a requirement that the resulting
triangles or tetrahedra have exactly those edge lengths. The Manual STL route
does not intrinsically require an OCC source size; the OECD/NEA–Vattenfall
Manual STL entry remains a documented, case-specific temporary OCC-to-STL
alias.
