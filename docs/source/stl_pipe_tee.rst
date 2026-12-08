OECD/NEA–Vattenfall T-junction Case
====================================

This Case reproduces the three-dimensional fluid-domain geometry and published
operating point of the OECD/NEA–Vattenfall T-junction benchmark.

Benchmark definition
--------------------

The test section uses a 140 mm main-pipe inner diameter and a 100 mm branch
inner diameter. The main straight-pipe extensions beyond the junction block are each 1070 mm.
Figure A2 gives 1220 mm from the junction midpoint to each main pipe end
(1070 mm straight-pipe length plus the 150 mm centreline-to-extension
reference shown in that drawing). Table A1 separately records the Plexiglas
block as 220 x 285 x 325 mm. The branch straight-pipe
extension above the block is 470 mm; the block top is 223 mm above the main
centreline, giving 693 mm from the centreline to the branch inlet. The baseline
fluid domain is the Boolean union of the cylindrical bores. The intersection
edge was described as slightly rounded, with a radius below 0.2 mm that was
not measured. The baseline therefore uses a sharp intersection and does not
invent a fillet.

The benchmark operating point is 9.0 L/s at 19 °C in the main inlet and 6.0 L/s
at 36 °C in the branch inlet. The temperature difference is 17 K. The
benchmark report specifies de-ionized tap water and points to the 1967 ASME
Steam Tables for properties, with thermal-expansion data from Incropera and
DeWitt.

Geometry, parameters and equations
----------------------------------

The machine-readable source of truth is
`grid/stl_to_gmsh/3d/pipe_tee/oecd_nea_vattenfall/automatic_tetrahedra/benchmark.json`.
It records dimensions, operating conditions, derived bulk velocities and
Reynolds-number estimates (using linearly interpolated Table A2 properties),
water/Plexiglas properties, measurement locations, uncertainties, formulas and
the future CFD-domain requirements.

The principal relations are

.. math::

   A = \frac{\pi D^2}{4}, \qquad
   U_b = \frac{Q}{A}, \qquad
   Re_D = \frac{\rho U_b D}{\mu}

and

.. math::

   T^* = \frac{T-T_{cold}}{T_{hot}-T_{cold}}.

The main inlet profile is fully developed and measured at x=-3D. The branch
profile is developing and measured 3.1 branch diameters upstream of the
junction. The report notes that the supplied inlet profiles came from an
earlier test with a different main/branch flow-rate ratio; this provenance is
retained in the benchmark data contract.

Reference measurements
----------------------

The report documents upstream LDV profiles at -3D_main and -3.1D_branch,
downstream LDV stations at 2.6D and 6.6D, downstream PIV velocity measurements
at 1.6D, 2.6D, 3.6D and 4.6D, and wall thermocouple measurements from 2D to 20D
downstream. The PIV measurements are isothermal; thermocouple data characterize
the thermal mixing case. The report also defines a curve-comparison metric
based on the mean absolute difference between computed and measured values.

Experimental data ownership
---------------------------

The original experimental data are owned by Vattenfall Research and
Development AB. The report states that tabular files were distributed to
benchmark participants. OneFLOW records their existence and provenance but
does not redistribute those files until source files and permission are
confirmed.

Current OneFLOW scope
---------------------

The Python reference and C++17 geometry driver use Gmsh/OpenCASCADE to create
one fluid-domain BooleanUnion from the perpendicular main and branch bores.
The source surface mesh keeps `wall`, `main_inflow`, `branch_inflow` and
`outflow` distinct, and the geometry exporter preserves checksum-bound STL
patches as portable surface evidence. The final MSH4 tetrahedral mesh is
generated directly from the same OpenCASCADE geometry script, not rebuilt from
the STL patches. This preserves both inlet Physical Groups and avoids a second
discrete-surface topology reconstruction. The shared MSH4 inspector checks
every tetrahedron vertex, edge midpoint and centroid against the analytic
union of the two cylindrical bores, in addition to checking boundary
connectivity and Physical Groups. A checksum-bound `*.geometry-validation.json`
report is written beside the final MSH4. Mesh Project creation, replacement and
import preserve the T-junction Case identity and inlet subregions. The Case is
registered in the existing Case Catalog and Mesh-to-CFD Validation workflow.

The current CFD stage is a bounded two-step smoke test only. The generated mesh is the local test section: its inlet caps are at the pipe ends, not at the benchmark LDV measurement planes, and its outlet does not reach the 20D thermocouple station. The future CFD-domain crop/extension requirements are explicitly recorded in benchmark.json. It does not establish
mesh convergence, physical accuracy, thermal mixing fidelity, turbulence
statistics or agreement with the benchmark. Future physical validation must
record fluid properties, inlet profiles, turbulence and thermal models, wall
treatment, mesh refinement, time step, averaging duration and data uncertainty.

References
----------

* B. L. Smith, J. H. Mahaffy and K. Angele, *Report of the OECD/NEA-Vattenfall
  T-Junction Benchmark exercise*, NEA/CSNI/R(2011)5 (2011).
  https://www.oecd-nea.org/upload/docs/application/pdf/2021-03/csni-r2011-5.pdf
* B. L. Smith, J. H. Mahaffy and K. Angele, “A CFD benchmarking exercise based
  on flow mixing in a T-junction,” *Nuclear Engineering and Design*, 264,
  80–88 (2013). DOI: 10.1016/j.nucengdes.2013.02.030.


Square-duct T-junction benchmark
--------------------------------

The ``square_duct`` family complements the circular OECD/NEA–Vattenfall
case. Its common dimensions are a 4 m x 1 m x 1 m main duct and a 1 m x 1 m
branch extension of 2 m beyond the main-duct wall. The same fluid domain is
available through three distinct geometry-source routes: a hand-faceted
planar STL, an OpenCASCADE BooleanUnion meshed directly, and the same OCC
surface exported to STL before generic surface-based volume meshing. The OCC
routes Boolean-union overlapping box primitives into one connected fluid
volume; the manual route remains an independently authored planar-facet
surface and is not represented as an OCC export.

The default operating mode assigns the left main port and branch as inlets,
with the right main port as outlet. The alternative ``main_inlets`` mode assigns
both main ports as inlets and the branch as outlet. The region manifest retains all three ports as separately named
subregions. The first volume mesh target is deliberately coarse (0.75 m) and
uses TETRA_4 elements. The registered CFD validation is a two-step smoke test
only; physical accuracy is not claimed.

Mesh Generation workbench
-------------------------

The ``T-Junction (3-Port Internal Flow)`` page exposes geometry provenance as
a separate selector from the operating mode:

* ``Circular duct / OCC Native`` — circular OCC Boolean geometry,
  meshed directly.
* ``Circular duct / OCC → STL`` — the same circular OCC geometry exported to
  STL and passed through the generic STL volume mesher.
* ``Circular duct / Manual STL`` — an independently generated analytic
  circular-bore surface, sampled on a Cartesian grid and triangulated with
  marching tetrahedra. This is an explicitly faceted approximation, not an
  OCC export or exact CAD representation.
* ``Square duct / OCC Native`` — overlapping OCC box primitives are
  Boolean-unioned and meshed directly as one connected volume.
* ``Square duct / OCC → STL`` — the square OCC surface is exported with
  checksum-bound wall, inlet/outlet and port subregions, then passed through
  the generic STL volume mesher.
* ``Square duct / Manual STL`` — the independently hand-authored planar-facet
  reference STL, passed through the generic STL volume mesher.

The geometry variant and geometry source are separate selectors. Only
registered combinations are offered. The circular manual-STL route is a
separate, faceted geometry implementation and must not be interpreted as an
exact reconstruction of the OCC surface. The page previews the command,
output directory and all three port assignments. The OECD/NEA circular route
also exposes ``Generic Planar Cut`` as a peer route: it starts from the
unextended Manual STL, clips the closed shell with three blind-input planes,
and reconstructs the volume mesh from the resulting named wall and port
surfaces. Binary STL coordinates are float32; the current experiment uses a
case-specific 1e-7 m plane-classification tolerance to account for endpoint
coordinate quantization at the 1.22 m main-pipe terminals. This value is not a
global vertex-welding tolerance or a universal cutting default. The cutting
planes remain at the exact benchmark coordinates: the tolerance does not
extend the pipes or shift the ports. The generic cutter's separate vertex
identity, intersection-consistency and mesh-quality principles are documented
in :doc:`stl_generic_surface_cutting`.
The three operating modes are ``main_left_branch_inlets``, ``main_inlets``
and ``branch_inlet``; they are not geometry-source labels. After mesh
generation, ``Mesh-to-CFD Validation...`` opens validation for the selected
catalog Case and mode. Its output is directed to the canonical
``pipe_tee/<geometry_variant>/<geometry_source>/automatic_tetrahedra/<mode>``
workspace under the user's OneFLOW mesh-validation directory.

The UI uses a coarse 0.75 m target for the square-duct routes and 0.03 m
for the circular-duct routes as starting volume-mesh controls. The circular
manual-STL generator also uses an explicitly recorded Cartesian surface step. These are
mesh-generation defaults, not mesh-convergence or physical-accuracy settings.


Cross-over investigation and reusable lessons
----------------------------------------------

The Circular comparison geometry and OECD/NEA geometry are also used as a
controlled cross-over pair to isolate generation-strategy defects. Their
physical dimensions are deliberately different and must remain unchanged.
Only the surface-generation/export strategy is exchanged in the first
experiment; the STL-to-volume reconstruction stage is held constant.

The required 2 x 2 matrix is:

* Circular geometry with Circular surface strategy (baseline).
* Circular geometry with OECD/NEA surface strategy (cross-over).
* OECD/NEA geometry with Circular surface strategy (cross-over).
* OECD/NEA geometry with OECD/NEA surface strategy (baseline).

Each run must preserve intermediate GEO, surface MSH, STL, region manifest
and final volume MSH artifacts, together with hashes, tool versions, stage
reports and geometry-aware checks. A zero Gmsh exit code or a non-empty
tetrahedron set is not sufficient evidence that the tetrahedra occupy the
intended fluid domain.

Initial source inspection found that the Circular OCC-to-STL path limits its
surface-mesh size separately from the volume-mesh size and subdivides the
exported surface triangles twice before orientation and closed-shell checks.
The OECD/NEA path uses its own geometry-aware surface exporter, with port,
area, radius and internal-wall checks, but does not use that subdivision
step. Both paths call the shared generic STL volume mesher. These are observed
implementation differences, not a proven root cause.

The experiment design, current source observations, interpretation guide and
completion criteria are recorded in
:file:`../reports/pipe_tee_cross_over_investigation.md`. The memo must be
updated with measured results and evidence before any root-cause statement is
promoted to a confirmed lesson.
