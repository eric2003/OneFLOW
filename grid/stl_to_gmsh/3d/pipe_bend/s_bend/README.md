# S-bend pipe: geometry stage

This is the first incremental stage of the constant-diameter S-bend benchmark.
It is intentionally not yet registered as an executable Mesh-to-CFD Case:
Gmsh, CGNS, OneFLOW, and CFD stages will be registered after their own
contracts and tests are implemented.

## Reference geometry

- Constant circular cross-section.
- Two equal circular arcs turning in opposite directions.
- Each arc turns 30 degrees; centerline radius / pipe diameter R/D = 5.
- Inlet and outlet straight sections are 3D by default.
- Inlet and outlet centerline tangents are parallel.
- Centerline offset is 2R(1-cos(30 degrees)) = 1.339745962... D.

The classical diffusing S-duct literature is a traceable source for the
double-arc centerline only. This benchmark deliberately keeps a constant
cross-section and does not reproduce the diffuser area ratio.

## Geometry-stage checks

The Python generator writes a closed fluid-domain STL, wall/inflow/outflow
patch STL files, a checksum-bound region manifest, and a geometry sidecar.

Automated checks cover connected components, boundary/non-manifold edges,
orientation consistency, degenerate triangles, positive enclosed volume,
analytic swept-volume comparison, parallel end tangents, expected offset,
region coverage, and provenance. The volume comparison uses a 3% tolerance
for the triangulated surface representation.

Topology and artifact-integrity failures fail this geometry stage. Other
engineering geometry concerns remain diagnosable and must not silently become
a gate for CGNS conversion or CFD smoke in later stages.

Run the focused test from the repository root:
python -m unittest grid.tests.python.stl_to_gmsh.test_s_bend_geometry
