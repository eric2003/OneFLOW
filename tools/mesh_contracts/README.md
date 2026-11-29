# Mesh contracts

This package defines tooling-side, format-neutral contracts for geometry and
mesh interchange. These contracts do not replace production C++ Mesh Core
types and do not claim that a file has been meshed or solved.

## Pipe Geometry Family

pipe_geometry.py defines version 1 of a reusable 3-D pipe geometry
description. It separates centerline, circular cross-section profile,
inlet/outlet frames, semantic boundary names, available geometry-to-mesh
routes, and the common stage order.

The S-bend and variable-diameter examples satisfy the same contract. The
variable-diameter example is declarative, not yet a production geometry
generator. It is the second-geometry architecture test: changing section
radius along the station is data in the same contract, not a new pipeline.

Stable route identifiers are occ_native, occ_to_stl, manual_stl, and
generic_circular_cut. The first two describe construction/provenance; Manual
STL describes an external source; Generic Circular Cut is an optional
surface-preparation operation. These are capabilities, not case-specific
script names.

The validator checks schema/version, explicit units, centerline and section
descriptors, positive radii, monotonic profile stations, non-zero port vectors,
unique inlet/outlet roles, boundary names, route identifiers and common stage
ordering. It does not construct geometry, infer port locations, normalize
port normals, prove closure, validate sweep-frame continuity, run Gmsh,
convert CGNS or execute OneFLOW. Those remain geometry/route adapters and
independently verified pipeline stages.

Run focused tests from the repository root:

    python -m unittest tools.mesh_contracts.test_pipe_geometry -v

## MeshSnapshot contract

See snapshot.py and test_snapshot.py for the mesh interchange manifest.
