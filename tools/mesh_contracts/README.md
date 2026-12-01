# Mesh contracts

This package defines tooling-side, format-neutral contracts for geometry and
mesh interchange. These contracts do not replace production C++ Mesh Core
types and do not claim that a file has been meshed or solved.

## Pipe Geometry Family

pipe_geometry.py defines version 1 of a reusable 3-D pipe geometry
description. It separates centerline, circular cross-section profile,
inlet/outlet frames, semantic boundary names, geometry/source routes,
optional surface operations, and the common stage order.

The S-bend and variable-diameter examples satisfy the same contract. The
variable-diameter pipe has a registered STL generator and GUI preset. Its
Debug/Smoke defaults use 24 circumferential divisions and a coarse 0.40 m
Gmsh target size to keep topology, Physical Group, CGNS handoff and CFD smoke
checks fast. These are workflow-validation settings, not accuracy settings;
use a separately configured finer mesh for quantitative CFD studies. The
variable-diameter profile remains data in the shared pipe contract rather than
a separate pipeline implementation.

Geometry/source routes are occ_native, occ_to_stl, and manual_stl. They
describe how the surface geometry originates. generic_circular_cut is an
optional surface operation, not a geometry source or a peer route. Keeping
these concepts separate allows any compatible source route to use the same
surface-preparation operation.

The validator checks schema/version, explicit units, supported centerline
parameters, positive radii, monotonic and length-covering straight-pipe profile
stations, valid port coordinates and non-zero port normals, unique inlet/outlet
roles, boundary names, route/operation identifiers and common stage ordering.
It does not construct geometry, infer port locations, normalize port normals,
prove closure, validate sweep-frame continuity, run Gmsh, convert CGNS or
execute OneFLOW. Those remain geometry/route adapters and independently
verified pipeline stages.

Run focused tests from the repository root:

    python -m unittest tools.mesh_contracts.test_pipe_geometry -v

## MeshSnapshot contract

See snapshot.py and test_snapshot.py for the mesh interchange manifest.
