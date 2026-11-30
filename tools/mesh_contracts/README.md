# Mesh contracts

This package defines tooling-side, format-neutral contracts for geometry and
mesh interchange. These contracts do not replace production C++ Mesh Core
types and do not claim that a file has been meshed or solved.

## Pipe Geometry Family

pipe_geometry.py defines version 1 of a reusable 3-D pipe geometry
description. It separates centerline, circular cross-section profile,
inlet/outlet frames, semantic boundary names, geometry/source routes,
optional surface operations, and the common stage order.

The S-bend and variable-diameter examples satisfy the same contract.
The straight variable-diameter example now has a production STL surface
generator registered by `grid/stl_to_gmsh/3d/pipe_bend/variable_diameter/stage.json`.
The Mesh Generation Workbench discovers that registration automatically and
offers **Straight Pipe (Variable Diameter) STL** in the STL-to-Gmsh geometry
preset. The generator writes a closed shell with separate wall, inflow and
outflow regions, checksum-bound manifests, and topology/volume checks. The
Gmsh-to-CFD stages remain progressive: the GUI marks the STL producer ready
and the downstream handoff/CGNS/OneFLOW/CFD stages must be validated before
they are described as complete.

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
