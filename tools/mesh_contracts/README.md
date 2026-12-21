# Mesh contracts

See [GEOMETRY_ARCHITECTURE.md](GEOMETRY_ARCHITECTURE.md) for the current implementation boundary and deferred extension points, including multi-segment composition and topology-changing transitions.

This package defines tooling-side, format-neutral contracts for geometry and
mesh interchange. These contracts do not replace production C++ Mesh Core
types and do not claim that a file has been meshed or solved.

## Pipe Geometry Family

`pipe_geometry.py` defines the shared version 1 pipe-geometry contract.
Centerlines and cross-sections are independent: supported centerlines include
straight segments, planar circular arcs and polylines; supported sections
include circular and rectangular profiles. The lower-level swept-surface
kernel also accepts ordered simple polygon boundaries, including concave
profiles. A section's frame origin is a placement reference only: it is not
assumed to be the area centroid, vertex average, or even a point inside the
section. Geometry adapters must preserve that distinction when converting
legacy centered-radius/width-height inputs. A piecewise profile is stationed
by cumulative centerline arc length, not by a global coordinate or an
assumption that the pipe is straight.

Circular profiles retain the existing `station_radius_pairs` representation
for compatibility. Rectangular profiles use
`station_width_height_pairs`, with rows
`[arc_length, width, height]`. Constant rectangular profiles use
`width` and `height`. Positive dimensions, strictly increasing stations,
and full centerline-length coverage are validated. Parametric centerlines
whose length is not analytically available defer profile extent validation to
their geometry adapter.

The S-bend and variable-diameter examples remain valid under the same
contract. `pipe_c_bend_rectangular_diffuser.json` adds a 90-degree C-bend
with a 2:1 linear width expansion and fixed height. For general polygon sections, cap triangulation is boundary-based rather than
center-fan-based. Self-intersecting boundaries are rejected. Multiple boundary
rings and holes require an explicit ring-aware profile representation and are
not yet supported by the current single-perimeter sweep API; they must not be
flattened into a fake single loop. The contract describes
geometry and workflow intent; it does not itself construct geometry, infer
port locations, prove surface closure, validate transported frame continuity,
run Gmsh, convert CGNS or execute OneFLOW.

Base geometry-construction methods are `occ_native`, `occ_to_stl`, and
`manual_stl`. `generic_planar_cut` is implemented by a reusable, blind-input
surface operation. A case may expose it as a peer geometry-to-mesh route only
when it owns an independent source shell, route workspace, runner and report;
the cutter itself remains geometry-agnostic and does not become the source
geometry's provenance.

Run focused tests from the repository root:

    python -m unittest tools.mesh_contracts.test_pipe_geometry -v

## MeshSnapshot contract

See `snapshot.py` and `test_snapshot.py` for the mesh interchange manifest.
