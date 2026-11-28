# Square-duct T-junction

A planar, hand-faceted counterpart to the circular OECD/NEA–Vattenfall T-junction.
The main duct is 4 m long with a 1 m × 1 m cross-section; the branch extends 2 m
from the top of the main duct and has the same cross-section. The three stable
ports are `main_left`, `main_right`, and `branch`.

## Geometry source

The currently implemented route is `manual_stl`: a deterministic STL surface
built from explicit coordinates and triangle connectivity. It uses no OCC
Boolean operation and checks closed-shell edge incidence and positive signed
volume. Gmsh imports this STL and creates an automatic TETRA_4 volume mesh.

The matching `occ_native` and `occ_to_stl` routes are not yet implemented.
They are intended to mirror the circular-duct benchmark:

- `occ_native`: construct the same square fluid volume with OpenCASCADE and mesh
  that volume directly.
- `occ_to_stl`: construct the same OCC volume, export its boundary to STL,
  re-import the STL, and generate tetrahedra using the generic STL mesher.

Do not treat a manually generated STL as an OCC export. The route identity must
describe the actual geometry-production path.

## Operating modes and scope

- `main_inlets`: both main ends are inlets; the branch is the outlet.
- `branch_inlet`: the branch is the inlet; both main ends are outlets.
- `benchmark`: one main end and the branch are inlets; the other main end is
  the outlet.

The initial Gmsh target is deliberately coarse and uses TETRA_4. A two-step
OneFLOW run is a smoke test only, not physical validation.
