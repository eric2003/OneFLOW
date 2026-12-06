# Circular-duct T-junction

This case uses the canonical two-cylinder definition from `t_junction.geo`.
It is independent of the former same-scale square-duct comparison geometry.

## Geometry contract

All dimensions are in **mm**:

- Main cylinder: radius 10, length 60, axis +X, from x=-30 to x=+30.
- Branch cylinder: radius 8, axis +Z, from z=0 to z=40.
- The cylinders overlap and are combined into one fluid volume using
  OpenCASCADE `BooleanUnion`.
- The three terminal ports are `main_left`, `main_right`, and `branch`.

## Initial mesh settings

- Minimum characteristic length: 1.5 mm.
- Maximum characteristic length: 3.0 mm.
- Curvature sizing: 12 points per circle.
- Surface algorithm: Gmsh algorithm 6 (Frontal-Delaunay).
- Volume algorithm: Gmsh algorithm 10 (HXT).
- Mesh optimization and Netgen optimization enabled.

## Implemented routes in this phase

- `occ_native`: construct the Boolean-unioned OCC fluid volume, generate its
  surface mesh and TETRA_4 volume mesh directly.
- `occ_to_stl`: construct the same OCC fluid volume, generate and export its
  initial surface STL, re-import that STL, rebuild/reparametrize the discrete
  surface, remesh it with the 1.5--3.0 mm size range, and generate TETRA_4.

The OCC-to-STL route must genuinely read the exported STL as its volume-mesh
input. The original OCC geometry is not used for the subsequent remeshing or
volume generation.

## Scope

This phase validates only OCC Native and OCC-to-STL. Manual STL and Generic
Planar Cut are not part of this new geometry definition yet; their earlier
same-scale comparison parameters must not be treated as parameters of this case.
