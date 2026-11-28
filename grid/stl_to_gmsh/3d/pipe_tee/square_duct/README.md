# Square-duct T-junction comparison reference

The square-duct T-junction is the established reference geometry for comparing
three independent geometry-generation routes. It is paired with the
same-envelope `circular_duct` comparison geometry; it is not derived from or
dimensioned after the OECD/NEA–Vattenfall experimental benchmark.

## Geometry

- Main duct: 4.0 m long, 1.0 × 1.0 m cross-section, axis +X.
- Branch: 1.0 × 1.0 m cross-section, extending 2.0 m above the main duct, axis +Z.
- Stable ports: `main_left`, `main_right`, and `branch`.
- Initial target volume mesh size: 0.75 m.

## Geometry-source routes

All three routes are implemented and form the reference set:

- `manual_stl`: construct a closed, explicitly faceted STL surface from
  deterministic coordinates and shared triangle connectivity, then generate
  the TETRA_4 volume mesh with the generic STL mesher.
- `occ_native`: construct the square fluid volume with OpenCASCADE and mesh
  that volume directly.
- `occ_to_stl`: construct the same OCC volume, export its boundary to STL,
  re-import the STL, and generate tetrahedra with the generic STL mesher.

The three routes must preserve the same geometry envelope, port identities,
operating modes, and volume-mesh target. Their source provenance remains
distinct and must never be inferred from the final STL appearance.

## Operating modes

- `main_left_branch_inlets`: main-left and branch are inlets; main-right is outlet.
- `main_inlets`: both main ends are inlets; branch is outlet.
- `branch_inlet`: branch is inlet; both main ends are outlets.

## Validation scope

The initial 0.75 m TETRA_4 mesh is deliberately coarse. It supports topology,
boundary mapping, CGNS handoff, OneFLOW ingestion, and bounded CFD smoke tests.
A two-step OneFLOW run is not physical validation. Mesh-quality acceptance and
physical accuracy remain separate future tasks.
