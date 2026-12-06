# Circular-duct T-junction comparison geometry

This is a same-scale numerical comparison counterpart to
[`square_duct`](../square_duct/README.md). It is deliberately separate from
[`oecd_nea_vattenfall`](../oecd_nea_vattenfall/automatic_tetrahedra/README.md),
which retains the published experimental benchmark dimensions.

## Geometry contract

- Main duct: 4.0 m long, diameter 1.0 m, axis +X, x=-2.0 to +2.0 m.
- Branch duct: diameter 1.0 m, axis +Z.
- Branch starts at z=0.0 m inside the main duct, overlaps it by 0.5 m, and ends at z=+2.5 m.
- Branch extension above the main duct's upper surface: 2.0 m.
- Stable ports: `main_left`, `main_right`, and `branch`.
- Initial TETRA_4 target volume mesh size: **0.75 m**, matching the square
  reference.

The main and branch bores are a Boolean union. The branch end plane at z=2.5 m
matches the square reference's upper extent. The comparison changes cross-
section shape while retaining the same outer envelope and port positions.

## Four peer geometry-source routes

- `occ_native`: Gmsh/OpenCASCADE constructs and directly meshes the union of
  the two circular cylinders; MSH retains mode-specific port Physical Groups.
- `occ_to_stl`: the same OCC construction exports a closed, named-port STL
  surface, which is re-imported through the shared region-aware STL volume mesher.
- `manual_stl`: an independent parametric surface generator constructs the
  exposed portions of both exact cylinders. It evaluates the analytic
  intersection curves x=+/-z, y=+/-sqrt(R^2-z^2), shares their vertices between
  both cylindrical patches, and triangulates the three exact terminal caps.
  The surface maximum edge length is 0.06 m; the route caps the volume-mesh
  target at 0.5 m (or the smaller user-requested value).
- `generic_planar_cut`: a separate Gmsh/OpenCASCADE BooleanUnion source shell is
  meshed at a uniform surface target (capped at 0.25 m), with curvature-driven
  sizing disabled to avoid a dense junction patch beside coarse straight runs.
  The shell is extended by 0.12 m beyond each terminal, exported without extra
  triangle subdivision, and passed as blind STL input to the geometry-agnostic
  multi-plane cutter. Three planes reconstruct the ports at the exact nominal
  x=±2.0 m and z=2.5 m locations. The cutter does not read geometry manifests
  or analytic geometry metadata.

The Manual STL surface maximum edge length (0.06 m) is intentionally
independent of the requested volume mesh target. The Generic Planar Cut route uses
an OCC-generated, uniformly sized source shell instead; this source sizing is
recorded in the cut report. Both STL routes then use the shared
`reparametrize` volume-mesh pipeline. Source-surface sizing does not override
the caller-specified volume mesh target.

## Operating modes

All routes use the shared modes:

- `main_left_branch_inlets`
- `main_inlets`
- `branch_inlet`

All STL-reimport routes use the same `reparametrize` region-aware surface
remeshing policy and preserve three named port subregions in the checksum-bound
region manifest. Their MSH uses aggregate `wall`, `inflow`, and `outflow`
Physical Groups. OCC Native remains CAD-native and retains mode-specific port
Physical Groups directly in MSH. All four routes emit the same route-validation
report schema and require non-empty boundary and TETRA_4 volume elements.

## Current scope

This is a debugging and method-comparison geometry, not a physical experiment.
First compare topology, port groups, mesh counts, degenerate surface elements,
TETRA_4 quality diagnostics, CGNS conversion, and OneFLOW ingestion at coarse
resolution. Only after all four routes pass should medium/fine mesh refinement
be introduced. A bounded CFD smoke test does not establish physical accuracy.
