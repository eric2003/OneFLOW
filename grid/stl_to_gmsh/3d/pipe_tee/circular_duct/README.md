# Circular-duct T-junction

This comparison Case represents the union of two perpendicular, equal-diameter
fluid bores. All dimensions are in metres.

## Geometry contract

- Main duct: diameter 1.0 m, length 4.0 m, axis +X, from x=-2.0 m to x=+2.0 m.
- Branch duct: diameter 1.0 m, axis +Z, from z=0 m to z=2.5 m.
- The exposed branch length above the main duct is 2.0 m.
- The three terminal ports are `main_left`, `main_right`, and `branch`.
- Operating modes preserve each port as a distinct named subregion.

## Comparison routes

- `occ_native`: construct the Boolean-unioned OCC fluid volume and generate
  the surface and TETRA_4 volume mesh directly from that solid.
- `occ_to_stl`: construct the same OCC fluid volume, export its named surface
  patches to STL, then reimport and remesh the exported surface before volume
  meshing.
- `manual_stl`: independently triangulate the analytic cylinder surfaces
  with shared intersection-curve nodes. Gmsh then classifies the wall-only STL
  with `forReparametrization=True`, creates parametrizable patches and
  remeshes the wall. The original three port caps are reattached and the
  resulting closed shell is audited before volume meshing.
- `generic_planar_cut`: use a geometry-neutral three-plane cutter on an
  independent closed source shell; the cutter itself does not consume analytic
  geometry metadata.

## Manual STL surface controls

- Source wall maximum edge length: 0.06 m.
- Gmsh parametrizable-patch wall remesh target: 0.03 m.
- Tetrahedral volume-mesh edge length: capped at 0.5 m.
- Gmsh surface classification angle: 40 degrees.
- Gmsh curve angle: 180 degrees.

The dedicated wall remesher records patch count, triangle quality, edge-length
statistics, analytic wall deviation, intersection-curve nodes and the three
open port loops. After the original port caps are reattached, the combined
shell must have zero boundary edges, zero non-manifold edges, no duplicate
triangles and exactly one connected face component.

## Interpretation

The routes share the same analytic dimensions, port identities and CFD
operating modes, but intentionally do not share the same surface construction
method. OCC Native tests direct CAD-volume meshing; OCC to STL tests an OCC-
derived discrete surface; Manual STL tests an independently generated and
explicitly reparameterized wall surface. Their surface-mesh counts should
therefore be compared together with edge-length and quality statistics, not
treated as if the input surfaces were identical.

The Mesh-to-CFD solver run is a bounded software smoke test, not a claim of
validated T-junction flow accuracy or mesh independence.
