# Circular-duct T-junction

This comparison Case uses the canonical two-cylinder geometry shared by OCC
Native and OCC-to-STL. All dimensions and mesh sizes are in millimetres.

## Geometry contract

- Main duct: radius 10 mm, diameter 20 mm, length 60 mm, axis +X, from
  x=-30 mm to x=+30 mm.
- Branch duct: radius 8 mm, diameter 16 mm, axis +Z, from z=0 mm to z=40 mm.
- The branch exposed length above the main cylinder is 30 mm.
- The three terminal ports are `main_left`, `main_right`, and `branch`.
- Operating modes preserve each port as a distinct named subregion.

## Comparison routes

- `occ_native`: construct the Boolean-unioned OCC fluid volume and generate
  the surface and TETRA_4 volume mesh directly from that solid.
- `occ_to_stl`: construct the same OCC fluid volume, export its named surface
  patches to STL, then reimport and remesh the exported surface before volume
  meshing.
  The OCC MSH2 parser, uniform surface subdivision and closed-shell orientation
  validator remain Circular-Duct-specific. Once the three geometric port groups
  are converted to coordinates, the route calls
  `grid/stl_to_gmsh/pipe_tee_surface_regions.py` for the closed STL, aggregate
  `wall`/`inflow`/`outflow` files, named port STL files and checksum-bound
  `region_manifest.json`. The Circular-Duct `.geometry.json` remains owned by
  its geometry producer and records the OCC dimensions, MSH2 hash and
  refinement level.
- `manual_stl`: independently triangulate the unequal-radius analytic
  cylinder surfaces with a shared intersection loop. The coarse combined
  source is allowed to have unmatched shell edges; its wall-only STL must
  independently pass the one-component / three-closed-port-loop manifold
  contract. Gmsh classifies that wall with
  `forReparametrization=True`, creates parametrizable patches and remeshes
  it. The original three named port caps are reattached only after remeshing.
  The resulting complete shell must then pass the strict closed-shell audit
  before volume meshing.
- `generic_planar_cut`: use a geometry-neutral three-plane cutter on an
  independent closed source shell; the cutter itself does not consume analytic
  geometry metadata.

## Manual STL surface controls

- Source wall maximum edge length: 1.5 mm.
- Gmsh parametrizable-patch wall remesh target: 0.75 mm.
- Tetrahedral volume-mesh size: selected Case mesh size, capped at 3 mm.
- Gmsh surface classification angle: 40 degrees.
- Gmsh curve angle: 180 degrees.

The dedicated wall remesher records patch count, triangle quality, edge-length
statistics, analytic wall deviation, intersection-curve nodes and the three
open port loops. It also measures the source and remeshed wall STL with the
same edge-length and triangle-quality statistics reader. The edge-length
coefficient of variation (CV) is reported before and after remeshing; it is a
diagnostic of size uniformity, not a mesh-density target or a pass/fail limit.
A lower CV means a narrower edge-length distribution, while the requested
target edge length controls the overall density. After the original port caps
are reattached, the combined shell must have zero boundary edges, zero
non-manifold edges, no duplicate triangles, exactly one connected face
component and Euler characteristic 2. The final volume-mesh conversion uses
the preserve policy so it does not reparameterize this wall a second time.

The wall target remains 0.75 mm and the volume mesh remains deliberately
coarser at 1.5--3.0 mm for this algorithm-validation case. The volume mesh is
intended to prove robust tetrahedralization, not to resolve the flow physics
or establish mesh independence.

## Interpretation

All four routes now use the same canonical geometry, port identities and CFD
operating modes. They differ only in how the wall surface is constructed and
meshed: direct CAD-volume meshing, OCC-derived STL remeshing, or independent
analytic STL generation followed by forced parametrizable-patch remeshing.
Compare surface triangle counts together with edge-length and quality
statistics; do not treat the input surface discretizations as identical.

The Mesh-to-CFD solver run is a bounded software smoke test, not a claim of
validated T-junction flow accuracy or mesh independence.


## Circular-duct route status

For `T-Junction: Circular Duct`, the GUI keeps the `Manual STL` route name as a
future implementation slot, but its current implementation is a temporary alias
of `OCC → STL`: both use the same OCC surface export, region-aware STL
remeshing, and volume-mesh pipeline. An independent hand-generated STL is
intentionally deferred.

`Generic Planar Cut` starts from the equivalent OCC-exported STL source (the
same source method currently used by the temporary Manual STL alias), applies
the generic three-plane STL cutter, and then uses the shared STL volume-mesh
processing path. This is a deliberate temporary simplification, not a claim
that an independent Manual STL generator is already available.


## OCC Native C++ provider

The OCC Native route has a native C++ geometry CLI command,
`OneFLOW_Geometry_CLI circular-tee-occ-native`. It writes an inspectable
OpenCASCADE `.geo` input using the same canonical dimensions and operating-mode
port identities as the Python reference, then invokes Gmsh directly for the
MSH 4.1 tetrahedral volume mesh. The Python entry under
`automatic_tetrahedra/occ_native/run_cpp_case.py` is only a workflow adapter:
it locates the prebuilt CLI, launches it, and validates the resulting physical
groups and TRI_3/TETRA_4 elements. It does not generate the geometry.

The Case Catalog exposes Python and Native C++ as separate implementations.
OCC → STL, Manual STL and Generic Planar Cut remain Python-only until their
respective native providers are implemented and verified.
