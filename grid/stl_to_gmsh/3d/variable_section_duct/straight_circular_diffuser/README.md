# Straight circular diffuser

The default geometry is a straight circular diffuser aligned with the X axis:
inlet diameter 1.0, outlet diameter 2.0, inlet straight 2.0, expansion 4.0,
and outlet straight 2.0 (geometry units: metres by default). The expansion
uses a cosine radius law with zero slope at both ends.

## Geometry-generation milestone

`geometry/python/generate_diffuser.py` produces an independently generated,
closed Manual STL shell, named boundary patches and checksum-bound provenance.
It uses the shared variable-section sweep kernel.

## Independent meshing routes

| Route | Geometry source | Current scope |
|---|---|---|
| OCC Native | OpenCASCADE circular-section loft using Gmsh `ThruSections` | Direct MSH4 volume mesh and four Physical Group validation |
| OCC → STL | Export the same OCC solid boundary to named-region STL, then use the shared region-aware STL mesher | Implemented and Gmsh integration-tested |
| Manual STL | Independent cosine-profile swept triangulated shell, then shared region-aware STL mesher | Implemented and Gmsh integration-tested |
| Generic Planar Cut | Blind-input two-plane cutter operating on the independently generated closed Manual STL | Implemented; Gmsh integration pending |

Manual STL is generated directly from the analytic cosine radius profile by the reusable swept-surface kernel; it does not consume OCC geometry. Its route runner is `manual_stl/automatic_tetrahedra/run_case.py`.

OCC Native and OCC → STL use the same OpenCASCADE `ThruSections` geometry definition. OCC Native meshes the volume directly; OCC → STL first meshes the OCC boundary, exports the three named boundary patches and a checksum-bound region manifest, then invokes the generic region-aware STL mesher. The two routes therefore differ at the surface-mesh/STL handoff, not in their analytic geometry.

OCC Native is implemented by
`occ_native/automatic_tetrahedra/run_case.py`. Its inspectable GEO file is
written to the case `input` directory; the MSH4 mesh and JSON validation
report are written to `results`. The runner requires non-empty
`wall`, `inflow`, `outflow` and `fluid_domain` Physical Groups, plus
boundary triangles and tetrahedra.

A successful route mesh is not yet a complete Mesh-to-CFD handoff. CGNS
conversion, OneFLOW ingestion and two-step CFD smoke remain separate
milestones and must be reported independently. Generic Planar Cut is implemented by `generic_planar_cut/automatic_tetrahedra/run_case.py`. Its diffuser-specific adapter supplies two transverse plane definitions to the shared blind-input cutter; the cutter itself does not read the geometry manifest or diffuser formula. The planes are placed one terminal-section division inside each end to avoid cutting exactly on the pre-existing STL end caps.

The four route meshes remain separate evidence. CGNS conversion, OneFLOW ingestion and two-step CFD smoke are still pending for every route.

## Native C++ implementation

The C++ implementation is exposed through the existing `OneFLOW_Geometry_CLI`
target and uses the shared `PipeGeometryConstructors` and STL sweep kernel.
Its `variable-section-pipe` command implements the same cosine radius law,
station counts, straight-section lengths and analytic volume as
`geometry/python/generate_diffuser.py`. The C++ route runner generates the
surface with the prebuilt executable, compares its wall tessellation, analytic and signed volumes, and named boundary
groups with a temporary Python reference. The two sweep kernels triangulate
planar end caps differently (centroid fan versus polygon triangulation), so
their total triangle counts are expected to differ by four without changing
the represented geometry. It then uses the shared
region-aware Gmsh volume mesher. It does not compile geometry sources at run
time or create a case-specific executable.


## Native C++ route coverage

The prebuilt `OneFLOW_Geometry_CLI` now supports all four routes through one
shared runner:

- **OCC Native**: C++ writes an inspectable OpenCASCADE `.geo` model from the
  shared cosine-profile station contract; Gmsh directly generates MSH4.
- **OCC → STL**: the same C++ OCC model is surface-meshed as MSH 4.1, exported to
  named-region STL, then passed through the shared region-aware volume mesher.
- **Manual STL**: C++ writes the independently swept shell and provenance;
  the named-region STL then uses the shared native C++ `mesh-stl-volume`
  pipeline for volume generation and MSH validation. The C++/Python geometry
  parity check runs in regression tests outside the Native C++ route.
- **Generic Planar Cut**: C++ generates the untrimmed source shell and invokes
  the shared blind-input C++ plane cutter. The cutter receives only plane
  geometry and half-space choices, never the analytic geometry manifest.

Each route has a thin case-local C++ adapter and uses the same prebuilt CLI;
no route compiles geometry sources at runtime or creates a case-specific
executable. Every result is checked for non-empty wall, inflow, outflow and
fluid-domain Physical Groups, boundary triangles and tetrahedra. This is
mesh-pipeline evidence; CGNS conversion, OneFLOW ingestion and CFD smoke
remain separate milestones.
