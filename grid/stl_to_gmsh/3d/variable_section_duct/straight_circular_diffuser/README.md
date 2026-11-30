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
| OCC → STL | Export the same OCC solid boundary to STL, then use the shared STL mesher | Not implemented |
| Manual STL | Independent swept triangulated shell, then shared STL mesher | Geometry generation implemented; volume route pending |
| Generic Planar Cut | Blind-input plane cutter operating on a closed surface | Not implemented |

OCC Native is implemented by
`occ_native/automatic_tetrahedra/run_case.py`. Its inspectable GEO file is
written to the case `input` directory; the MSH4 mesh and JSON validation
report are written to `results`. The runner requires non-empty
`wall`, `inflow`, `outflow` and `fluid_domain` Physical Groups, plus
boundary triangles and tetrahedra.

A successful route mesh is not yet a complete Mesh-to-CFD handoff. CGNS
conversion, OneFLOW ingestion and two-step CFD smoke remain separate
milestones and must be reported independently. The other three routes must
not be inferred to work from OCC Native success.
