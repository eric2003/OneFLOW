# Circular-duct T-junction

This comparison Case uses the canonical two-cylinder geometry shared by all
four routes. All dimensions and mesh sizes are in millimetres.

## Geometry contract

- Main duct: radius 10 mm, diameter 20 mm, length 60 mm, axis +X, from
  x=-30 mm to x=+30 mm.
- Branch duct: radius 8 mm, diameter 16 mm, axis +Z, from z=0 mm to z=40 mm.
- The branch exposed length above the main cylinder is 30 mm.
- The three terminal ports are `main_left`, `main_right`, and `branch`.
- Operating modes preserve each port as a distinct named subregion.

## Comparison routes

- `occ_native`: construct the Boolean-unioned OCC fluid volume and generate
  the surface and TETRA_4 volume mesh directly from that solid. The MSH4 mesh
  retains the mode-specific port Physical Groups.
- `occ_to_stl`: construct the same OCC fluid volume, export its named surface
  patches to STL through the public T-junction surface exporter, then reimport
  and remesh the exported surface with the shared region-aware
  `reparametrize` volume-meshing policy.
- `manual_stl`: currently a temporary alias of `occ_to_stl`. It uses the
  same OCC source, public surface exporter and region-aware volume mesher.
  The independent analytic unequal-radius Manual STL generator is deferred;
  the retained Case name is an implementation slot, not a claim that this
  independent route is complete.
- `generic_planar_cut`: start from the same closed OCC-to-STL source, treat it
  as blind input, and apply the geometry-neutral three-plane cutter at the
  exact terminal planes. The source geometry is not extended. Complete
  coplanar terminal caps are reused, and all three named port subregions are
  retained in the cut result.

The OCC MSH2 parser and orientation validation remain Circular-Duct-specific.
After the port triangles are converted to coordinates, the route delegates
closed STL serialization, aggregate `wall`/`inflow`/`outflow` patches,
named port STL files and the checksum-bound `region_manifest.json` to
`grid/stl_to_gmsh/pipe_tee_surface_export_contract.py`. The geometry sidecar
records the OCC dimensions, MSH2 hash and refinement level.

All STL-derived routes use the shared region-aware volume mesher with
`reparametrize`. The cutter reads only the source STL and its three plane
definitions; it does not read the source geometry sidecar or source region
manifest. Its output region manifest is generated from the cut surface itself.

## Native C++ implementations

The Case Catalog keeps Python, Hybrid and Native C++ selections separate. Generic Planar Cut is now the first circular-duct route launched directly from the GUI as one native C++ CLI command. The other STL-derived C++ slots still use their existing adapters and are not yet standalone GUI launch paths. The OCC Native route launches `circular-tee-occ-native-case` directly from
the GUI. The command writes the canonical OCC geometry, invokes Gmsh for the
MSH4 volume mesh, then parses the result in C++ and checks the mode-specific
Physical Groups and TETRA_4 elements.

The OCC→STL and temporary Manual STL alias now launch the native CLI command
`circular-tee-occ-stl-volume-case` directly from the GUI. Generic Planar Cut
uses a separate native CLI entry point, `circular-tee-generic-planar-cut-volume`, which
runs OCC source generation, native MSH-to-STL export, blind-input `cut-three`,
native STL region-manifest generation, native classified STL reconstruction,
Gmsh volume meshing and MSH validation in one C++ process. It does not invoke
Python route helpers or the Python surface exporter. The cutter reads only the
source STL and explicit plane parameters, not source geometry metadata or a
source region manifest.

The native geometry CLI also provides `export-tjunction-msh` to read a named MSH 4.1 (or compatibility MSH 2.2) surface directly in C++, map the `wall`, `main_left`, `main_right`, and `branch` physical groups, and write the public STL/region-manifest contract. This is a native C++ building block; it does not change the existing Python or hybrid route adapters.\n\nThe temporary Manual STL alias policy applies only to this unequal-radius
circular-duct comparison geometry. It does not change Manual STL behavior for
other T-junction geometries.

For a complete native C++ OCC-to-STL path, use `circular-tee-occ-stl-volume`. It generates the OCC source surface MSH 4.1, converts the named physical groups to the checksum-bound STL/region-manifest artifacts through the native exporter, then calls the native classified-STL volume-mesh pipeline and MSH validator. It is a separate C++ entry point and does not replace or alter the existing Python/hybrid workflow.

## Interpretation

All four routes use the same canonical geometry, port identities and CFD
operating modes. Their mesh-generation paths are separate evidence and are
selected independently in Mesh-to-CFD Validation. The CFD run is a bounded
software smoke test, not a claim of validated T-junction flow accuracy,
mesh independence or production mesh quality.
