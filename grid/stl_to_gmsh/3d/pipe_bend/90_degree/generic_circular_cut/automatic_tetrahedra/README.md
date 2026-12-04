# 90-degree pipe bend — Generic Circular Cut

This route generates an independent closed source surface with 0.2 m of
sacrificial straight extension beyond the intended inlet and outlet planes.
The geometry-independent plane cutter then trims the source at the registered
port locations and creates new circular inlet/outlet caps. It does not read
the source geometry manifest or source region manifest.

The default cut planes are:

- Inlet: point `(-1.5, 0, 0)`, normal `(1, 0, 0)`, keep the positive side
- Outlet: point `(1.0, 2.5, 0)`, normal `(0, 1, 0)`, keep the negative side

The resulting `closed_surface.stl` and `region_manifest.json` are passed to
the shared region-aware Gmsh volume mesher. The route must preserve non-empty
`wall`, `inflow`, `outflow`, and `fluid_domain` groups.

The route exposes both the Python reference cutter and the native C++
`StlSurfaceCut` kernel through the shared `OneFLOWGeometry cut` command.
Both implementations use the same cut-plane contract and region-aware Gmsh
volume mesher; their output workspaces are isolated under `python/` and
`cpp/`.
