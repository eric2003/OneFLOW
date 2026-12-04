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

The current registered implementation is the Python reference. The C++
implementation will use the shared `StlSurfaceCut` kernel and will be
registered only after its CLI and end-to-end mesh checks are in place.
