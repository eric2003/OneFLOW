# 90-degree pipe bend — Generic Planar Cut

This route generates the closed source surface at the actual inlet and outlet
terminal faces. The former 0.2 m sacrificial extension is not required: the
generic cutter can cut at arbitrary configured locations and can reuse a
complete, correctly oriented source cap when a cutting plane coincides with
an existing terminal face.

The case owns its plane definitions in
`input/generic_planar_cut_planes.json`. The Python route passes that
configuration to the geometry-independent multi-plane cutter; the number of
planes is data, not a workflow-stage type. The current Pipe Bend definition
contains two planes:

- Inlet: point `(-1.5, 0, 0)`, normal `(1, 0, 0)`, keep the positive side
- Outlet: point `(1.0, 2.5, 0)`, normal `(0, 1, 0)`, keep the negative side

The shared route stages are:

- `source_stl_generation`
- `surface_cut`
- `volume_mesh_generation`

Each stage writes its own lifecycle evidence under `events/`. The stage name
does not encode the number of cutting planes. The cutter does not read the
source geometry manifest or source region manifest.

The resulting `closed_surface.stl` and `region_manifest.json` are passed to
the shared region-aware Gmsh volume mesher. The route must preserve non-empty
`wall`, `inflow`, `outflow`, and `fluid_domain` groups.

The Python route uses the shared multi-plane JSON interface. The native C++
STL cutting kernel already has a generic multi-plane request/API, but the Pipe
Bend native CLI route still uses its legacy two-port command. Exposing the
shared JSON request through that CLI is the remaining alignment task. Both
routes retain the same source geometry dimensions and output-region contract.
