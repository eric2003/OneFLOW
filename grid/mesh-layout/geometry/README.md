# Mesh Layout Geometry Definitions

This directory is owned by the Mesh Layout workflow. It is intentionally
separate from the STL-to-Gmsh geometry asset catalog at
`grid/stl/geometry/`.

## Parameter sets

`parameter_sets/flat_plate/` contains extracted geometry-only reference
parameters for the laminar and turbulent flat-plate domains. Each document
records domain bounds, plate segment dimensions, units and source-case
provenance. These files are not currently consumed by the runtime; the
case-local `flat_plate.json` files remain the authoritative execution
configuration.

Mesh topology remains with each Mesh Layout Case: block decomposition,
interfaces, boundary labels, point counts and spacing distributions do not
belong in these geometry parameter sets.

No separate Mesh Layout asset catalog is introduced. A future shared geometry
identity registry should be considered only when a concrete geometry is
demonstrably reused across independent workflows.
