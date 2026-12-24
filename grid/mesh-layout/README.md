# Mesh Layout Cases

Mesh layout cases are organized by spatial dimension:

- `2d/` contains planar layouts and flat-plate templates.
- `3d/` contains volumetric layouts.

Case names describe the specific geometry or topology being demonstrated.
For two-block cases, the name identifies the shared entity and the interface
discretization. For example, `two_blocks_shared_edge_endpoints_only` is the
two-cell baseline; `two_blocks_shared_edge_one_interior_node` adds exactly
one node inside the shared edge.

Keep each example focused on one new condition. Do not combine unrelated
boundary-condition, mesh-quality, conversion, or solver demonstrations into
a foundational layout case. Add a new case when a new topology or discretization
condition needs its own test evidence.


## Geometry and topology ownership

A Mesh Layout Case owns its computational-domain geometry and its mesh
topology. Case-local parameter files describe the domain dimensions; layout
definitions describe block decomposition, shared interfaces, boundary labels,
point counts and spacing distributions.

Mesh Layout does not reference the STL-to-Gmsh geometry asset catalog at
`grid/stl/geometry/catalog.json`. Mesh Layout Cases must not declare
`geometry_asset_ids` from that catalog. Similar coordinates do not by
themselves establish a shared geometry identity.

The extracted flat-plate geometry parameter sets under
`geometry/parameter_sets/flat_plate/` preserve geometry-only bounds and
plate dimensions with their source-case provenance. They are reference
metadata, not runtime inputs: the existing case-local `flat_plate.json`
files remain authoritative for execution. These parameter sets deliberately
exclude mesh distributions, point counts, block topology and boundary labels.
