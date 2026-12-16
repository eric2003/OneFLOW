# Square-duct T-junction comparison reference

The square-duct T-junction is the established reference geometry for comparing
four independent geometry-generation and surface-processing routes. It is paired with the canonical
unequal-radius `circular_duct` comparison geometry; the two families have
different physical scales and neither is derived from or dimensioned after the
OECD/NEA–Vattenfall experimental benchmark.

## Geometry

- Main duct: 4.0 m long, 1.0 × 1.0 m cross-section, axis +X.
- Branch: 1.0 × 1.0 m cross-section, extending 2.0 m above the main duct, axis +Z.
- Stable ports: `main_left`, `main_right`, and `branch`.
- Initial target volume mesh size: 0.75 m.

## Geometry-source routes

All four routes are implemented and form the reference set:

- `manual_stl`: construct a closed, explicitly faceted STL surface from
  deterministic coordinates and shared triangle connectivity, then generate
  the TETRA_4 volume mesh with the generic STL mesher.
- `occ_native`: construct the square fluid volume with OpenCASCADE and mesh
  that volume directly.
- `occ_to_stl`: construct the same OCC volume, export its boundary to STL,
  re-import the STL, and generate tetrahedra with the generic STL mesher.
  The native C++ route creates the OCC source geometry through the Geometry
  CLI, invokes Gmsh for the source surface mesh, then uses
  `square-tee-export` and the shared C++ STL/region exporter to write the
  closed STL, named port subregions, checksums and `region_manifest.json`.
  The Python reference route retains its independent MSH parser, subdivision,
  shell orientation and export implementation. Square-specific connected
  coplanar wall patches remain `wall_planar_*` annotations.
- `generic_planar_cut`: generate a coarse OCC source shell with the exact
  terminal faces, export it to STL, then invoke the geometry-agnostic
  multi-plane cutter using only the STL and three explicit terminal planes.
  Neither implementation reads analytic geometry metadata or the source
  region manifest during cutting; both reuse the three coplanar source caps
  and write a fresh wall/inflow/outflow region manifest before volume meshing.
  The native C++ CLI owns the Square case planes and derives its cut tolerance
  from binary STL float32 coordinate precision, global coordinate scale, shortest edge and minimum triangle altitude.

The four routes must preserve the same geometry envelope, port identities,
operating modes, and volume-mesh target. Their source provenance remains
distinct and must never be inferred from the final STL appearance.

## Operating modes

- `main_left_branch_inlets`: main-left and branch are inlets; main-right is outlet.
- `main_inlets`: both main ends are inlets; branch is outlet.
- `branch_inlet`: branch is inlet; both main ends are outlets.

## Physical Surface contract

The final MSH 4.1 boundary groups are independent of the route and retain all
three terminal identities. Every route must emit exactly `wall`, the three
mode-specific port groups below, and `fluid_domain`; it must not additionally
emit aggregate `inflow` or `outflow` groups when all three port subregions are
promoted.

| Operating mode | Main-left port | Main-right port | Branch port |
|---|---|---|---|
| `main_left_branch_inlets` | `main_left_inflow` | `main_right_outflow` | `branch_inflow` |
| `main_inlets` | `main_left_inflow` | `main_right_inflow` | `branch_outflow` |
| `branch_inlet` | `main_left_outflow` | `main_right_outflow` | `branch_inflow` |

The STL `region_manifest.json` may retain the parent regions `wall`,
`inflow`, and `outflow` for surface organization. Its three named port
subregions remain separate. The shared STL-to-Gmsh converter promotes those
subregions to individual Physical Surface groups; the parent regions are not
emitted as overlapping aggregate Physical Surface groups.

Both Python reference and native C++ implementations are registered for all
four routes. The native C++ CLI provides `square-tee-stl`,
`square-tee-occ-geo`, `square-tee-export`, `cut-three`, and
`validate-square-tee`. Python is used to orchestrate CI and launch external
Gmsh processes; STL generation/export, cutting, volume-mesh invocation,
Physical Group checks, MSH reading, and analytic boundary validation are
performed by native C++ components. The Python reference remains independent
and is not rewritten to call the C++ implementation.

## Validation scope

The initial 0.75 m TETRA_4 mesh is deliberately coarse. It supports topology,
boundary mapping, CGNS handoff, OneFLOW ingestion, and bounded CFD smoke tests.
A two-step OneFLOW run is not physical validation. Mesh-quality acceptance and
physical accuracy remain separate future tasks.

## Boundary geometry contract

The boundary geometry is invariant across all four routes. Only the boundary
triangulation and interior tetrahedral connectivity may differ.

The generated MSH boundary is checked against the analytic square-tee model:
all boundary triangles must lie on the expected axis-aligned planar faces, each
face family must recover its analytic area, and the complete boundary must
retain the exact coordinate envelope:

- X: [-2.0, 2.0] m
- Y: [-0.5, 0.5] m
- Z: [-0.5, 2.5] m

The analytic boundary area is 26.0 m2. The per-face checks additionally ensure
that the two broad side faces each cover 6.0 m2, the main-duct end caps each
cover 1.0 m2, the branch end cap covers 1.0 m2, and the remaining wall faces
cover their expected areas.

This contract does not require the four routes to use identical boundary
nodes or triangles. It does require exact planar coverage, including the
sharp corners and the full port cross-sections. A route that rounds, clips,
shrinks, or otherwise changes a corner fails even if Gmsh creates a valid
volume mesh and all Physical Groups are present. The native C++ route performs
the MSH 4.1 read, exact Physical Group inventory,
TRI_3/TETRA_4 element checks, analytic face classification, per-face area
checks, coordinate-envelope checks and sharp-corner checks in the
`validate-square-tee` CLI command. The Python reference retains its own
validator. Both write the route evidence beside the generated MSH file as
`.geometry-validation.json`.

The native C++ cut tolerance includes half an ULP of binary STL float32 coordinates plus a double-precision arithmetic bound based on the measured coordinate magnitude and bounding-box diagonal, without a unit-scale floor; it is rejected if it reaches one tenth of the smallest protected edge or triangle altitude. The native C++ validator uses a separate scale-relative coordinate tolerance based on
the measured boundary extent. The Python reference's 1e-8 m comparison
tolerance is not a permitted geometric simplification or a CFD accuracy
target.
