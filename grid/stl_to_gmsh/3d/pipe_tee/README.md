# Pipe Tee Mesh Benchmark

This benchmark separates cross-section shape from geometry provenance. Every
registered Case declares the same identity fields:

- `benchmark_family`: `pipe_tee`
- `geometry_variant`: `square_duct` or `circular_duct`
- `geometry_source`: `occ_native`, `occ_to_stl`, or `manual_stl`
- `volume_mesh_method`: `automatic_tetrahedra`

## Geometry-source routes

| Source | Circular duct | Square duct | Contract |
| --- | --- | --- | --- |
| `occ_native` | Implemented | Planned | Construct and mesh the OCC fluid volume directly; no STL re-import. |
| `occ_to_stl` | Implemented | Planned | Construct with OCC, export the boundary as STL, re-import it, then generate tetrahedra through the generic STL mesher. |
| `manual_stl` | Not yet registered as an independent route | Implemented | Use a hand-authored STL surface; no OCC geometry construction. |

The square-duct reference geometry is a deterministic, hand-faceted surface.
Its current registered Case is `stl_to_gmsh_pipe_tee_square_duct`. A previous
`*_smoke` alias duplicated the same producer and geometry and has been removed:
CFD smoke is a lifecycle stage of a geometry Case, not a second geometry identity.

The circular-duct implementation provides the reference architecture for adding
the two missing square-duct OCC routes. The routes must be real, independently
executed producers; an OCC route must not be simulated by relabeling the manual
STL output.

## Shared geometry and operating-mode contract

Both cross-section variants represent a connected internal-flow volume with two
ends on the straight main duct and one perpendicular branch. Stable port
identities are `main_left`, `main_right`, and `branch`.

- `main_left_branch_inlets`: the left main port and branch are inlets; the right main port is the outlet.
- `main_inlets`: both main-duct ends are inlets; the branch is the outlet.
- `branch_inlet`: the branch is the inlet; both main-duct ends are outlets.

For OCC-native meshes, mode-specific port Physical Groups are retained directly
in MSH. For STL-reimport routes, MSH uses aggregate `wall`, `inflow`, and
`outflow` groups; the three stable port identities remain in the checksum-bound
region manifest. These are distinct artifact contracts.

## Validation workspace

Mesh-to-CFD output is stored outside the source tree under
`%USERPROFILE%/.oneflow/mesh-validation/pipe_tee/`, partitioned by:

`geometry_variant / geometry_source / volume_mesh_method / operating_mode`.

The Case ID remains in the run report as metadata; it is not duplicated as a
workspace directory level.

Each Case owns a separate leaf directory. The report records geometry identity,
operating mode, mesh evidence, CGNS conversion, OneFLOW ingestion, and the
bounded CFD smoke-test result.

A two-step CFD smoke test checks execution and data handoff only. It does not
claim mesh-quality acceptance or physical CFD accuracy.
