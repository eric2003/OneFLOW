# Pipe Tee Mesh Benchmark

The pipe-tee suite separates cross-section shape, geometry provenance, and
validation scope. Every registered Case uses the same identity dimensions:

- `benchmark_family`: `pipe_tee`
- `geometry_variant`: `square_duct` or `circular_duct`
- `geometry_source`: `occ_native`, `occ_to_stl`, or `manual_stl`
- `volume_mesh_method`: `automatic_tetrahedra`

## Currently registered geometry routes

| Geometry variant | OCC Native | OCC → STL | Manual STL |
| --- | --- | --- | --- |
| Circular duct | Registered | Registered | Registered |
| Square duct | Registered | Registered | Registered |

Each route is a distinct producer. An OCC route constructs the fluid domain
with OpenCASCADE; OCC → STL exports that boundary and re-imports it through the
generic STL mesher; Manual STL constructs an independent faceted surface
without OCC geometry construction.

**Important scope distinction:** the currently registered circular-duct Cases
use the OECD/NEA–Vattenfall dimensions (main diameter 0.14 m, branch diameter
0.10 m, main half-length 1.22 m, branch cap at z=0.693 m). They are not yet
dimensionally comparable with the square-duct Cases. The OECD/NEA–Vattenfall
reference geometry and its experimental-validation roadmap must remain intact.

## Planned same-scale comparison geometry

A separate circular comparison geometry is to be added; it must not replace or
silently modify the OECD/NEA–Vattenfall benchmark. It will match the square-duct
reference's overall envelope and port layout:

| Parameter | Square reference | Circular comparison |
| --- | ---: | ---: |
| Main duct length | 4.0 m | 4.0 m |
| Main cross-section | 1.0 × 1.0 m | diameter 1.0 m |
| Branch extension above main duct | 2.0 m | 2.0 m |
| Branch cross-section | 1.0 × 1.0 m | diameter 1.0 m |
| Initial volume mesh size | 0.75 m | 0.75 m |

The circular branch centreline is +Z and its end cap is at z=2.5 m, matching
the square geometry's upper extent. The main duct axis is +X. Both geometries
retain the same three port identities: `main_left`, `main_right`, and
`branch`.

The comparison is intended to isolate the effect of cross-section shape and
geometry-generation route. It is a numerical method/debugging case, not an
experimental benchmark and not a substitute for the OECD/NEA–Vattenfall
geometry. Coarse meshes are used first to expose topology, boundary, and
handoff defects quickly; medium/fine refinement follows only after all routes
pass the same checks.

## Shared operating-mode contract

- `main_left_branch_inlets`: the left main port and branch are inlets; the right main port is the outlet.
- `main_inlets`: both main-duct ends are inlets; the branch is the outlet.
- `branch_inlet`: the branch is the inlet; both main-duct ends are outlets.

For OCC-native meshes, mode-specific port Physical Groups are retained directly
in MSH. For STL-reimport routes, MSH uses aggregate `wall`, `inflow`, and
`outflow` groups; the three stable port identities remain in the checksum-bound
region manifest.

## Validation workspace

Mesh-to-CFD output is stored outside the source tree under
`%USERPROFILE%/.oneflow/mesh-validation/pipe_tee/`, partitioned by:

`geometry_variant / geometry_source / volume_mesh_method / operating_mode`.

The Case ID remains in the run report as metadata; it is not duplicated as a
workspace directory level. Each Case owns a separate leaf directory. The report
records geometry identity, operating mode, mesh evidence, CGNS conversion,
OneFLOW ingestion, and the bounded CFD smoke-test result.

A two-step CFD smoke test checks execution and data handoff only. It does not
claim mesh-quality acceptance or physical CFD accuracy.
