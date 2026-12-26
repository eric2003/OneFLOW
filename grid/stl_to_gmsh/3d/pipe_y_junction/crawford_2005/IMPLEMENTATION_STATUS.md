# Implementation status

Case: `pipe_y_junction/crawford_2005`

| Route | Python | Hybrid | CPP |
|---|---|---|---|
| `occ_native` | Implemented, unverified | Scaffold | Scaffold |
| `occ_to_stl` | Scaffold | Scaffold | Scaffold |
| `manual_stl` | Scaffold | Scaffold | Scaffold |
| `generic_planar_cut` | Scaffold | Scaffold | Scaffold |

The Python `occ_native` slice now has an independent benchmark-driven OCC
geometry model, an external-workspace runner, MSH 4.1 Physical Group and
element validation, and stage-level Python CORE events. It is not yet
registered as runnable in the Case Catalog. No real Gmsh execution or CI pass
is claimed until the focused tests and exact-commit workflows complete.

Scaffold means the directory and route contract exist. It does not mean a
runner, geometry CORE, volume mesher or validation evidence exists.

## Computational domain baseline

Crawford (2005), Chapter 4, Section 4.6, specifies 50D for upstream junction
legs and 70D for downstream junction legs. With D = 25.4 mm, these are
1270 mm and 1778 mm respectively. The assignment is flow-configuration
specific: dividing flow uses leg 3 as upstream and legs 1/2 as downstream;
combining flow uses legs 1/2 as upstream and leg 3 as downstream. These are
CFD domain lengths, not the experimental rig's 100D/120D straight-pipe lengths.
The values and source provenance are recorded in `automatic_tetrahedra/benchmark.json`.

## Geometry and boundary naming

The geometric core uses stable port identities `leg_1`, `leg_2`, and
`leg_3`. The included 60-degree angle is between legs 1 and 2, which are
symmetric about the leg-3 axis. Dividing/combining flow roles are separate
benchmark mappings; CFD adapters will map those identities to inlet/outlet
semantics without changing the geometry model.

## Completion requirements

- [x] Independent Python OCC-native geometry and MSH 4.1 route implementation.
- [ ] Real Gmsh run verifies one connected volume, three end caps, Physical Groups,
      and non-empty TETRA_4/TRI_3 elements.
- [ ] Independent Python CORE for the other three routes.
- [ ] Hybrid implementations where Python and C++ both perform substantive
      CORE work; a Python launcher alone does not qualify.
- [ ] Independent Native C++ CORE for all four routes.
- [ ] Shared CFD boundary adapter for dividing/combining port-role mappings.
- [ ] Stage-level event evidence and failure/interruption tests for every route.
- [ ] Catalog-driven tests and Case Catalog registration after runnable acceptance.
- [ ] Digitized experimental pressure data with figure/table provenance.
- [ ] CGNS handoff validation for the three-port boundary contract.
