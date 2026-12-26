# Implementation status

Case: `pipe_y_junction/crawford_2005`

| Route | Python | Hybrid | CPP |
|---|---|---|---|
| `occ_native` | Scaffold | Scaffold | Scaffold |
| `occ_to_stl` | Scaffold | Scaffold | Scaffold |
| `manual_stl` | Scaffold | Scaffold | Scaffold |
| `generic_planar_cut` | Scaffold | Scaffold | Scaffold |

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

## Completion requirements

- [ ] Independent Python CORE for all four routes.
- [ ] Hybrid implementations where Python and C++ both perform substantive
      CORE work; a Python launcher alone does not qualify.
- [ ] Independent Native C++ CORE for all four routes.
- [ ] Preserve `inlet`, `outlet_1`, `outlet_2` as distinct regions.
- [ ] MSH 4.1 Physical Groups and TETRA_4 validation.
- [ ] Stage-level event evidence, including failure/interruption.
- [ ] Catalog-driven tests; no duplicate hardcoded route lists.
- [ ] Digitized experimental pressure data with figure/table provenance.
- [ ] CGNS handoff validation for the three-port boundary contract.

Register a route in the Case Catalog only when its selected implementation is
runnable and covered by tests. Do not add placeholder scripts or fake PASS
states.
