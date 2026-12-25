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
