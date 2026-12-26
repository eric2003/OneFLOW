# Implementation status

Case: `pipe_y_junction/crawford_2005`

| Route | Python | Hybrid | CPP |
|---|---|---|---|
| `occ_native` | Implemented, Linux Gmsh verified, GUI registered | Scaffold | Scaffold |
| `occ_to_stl` | Scaffold | Scaffold | Scaffold |
| `manual_stl` | Scaffold | Scaffold | Scaffold |
| `generic_planar_cut` | Scaffold | Scaffold | Scaffold |

The Python `occ_native` slice has an independent benchmark-driven OCC
geometry model, an external-workspace runner, MSH 4.1 Physical Group and
element validation, and stage-level Python CORE events. A single GUI run
generates both dividing and combining configurations. Linux and Windows
Gmsh 4.15.2 integration logs verified both flow configurations; the GUI
catalog entry is `stl_to_gmsh_pipe_y_junction_crawford_2005_occ_native`.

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
benchmark mappings. The generated MSH uses semantic Physical Groups:
``wall``, ``inflow``, and ``outflow``. Dividing assigns leg 3 to
``inflow`` and legs 1/2 to ``outflow``; combining reverses those roles.
The stable leg-to-role mapping is retained in the generated geometry report.
The Gmsh-to-CGNS converter therefore writes standard ``BCWall``,
``BCInflow``, and ``BCOutflow`` types instead of treating the named legs
as unknown ``UserDefined`` boundaries.

## Completion requirements

- [x] Independent Python OCC-native geometry and MSH 4.1 route implementation.
- [x] Real Linux and Windows Gmsh runs verify dividing/combining meshes, expected
      Physical Groups, and non-empty TETRA_4/TRI_3 elements.
- [x] Catalog registration for the verified Python OCC Native route.
- [ ] Independent Python CORE for `occ_to_stl`, `manual_stl`, and
      `generic_planar_cut`.
- [ ] Hybrid implementations where Python and C++ both perform substantive
      CORE work; a Python launcher alone does not qualify.
- [ ] Independent Native C++ CORE for all four routes.
- [x] Flow-dependent semantic boundary groups for dividing/combining, with
      standard CGNS BCWall/BCInflow/BCOutflow conversion.
- [ ] Stage-level event evidence and failure/interruption tests for every route.
- [ ] Mesh-quality acceptance, CGNS handoff, and CFD physical validation.
- [ ] Digitized experimental pressure data with figure/table provenance.
