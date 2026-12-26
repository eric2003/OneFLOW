# occ_native — Python

**Status: implemented and verified on Linux and Windows; registered in the OneFLOW GUI Case Catalog.**

The Python CORE is in `geometry/python/y_junction_occ.py` and this route's
`python/run_case.py`. It reads the case-owned `benchmark.json`, builds the
three-cylinder OpenCASCADE BooleanUnion, invokes Gmsh for tetrahedral volume
meshes, and validates MSH 4.1 Physical Groups and TRI_3/TETRA_4 elements.

Geometric ports remain `leg_1`, `leg_2`, and `leg_3`. Dividing and
combining configurations use the benchmark's role-dependent 50D/70D extents.
The GUI invokes this runner once and generates both configurations in the
selected external workspace. Direct CLI calls may still select one flow with
`--flow-configuration dividing` or `combining`.

Generated files and event evidence are written to the caller-supplied workspace
outside the source tree. Stage events are written below `events/` with Python
CORE identity and START/END status, including failures.

Example:

```powershell
python grid/stl_to_gmsh/3d/pipe_y_junction/crawford_2005/automatic_tetrahedra/occ_native/python/run_case.py --case-directory "$env:USERPROFILE/.oneflow/mesh-validation/y-junction/occ-native" --gmsh gmsh
```

This acceptance covers geometry construction, MSH 4.1 structure, named
Physical Groups and non-empty surface/volume elements. It does not claim
tetrahedron quality acceptance, CGNS handoff, or CFD physical validation.
