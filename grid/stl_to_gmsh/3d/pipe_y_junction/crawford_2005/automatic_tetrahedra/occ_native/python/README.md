# occ_native — Python

**Status: implemented as an independent Python route; execution and CI verification pending.**
This route is not yet registered as runnable in the Case Catalog.

The Python CORE is in `geometry/python/y_junction_occ.py` and this route's
`python/run_case.py`. It reads the case-owned `benchmark.json`, builds the
three-cylinder OpenCASCADE BooleanUnion, invokes Gmsh for a tetrahedral volume
mesh, and validates MSH 4.1 Physical Groups and TRI_3/TETRA_4 elements.

Geometric ports remain `leg_1`, `leg_2`, and `leg_3`. The 60-degree angle
is the included angle between legs 1 and 2; leg 3 lies on the opposite
bisector. Dividing and combining configurations change only the role-dependent
50D/70D leg extents and CFD mapping, not the geometric port identities.

Generated files and event evidence must be written to a caller-supplied
workspace outside the source tree. Stage events are written below `events/`
with Python CORE identity and START/END status, including failures.

Example:

```powershell
python grid/stl_to_gmsh/3d/pipe_y_junction/crawford_2005/automatic_tetrahedra/occ_native/python/run_case.py --case-directory "$env:USERPROFILE/.oneflow/mesh-validation/y-junction/occ-native" --gmsh gmsh --flow-configuration dividing
```

Do not add this route to the GUI/catalog until the focused tests and a real
Gmsh run have verified the generated geometry, all three end caps, the closed
fluid volume, and the MSH 4.1 mesh.
