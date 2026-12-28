# manual_stl — python

Temporary Manual STL alias for the Crawford (2005) 60-degree Y-junction.

Implementation language: `python`.

Status: implementation delegates to the validated OCC-to-STL exporter; the
Manual STL route's dividing and combining runtime acceptance is pending.

The route intentionally reuses the exact OCC-derived closed STL and named port
patches produced by the shared Y-junction OCC-to-STL pipeline. It does not
maintain an independent Cartesian/voxel source-shell generator. The exported
STL is then imported by the same region-aware Gmsh volume-mesh workflow, with
the same surface topology preservation and mesh-quality contract.

Stable geometric port identities are `leg_1`, `leg_2`, and `leg_3`.
Flow roles remain separate: dividing uses leg 3 as inflow and legs 1/2 as
outflow; combining uses legs 1/2 as inflow and leg 3 as outflow.

Run outside the source tree:

```bash
python grid/stl_to_gmsh/3d/pipe_y_junction/crawford_2005/automatic_tetrahedra/manual_stl/python/run_case.py --case-directory <workspace> --flow-configuration dividing
python grid/stl_to_gmsh/3d/pipe_y_junction/crawford_2005/automatic_tetrahedra/manual_stl/python/run_case.py --case-directory <workspace> --flow-configuration combining
```

The alias writes route-specific geometry, STL, MSH, report, and implementation
events into the supplied external workspace. It preserves the required
`wall`, `fluid_domain`, and three role-qualified port Physical Groups.

The legacy `--source-grid-mm` argument remains accepted for command-line
compatibility but is ignored: source-surface resolution is controlled by the
shared OCC-to-STL route's `--volume-mesh-mm` setting.
