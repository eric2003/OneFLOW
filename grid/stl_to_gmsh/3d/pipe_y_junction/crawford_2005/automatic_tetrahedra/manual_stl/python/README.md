# manual_stl — python

Independent source-STL generation for the Crawford (2005) 60-degree Y-junction.

Implementation language: `python`.

Status: implemented; real Gmsh acceptance and mesh-quality validation are pending.

The source shell is polygonized directly from the benchmark's three finite
cylindrical legs and the common intersection of the three full-bore junction
cylinders. It does not invoke OCC or reuse OCC-to-STL output. The current
Cartesian source grid defaults to 2.54 mm; it is a geometric approximation,
so source-grid sensitivity and mesh quality must be checked before treating
the route as benchmark-validated.

Stable geometric port identities are `leg_1`, `leg_2`, and `leg_3`.
Flow roles are applied separately: dividing uses leg 3 as inflow and legs 1/2
as outflow; combining uses legs 1/2 as inflow and leg 3 as outflow.

Run outside the source tree:

```bash
python grid/stl_to_gmsh/3d/pipe_y_junction/crawford_2005/automatic_tetrahedra/manual_stl/python/run_case.py --case-directory <workspace> --flow-configuration dividing
python grid/stl_to_gmsh/3d/pipe_y_junction/crawford_2005/automatic_tetrahedra/manual_stl/python/run_case.py --case-directory <workspace> --flow-configuration combining
```

The runner validates the closed source shell, creates a region manifest with
`wall` and independently addressable port subregions, invokes shared
region-aware volume meshing, and requires MSH 4.1 groups for `wall`,
`fluid_domain`, and all three role-qualified ports. Generated data and stage
events stay in the supplied external workspace.
