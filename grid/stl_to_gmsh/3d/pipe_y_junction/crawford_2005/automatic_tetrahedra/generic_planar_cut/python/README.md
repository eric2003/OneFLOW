# Crawford (2005) Y-Junction — Generic Planar Cut / Python

This route separates source geometry construction from geometry-neutral STL cutting:

1. Build the benchmark-defined source fluid surface and export a closed STL.
2. Pass only that STL and a versioned three-plane request to the shared
   `grid.stl_import.cut_surface_cli` cutter.
3. Independently validate the closed cut shell and exact wall/port subregion
   partition.
4. Generate and inspect an MSH 4.1 tetrahedral volume mesh.

The cutter receives no OCC model, source-region manifest, or analytic geometry
metadata. Geometric port identities (`leg_1`, `leg_2`, `leg_3`) remain
stable; the selected `dividing` or `combining` benchmark configuration maps
each port to its CFD inflow/outflow role.

Run outside the source tree, using an installed Gmsh executable:

```console
python grid/stl_to_gmsh/3d/pipe_y_junction/crawford_2005/automatic_tetrahedra/generic_planar_cut/python/run_case.py --case-directory <external-workspace> --flow-configuration dividing
```

Use `--flow-configuration combining` for the inverse two-inlet/one-outlet
case. Source surface size and final volume mesh size are independent controls.

Status: implementation is registered as **Not Verified** until real Gmsh
execution validates both flow configurations and the required MSH 4.1
Physical Groups. Static contract tests do not substitute for runtime acceptance.
