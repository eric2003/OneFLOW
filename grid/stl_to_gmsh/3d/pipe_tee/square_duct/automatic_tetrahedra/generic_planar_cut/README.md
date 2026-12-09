# Square-duct T-junction Generic Planar Cut

This Python reference route validates the geometry-agnostic multi-plane STL
cutting service on the square-duct T-junction.

## Pipeline

1. Generate the coarse OCC source surface using the square-duct reference
   geometry and selected operating mode.
2. Export the source boundary to STL without additional triangle subdivision.
3. Run grid.stl_import.cut_surface_cli with three explicit terminal planes:
   main_left, main_right, and branch.
4. Reuse the three source caps because each cutting plane coincides with an
   existing complete terminal face. The cutter receives only the STL and plane
   request; it does not read analytic geometry metadata or the source region
   manifest.
5. Generate a TETRA_4 volume mesh from the cut result and validate wall, inflow,
   outflow, and fluid_domain Physical Groups.
6. Verify the exact square-tee boundary envelope and analytic face areas.

## Reference parameters

- Source surface mesh size: 0.75 m
- Volume mesh size: 0.75 m
- Cut tolerance: derived from source bounds, edge-length distribution, local triangle altitudes, and binary-STL float32 coordinate precision
- Terminal extension: 0 m
- Cap policy: reuse complete coplanar source terminal faces
- MSH output: Gmsh 4.1

The three supported operating modes match the other square-duct routes.
Generated files are written only under the requested case directory.
