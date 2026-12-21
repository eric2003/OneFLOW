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
5. Generate a TETRA_4 volume mesh from the cut result and validate wall, the
   three mode-specific port Physical Surface groups, and fluid_domain.
6. Verify the exact square-tee boundary envelope and analytic face areas.

## Reference parameters

- Source surface mesh size: 0.75 m
- Volume mesh size: 0.75 m
- Python reference cut tolerance: derived from source bounds, edge-length distribution, local triangle altitudes, and its STL coordinate representation
- Native C++ cut tolerance: half an ULP of binary STL float32 coordinates or the double-precision arithmetic bound based on the measured coordinate magnitude and bounding-box diagonal, whichever is larger; checked against the minimum source edge and triangle altitude
- Terminal extension: 0 m
- Cap policy: reuse complete coplanar source terminal faces
- MSH output: Gmsh 4.1

The three supported operating modes match the other square-duct routes.
Generated files are written only under the requested case directory.

## Physical port identity

The cut result keeps `main_left`, `main_right`, and `branch` as independent
subregions. The shared volume mesher promotes them to the mode-specific
Physical Surface names listed in the parent Square-duct T-junction README.
The aggregate parent regions `inflow` and `outflow` remain in the region
manifest only; they are not overlapping final Physical Surface groups.

The native C++ implementation performs the three-plane cut through the
Geometry CLI `cut-three --case square_duct` command. The native CLI supplies
the three case planes from the Square-duct geometry contract, reads only the
STL input, and derives its tolerance from the measured source geometry. It
rejects a tolerance that reaches one tenth of the smallest source edge or
triangle altitude. It does not import the Python reference runner or its
plane/tolerance functions.

After volume meshing, the native `validate-square-tee` command reads MSH 4.1
through the shared C++ Gmsh reader and checks the exact mode-specific Physical
Groups, TRI_3/TETRA_4 element types, analytic planar face coverage, face areas,
coordinate envelope and sharp corners. Python remains the orchestration layer
for CI; it does not parse or validate the native C++ MSH output.
