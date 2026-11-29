# S-bend pipe: independent STL-to-Gmsh routes

This case is a constant-diameter planar S-bend with two equal-radius,
opposite-curvature arcs. The inlet and outlet centerline directions are
parallel. The geometry contract and default parameters are defined in
`stage.json` and `geometry/python/generate_s_bend.py`.

## Route A: generated named regions

The primary route generates the closed fluid-domain STL and the three named
surface patches directly:

- `wall`
- `inflow`
- `outflow`

The checksum-bound `region_manifest.json` identifies the patches. The shared
region-aware STL volume mesher reconstructs the Gmsh geometry and creates
Physical Groups `wall`, `inflow`, `outflow`, and `fluid_domain`.

This route preserves the full geometry definition, including the complete
straight inlet and outlet lengths.

## Route B: generic circular-port cutting

The independent comparison route deliberately treats the generated closed
STL as a blind triangle shell. It does not read the S-bend geometry manifest,
centerline, radius, or patch metadata.

The shared generic two-plane cutter trims the shell at two planes normal to
the parallel inlet/outlet directions, extracts one closed loop at each plane,
triangulates fresh end caps, and writes:

- `closed_surface.stl`
- `wall.stl`
- `inflow.stl`
- `outflow.stl`
- `region_manifest.json`
- `cut_report.json`

For the integration test, each cutting plane is placed one axial surface
station inside the original end cap. This avoids coincident source-cap
triangles and demonstrates that the generic cutter can discover new circular
port loops from the surface alone. Consequently, this comparison route has
slightly shorter straight sections than Route A; it is not a bitwise or
dimensionally identical duplicate of the primary route.

Both routes use the same Gmsh volume-meshing service and are required to
produce non-empty dimension-2 `wall`, `inflow`, and `outflow` groups plus
the dimension-3 `fluid_domain` group. The exterior triangle groups must form
an exact partition of the MSH boundary triangles.

## Verification boundary

The current Gmsh integration checks establish MSH 4.1 readability, non-empty
tetrahedral volume elements, and named Physical Groups. Tetrahedron quality
acceptance, CGNS conversion, OneFLOW ingestion, and CFD smoke execution are
separate downstream milestones. A successful Gmsh run does not claim those
stages are complete.
