# Straight rectangular duct

Baseline geometry: length 4.0 m, width 1.0 m, height 0.8 m, constant rectangular section. Four independent routes are registered: OCC Native, OCC → STL, Manual STL, and Generic Planar Cut. The Generic Planar Cut route is recorded as its own `geometry_source` in the Case catalog and validation workspace, matching the diffuser route. Its input surface is still the independently generated Manual STL; that implementation detail belongs in `geometry_provenance`, not as an extra directory level. The operating mode (currently `inlet_outlet`) remains the final workspace component.

Gmsh MSH 4.1 ASCII is the preferred intermediate and final mesh format. OCC → STL writes the OCC surface mesh as MSH 4.1 and exports named Physical Surface TRI_3 patches to STL. The shared surface reader also accepts legacy MSH 2.x ASCII files; binary MSH files and higher-order surface elements are outside this export reader's current scope.

All routes require the same named Physical Groups and produce separate MSH4 evidence. The stage registry exposes the geometry preset in Mesh Generation.

## Explicit planar STL wall patches

The Manual STL and Generic Planar Cut inputs retain one aggregate `wall`
Physical Group, but the wall region is also partitioned into four independent
coplanar STL subregions: `wall_y_min`, `wall_y_max`, `wall_z_min`, and
`wall_z_max`. The inlet and outlet remain separate end patches. The four
wall subregions are checksum-bound children of `wall`; together their
orientation-independent triangle multiset must exactly reproduce the parent
wall STL. They do not create four different CFD boundary conditions.

The partition is derived from coplanarity and shared-edge connectivity, not
from STL triangle ordering. Each patch is checked against its expected
longitudinal plane and retained as an independent Gmsh discrete surface.
This first stage tests explicit STL decomposition while preserving the
original triangle coordinates. Gmsh feature-angle classification and automatic
surface reparameterization are a separate subsequent experiment; their
results must be compared against these four known planar patches rather than
silently replacing the explicit decomposition.
