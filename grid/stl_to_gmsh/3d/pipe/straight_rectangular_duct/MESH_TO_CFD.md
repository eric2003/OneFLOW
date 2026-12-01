# Straight rectangular duct

Baseline geometry: length 4.0 m, width 1.0 m, height 0.8 m, constant rectangular section. Four independent routes are registered: OCC Native, OCC → STL, Manual STL, and Generic Circular Cut. The last is a blind-input surface operation applied to the independently generated Manual STL, not a separate geometry source.

Gmsh MSH 4.1 ASCII is the preferred intermediate and final mesh format. OCC → STL writes the OCC surface mesh as MSH 4.1 and exports named Physical Surface TRI_3 patches to STL. The shared surface reader also accepts legacy MSH 2.x ASCII files; binary MSH files and higher-order surface elements are outside this export reader's current scope.

All routes require the same named Physical Groups and produce separate MSH4 evidence. The stage registry exposes the geometry preset in Mesh Generation.
