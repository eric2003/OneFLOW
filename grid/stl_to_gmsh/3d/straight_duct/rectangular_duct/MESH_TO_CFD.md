# Straight rectangular duct

Baseline geometry: length 4.0 m, width 1.0 m, height 0.8 m, constant rectangular section. Four independent routes are registered: OCC Native, OCC → STL, Manual STL, and Generic Planar Cut. Every route offers Python Reference and Native C++ implementations through the Case Catalog.

`stage.json` is the shared parameter contract for both languages. It also
owns the Generic Planar Cut inlet/outlet offset fractions, so the cut planes
move consistently when the duct length changes. The C++ implementation uses
the unified `OneFLOWGeometry` CLI and the shared sweep and planar-cut kernels;
the Python runner remains responsible for the common Gmsh, conversion, and
CFD smoke workflow. The implementation choice changes the geometry producer
only, not the downstream validation stages.

Gmsh MSH 4.1 ASCII is the preferred intermediate and final mesh format. OCC → STL writes the OCC surface mesh as MSH 4.1 and exports named Physical Surface TRI_3 patches to STL. The shared surface reader also accepts legacy MSH 2.x ASCII files; binary MSH files and higher-order surface elements are outside this export reader's current scope.

All routes require the same named Physical Groups and produce separate MSH4 evidence. The stage registry exposes the geometry preset in Mesh Generation.
