# Straight rectangular duct

Baseline geometry: length 4.0 m, width 1.0 m, height 0.8 m, constant rectangular section. Four independent routes are registered: OCC Native, OCC → STL, Manual STL, and Generic Planar Cut. Each route exposes both Python Reference and Native C++ implementations in Mesh-to-CFD Validation. The implementation selector is catalog-driven; the GUI does not contain a rectangular-duct-specific language switch.

## Shared geometry contract

`stage.json` is the single source of truth for the geometric parameters
(`length`, `width`, `height`, `axial_divisions`), units, and the
inlet/outlet cut-plane offset fractions. The Python reference generator and
the unified `OneFLOWGeometry` CLI both read this same stage contract. A
parameter change therefore does not require editing parallel Python defaults
and C++ defaults.

The typed C++ `BuildRectangularDuctSurface` Builder delegates triangulation
to the shared `BuildStlSweptSurface` kernel. It validates the closed shell,
outward orientation, and analytic volume before writing the STL and
checksum-bound `wall`, `inflow`, and `outflow` region files. The same
prebuilt `OneFLOWGeometry` executable also emits the inspectable OCC GEO
description and invokes the shared C++ planar cutter; no case-specific
executable or per-run compilation is introduced.

## Geometry routes

- **OCC Native**: build the OCC solid from the stage contract and mesh the volume directly
- **OCC → STL**: mesh the OCC boundary, export named Physical Surface TRI_3 patches, then use the shared STL volume mesher
- **Manual STL**: build a rectangular swept shell with the C++ or Python sweep implementation. The Native C++ implementation passes its named-region STL and checksum-bound manifest to the shared `mesh-stl-volume` pipeline; Python Reference and Hybrid retain the Python STL mesher.
- **Generic Planar Cut**: independently generate the source shell, cut it using the configured end-offset fractions and common plane-cut algorithm, then use the shared region-aware volume mesher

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
