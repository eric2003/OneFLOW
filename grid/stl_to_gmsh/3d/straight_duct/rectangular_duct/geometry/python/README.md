# Straight rectangular duct geometry reference

The Python reference generator reads `generator.parameters` and `generator.units`
from the Case's `stage.json`; it does not maintain a second set of geometric
defaults. The same stage contract is consumed by the unified C++ geometry CLI.

The four route runners share the same geometry contract and downstream Gmsh
validation: OCC Native, OCC → STL, Manual STL, and Generic Planar Cut. The
Python generator is the reference implementation of the polygonal swept
surface; its C++ counterpart calls the reusable `BuildStlSweptSurface` kernel
through the typed rectangular-duct Builder.
