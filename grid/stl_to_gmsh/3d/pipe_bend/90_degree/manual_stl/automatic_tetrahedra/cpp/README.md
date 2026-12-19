# Native C++ implementation

This route uses the shared `OneFLOWGeometry pipe-bend` command. The geometry
algorithm and named-region STL export are implemented in C++ and linked into
the single CMake target `OneFLOWGeometry`.

The dedicated process adapter is
`grid/stl_to_gmsh/run_pipe_geometry_native_cpp_case.py`. It invokes the
prebuilt CLI for both source STL generation and native `mesh-stl-volume`
execution, passing the generated checksum-bound `region_manifest.json`.
The native pipeline validates the closed shell, named wall/inflow/outflow
regions, MSH 4.1 structure, and tetrahedral topology. No runtime compilation
or route-specific executable is introduced.
