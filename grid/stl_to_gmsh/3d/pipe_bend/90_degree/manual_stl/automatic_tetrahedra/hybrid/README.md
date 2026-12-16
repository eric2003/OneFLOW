# Native C++ implementation

This route uses the shared `OneFLOWGeometry pipe-bend` command. The geometry
algorithm is implemented in `codes/geometry/constructors` and linked into
the single CMake target `OneFLOWGeometry`.

The shared Python process adapter is
`grid/stl_to_gmsh/run_pipe_geometry_case.py`; the Case Catalog selects
`--geometry pipe-bend`. No route-specific C++ executable or run-time
compilation is introduced.
