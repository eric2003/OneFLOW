# 90-degree pipe bend — Manual STL route

This route creates the circular-section surface directly from the analytic
centerline and circular profile. It does not create an OCC solid or pass
through an OCC-to-STL export.

The Python reference implementation uses the 90-degree pipe-bend geometry
generator and Python volume mesher. The Hybrid implementation retains its
existing Python-backed volume-meshing path.

The native C++ implementation uses the shared `OneFLOWGeometry pipe-bend`
command and the dedicated
`grid/stl_to_gmsh/run_pipe_geometry_native_cpp_case.py` adapter. The adapter
passes the producer's checksum-bound `region_manifest.json` to the existing
native `mesh-stl-volume` command. That C++ pipeline validates the closed
shell, named `wall`/`inflow`/`outflow` regions, MSH 4.1 structure, and
tetrahedral topology. Build `OneFLOWGeometry` once through CMake.

Workspace layout:

```text
.oneflow/mesh-validation/pipe_bend/90_degree/manual_stl/
└── automatic_tetrahedra/inlet_outlet/
    ├── cpp/
    └── python/
```

Both implementations must preserve the same `wall`, `inflow`,
`outflow`, and `fluid_domain` Physical Group contract.
