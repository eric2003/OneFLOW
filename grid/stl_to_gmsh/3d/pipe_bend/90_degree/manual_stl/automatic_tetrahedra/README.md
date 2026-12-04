# 90-degree pipe bend — Manual STL route

This route creates the circular-section surface directly from the analytic
centerline and circular profile. It does not create an OCC solid or pass
through an OCC-to-STL export.

The Python reference implementation uses the 90-degree pipe-bend geometry
generator. The native C++ implementation uses the shared
`OneFLOWGeometry pipe-bend` command and the common
`grid/stl_to_gmsh/run_pipe_geometry_case.py` adapter. Both then use the same
region-aware Gmsh volume mesher.

The C++ implementation is not a route-specific executable and the Python
adapter never compiles it. Build `OneFLOWGeometry` once through CMake.

Workspace layout:

```text
.oneflow/mesh-validation/pipe_bend/90_degree/manual_stl/
└── automatic_tetrahedra/inlet_outlet/
    ├── cpp/
    └── python/
```

Both implementations must preserve the same `wall`, `inflow`,
`outflow`, and `fluid_domain` Physical Group contract.
