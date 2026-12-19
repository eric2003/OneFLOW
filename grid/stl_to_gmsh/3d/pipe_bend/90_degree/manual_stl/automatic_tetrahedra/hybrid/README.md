# Hybrid implementation

This route retains the shared C++ geometry producer and the Python-backed
volume-meshing path. Its process adapter is
`grid/stl_to_gmsh/run_pipe_geometry_hybrid_case.py`.

The Hybrid route remains separate from the native C++ implementation:
`run_pipe_geometry_native_cpp_case.py` owns the native `mesh-stl-volume`
stage, while this route continues to use
`grid/stl_to_gmsh/generate_volume_mesh.py`.
