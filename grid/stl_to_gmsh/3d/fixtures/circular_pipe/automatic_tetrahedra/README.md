# Straight circular pipe

This Case has independent Python-reference and Hybrid implementations. The Python
reference constructs the straight cylindrical shell directly, writes the
`wall`, `inflow`, and `outflow` triangle patches plus checksum-bound
region/geometry manifests, then uses the shared region-aware Gmsh volume
mesher. It does not invoke the native geometry executable.

The Python generator is
`geometry/python/generate_circular_pipe.py`; the Python Case entry point is
`python/run_case.py`. Generated artifacts are written under the selected
workspace's `input/` and `results/` directories, with execution evidence
under the workspace event directory managed by the GUI.

The existing Hybrid implementation remains separate and continues to use the
shared native Geometry CLI plus the Python volume-meshing adapter. The
`run_circular_pipe_cpp_case.py` compatibility entry point is not registered
as a pure CPP implementation because its volume-meshing stage still invokes
the Python mesher. Do not infer language classification from that filename.

Run the geometry regression tests with:

```powershell
python -m unittest grid.tests.python.stl_to_gmsh.test_circular_pipe_geometry
```
