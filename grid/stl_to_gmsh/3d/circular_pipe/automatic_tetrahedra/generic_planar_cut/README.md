# Circular Pipe — generic_planar_cut

Python reference implementation for the straight circular pipe. All routes use the same geometry defaults: radius 0.5 m, length 3.0 m, 48 circumferential divisions and 24 axial divisions. Mesh size is an independent Gmsh control.

Required MSH4 physical groups: `wall` (2D), `inflow` (2D), `outflow` (2D), and `fluid_domain` (3D). Every group must contain elements and the volume mesh must contain tetrahedra.

Run with:

```powershell
python grid/stl_to_gmsh/3d/circular_pipe/automatic_tetrahedra/generic_planar_cut/python/run_case.py --case-directory <workspace> --gmsh <gmsh-executable>
```

This entry is Python-only at this stage. Hybrid and native C++ implementations are not implied by this directory.
