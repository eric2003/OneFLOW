# OECD/NEA–Vattenfall OCC-to-STL classified reconstruction experiment

This is an isolated diagnostic experiment for the reported failure in the existing OCC → STL route, where the STL-derived tetrahedral mesh may extend outside the pipe bores.

It deliberately uses the actual STL produced by the existing OCC geometry producer, not a hand-built substitute:

1. Run `geometry/python/generate_pipe_tee.py` with the benchmark geometry and a 0.030 m source surface target.
2. Verify the producer's analytic surface report and STL SHA256.
3. Merge that exact STL into a fresh Gmsh model.
4. Apply `CreateTopology`, `ClassifySurfaces`, and `CreateGeometry` to the complete shell.
5. Create one closed surface loop and one fluid volume.
6. Generate a coarse HXT tetrahedral mesh.
7. Independently inspect every tetrahedron's four vertices, six edge midpoints and centroid against the benchmark's finite-cylinder Boolean union. Dimensions are loaded from `benchmark.json` and expressed in metres.

## Fixed first experiment

| Parameter | Value |
|---|---:|
| Main bore diameter | 0.140 m |
| Branch bore diameter | 0.100 m |
| Main inlet/outlet lengths | 1.220 m each |
| Branch length | 0.693 m |
| OCC source surface target | 0.030 m |
| Volume mesh minimum | 0.015 m |
| Volume mesh maximum | 0.035 m |
| Surface classification angle | 4e-4 rad |
| Curve classification angle | 1e-3 rad |
| 3D algorithm | Gmsh HXT (10) |

The test intentionally does not execute `Mesh 2` before volume meshing. No separate surface-remeshing command is introduced.

## Run

```powershell
python grid/stl_to_gmsh/3d/pipe_tee/oecd_nea_vattenfall/experiments/occ_to_stl_reconstruction/run_case.py --case-directory "$env:TEMP/oecd_occ_to_stl_reconstruction" --gmsh gmsh --surface-mesh-size 0.030 --volume-mesh-min 0.015 --volume-mesh-max 0.035
```

The experiment writes the input STL, source sidecars, `.geo`, `.msh`, and `experiment-report.json` into the requested case directory. The report records input hashes, geometry dimensions, Gmsh output, mesh statistics, containment results, and stage timings.

This is a diagnostic experiment, not yet the production OCC-to-STL meshing implementation. A passing result proves that the classified whole-shell approach works for this exact generated STL and parameter set; it does not by itself establish generality for arbitrary STL surfaces or operating modes.
