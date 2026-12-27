# Crawford Y-Junction — Python OCC-to-STL

This route is independent from the OCC Native volume-meshing route. It:

1. Builds the Crawford benchmark fluid-domain geometry from the shared flow-independent junction model and the selected Dividing/Combining domain.
2. Uses Gmsh/OpenCASCADE to generate a **surface-only** MSH 4.1 mesh.
3. Exports the closed boundary as STL. Its region manifest uses `wall`, `inflow`, and `outflow` as the volume pipeline's parent regions, while preserving each geometric port as a named child subregion.
4. Reimports the closed STL through the shared region-aware STL-to-Gmsh volume pipeline using the `preserve` surface-topology strategy, retaining the already validated discrete OCC boundary patches; the port subregions must exactly partition their parent regions.
5. Validates MSH 4.1, non-empty boundary groups, and non-empty TETRA_4 volume elements.

The source STL and intermediate surface mesh are kept under the external case workspace's `input/<flow-configuration>` directory. Generated volume meshes and reports are written under `results`; stage evidence is written under `events`.

## Run

```bash
python grid/stl_to_gmsh/3d/pipe_y_junction/crawford_2005/automatic_tetrahedra/occ_to_stl/python/run_case.py \
  --case-directory /path/to/external/mesh-validation/crawford-y-junction-occ-to-stl \
  --gmsh gmsh \
  --mesh-size-mm 5.08 \
  --flow-configuration both
```

The default flow configuration is `both`. Dividing maps `leg_3` to inflow and `leg_1`/`leg_2` to outflow; Combining maps `leg_1`/`leg_2` to inflow and `leg_3` to outflow. Geometric port identities remain unchanged.

## Verification

The focused orchestration and event-contract tests are in
`grid/tests/python/stl_to_gmsh/test_y_junction_occ_to_stl.py`. Real Gmsh acceptance
has passed on Linux and Windows for both Dividing and Combining configurations,
including STL reimport, MSH 4.1 output, tetrahedral volume elements, and all five
required Physical Groups. The Catalog marks Python as Implemented; Hybrid and C++
remain Not Implemented. The real-Gmsh Linux/Windows acceptance was exercised in
GitHub Actions run `52131838365`; that workflow's overall failure belongs to the
separate Manual STL route, not this OCC-to-STL route.
