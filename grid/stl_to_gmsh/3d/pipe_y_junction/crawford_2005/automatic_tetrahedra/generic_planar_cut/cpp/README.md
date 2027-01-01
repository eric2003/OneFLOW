# generic_planar_cut — cpp

The native C++ geometry core is available through `OneFLOW_Geometry_CLI cut-request`.
It consumes a blind source STL and the canonical
`oneflow.generic-multi-plane-cut-request` JSON document, executes
`ExecuteStlCutRequest()`, and exports the closed surface, wall, per-port
subregions, parent regions, and cut report.

Example invocation (the output workspace must be outside the source tree):

```console
OneFLOW_Geometry_CLI cut-request ^
  --input source.stl ^
  --request planes.json ^
  --output-directory cut ^
  --events events/surface_cut.events.jsonl ^
  --implementation-id pipe_y_junction.crawford_2005.generic_planar_cut.cpp ^
  --stage-id surface_cut
```

The request must use the geometric identities `leg_1`, `leg_2`, and
`leg_3`; each plane's boundary assignment maps its subregion to the
flow-dependent parent region (`inflow` or `outflow`). Do not encode flow
roles into geometric port identities.

The runnable route entry point is:

```console
python grid/stl_to_gmsh/3d/pipe_y_junction/crawford_2005/automatic_tetrahedra/generic_planar_cut/cpp/run_case.py ^
  --case-directory <external-workspace> ^
  --gmsh <gmsh-executable> ^
  --geometry-executable <OneFLOW_Geometry_CLI> ^
  --flow-configuration dividing
```

Use `--flow-configuration combining` for the inverse flow mapping. The shared
route runner builds the benchmark source surface and request, but the
`surface_cut` CORE is the native C++ `cut-request` command. It independently
validates the C++ artifacts, checks all three source-port perimeters and
zero-inset cap regeneration, then generates and inspects the MSH 4.1 volume
mesh. Runtime acceptance for both flow configurations is still required
before the implementation is marked verified or enabled by default in GUI.
