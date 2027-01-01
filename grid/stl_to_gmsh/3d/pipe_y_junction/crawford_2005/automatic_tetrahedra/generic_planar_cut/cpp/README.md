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

Status: **C++ cutting core implemented; end-to-end route runner not yet
implemented or registered as runnable.** This command alone does not generate
the source STL, validate the three port perimeters, generate the MSH 4.1
volume mesh, or prove GUI execution. Keep the Catalog implementation status
Not Implemented until those steps and both `dividing` and `combining`
runtime tests are complete.
