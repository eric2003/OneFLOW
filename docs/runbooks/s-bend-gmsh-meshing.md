# S-bend Gmsh meshing and CI runbook

## Scope

This runbook records the S-bend STL-to-volume-mesh failure found in the
cross-platform Gmsh integration job. It distinguishes the region-aware STL
smoke test from the separate OpenCASCADE (OCC) route tests.

## Failure evidence

The Windows and Ubuntu jobs both timed out in the S-bend test after eight
minutes. The preserved Windows diagnostics contained:

- 6,912 wall triangles and 48 triangles for each port cap;
- the generated GEO file imported the three STL regions, created a surface
  loop and volume, then requested a 3-D mesh;
- no MSH file or run report existed when the process was terminated.

The test was previously labelled "OCC Native" in the Actions UI, but the
failing test calls `generate_volume_mesh` on the region-aware STL input. It
does not execute the OCC sweep route. The UI step name must describe the
actual STL route; the separate four-route test covers `occ_native`,
`occ_to_stl`, `manual_stl`, and `generic_circular_cut`.

## Meshing algorithm policy

For the S-bend region-aware STL integration, explicitly select Gmsh's
3-D Frontal algorithm:

```python
generate_volume_mesh(
    stl,
    mesh_path,
    gmsh,
    0.30,
    0.30,
    gmsh_num_threads=1,
    gmsh_algorithm_3d=4,
    gmsh_timeout_seconds=300,
)
```

This corresponds to the CLI override
`-setnumber Mesh.Algorithm3D 4`. Do not rely on Gmsh's implicit default
algorithm for this case. The generic circular-cut route also explicitly uses
algorithm 4. The current `occ_native`, `occ_to_stl`, and `manual_stl`
branches in the four-route runner do not all set the same override: the OCC
route invokes Gmsh directly, while the STL routes use the shared mesher with
its default. Treat their current timings and mesh differences as comparisons
of both geometry route and meshing algorithm until those settings are made
explicit and aligned.

The baseline route test should generate one mesh. Repetition belongs in the
dedicated repeated-run test, which performs three independent Frontal runs
with a fixed random factor and seed. Mesh hashes are diagnostic only; the
acceptance criteria are non-empty volume and boundary elements and complete,
non-empty physical groups.

## Runtime limits and evidence

- `generate_volume_mesh` defaults to a 600-second Gmsh process timeout and
  accepts an explicit `gmsh_timeout_seconds` override.
- The S-bend baseline and generic-cut tests use a 300-second process timeout.
- The repeated-run test uses a 180-second timeout per Gmsh invocation.
- The GitHub Actions step timeout remains the outer guard. Its timeout must
  exceed the process timeout enough to let Python write the failure report and
  preserve diagnostic artifacts.
- Timeout reports retain partial Gmsh stdout/stderr where available and record
  the configured process timeout.

A timeout is a failed validation, not a reason to silently retry with a longer
limit. Inspect the preserved `.geo`, STL region manifest, Gmsh command,
partial output, and run report before changing mesh size or geometry.

## Regression checklist

1. Verify the generated S-bend shell is closed, connected, consistently
   oriented, and has the expected wall/inflow/outflow regions.
2. Verify the region-aware STL volume test uses Frontal algorithm 4 and a
   bounded Gmsh process.
3. Verify the dedicated repeat test performs three independent valid runs;
   do not require bitwise-identical MSH files.
4. Verify Generic Circular Cut and all four geometry routes still produce
   non-empty tetrahedra and non-empty `wall`, `inflow`, `outflow`, and
   `fluid_domain` groups.
5. Keep OCC Native distinct from STL-based routes in test names, GUI labels,
   reports, and documentation.
