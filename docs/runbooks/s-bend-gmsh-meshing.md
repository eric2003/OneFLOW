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

## Discrete topology and meshing strategy

The follow-up run produced a valid Gmsh process exit code but no volume
elements. Both platforms reported:

- 88 invalid elements remaining on surface 1;
- 304 warnings, including intersecting surface elements;
- `No elements in volume 1`;
- 1,004 boundary triangles and zero tetrahedra.

The source STL itself passed the closed-shell checks: 7,008 triangles,
3,506 vertices, Euler characteristic 2, and positive signed volume
(approximately 8.7992). The failure therefore occurs after import, during
Gmsh's discrete-surface topology/reparametrization path; it is not evidence
that a zero-tetrahedron mesh should be accepted.

Gmsh's default `CreateTopology;` makes surfaces simply connected, and
`CreateGeometry;` attempts to parameterize each discrete surface with a
single map. The S-bend wall is an annular curved surface. Splitting it and
reparametrizing it can invalidate the original region tags or create
intersecting remeshed facets. See the official
[Gmsh mesh API documentation](https://gmsh.info/doc/texinfo/) for
`CreateTopology` and `CreateGeometry`.

The next controlled experiment uses the explicit
`region_surface_topology="preserve"` strategy:

```geo
Coherence Mesh;
CreateTopology{0,1};
Surface Loop(1) = {wall[], inflow[], outflow[]};
Volume(1) = {1};
```

This disables the simply-connected splitting option and does not call
`CreateGeometry`; the imported region patches and their original mesh are
kept as discrete surfaces. The test uses Gmsh 3-D Delaunay algorithm 1 and a
300-second process timeout. This is an experiment, not yet a confirmed fix:
the CI result must still prove that tetrahedra are generated and all four
Physical Groups are non-empty.

The baseline route test generates one mesh. Repetition belongs in the
dedicated repeated-run test, which performs three independent runs with a
fixed random factor and seed. Mesh hashes are diagnostic only; the acceptance
criteria are non-empty volume and boundary elements and complete, non-empty
physical groups.

The same discrete-surface rule also applies to the **Manual STL** route. Its
wall patch is one annular curved discrete surface (6,912 triangles). The
Windows four-route diagnostic showed that the default topology creation and
geometry reparameterization path left 88 invalid elements on that surface;
Gmsh then stalled in 3-D boundary recovery while tetrahedrizing only 504 nodes
and timed out at 600 seconds. The manual route now opts into
region_surface_topology="preserve" and uses a bounded, deterministic
3-D meshing invocation (algorithm 4, one thread, random factor 0, seed 1,
300-second timeout). This is route-specific: do not change the global STL
default or the OCC-to-STL route based on this S-bend observation alone.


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
2. Verify the region-aware STL volume test preserves the discrete region topology,
   generates non-empty tetrahedra, and uses a bounded Gmsh process.
3. Verify the dedicated repeat test performs three independent valid runs;
   do not require bitwise-identical MSH files.
4. Verify Generic Circular Cut and all four geometry routes still produce
   non-empty tetrahedra and non-empty `wall`, `inflow`, `outflow`, and
   `fluid_domain` groups.
5. Keep OCC Native distinct from STL-based routes in test names, GUI labels,
   reports, and documentation.
