# S-bend Gmsh meshing: evidence and regression runbook

## Purpose

This document is a cumulative record of verified S-bend meshing behavior. It is
intended to prevent repeated experiments and regressions. Treat historical
successful commits, test definitions, generated inputs, Gmsh commands, and CI
logs as evidence. Do not promote a plausible explanation into a production
rule until a controlled experiment demonstrates it.

The S-bend routes are independent geometry-to-volume-mesh paths:

- `occ_native`: construct the fluid volume with OpenCASCADE and mesh it.
- `occ_to_stl`: construct with OpenCASCADE, export the named boundary patches
  to STL, then create the volume mesh from those patches.
- `manual_stl`: generate the closed S-bend STL directly, then mesh that STL.
- `generic_planar_cut`: generate a source surface, discover new inlet and
  outlet loops with the generic surface cutter, then mesh the resulting
  region-aware STL.

All routes must be judged against the same structural contract: non-empty
volume tetrahedra, non-empty boundary triangles, and non-empty Physical Groups
`wall`, `inflow`, `outflow`, and `fluid_domain`. A successful Gmsh exit
code alone is not sufficient.

## Boundary remeshing policy

An imported STL is a faceted geometric description, not an instruction to
freeze its input triangles as the final CFD boundary mesh. The normal workflow
must allow Gmsh to remesh imported boundary entities according to the requested
mesh-size bounds, curvature controls, and meshing algorithm. Therefore
`Mesh.MeshOnlyEmpty` is **disabled by default** (`0`, or left unset in the GEO
file).

`Mesh.MeshOnlyEmpty = 1` is a special opt-in only when a workflow explicitly
requires existing mesh elements on already-meshed entities to remain untouched.
It restricts meshing to entities that do not already have mesh elements; it is
not a generic STL preservation switch and must not be coupled to
`region_surface_topology="preserve"`. The latter controls discrete-surface
topology construction, not whether the existing triangle elements are frozen.

Every run report records `gmsh_mesh_only_empty`. Tests must verify both the
selected policy and the generated GEO, and should compare input/output surface
triangle counts, size distributions, and geometric deviation when validating
actual remeshing behavior. Physical Groups and geometric boundary fidelity must
remain valid after remeshing.

## CI topology and what a green check means

The Python Tooling workflow has two distinct classes of jobs:

1. `Python services` (Windows, Ubuntu, and macOS), which run the broad Python and GUI
   test suite.
2. `Generic STL volume meshing` (Windows, Ubuntu, and macOS), which installs Gmsh
   4.15.2 and runs real Gmsh integration tests, including the S-bend routes.

The regular `OneFLOW_Windows_CI` and `OneFLOW_Linux_CI` workflows are also
separate. Their success does not prove that the Python Tooling Gmsh integration
job passed. Always identify the workflow and job name before interpreting a
green Actions run as evidence for a particular geometry route.

The Generic STL volume-meshing matrix explicitly invokes
`SBendGeometryTest.test_gmsh_generates_remeshed_s_bend_volume_from_unified_shell`
on Windows, Ubuntu, and macOS. The test is separate from the four established
routes, has its own eight-minute step timeout, and uses the same Gmsh 4.15.2
installation and diagnostic artifact directory. A green four-route step does
not imply that this experimental unified-shell route ran; inspect its dedicated
step result. The Python-tooling jobs intentionally run the same test module
without enabling Gmsh integration tests, so they cover the fast geometry and
manifest contracts without duplicating the expensive Gmsh run.

The current Python Tooling Gmsh matrix uses Python 3.11, Gmsh 4.15.2,
`ONEFLOW_RUN_GMSH_TESTS=1`. The S-bend runner measures the OCC Native 3-D
Gmsh invocation, then gives each later route max(120 seconds, 10 × that
measured duration). The OCC Native baseline itself has a 120-second floor.
The same route budget bounds the OCC-to-STL surface export and STL volume
meshing. The four-route test has a 10-minute GitHub Actions step ceiling and
continues to the remaining routes after an individual route fails, so one
pathological geometry does not hide evidence from the other routes. The shared
volume-mesh generator retries eligible process/output failures, but a process
timeout is terminal and is never retried with identical inputs. The job uploads diagnostics from
`ONEFLOW_GMSH_DIAGNOSTICS_DIR`. Preserve these boundaries; do not run the
entire expensive matrix merely to repeat one diagnosis.

## Gmsh process retry policy

Run `46436810173` provides a concrete operational reason for bounded retry:
on Windows, three invocations used the same STL, GEO, Gmsh 4.15.2, Frontal
algorithm, one thread, and random seed. The first two produced valid meshes
(2,064 and 2,110 tetrahedra); the third produced no tetrahedra and reported
invalid surface elements. This is sufficient evidence that a Gmsh process
can fail intermittently without a corresponding change to OneFLOW inputs.

OneFLOW therefore treats Gmsh as an external tool and does not try to
characterize or fix its internal meshing algorithm:

- First valid mesh wins. A successful first invocation ends the stage.
- Retry after a non-zero process exit or an output containing zero
  tetrahedra. A process timeout is terminal: do not spend another full
  timeout on the identical command and inputs.
- Every retry reuses the exact same command, geometry, STL, mesh sizes,
  topology mode, thread count, algorithm, and random settings.
- Three total invocations is a hard ceiling for retry-eligible failures, not
  a target. A timeout ends the operation after its first bounded attempt.
- The report records the attempt number, status, tetrahedron/node counts when
  available, and stdout/stderr tails. If all attempts fail, the stage fails
  and the diagnostics remain available.
- No dedicated repeated-generation test is part of the normal CI matrix.
  Unit tests mock the process to verify stop-on-first-success and the
  two-retry ceiling without spending CI time repeatedly invoking Gmsh.

This policy is recovery from an occasional external-process failure. It does
not claim that all invalid meshes are transient, and it does not change
geometry or meshing settings to force a pass.

## Historical CI evidence

The following records were inspected from GitHub Actions logs. They are
deliberately separated by workflow so that a passing core CI run is not
mistaken for a passing Gmsh integration run.

| Run | Commit | Workflow/job result | What it establishes |
|---|---|---|---|
| [46205843681](https://github.com/eric2003/OneFLOW/actions/runs/46205843681) | `9a855390b0` | Generic STL volume meshing passed on Windows and Linux | Earlier green Gmsh integration baseline; Python services failed separately |
| [46221565891](https://github.com/eric2003/OneFLOW/actions/runs/46221565891) | `978cb46168` | Generic STL volume meshing passed on Windows and Linux | Earlier green Gmsh integration baseline; Python services failed separately |
| [46260190656](https://github.com/eric2003/OneFLOW/actions/runs/46260190656) | `a972b57f44` | Generic STL volume meshing passed on Windows and Linux | Earlier green Gmsh integration baseline; Python services failed separately |
| [46270117000](https://github.com/eric2003/OneFLOW/actions/runs/46270117000) | `ccb6257ab3` | Generic STL volume meshing: Linux passed, Windows failed | Cross-platform divergence was already observable |
| [46271612134](https://github.com/eric2003/OneFLOW/actions/runs/46271612134) | `87063797be` | Generic STL volume meshing: Linux passed, Windows failed | Same asymmetric result in a nearby run |
| [46343663757](https://github.com/eric2003/OneFLOW/actions/runs/46343663757) | `a930b1521e` | Generic STL volume meshing: Linux passed, Windows failed | Same asymmetric result |
| [46384320224](https://github.com/eric2003/OneFLOW/actions/runs/46384320224) | `a3d8e94e0e` | Generic STL volume meshing: Linux passed, Windows failed | Same asymmetric result |
| [46422516734](https://github.com/eric2003/OneFLOW/actions/runs/46422516734) | `4620625272` | Generic STL volume meshing passed on Windows and Linux | Historical two-platform pass of all four S-bend routes; details below |
| [46436810173](https://github.com/eric2003/OneFLOW/actions/runs/46436810173) | `f7eec2bdd8` | Generic STL volume meshing failed on Windows and Linux | First inspected run after the full-route pass with new S-bend test failures; details below |
| [46530194654](https://github.com/eric2003/OneFLOW/actions/runs/46530194654) | `c36bc27196` | OneFLOW Windows CI passed | Core OneFLOW build/test baseline passed; not the Generic STL Gmsh matrix |
| [46530194617](https://github.com/eric2003/OneFLOW/actions/runs/46530194617) | `c36bc27196` | OneFLOW Linux CI passed | Same distinction on Linux |
| [46535831813](https://github.com/eric2003/OneFLOW/actions/runs/46535831813) | `2f2ceab287` | OneFLOW Windows CI passed | Core CI passed while the separate Python Tooling Gmsh matrix failed |
| [46535831999](https://github.com/eric2003/OneFLOW/actions/runs/46535831999) | `2f2ceab287` | OneFLOW Linux CI passed | Same distinction on Linux |
| [46535831848](https://github.com/eric2003/OneFLOW/actions/runs/46535831848) | `2f2ceab287` | Python services passed; Generic STL volume meshing failed on both OSes | Later S-bend failures described below |
| [46539741658](https://github.com/eric2003/OneFLOW/actions/runs/46539741658) | `307dada979` | Python services passed; Generic STL volume meshing failed on both OSes | The later failure pattern persisted |
| [46556070417](https://github.com/eric2003/OneFLOW/actions/runs/46556070417) | `2e0681e5e9` | Python services passed; Generic STL volume meshing passed on Windows and Linux | Manual STL recovered after leaving `Mesh.MeshOnlyEmpty` unset; all four S-bend routes passed |

### Last inspected full-route passing baseline: run 46422516734

This is the most important comparison point currently found. The run was created
at 2026-11-30 12:50 UTC on commit `462062527228228fe6125285a26ed7c184a1ab76`.
Both Generic STL volume-meshing jobs passed:

- Windows job `141861022290`: all four S-bend routes printed PASS. The route
  mesh counts were 1,821 tetrahedra for OCC Native, 2,123 for OCC → STL,
  2,138 for Manual STL, and 2,076 for Generic Planar Cut.
- Linux job `141861022745`: all four S-bend routes printed PASS. The route
  mesh counts were 1,841, 2,205, 2,260, and 1,954 tetrahedra respectively.
- Both logs ran the direct region-aware S-bend test, the repeated-run test,
  the generic-cut test, and `test_all_s_bend_routes_generate_valid_volume_meshes`.
  The combined test command completed successfully on both platforms.

The different tetrahedron counts are expected observations, not a failure:
the acceptance contract is valid mesh structure and required groups, not
identical element counts or byte-identical meshes.

### Manual STL: historical success and the first isolated regression candidate

The question "has Manual STL ever generated a real S-bend volume mesh?" has a
confirmed answer: **yes**. In run
[46422516734](https://github.com/eric2003/OneFLOW/actions/runs/46422516734),
the all-four-route test passed on both platforms:

- Windows Manual STL: 2,138 tetrahedra.
- Linux Manual STL: 2,260 tetrahedra.
- Both jobs also validated non-empty boundary triangles and all four required
  Physical Groups. This was not inferred from Gmsh's exit code alone.

The passing baseline is commit
`462062527228228fe6125285a26ed7c184a1ab76`. Its Manual STL route called
`generate_volume_mesh` with mesh size 0.30 and no explicit 3-D algorithm,
thread, reproducibility, random-factor, or random-seed overrides. Its
generated region-aware GEO used:

```geo
Coherence Mesh;
CreateTopology;
CreateGeometry;
Surface Loop(1) = {wall[], inflow[], outflow[]};
Volume(1) = {1};
```

It did **not** contain `Mesh.MeshOnlyEmpty = 1;`. The historical full S-bend
STL SHA-256 was
`d65a5a9a46bfbb5fc6eb156af1711f9bc0f4d794baa5b629bd3293804bd4331b`, which
matches the full STL captured in the later failing Manual STL diagnostics.
The geometry generator and Manual route producer are unchanged between the
green baseline and the current route. This makes the source surface a
controlled, byte-identical comparison rather than a different geometry.

The first concrete code-level difference found is commit
`6821d2ba016f` (`Preserve imported STL surface mesh for volume meshing`,
2026-11-30 14:24 UTC). It added `Mesh.MeshOnlyEmpty = 1;` unconditionally to
the shared region-aware GEO builder. That change was made after the green
run. The current Manual STL route inherited this global setting even though
the historical successful Manual STL route did not use it. The current
failure's 88 invalid surface elements and stall during Gmsh boundary recovery
are consistent with a bad interaction, but are not proof by themselves.

The subsequent commit `52bfaf057030` added the separate
`region_surface_topology` choice. Current Manual STL remains on
`reparametrize` (`CreateTopology;` + `CreateGeometry;`), as in the green
baseline. Current Generic Planar Cut explicitly uses `preserve`
(`CreateTopology{0,1};`) and also has a different cut-generated input
surface. Therefore Generic Planar Cut's success cannot be attributed to one
parameter without a same-input experiment.

#### Parameter matrix

| Setting | Green Manual STL baseline | Failing Manual STL before correction | Manual STL after correction | Current Generic Planar Cut |
|---|---|---|---|---|
| Input geometry | Full generated S-bend STL | Same full STL | Same full STL | Cutter-produced closed surface |
| Mesh size | 0.30 | 0.30 | 0.30 | 0.30 |
| `Mesh.MeshOnlyEmpty` | Unset (Gmsh default) | Forced to 1 globally | Unset (Gmsh default) | Unset (Gmsh default) |
| Region topology | `reparametrize` | `reparametrize` | `reparametrize` | `preserve` |
| 3-D algorithm | Gmsh default | Gmsh default | Gmsh default | 4 (Frontal) |
| Threads | Gmsh default | Gmsh default | Gmsh default | 1 |
| Random factor | Gmsh default | Gmsh default | Gmsh default | 0.0 |
| Random seed | Gmsh default | Gmsh default | Gmsh default | 1 |
| Process timeout | Not bounded in that historical runner | Measured OCC baseline, minimum 120 s | Measured OCC baseline, minimum 120 s | Same measured budget |

#### Controlled result: Manual STL recovered on both platforms

The first controlled regression test changed **only**
`Mesh.MeshOnlyEmpty` for Manual STL: it leaves the option unset (Gmsh
default), matching the historical GEO. It did not switch Manual STL to
Frontal, single-threaded execution, fixed random settings, or preserved
topology. Generic Planar Cut's settings were left unchanged.

Run [46556070417](https://github.com/eric2003/OneFLOW/actions/runs/46556070417)
on commit `2e0681e5e94987afe0d609cfc8177431981807e5` confirms the result:

- Windows job `142331315630`: Manual STL generated **2,149 tetrahedra**,
  1,266 boundary triangles, and passed the mesh-structure and Physical Group
  checks. Minimum surface-triangle quality was 0.38995.
- Linux job `142331315253`: Manual STL generated **2,260 tetrahedra**,
  1,312 boundary triangles, and passed the same checks. Minimum
  surface-triangle quality was 0.41128.
- The all-four-route integration step passed on both platforms. The direct
  Generic Planar Cut integration step also passed on both platforms.
- Both Manual STL runs produced a valid mesh on the first Gmsh attempt.

This is a strong controlled confirmation that the global
`Mesh.MeshOnlyEmpty = 1;` override was a regression trigger for the historical
Manual STL setup: the same geometry and mesh size passed when that setting was
left at Gmsh's default. This is route-specific experimental evidence, not a
reason to keep the option enabled on another STL route. The architecture policy
is that imported STL boundary elements are remeshable by default; topology
preservation and element preservation are independent choices.

Keep topology handling route-scoped, but distinguish permission from
actual remeshing. Both Manual STL and Generic Planar Cut leave
`Mesh.MeshOnlyEmpty` unset. Manual STL uses `CreateTopology;` +
`CreateGeometry;` and demonstrably regenerates its boundary mesh. Generic
Circular Cut currently uses `CreateTopology{0,1};` without `CreateGeometry;`.
Its discrete surface entities therefore retain the imported facets even though
`Mesh.MeshOnlyEmpty` is disabled.

This is confirmed by the Linux diagnostics artifact from run
[46557500049](https://github.com/eric2003/OneFLOW/actions/runs/46557500049):
the cut STL and output MSH both contain 6,812 surface triangles, and a
coordinate-based comparison of the complete triangle multisets found them
identical. Thus Generic Planar Cut currently creates a valid volume mesh but
does **not** remesh its boundary. This is a known limitation, not the intended
long-term default and not evidence that `Mesh.MeshOnlyEmpty=0` is ineffective.

Gmsh's documented STL-remeshing workflow is tutorial
[t13](https://gmsh.info/doc/texinfo/gmsh.html#t13): classify the input facets
with `ClassifySurfaces`, then create parametrizations with `CreateGeometry`.
Gmsh notes that each discrete entity must be representable by a single map;
complex annular or highly connected patches may need to be split into
parameterizable patches. The next controlled experiment is therefore to retain
the named wall/inflow/outflow regions and annular topology while introducing
parameterizable patches, then verify that the resulting boundary triangle
multiset changes without losing geometric fidelity or Physical Groups. Do not
replace the currently passing route until that experiment passes on both
platforms.

Generic Planar Cut continues to use its cut-generated geometry, preserved
discrete topology, Frontal algorithm 4, single thread, and fixed random
factor/seed. A future workflow that genuinely needs frozen boundary elements
must opt in explicitly and document why.

The demonstrated shared invariants are the mesh size, bounded route timeout,
valid-MSH acceptance contract, and required Physical Groups. Any future
parameter changes must keep the same one-variable-at-a-time protocol and
must not regress the confirmed Manual STL baseline.


### Manual STL surface organization: partitioned and unified

Manual STL supports two input-organization contracts. They describe how named boundary regions are supplied, not two different CFD boundary-condition models:

- **Partitioned Surface Set** (`surface_organization="partitioned"`, the default): the closed shell is accompanied by separate `wall`, `inflow`, and `outflow` STL patches. The converter verifies each patch checksum and checks that the orientation-independent triangle multisets form an exact partition of the closed shell.
- **Unified Surface Shell** (`surface_organization="unified"`): one closed STL is accompanied by `region_manifest_unified.json`. The manifest binds labels to triangle indices and the SHA-256 of the exact STL byte stream. The converter rejects duplicate, missing, out-of-range, or non-integer indices, then writes three derived region-patch STL artifacts for Gmsh import. This keeps the source asset unified while preserving distinct Gmsh surface entities and the `wall`, `inflow`, and `outflow` Physical Groups.

The unified manifest is index-based deliberately: STL triangle ordering is part of the provenance contract. Re-exporting, reordering, or editing the STL invalidates its checksum and requires regenerating the region manifest. The current unified format does not support subregions. Derived patch STLs are written beside the generated GEO file under the directory named `<geo-stem>_regions/` so they are inspectable; they are generated artifacts, not authoritative geometry assets.

The default remains `partitioned`. Unified mode is an opt-in experimental input path until its real-Gmsh volume-mesh and CFD-smoke results pass on both Windows and Linux. Passing the index/manifest and GEO-generation tests proves the data contract only; it does not establish remeshing quality, geometric fidelity after Gmsh classification, or CFD validity. Do not change the currently passing Manual STL route or its default based on this unit-level verification alone.

### First inspected failure after that full-route pass: run 46436810173

The next inspected run was created at 2026-11-30 14:14 UTC on commit
`f7eec2bdd8eeaf02fbbf8bbb657231f6f1017c65`. The comparison from
`4620625272` to `f7eec2bdd8` spans 10 commits. It does **not** show a
single isolated S-bend algorithm change; it includes diffuser integration
work, a combined test-command expansion, and shared mesh/report changes.
The first failures were distinct:

- Windows direct Generic Planar Cut S-bend test: Gmsh exited with code 0,
  but the output had 38 nodes, 72 elements, 72 surface triangles, and zero
  tetrahedra. The mesh-structure validator correctly rejected it.
- Windows and Linux all-four-routes test: import failed before the route loop
  because `run_s_bend_route.py` used the generic module name
  `cut_planes`, which resolved to the diffuser's
  `straight_circular_diffuser/geometry/python/cut_planes.py`. That module
  does not export `build_s_bend_cut_planes`. This is a Python module-isolation
  defect, not a Gmsh meshing failure.
- The inspected Linux direct Generic Planar Cut test did not show the same
  zero-tetrahedron failure in this run.

This establishes two independent regression classes after the known-good
baseline: a platform-specific zero-tetrahedron result and a module-name
collision in the combined test process. It does not establish that the
manual-STL route was already timing out at this point.

### Source-level comparison: known-good commit to first failing run

A GitHub compare of the known-good full-route commit
`462062527228228fe6125285a26ed7c184a1ab76` and the first inspected failing
commit `f7eec2bdd8eeaf02fbbf8bbb657231f6f1017c65` contains 10 commits:

| Commit | Change | Relevance to S-bend |
|---|---|---|
| `267c0b600d` | Normalize optional subprocess output before writing failure reports | Shared report robustness only; no Gmsh command, geometry, or meshing-option change |
| `c9ba583e31` | Add diffuser OCC Native route and geometry test module | Adds a test module that inserts the diffuser geometry directory at the front of global `sys.path` |
| `dd29087d4c` | Add diffuser OCC Native integration test to the same Gmsh unittest command as S-bend | Exposes the shared-process import-path interaction |
| `954d7623c1` | Widen diffuser OCC end-cap bounding-box selection | Diffuser geometry only |
| `fbae6713ce` | Add diffuser OCC-to-STL route and test | Adds another diffuser route; does not modify S-bend geometry |
| `96baf76eff` | Load diffuser route runners under unique module names | Avoids collisions between repeated generic runner filename `run_case.py`; does not isolate all imported modules |
| `86064cad81` | Make route status output ASCII | Console output only |
| `39014d06e6` | Add diffuser Manual STL route and test | Adds another diffuser route |
| `78d8aa8b71` | Add diffuser Generic Planar Cut route and test | Adds a generic module import in the diffuser code and extends the shared integration command |
| `f7eec2bdd8` | Load diffuser `cut_planes.py` by an explicit file spec | Avoids importing the diffuser adapter under the generic module name, but leaves its directory at the front of global `sys.path` |

The key test-isolation defect is now demonstrated by the code and CI traceback:

- The diffuser test module executes
  `sys.path.insert(0, str(GENERATOR))` at module import time.
- The S-bend route runner later executes
  `from cut_planes import build_s_bend_cut_planes`.
- Python resolves that generic name to the diffuser directory's
  `cut_planes.py`, which exports `build_diffuser_cut_planes`, not the
  S-bend function.
- The traceback in Windows job `141910884143` of run
  `46436810173` confirms the exact resolved path and missing symbol.
- Commit `f7eec2bdd8` switched the diffuser adapter to an explicit import
  spec, but did not remove the diffuser directory from global `sys.path`.
  Therefore it did not fully solve the path-shadowing mechanism.

This is a test-process isolation regression introduced when the diffuser test
module was added to the same Gmsh integration process (the test module was
added in `c9ba583e31`; the shared Gmsh command was expanded in
`dd29087d4c`). It is not a change to S-bend geometry or the Gmsh meshing
algorithm. A future correction should load diffuser geometry modules by
explicit package/file identity or scope and restore `sys.path`; it must not
change the S-bend mesh algorithm to compensate for this import error.

### Separate mesh-generation observation in the first failing run

The same Windows job `141910884143` also recorded a direct
`generic_planar_cut` S-bend run where Gmsh exited with code 0 but
`generate_volume_mesh.py` rejected the result because it contained no
`TETRA_4` elements. The test process then reported two errors: this
zero-tetrahedron validation failure and the independent import error above.

The shared change in `267c0b600d` only normalized captured subprocess output
for reporting. The inspected diff does not change the Gmsh command, input
geometry, mesh size, algorithm, random settings, or volume-mesh validation.
The later diffuser route additions also do not alter the S-bend route runner.
Thus the zero-tetrahedron result is not currently attributable to a source
change in the S-bend mesher. It is a separate observed Gmsh outcome that needs
a focused same-input rerun and artifact comparison before any algorithm
change. The earlier two-platform pass in run `46422516734` proves that this
route can succeed; it does not establish why the later Windows run produced
no tetrahedra.

### Observed route behavior in the two Python Tooling runs

The run `46535831848` (commit `2f2ceab287`) and the later run
`46539741658` (commit `307dada979`) show a consistent pattern:

- `occ_native` and `occ_to_stl` completed successfully in the inspected
  four-route run logs.
- `manual_stl` reached the configured Gmsh process timeout (600 seconds) on
  both Windows and Linux. The log included
  `Warning : 88 elements remain invalid in surface 1`.
- `generic_planar_cut` succeeded on Windows in both inspected runs. On
  Linux, Gmsh returned exit code 0 but the resulting MSH contained 1,004
  surface triangles and zero tetrahedra. This is a validation failure, not a
  successful volume mesh.
- Other STL/Gmsh integration cases in those jobs generated valid meshes. The
  failures are route-specific; they do not establish that the entire STL
  conversion pipeline is broken.
- Python services passed on both operating systems in these runs. The failure
  was isolated to the real-Gmsh integration jobs.

In run `46535831848`, the inspected Linux job was
`142261408454` and the Windows job was `142261408782`. In run
`46539741658`, the Linux job was `142274991754` and the Windows job was
`142274991322`. Consult the complete job logs and uploaded diagnostic
artifacts before changing a route.

These records show that the two failure modes were not introduced solely by
the final rollback commits: they were already present in the earlier
`2f2ceab287` run and persisted in the later `307dada979` run. They also do
not prove that every earlier S-bend version failed. Earlier passing versions
must be identified by the exact workflow, job, commit, test name, and
diagnostics; a passing core CI run is not a substitute.

### Cross-platform S-bend OCC-to-STL divergence: run 50981848153

Run [50981848153](https://github.com/eric2003/OneFLOW/actions/runs/50981848153)
provides a direct three-platform comparison of
`test_all_s_bend_routes_generate_valid_volume_meshes`:

- Ubuntu and Windows both passed all four routes, including `occ_to_stl`.
  Both used the official Gmsh **4.15.2** release binary.
- macOS passed `occ_native`, `manual_stl`, and `generic_planar_cut`, but
  failed `occ_to_stl` during Gmsh 3-D tetrahedralization. The failure was
  `PLC Error: A segment and a facet intersect`; the generated surface
  geometry passed the shared STL topology checks and had 1,006 triangles,
  Euler characteristic 2, and positive signed volume.
- macOS used the Homebrew executable labelled **4.15.2-git**, whereas the
  other two platforms used the exact **4.15.2** release. The source GEO,
  surface export route, mesh-size request (0.30), and OneFLOW code path were
  otherwise the same.

This is a meaningful runtime-build mismatch and explains why the earlier
Homebrew metadata exception was too permissive: a formula's stable version
does not prove that its compiled executable is the exact release binary.
The current correction rejects `4.15.2-git` and lets macOS fall back to the
architecture-matched, checksum-verified official DMG. The Homebrew download
cache remains available, but an incompatible executable cannot satisfy the
pinned runtime contract.

The build-label difference is a strong candidate for the platform divergence,
not yet a proven sole cause. Re-run the same S-bend integration test on macOS
with the official binary before changing STL topology, triangle density,
Gmsh algorithms, or tolerances. If the official binary still fails, compare
the preserved OCC surface MSH/STL/GEO artifacts and Gmsh output before making
a geometry-level change. Do not weaken acceptance or mask this route as SKIP
when the exact runtime is available.

## Historical implementation decisions and their evidence level

### Confirmed practices

- Keep the four routes independent and name them according to the actual
  geometry construction path. Do not label an STL-based test as OCC Native.
- Validate the MSH contents and all required Physical Groups. Do not accept
  Gmsh exit code 0 when the volume has no tetrahedra.
- Keep normal Gmsh integration tests to one successful process invocation. The shared generator retries only after a failed process or an output with zero tetrahedra; it stops immediately on the first valid mesh.
- Do not require bitwise-identical unstructured meshes across independent
  Gmsh processes. Compare structural validity and useful quality metrics;
  hashes are diagnostic evidence only.
- Preserve the generated STL, region manifest, GEO, Gmsh version/command,
  partial stdout/stderr, MSH, and report for failed integration runs whenever
  available.
- Keep Gmsh process timeouts and GitHub Actions step/job timeouts bounded.
  The S-bend runner measures the OCC Native 3-D Gmsh invocation, then gives
  each later route max(120 seconds, 10 × that measured duration). If OCC
  Native is 0.18 seconds, the calculated 1.8-second budget is raised to the
  120-second floor. The same computed budget bounds the OCC-to-STL surface
  export and each STL volume-mesh process. The four-route test continues to
  the remaining routes after a route failure and reports the accumulated
  failures at the end. A timeout is terminal for that route; it is not
  permission to retry the same timed-out command.

### Experiments that are not established as general fixes

- The `region_surface_topology="preserve"` option is not a global fix and
  must not become the shared default. However, a route-specific S-bend finding
  is now established: the successful direct Generic Planar Cut test and
  failing route-runner test used the same cut STL (SHA-256
  `a7db3ee5d4fc504cbb1fed59231dcb81c6b3204e7a49a67f57d55d439404f29a`),
  Gmsh 4.15.2, mesh size 0.30, algorithm 4, one thread, random factor 0.0,
  and seed 1. The successful GEO used `CreateTopology{0,1};` and reported
  `preserve`; the failing GEO used `CreateTopology;` plus
  `CreateGeometry;` and reported `reparametrize`. The latter produced
  hundreds of intersecting-element warnings and zero tetrahedra. Therefore
  the S-bend Generic Planar Cut route runner now explicitly requests
  `preserve`, and its integration test asserts that route setting. This is a
  route-scoped correction, not a change to other geometries or the shared
  default.

  Preserve mode is not a guarantee against every Gmsh failure: the Windows
  diagnostics from run `46436810173` showed two successful preserve-mode
  runs followed by one failed preserve-mode run with 22 invalid surface
  elements and zero tetrahedra. The bounded retry policy may recover an
  individual invocation, but it does not prove that preserve mode solved the
  underlying intermittent Gmsh behavior.
- Gmsh 3-D algorithm choices (including Frontal algorithm 4 and Delaunay
  algorithm 1) have been explored for different S-bend paths. Do not transfer
  an algorithm setting from one route to another without a controlled
  comparison using the same input, mesh sizes, Gmsh version, and acceptance
  checks.
- Fixed random factor/seed settings are useful for controlled experiments,
  but do not by themselves establish the cause of a failure or guarantee
  bitwise-identical output across platforms.
- The warning about 88 invalid surface elements is a useful symptom. It is
  not, by itself, proof of a particular STL winding, annular-topology, or
  reparametrization defect.

The earlier runbook text that attributed the failure to a specific discrete
surface topology mechanism and prescribed topology preservation as the fix
was too conclusive for the evidence then available. Treat that explanation as
an unconfirmed hypothesis, not as a repository-wide rule.

## Controlled investigation protocol

When a route fails:

1. **Freeze the baseline.** Record the exact `hexin` commit, OS, Python and
   Gmsh versions, test method, command line, mesh-size inputs, timeout, and
   source STL/region-manifest hashes.
2. **Compare with known passing evidence.** Find the closest earlier commit
   where the same route and same test passed. Compare the test, GEO generator,
   STL producer, Gmsh options, and CI environment—not merely the final mesh.
3. **Change one variable at a time.** Keep geometry, input STL, mesh size,
   Physical Groups, and all unrelated options fixed. Do not simultaneously
   change meshing algorithm, topology mode, random seed, and timeout.
4. **Use bounded recovery, not repeated validation.** A normal route test
   starts one Gmsh process. A process timeout is terminal; do not repeat an
   identical command after it has consumed its full time budget. Other
   retry-eligible failures may retry with the exact same command and inputs,
   up to three total invocations. The first valid mesh wins. Do not run extra
   copies of a successful route just to measure Gmsh variability. Inspect the
   preserved per-attempt logs and artifacts before changing OneFLOW.
5. **Inspect the evidence before editing.** Compare generated GEO files,
   Gmsh commands and logs, mesh element counts, Physical Groups, and quality
   summaries. Distinguish process timeout, invalid surface mesh, and
   zero-volume-element output; they are different failure classes.
6. **Make the smallest route-scoped change.** Add a regression test for the
   demonstrated cause. Preserve successful routes and existing defaults.
7. **Verify both platforms.** Run the focused integration test on Windows and
   Linux, then run the relevant Python tests. Only then update this runbook
   from hypothesis to confirmed practice.

Do not alter the input geometry, STL triangle density, requested mesh size,
or CFD smoke configuration merely to make a test pass. The bounded retry
policy is a shared process-reliability measure, not a meshing-algorithm fix:
it uses identical inputs and options, stops immediately on success, and
reports all attempts if the three-attempt limit is exhausted.

## Regression checklist

- [ ] Confirm the generated S-bend shell is closed, connected, consistently
      oriented, and has the expected named regions.
- [ ] Confirm the region-aware STL baseline creates non-empty tetrahedra,
      boundary triangles, and all required non-empty Physical Groups.
- [ ] Confirm a successful first Gmsh invocation is accepted without launching
      another process; timeout is terminal; retry-eligible failures retry at
      most twice with unchanged inputs and options.
- [ ] Confirm each S-bend Gmsh process is bounded by max(120 seconds, 10 × measured OCC Native elapsed time) and the
      four-route CI step is bounded to 10 minutes.
- [ ] Confirm `generic_planar_cut` creates fresh inlet/outlet loops and
      that its volume mesh contains tetrahedra on both operating systems.
- [ ] Confirm all four independent routes produce valid volume meshes and
      the expected Physical Groups.
- [ ] Keep OCC Native distinct from STL-based routes in tests, GUI labels,
      reports, and documentation.
- [ ] Preserve the diagnostic artifacts and record the exact CI run and commit.

## Reference commits

These commits are useful historical waypoints, not automatic endorsements of
their resulting behavior:

- `6192a35ea1`: selected Frontal algorithm 4 for the S-bend generic-cut
  experiment.
- `6313f0f57f`: introduced the S-bend meshing runbook and CI findings.
- `0c42430d82`: documented region-aware STL topology modes.
- `2f2ceab287`: introduced a discrete-topology preservation change for the
  S-bend generic-cut path; the associated Python Tooling run
  `46535831848` still showed the route-specific failures listed above.
- `164c54134e`: current `hexin` head at the time this record was assembled;
  it contains the rollback of the later unverified manual-STL topology
  changes. The Python Tooling Gmsh matrix for this exact head has not been
  established by the runs listed above.
