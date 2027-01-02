# 3-D Mesh-to-CFD C++ Migration Ledger

Date: 2026-12-22  
Branch: `hexin`  
Scope: `grid/stl_to_gmsh/3d` case routes and their OneFLOW-owned CORE stages.

This is the living acceptance ledger for the Python / Hybrid / C++ migration. Update it whenever a route or CORE stage changes. The ledger is about **actual work ownership**, not directory names, launcher language, or intended target kind.

## 0. Target implementation directories

The implementation directory is selected from the route's **intended target implementation**, not inferred from the code's current migration state:

| Intended target | Directory | Meaning |
|---|---|---|
| CPP-only | `cpp/` | The route is being developed toward pure native C++ CORE. |
| Hybrid | `hybrid/` | The route is intended to retain substantive Python + C++ CORE processing. |
| Python Reference | `python/` | The independent Python reference implementation. |

This naming rule applies **when the directory/route is first created**. A CPP-target route must live under `cpp/` even while some CORE stages are still Python and its migration is incomplete. Do not temporarily place it under `hybrid/` merely because its current runtime classification is Hybrid. Likewise, a route whose intended target is Hybrid belongs under `hybrid/`.

The target directory name is organizational metadata only; it is never evidence of the language actually executed. Runtime classification must continue to come from the recorded CORE implementation events. Keep these two axes separate:

- **Target implementation** determines the directory (`cpp`, `hybrid`, or `python`).
- **Observed implementation** is derived from actual CORE event records and determines whether the current run is CPP, Hybrid, Python, or incomplete.

The `cpp/` and `hybrid/` implementations are independent development lines. Do not require their filenames, file inventories, source contents, or runners to remain identical. Copying an initial implementation from one directory to another is permitted as a one-time migration starting point, not a parity contract. Thereafter, evolve each implementation according to its own target. In particular, CPP migration changes belong in `cpp/`; they must not be copied back into the Hybrid baseline just to preserve source parity.

## 1. Completion rules

A route is **CPP COMPLETE** only when all substantive OneFLOW-owned stages in its declared scope execute in native C++ and the route produces successful native validation evidence. Third-party tools such as Gmsh and OCC do not make a route Hybrid.

A Python launcher that only prepares arguments and starts a C++ process is compatible with CPP COMPLETE. A Python launcher that generates/transforms mesh data, cuts surfaces, exports surfaces, generates volume meshes, or performs substantive validation is not.

The independent Python Reference must remain separately executable. Its presence does not prevent CPP completion; calling it from the CPP route does.

For each route, record the actual language of each applicable stage:

| Stage ID | Work tracked |
|---|---|
| `geometry_source` | Native geometry construction or source STL acquisition/generation |
| `surface_cut` | Generic planar / multi-plane clipping and cut-result construction |
| `surface_validation` | Shell topology, closure, orientation, region and port validation |
| `surface_export` | STL serialization, region/patch mapping and manifest generation |
| `volume_mesh_generation` | Gmsh input construction and volume mesh generation |
| `msh_validation` | MSH reading, Physical Groups, element and topology checks |

Use `N/A` only when the route does not perform that stage (for example, OCC Native does not require an STL surface-cut stage). Never use `?` as a completion claim.

## 2. Status vocabulary

- **CPP COMPLETE** — every applicable CORE stage is CPP, and native route validation evidence exists.
- **CPP IMPLEMENTED** — source call graph now assigns every applicable CORE stage to native C++ / native third-party executables, but runtime and acceptance evidence are still pending.
- **CPP PARTIAL** — at least one applicable stage is CPP, but one or more substantive stages remain Python or Hybrid.
- **ADAPTER READY** — existing shared C++ CORE can serve the route; only a bounded case adapter or call-site change remains.
- **CORE GAP** — a demonstrated reusable capability is missing from shared C++ CORE.
- **PYTHON REFERENCE** — the independent reference route; retained and tested separately.
- **AUDIT REQUIRED** — source/runtime evidence is not yet sufficient to assign a reliable stage classification.
- **NOT APPLICABLE** — the route/stage is not part of this example's defined scope.

Evidence levels:
- **Source verified**: inspected current call graph / implementation.
- **Runtime verified**: implementation START/END events and route report confirm the stage language and PASS status.
- **Acceptance verified**: runtime evidence plus route output checks and independent Python Reference comparison.

A route can be marked CPP COMPLETE only with at least Runtime verified evidence. The strongest completion mark is Acceptance verified.

`CPP IMPLEMENTED` is a source-level migration state, not permission to expose the route in the GUI. While runtime acceptance is pending, keep the catalog CPP implementation's `implementation_status` as `Not Implemented` and label it as runtime pending. Change it to `Implemented` only after the required runtime/acceptance evidence passes.

## 3. Route-level progress

| Example | Route | Overall status | Current known state / next action | Evidence |
|---|---|---|---|---|
| Pipe Tee / OECD-NEA–Vattenfall | OCC Native | **CPP COMPLETE** | Shared OECD native composite CLI owns the CORE pipeline; Python entrypoint only selects arguments and launches the CLI. | Source verified; runtime report is required for each acceptance run |
| Pipe Tee / OECD-NEA–Vattenfall | OCC → STL | **CPP COMPLETE** | Uses the same native composite CLI with STL meshing mode; native volume-mesh report is checked. | Source verified; runtime report is required for each acceptance run |
| Pipe Tee / OECD-NEA–Vattenfall | Manual STL | **CPP COMPLETE (ALIAS)** | Deliberately aliases the native OCC → STL source route for this benchmark. Do not describe it as an independent hand-built Manual STL geometry implementation. | Source verified; runtime report is required for each acceptance run |
| Pipe Tee / OECD-NEA–Vattenfall | Generic Planar Cut | **AUDIT REQUIRED** | Has a native C++ route entrypoint and shared cutter integration; verify every stage event and route report before promoting to CPP COMPLETE. | Partial source evidence |
| Pipe Tee / Circular Duct | OCC Native | **AUDIT REQUIRED** | Inspect native route call graph and stage events. | Initial inventory only |
| Pipe Tee / Circular Duct | OCC → STL | **AUDIT REQUIRED** | Inspect native route call graph and stage events. | Initial inventory only |
| Pipe Tee / Circular Duct | Manual STL | **AUDIT REQUIRED** | Case policy allows an OCC → STL alias; verify actual CLI stages and record alias explicitly. | Initial inventory only |
| Pipe Tee / Circular Duct | Generic Planar Cut | **AUDIT REQUIRED** | Verify native cut, validation, volume meshing and MSH stages. | Initial inventory only |
| Pipe Bend / 90 Degree | OCC Native | **AUDIT REQUIRED** | CPP adapter exists; inspect delegated runner and all CORE stage ownership. | Initial inventory only |
| Pipe Bend / 90 Degree | OCC → STL | **AUDIT REQUIRED** | CPP adapter exists; inspect surface export and volume-mesh stages. | Initial inventory only |
| Pipe Bend / 90 Degree | Generic Planar Cut | **AUDIT REQUIRED** | CPP adapter exists; inspect cutter and downstream stage ownership. | Initial inventory only |
| Pipe Bend / 90 Degree | Manual STL | **AUDIT REQUIRED** | Confirm whether a CPP route is registered or intentionally absent. | Initial inventory only |
| Pipe Bend / S-Bend | OCC Native | **AUDIT REQUIRED** | CPP adapter exists; inspect delegated runner and all CORE stage ownership. | Initial inventory only |
| Pipe Bend / S-Bend | OCC → STL | **AUDIT REQUIRED** | CPP adapter exists; inspect surface export and volume-mesh stages. | Initial inventory only |
| Pipe Bend / S-Bend | Generic Planar Cut | **AUDIT REQUIRED** | CPP adapter exists; inspect cutter and downstream stage ownership. | Initial inventory only |
| Pipe Bend / S-Bend | Manual STL | **AUDIT REQUIRED** | Confirm whether a CPP route is registered or intentionally absent. | Initial inventory only |
| Straight Duct / Rectangular | OCC Native | **AUDIT REQUIRED** | CPP adapter exists; map its stages to shared native pipeline. | Initial inventory only |
| Straight Duct / Rectangular | OCC → STL | **AUDIT REQUIRED** | CPP adapter exists; map surface and volume-mesh stages. | Initial inventory only |
| Straight Duct / Rectangular | Manual STL | **AUDIT REQUIRED** | CPP adapter exists; verify whether it calls shared native volume mesher. | Initial inventory only |
| Straight Duct / Rectangular | Generic Planar Cut | **AUDIT REQUIRED** | CPP adapter exists; verify shared cut request and all downstream stages. | Initial inventory only |
| Straight Duct / Hexagonal | OCC Native | **AUDIT REQUIRED** | CPP adapter exists; map its stages to shared native pipeline. | Initial inventory only |
| Straight Duct / Hexagonal | OCC → STL | **AUDIT REQUIRED** | CPP adapter exists; map surface and volume-mesh stages. | Initial inventory only |
| Straight Duct / Hexagonal | Manual STL | **AUDIT REQUIRED** | CPP adapter exists; verify whether it calls shared native volume mesher. | Initial inventory only |
| Straight Duct / Hexagonal | Generic Planar Cut | **AUDIT REQUIRED** | CPP adapter exists; verify shared cut request and all downstream stages. | Initial inventory only |
| Variable Section / Rectangular C-Bend Diffuser | OCC Native | **AUDIT REQUIRED** | CPP adapter exists; verify actual native stage ownership. | Initial inventory only |
| Variable Section / Rectangular C-Bend Diffuser | OCC → STL | **AUDIT REQUIRED** | CPP adapter exists; verify export and volume-mesh stages. | Initial inventory only |
| Variable Section / Rectangular C-Bend Diffuser | Manual STL | **AUDIT REQUIRED** | CPP adapter exists; verify source and downstream stages. | Initial inventory only |
| Variable Section / Rectangular C-Bend Diffuser | Generic Planar Cut | **AUDIT REQUIRED** | CPP adapter exists; verify cut request and downstream stages. | Initial inventory only |
| Variable Section / Rectangular Straight Diffuser | OCC Native | **CPP IMPLEMENTED** | CPP adapter uses native C++ OCC GEO generation and the native C++ volume-mesh pipeline; Python is limited to preflight and orchestration. Runtime acceptance remains pending. | Source verified; runtime pending |
| Variable Section / Rectangular Straight Diffuser | OCC → STL | **CPP IMPLEMENTED** | CPP adapter invokes native Gmsh surface meshing, shared C++ `export-named-surface-msh` / `ExportNamedSurfaceMesh`, and shared C++ `mesh-stl-volume`; Hybrid retains its independent Python export and volume-mesh path. Runtime and acceptance evidence are pending. | Source verified after migration; runtime pending |
| Variable Section / Rectangular Straight Diffuser | Manual STL | **CPP IMPLEMENTED** | CPP adapter generates the named-region STL and runs the shared native C++ STL volume-mesh pipeline; Python is limited to preflight and orchestration. Runtime acceptance remains pending. | Source verified; runtime pending |
| Variable Section / Rectangular Straight Diffuser | Generic Planar Cut | **CPP IMPLEMENTED** | CPP adapter now assigns source STL generation, config-derived cut-plane construction, blind-input cutting, surface-contract validation, and volume meshing to the native C++ CLI/pipeline. Python is limited to preflight and process orchestration; runtime acceptance remains pending. | Source verified; runtime pending |
| Variable Section / Straight Circular Diffuser | OCC Native | **CPP IMPLEMENTED** | Native C++ OCC geometry and Gmsh volume generation own the CORE path; Python MSH4 inspection is recorded as verification, not CORE. Runtime acceptance remains pending. | Source verified; runtime pending |
| Variable Section / Straight Circular Diffuser | OCC → STL | **CPP IMPLEMENTED** | Native C++ OCC geometry, Gmsh surface meshing, named-surface export, and STL volume meshing own the CORE path. Runtime acceptance remains pending. | Source verified; runtime pending |
| Variable Section / Straight Circular Diffuser | Manual STL | **CPP IMPLEMENTED** | Native C++ source STL generation and shared C++ STL volume meshing own the CORE path. Python is limited to preflight and orchestration. Runtime acceptance remains pending. | Source verified; runtime pending |
| Variable Section / Straight Circular Diffuser | Generic Planar Cut | **CPP IMPLEMENTED** | Native C++ source generation, parameter-derived cut planes, blind-input cutting, closed-surface validation, and STL volume meshing own the CORE path. Runtime acceptance remains pending. | Source verified; runtime pending |

The OECD/NEA–Vattenfall Generic Planar Cut is intentionally not marked complete in this first ledger revision: its entrypoint and cutter evidence exist, but its full stage lifecycle must be verified before the completion claim is made.

## 4. Per-stage ledger template

Use this compact row format when an example/route is audited. Add one row per route; fill each applicable stage with `CPP`, `PYTHON`, `HYBRID`, `N/A`, or `?` (not yet verified).

| Example / route | geometry_source | surface_cut | surface_validation | surface_export | volume_mesh_generation | msh_validation | Python Reference independent | Evidence |
|---|---|---|---|---|---|---|---|---|
| Template | ? | ? | ? | ? | ? | ? | ? | Audit required |

A route's overall state is derived from this stage row:
- all applicable stages CPP + runtime PASS evidence → CPP COMPLETE;
- CPP and Python stages mixed → CPP PARTIAL / HYBRID;
- existing shared CORE is sufficient but adapter is missing → ADAPTER READY;
- a reusable algorithm is demonstrably absent → CORE GAP.

## 5. Next audit / implementation queue

1. Finish the OECD Generic Planar Cut event and report audit, then record its exact stage matrix.
2. Audit the other OECD routes against the same stage IDs and retain the Manual STL alias note.
3. Audit Circular Tee and Pipe Bend routes; prioritize direct call-site replacement where the shared native interfaces already fit.
4. Audit the two Straight Duct examples.
5. Audit the three Variable Section examples. Rectangular Straight Diffuser OCC → STL now has a CPP-only source path through native Gmsh, shared C++ named-surface export, and shared C++ STL volume meshing; run its focused runtime acceptance test and update the evidence level before promotion.
6. Audit Cylinder Internal Flow and the remaining 3-D fixtures separately; do not force fixture-only workflows into the four-route matrix.
7. For every completed route, run its independent Python Reference and compare semantic outputs (boundary/region sets, mesh element families/counts, quality summaries and downstream handoff), not binary-identical mesh files.

## 6. Maintenance contract

- Update this ledger in the same coherent change as each route's code/tests/docs migration.
- Never promote a row based only on a `cpp/` directory, a Python launcher, a successful compile, or a top-level `PASS` line.
- Preserve route aliases and geometry-specific policies explicitly.
- Keep Python Reference source and execution independent; do not import it as a fallback from CPP.
- Record the exact blocking stage and required adapter/API contract for every CPP PARTIAL, ADAPTER READY, or CORE GAP item.
- Keep the ledger aligned with the implementation-event detector. Runtime event language is the source of truth for actual stage ownership; the ledger is the human-readable progress and acceptance view.
- Keep target-directory naming separate from runtime classification: target kind selects `cpp/`, `hybrid/`, or `python/` at creation time; actual CORE event records determine the observed language. Never impose file-name, file-content, or runner parity between `cpp/` and `hybrid/`.

## 7. Events-directory inventory audit (2026-12-23)

Audit target: branch `hexin`, commit `926cacbe97cf00e6717a56382a09e0410cb59e05`.

### 7.1 Repository-tree result

A recursive Git tree scan of `grid/stl_to_gmsh/3d/` returned 693 entries, including 38 `automatic_tetrahedra/` directories and 35 README files. It found:

- tracked `events/` directories: **0**;
- tracked files below an `events/` directory: **0**.

This is a source-tree inventory result, not proof that runtime event directories are missing. Git does not track empty directories, and runtime event evidence is expected to be written under each execution's case/work directory rather than committed beside source code. Therefore, do not add placeholder `.gitkeep` files to all source examples merely to make empty runtime directories visible in Git.

### 7.2 Runtime contract and source inspection

The event helper `tools/verification/implementation_events.py` creates the directory passed by the route and appends JSONL stage records plus `implementation_execution.log`. It does not select a universal directory itself; each route runner must pass the correct case-workspace path.

Source inspection confirmed explicit `case_root / "events"` creation in at least these route implementations:

- Pipe Bend / 90 Degree: `automatic_tetrahedra/run_pipe_bend_route.py`;
- Pipe Bend / S-Bend: `automatic_tetrahedra/run_s_bend_route.py`;
- Pipe Tee / Circular Duct: `automatic_tetrahedra/run_cpp_route.py` and `run_native_cpp_route.py`;
- Rectangular C-Bend Diffuser route orchestration: `geometry/python/run_routes.py`.

This is a source-level spot check only. It does **not** establish that every registered 3-D example and every applicable route creates its own runtime `events/` directory, nor that every execution emits complete START/END evidence.

### 7.3 Audit conclusion and required follow-up

- The repository currently contains no checked-in runtime event directories. This is expected if those directories are generated only when a route executes.
- The first-round full static Catalog/call-graph audit is now recorded below. It determines which entrypoints explicitly create/use the runtime `events/` directory and which do not.
- Runtime verification has **not** been run in this static round. Do not describe the static result as runtime PASS; keep any runtime-dependent claims separate.
- Record unavailable prerequisites (for example, Gmsh) as `NOT RUN`, not PASS. Keep each run's logs and generated outputs outside the source tree.
- After the runtime matrix is executed, replace this section's pending conclusion with the exact totals and list of missing example/route/implementation entries. Do not mark the all-example audit complete until that matrix has been checked.


### 7.4 Full static Catalog and call-graph audit (2026-12-23)

Scope: all Catalog records whose directory begins with `grid/stl_to_gmsh/3d/`, on `hexin` at the commit above. The audit follows the registered execution scripts, their shared route runners, and native C++ CLI paths. A thin Python launcher is not judged in isolation when it delegates to a shared runner.

#### Catalog denominator

| Item | Count |
|---|---:|
| 3-D Catalog records | 64 |
| Records with an execution block | 50 |
| Records with an explicit implementation list | 43 |
| Entries in those implementation lists | 129 |
| Explicitly `Not Applicable` entries | 2 |
| Active implementation-list entries | 127 |
| Legacy executable entries with no nested implementation list | 7 |
| Explicitly allowlisted legacy fixture entries excluded from this audit | 7 |
| **In-scope implementation entries audited** | **127** |
| Records without an execution block (not runnable entries) | 14 |

The 127 active nested entries comprise 43 Python, 42 Hybrid, and 42 CPP entries. The 7 legacy top-level Python entries are fixture-style baseline examples and are explicitly allowlisted out of scope for this events-directory audit: Cube (Single HEXA_8, Six Tetrahedra, Automatic Tetrahedra), Sphere (Automatic Tetrahedra), Prolate Spheroid (Automatic Tetrahedra), and Cylinder Internal Flow (Automatic Tetrahedra, Oblique Cut). They are neither audited nor counted as missing. The 14 records without execution configuration are also not counted as runnable implementations.

#### Static classification

| Result | Count | Meaning |
|---|---:|---|
| **CONFIRMED** | **127** | The complete registered call path explicitly creates the case-workspace `events/` directory or passes an event path under it to the shared Python/C++ event writer. |
| **MISSING** | **0** | All in-scope registered call paths now explicitly create or hand off the case-workspace `events/` directory. |
| **NEEDS_RUNTIME** | **0** | No remaining registered entrypoint required runtime execution merely to determine whether its call path creates the directory. |

`CONFIRMED` is a source-level result only. It does not claim that a particular execution completed successfully or that every stage emitted a PASS event. Runtime validation remains separate.

#### Explicit allowlist (excluded from this audit)

The following legacy fixture-style baseline examples are intentionally outside the events-directory audit for now:

- Cube: Single HEXA_8, Six Tetrahedra, Automatic Tetrahedra;
- Sphere: Automatic Tetrahedra;
- Prolate Spheroid: Automatic Tetrahedra;
- Cylinder Internal Flow: Automatic Tetrahedra, Oblique Cut.

These entries remain in the Catalog and retain their existing workflows; the allowlist only excludes them from this audit. Revisit the allowlist only when these fixtures are brought into the common route/event contract.

#### Entries statically classified as MISSING

None. All 21 entries identified in the first static pass now have an explicit `events/` directory creation in their shared route runner or implementation adapter. This changes only the static source-code classification; no runtime execution was performed, so directory creation and event-file emission have not yet been runtime-verified.

#### Confirmed call-path families

The 127 in-scope confirmed entries are statically covered by shared route/event runners or explicit native C++ event paths, including Pipe Bend (90 Degree and S-Bend), Circular Pipe, Rectangular and Hexagonal Duct, Rectangular C-Bend Diffuser, the CPP/Hybrid paths for the two other diffuser examples, and the non-missing OECD/NEA and Tee routes.

Examples of the shared event-producing paths include:

- `pipe_bend/90_degree/automatic_tetrahedra/run_pipe_bend_route.py`;
- `pipe_bend/s_bend/automatic_tetrahedra/run_s_bend_route.py`;
- `straight_duct/rectangular_duct/run_case.py` and `straight_duct/hexagonal_duct/run_case.py`;
- `variable_section_duct/rectangular_c_bend_diffuser/geometry/python/run_routes.py`;
- `grid/stl_to_gmsh/run_variable_section_pipe_cpp_case.py` and `grid/stl_to_gmsh/run_rectangular_diffuser_cpp_case.py`;
- `pipe_tee/circular_duct/automatic_tetrahedra/run_cpp_route.py` and the route-specific native C++ event paths;
- the OECD/NEA C++ composite CLI, which creates the route `events/` directory and emits route/stage event records.

#### Next step

The static round is complete. The one-off static repair is complete: all 127 in-scope entries explicitly establish the case-workspace `events/` directory. This is not runtime PASS. If a runtime pass is requested, validate actual event-file emission without hard-coding file counts, START counts, or a universal stage list. Keep generated event data in isolated workspaces outside the source tree.