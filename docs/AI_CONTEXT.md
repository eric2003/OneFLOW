## 2026-12-27 continuation: unify deterministic engineering contract preflight

Starting `hexin` HEAD: `3cd187fef1db86b3422721266f3cfcc757ee4ca8`.

- The repository had separate deterministic checks for verification catalog/evidence,
  Case Catalog and lifecycle files, case implementation-selection wiring, and geometry
  implementation completeness. They were not composed into one local command.
- The preflight now composes those existing validators without maintaining a duplicate
  case/route allowlist. It is read-only and does not invoke Gmsh, mesh generation,
  compilation, or CFD.
- Structural mismatches, missing implementation declarations, build-registration gaps,
  and unregistered geometry runners block the gate. An explicitly declared
  `Not Implemented` capability with a reason is a warning rather than a malformed
  contract.
- Entry point: `python -m tools.verification.preflight`. The Change Gate consumes
  the same result before selecting affected Python tests.
- Focused tests cover warning/error classification. Local execution is unavailable
  in this GitHub-only editing session; exact-commit Python Tooling and platform CI
  must verify the change.

Next: inspect exact-commit CI and then add the preflight as an independent GUI action;
keep it separate from heavier numerical and external-tool validation gates.

---

## 2026-12-22 continuation: filesystem identity in cross-platform Gmsh validation

Starting `hexin` HEAD: `687cd4dc058b6ef2ef2b09d1a3824b5a15c65391`.

- The preceding Windows and macOS Python-tooling failure came from comparing the
  spelling of a Gmsh executable path rather than the filesystem object it identified.
  Windows 8.3 aliases (such as `RUNNER~1` / `runneradmin`) and macOS
  `/var` / `/private/var` aliases are known platform behavior, not exceptional CI
  conditions.
- The durable path contract already lives in
  `docs/DEVELOPMENT_PRINCIPLES.md`: use filesystem identity for existing paths,
  and use the owning path utility for normalized-path policy and missing descendants.
- The Gmsh preflight regression now checks `Path.samefile()`; the shared path utility
  already has a Windows 8.3 alias test. This continuation removes a duplicate
  same-named Gmsh version test and adds coverage for resolved filesystem aliases.
- The relevant tests are registered in the existing Python test runner. No new
  platform-specific runtime branch or GUI dependency is introduced.
- Validation status for this slice: source and test changes are prepared; local execution
  is unavailable in this GitHub-only editing session. Exact-commit Actions results remain
  pending and must be checked separately.

Next: inspect the exact-commit Windows, macOS, and Linux Python-tooling results. If
another path assertion fails, classify whether it tests spelling, normalization,
containment, or filesystem identity before changing it.

---

<!-- Entry point. Added 2026-11-08 so a fresh session finds the right mainline,
     the fixed cluster paths and the trap list before reading 600 lines of history. -->

## 2026-12-21 continuation: bring macOS CI to full Ubuntu parity

Starting `hexin` HEAD: `81f0f44e44a33ab23381a9464aa090094f8a49a2`.

- The previous macOS workflow was a GUI/contract-focused job with a partial native
  geometry build. It did not mirror Ubuntu's complete default build/install, CTest,
  Python mesh/export/contract suites, installed OneFLOW regression, pinned Gmsh
  integration, OECD/NEA native C++ route acceptance, or opt-in S-bend Mesh-to-CFD graph.
- The updated macOS workflow carries the Ubuntu validation graph forward, adapting
  Apple Clang, Homebrew dependency paths, macOS dynamic-library loading, and the pinned
  Gmsh macOS application bundle. Existing macOS GUI smoke checks remain included.
- The shared Gmsh setup action now supports macOS with architecture-matched Gmsh 4.15.2
  DMGs, checksum verification, and cache reuse.
- Status at documentation update: workflow definitions implemented; macOS runtime
  execution and exact-commit Actions results remain unverified until CI completes.
- Deferred: source-file dependency metadata refactor. This parity slice does not broaden
  optional-dependency condition compilation beyond enabling the same MPI/CGNS/METIS
  feature set as Ubuntu.

Next: inspect exact-commit macOS logs and fix concrete platform-specific failures without
weakening or dropping Ubuntu-equivalent validation stages.

---

## Start here (checked 2026-11-19)

This repository carries **two independent mainlines**. Decide which one a request targets first.

**Accelerator objective: accelerate while preserving correctness.** Establish the numerical,
physical and state/communication contracts, pass the applicable correctness gates, then
demonstrate reproducible end-to-end speedup on a comparable basis. Task ordering and timing
targets are subordinate to this objective; see the development plan §0.

| Mainline | Entry | Branch |
|---|---|---|
| Runtime / case-configuration refactor (R1) | `## 1. Read this first` further down this page | `hexin` |
| **DCU accelerator mainline (3D Euler device residency)** | [`plans/oneflow-development-plan.md`](plans/oneflow-development-plan.md) + [`plans/oneflow-development-todo.md`](plans/oneflow-development-todo.md) | `dev`; `master` kept identical to upstream |

Reading order for the accelerator mainline:

1. `AGENTS.md` — branch model, gate order, measurement discipline, workspace rules.
2. `plans/oneflow-development-todo.md` — current execution slice using the Phase Plan task IDs.
3. `handoff/oneflow-current-handoff.md` — fixed paths, environment constants, and **the trap
   list in §5**. Read §5 before touching the cluster: it records each mistake that cost a round.
4. `runbooks/oneflow-kunshan-workspace-runbook.md` — single workspace layout, build recipe,
   the multi-zone fixture recipe (§1b) and the naming rules (§1c).

**Handoff means exactly two reads, both living files edited in place — never create a dated copy:**

| Question | Read |
|---|---|
| What is done, what is next | `plans/oneflow-development-todo.md` (current slice) |
| How to run it, what already burned us | `handoff/oneflow-current-handoff.md` §1–§3 (paths/constants/commands), §4 (task pointer), §5 (traps) |

For routine session closure, update the active slice in Living TODO and §4/§5 of the handoff in place.
If a change also invalidates this entry point or the long-term plan/runbook, update those
specific statements in the same slice; do not create another handoff.

Accelerator H1 milestone (2026-11-11, starting base `1d283c31a`): solver revision
`6f7a49e3d` passed target-node HIP/profiler CTest 22/22, multi-zone trace (resident
24/0/0), 200-step residual/aero comparison, CPU normal/strict 5/5 each and 50-step
HIP stability. Five paired 1/1000-step runs close MG accounting to corrected wall
within 0.34–2.14%; median wall is 11.55 ms/step on that allocation. This is diagnostic
evidence, not a new speedup claim. Exact basis and scope medians are in the historical evidence linked from Living TODO.

Opt-in `ScopedHostTimer` adds inclusive/exclusive MG-root accounting without new
synchronization. Stage/task schemas stay unchanged; `.host.tsv` gets rank/count/closure
validation. Missing `residual_zero` / `host_mirror_refresh` registrations were fixed.
Local profiler tests 6/6, task tests 58/58 and Python accounting/rank tests 4/4 each passed.
The macOS CLI stopped before CFD on an empty executable-directory result; no local CFD
pass is claimed. A full GoogleTest run was not performed.

Manual Linux Build for the solver revision exposed a pre-existing GeometryCore test-link
omission. `fb246bb3a` adds `StructuredPartition.cpp` only to that test library; production
sources/configuration/cases are identical to the tested solver revision. Local grid,
CGNS lifecycle and structured partition tests pass 21/21, 4/4 and 9/9. Linux Build passed
for `fb246bb3a` (build only); numerical gates/profile data remain tied to `6f7a49e3d`.
H1 is complete. Old attic cleanup continues in a separate CPU job; current evidence is retained.

Next accelerator slice on `dev`: **complete M6 aerodynamic acceptance for the
combined hooks**. On Kunshan, solver revision `cc1dd4b3a` passed the HIP viscous
contract (6/6). The 400-step single-DCU baseline and viscous-only arms produced
byte-identical aero and residual files. The three-step face check reported one
near-zero energy difference on step 1 (absolute `4.38e-40`) but did not count
NaN/Inf. Commit `169d59892` fixes that check: `CompareViscousFaceFlux`
(`codes/uns/include/ViscousFluxSelfCheck.h`) classifies non-finite values before the
relative comparison, labels a wall only for `bcType == SOLID_SURFACE`, prints the
per-face absolute difference, and ends each report with
`SELFCHECK result=PASS|FAIL`. Local GoogleTest 10/10, Euler-domain 15/15,
viscous-policy 24/24; the touched `UNsVisFlux` translation unit compiles.
The commit has not run on the cluster, so B.3.1 stays Partial; the combined-hook,
converged-force and multi-zone checks remain open, and so does A.4.

Do not improvise these:

| Item | Value |
|---|---|
| Cluster access | `scnet-hpc` skill at its current installed location. OpenAPI stays the default submit backend; SSH is available again since 2026-11-19 (`kseshell`/Kunshan, `zzeshell`/Central-China zone 1) after renewed keys, expiring 2027-02-05 and 2027-02-07 |
| Cluster workspace | `$HOME/oneflow/` with `src/ build/app/ fixtures/ evidence/<category>/<jobid>/ snapshots/ scripts/ logs/` (six fixed categories, runbook §1c) |
| Source transfer | `git archive` → `upload` to `snapshots/` → job unpacks into `src/OneFLOW` (no rsync: OpenAPI has no `exec`) |
| Build | `scripts/build-app.sh` — rebuilds `OneFLOW_RuntimeObjects` **then** `OneFLOW/fast` |
| Gates | `scripts/gate.slurm`, `scripts/cpu-regression.slurm`, `scripts/paired-ab.slurm` |

Measurement rules that already invalidated results once: 1000-step minimum, subtract the
1.4–1.6 s startup, never compare single samples across nodes, and report weak scaling only with
a fixed cell count per rank. Details: handoff §5 items 12–22.

## 2026-11-20 continuation: resolve mesh GoogleTest evidence declarations

The user reported 1337/1337 tests passing before this slice. That is a
pre-change baseline only; this slice only corrects contract metadata.

The verified `hexin` HEAD at the start of this slice was
`ae9802b81466870265bab4b6893c01301d1acd12`.

Priority alignment: recent work hardens GoogleTest ↔ CMake discovery and
static evidence resolution. The mesh conversion boundary contract still had
one GoogleTest entry that used a source path as `reference` instead of
`Suite.Test`, so resolution stopped at `declared` and could not bind CMake
discovery or Workbench "resolved file" navigation.

Fixed `mesh/unstructured-cgns-writer` verification entry for
`GmshTwoQuadsOneFlowTest.ConvertsTwoAdjacentQuadsThroughCgnsIntoNativeGrid`
with scope pointing at `tests/geometry/GmshTwoQuadsOneFlowTest.cpp`.

After the change, all five evidence items on that contract resolve to
repository files and matching declarations. Catalog tests:
`tools.verification.test_contract_catalog` (54) pass in this environment.

Still `declared_not_executed` at the claim level: static resolution is not
execution. Do not treat this as CFD or residual proof.

Changed files:

- `tools/verification/contracts/mesh/unstructured-cgns-writer.json`
- `docs/AI_CONTEXT.md`

Next action: keep mesh code and new Cases attached to this boundary; prefer
one more executable evidence binding (runtime/CTest discovery on the same
targets) over a new input format reader.

---

## 2026-11-16 continuation: fix post-run geometry lineage reporting

Starting `hexin` HEAD: `5a04bddd842d6b572048ffbc78d5552a1a580151`.

- A user-run 3D cylinder existing-MSH validation completed MSH staging,
  Gmsh-to-CGNS conversion, and CGNS-to-OneFLOW ingestion, but then raised
  `NameError: name 'steps' is not defined` while collecting downstream
  artifacts for the final geometry-lineage report.
- The graph declarations are held in `cases`; the final reporting block
  incorrectly referenced a stale local name `steps` after the workflow
  graph refactor.
- Added `_downstream_lineage_artifacts()` and now build the report from the
  same `cases` declarations used to create the graph. Added a focused
  regression test for CGNS and native-grid paths and their parent links.
- The reported run reached successful grid ingestion, but did not enter CFD
  solve. This fix only removes the post-run reporting exception; it does not
  claim that the CFD smoke stage ran or that physical accuracy was validated.
- Commits: `103025185e5f3d4bb6bfa26978b594695f8b7cd1` (implementation),
  `479e36c736b62e60a6c468357f8a59665edf586d` (regression test).
  Added a durable development principle requiring post-run reporting to consume
  the canonical workflow declarations (or typed plan), with report aggregation
  kept independently testable. The principle update is commit
  `a18bd60657495b1765beb303419b4cb25343455b`.
  Exact-commit CI and local Windows execution have not yet been verified.

Next: run the focused Mesh-to-CFD validation tests and inspect CI for the exact
`hexin` HEAD before treating this workflow path as verified.

---

## 2026-11-16 continuation: final geometry lineage handoff and GUI initialization fix

Starting `hexin` HEAD: `b7051a2fa23dd24b09092a483785ae58c59f6add`.

- CGNS companion lineage records now identify the exact staged MSH parent path,
  filename and checksum. Native-grid records identify the CGNS parent path,
  filename and checksum.
- Project reopen validates each sidecar against its artifact, parent artifact,
  project STL and (when present) project MSH. Replacing a CGNS artifact also
  invalidates a native-grid record linked to the previous CGNS checksum.
- The STL geometry selector now connects its change signal only after all
  dependent controls have been constructed. CI logs had exposed an early Qt
  callback during combo-box population, before the output widget existed.
- The Python Tooling workflow passed on intermediate commit
  `8572bc06a320fb79f9bb998aba48819930e70ccf` after the new project tests and
  their registry/CI entries were added. A prior run on `bb5cbca` failed because
  the GUI test lacked a local `SimpleNamespace` import; that was fixed and the
  later Python Tooling run passed.
- Exact-commit Python Tooling, Windows and Linux workflows for
  `f5421335c60c6152622e2b8b51f340b51b766646` are queued; no exact-commit pass
  or local execution is claimed.

Next: inspect exact-commit CI results and continue from the verified project
lineage lifecycle. Do not treat metadata-only non-STL registration as a
working parser, previewer or meshing adapter.

---

## 2026-11-16 continuation: verify parent links when reopening projects

Starting `hexin` HEAD: `918b6ca0a574e4c256af94b4f3f721417bc7baf0`.

- CGNS sidecars now record the staged MSH parent path, filename and checksum;
  native-grid sidecars record the corresponding CGNS parent reference.
- Mesh project reopening verifies each downstream artifact against its own
  checksum, its parent file/checksum, the current project STL checksum and
  the project MSH checksum when present.
- Replacing a CGNS file invalidates both its own lineage record and a native
  grid that refers to the previous CGNS bytes. Broken chains are not displayed
  as trusted derived artifacts.
- Expanded project lifecycle tests to cover both downstream artifacts and
  invalidation after an upstream artifact is replaced.

No local execution or exact-commit CI pass is claimed.

Next: review Python Tooling and Windows/Linux CI evidence for the lineage
and project reopen slices, then decide whether to implement the first real
non-STL geometry parser adapter.

---

## 2026-11-16 continuation: restore lineage when reopening mesh projects

Starting `hexin` HEAD: `7286c7600ffa2c658db639e9e1bc11aa2e1022e4`.

- `load_mesh_project()` now reconstructs a read-only geometry lineage from
  the project STL, its checksum-matching `.geometry.json`, the current MSH,
  and verified CGNS/native-grid sidecars under `validation/`.
- `StlToGmshDialog` displays provenance, source STL checksum, asset/generator
  identity, MSH checksum and downstream conversion artifacts for opened projects.
- Reopening a project does not trust a sidecar whose STL or derived artifact
  checksum no longer matches. Unknown history remains unknown.
- Added project reopen tests for valid lineage and tampered source manifests,
  plus a GUI test for the project lineage panel.

No local execution or exact-commit CI pass is claimed.

Next: make the Geometry Library and mesh project share an explicit project
asset reference for non-STL sources, then implement a first real non-STL
format adapter rather than broadening metadata-only claims.

---

## 2026-11-16 continuation: persist lineage beside conversion artifacts

Starting `hexin` HEAD: `8e56d3b23e592d5af9a342a73afd7d8076d62a18`.

- Successful Gmsh-to-CGNS conversion writes
  `<output.cgns>.geometry-lineage.json` with source geometry, MSH and CGNS hashes.
- CGNS-to-OneFLOW verifies the CGNS sidecar against the CGNS bytes, then
  writes the inherited lineage beside the native grid with a parent checksum.
- Sidecars do not modify binary formats. Unknown historical provenance stays
  unknown; missing or mismatched sidecars fail the handoff.
- Tests cover both artifact formats and rejection after artifact replacement.

No local execution or exact-commit CI pass is claimed.

Next: expose persisted lineage in generated mesh project open/review flows.

---

## 2026-11-16 continuation: persist lineage beside conversion artifacts

Starting `hexin` HEAD: `8e56d3b23e592d5af9a342a73afd7d8076d62a18`.

- Successful Gmsh-to-CGNS conversion now writes
  `<output.cgns>.geometry-lineage.json`, containing the verified geometry
  provenance, source STL (when available), Gmsh MSH checksum and CGNS checksum.
- CGNS-to-OneFLOW verifies the CGNS artifact checksum against its sidecar
  before accepting the lineage, then writes the inherited record beside the
  native grid and links it to the exact CGNS input checksum.
- Sidecars do not alter CGNS/native-grid binary formats. Unknown historical
  provenance remains unknown. Missing, malformed or mismatched sidecars fail
  the lineage handoff stage rather than silently claiming continuity.
- Added unit coverage for CGNS/native-grid persistence and artifact tampering.

No local execution or exact-commit CI pass is claimed yet.

Next action: add project save/open discovery of these sidecars and expose
lineage details from the generated mesh project itself, not only the validation
run. Then consider a real non-STL geometry adapter with format-specific tests.

---

## 2026-11-16 continuation: carry lineage through conversion artifacts

Starting `hexin` HEAD: `67d7083d09ecc6f93942692ea644811c5c65230a`.

- Mesh-to-CFD lineage now extends beyond the source STL and MSH: successful
  CGNS and OneFLOW native-grid outputs are included when present, each with
  its format, path, SHA-256 and parent artifact.
- The result tree renders these downstream artifacts beside the geometry
  source and mesh producer information.
- Missing downstream files are omitted rather than represented as successful
  outputs; stage status remains governed by the workflow report.

Exact-commit CI is pending. No local execution is claimed.

Next action: persist lineage on the CGNS artifact itself so it remains
available outside Mesh-to-CFD Validation, and verify the geometry import
catalog lifecycle on a clean and existing user workspace.

---

## 2026-11-16 continuation: non-STL Geometry Library import entry

Starting `hexin` HEAD: `f87c23b13b47397c6dd0a77fbe42d8ccf586de7c`.

- Added user-owned metadata registration for STEP/STP, IGES/IGS, BREP, OBJ,
  PLY, XYZ, PTS, PCD and OneFLOW `.implicit.json` files.
- Imports are content-addressed and copied below `.oneflow/geometry-library`;
  original filename and source SHA-256 are retained. Unknown dimensionality
  is null, not guessed. This does not claim parsers, preview, meshing or CAD
  reconstruction support.
- Added the explicit Python Tooling workflow step for the new asset-store tests.
- Updated the asset schema, GUI module documentation and Geometry Library details.

Exact-commit Windows, Linux, Python Tooling and documentation workflows are
pending. No local test execution is claimed.

Next action: preserve asset lineage through Gmsh-to-CGNS and project lifecycle,
then implement one actual non-STL parser/preview adapter with tests.

---

## 2026-11-16 continuation: metadata-only non-STL asset registration

Starting `hexin` HEAD: `edc101a526fda6af1e7e2a1b594e37c04017c00b`.

- Geometry Library now exposes a non-STL import action for STEP/STP, IGES/IGS,
  BREP, OBJ, PLY, XYZ, PTS, PCD and OneFLOW `.implicit.json` representations.
- Imported files are copied to the user-owned `.oneflow/geometry-library`
  store, assigned content-derived IDs and SHA-256 checksums, and shown beside
  repository assets. The source filename is recorded; unknown upstream
  authorship is not inferred.
- This is deliberately metadata-only registration. No CAD/point-cloud parser,
  preview, mesher or implicit-field evaluator is claimed. Imported dimensionality
  remains null until an adapter can establish it.
- Updated the asset schema, Geometry Library display, module README and tests.

No local test execution or exact-commit CI pass is claimed yet.

Next action: connect the geometry lineage into the Gmsh-to-CGNS artifact and
project save/open contract, then implement one real non-STL adapter (CAD or
point-cloud) with explicit capability and validation tests.

---

## 2026-11-16 continuation: Geometry lineage in Mesh-to-CFD Validation

Starting `hexin` HEAD: `356acdf416a31391821d7a0fa1ed99e36758484f`.

- The six historical 3-D cube STL Cases explicitly declare geometry
  provenance `unknown`; no generator or author has been inferred.
- Mesh-to-CFD reports now capture the source STL path and SHA-256, any
  checksum-verified `.geometry.json` asset/definition/generator metadata,
  and the derived MSH path and SHA-256.
- A malformed, missing or checksum-mismatched sidecar is not treated as
  trusted asset provenance. User-selected MSH files without a project
  source record are not incorrectly attributed to the default sphere.
- The result tree renders provenance, source surface, generator and derived
  mesh rows next to the existing stage outcomes. Focused tests cover unknown
  historical origin, valid sidecars and tampered sidecar rejection.

No local execution or exact-commit CI pass is claimed yet.

Next action: extend the same lineage envelope across Gmsh-to-CGNS and the
mesh project save/open lifecycle, then add non-STL import adapters through
the Geometry Library without advertising unsupported format operations.

---

## 2026-11-16 continuation: Geometry Library as the STL generation entry point

Starting `hexin` HEAD: `a0e860de08fcd1f7d8ddc3b2c2caa4f9e6b19780`.

- Generated STL sidecars now bind stable asset IDs to a canonical geometry
  definition snapshot and SHA-256, separate definition parameters from
  tessellation parameters, and record generator version/source path/source
  checksum plus STL checksum. The legacy `parameters` field is retained.
- The Mesh Generation hub now has one Geometry Library entry. Selecting a
  supported asset opens its matching parameter editor; assets without an
  implemented editor remain browse-only. The duplicate standalone
  Generate STL Geometry entry was removed.
- Historical STL fixtures are not retroactively attributed to the current
  generator. Source SHA-256 identifies source bytes, not a Git revision.
- Added focused generator-manifest and GUI asset-selection assertions.

The exact-commit Python Tooling, Windows and Linux workflows are pending;
no local GUI test execution is claimed.

Next action: propagate geometry provenance and representation hashes through
mesh projects and Mesh-to-CFD run reports, explicitly marking historical cube
fixture origins unknown where no source evidence exists. Then render that
lineage in the Mesh-to-CFD result panel.

---

## 2026-11-16 continuation: enforce consumer-visible text formatting checks

Starting `hexin` HEAD: `386c2adbde0ef883415ff42d65de8a570814d688`.

The Geometry Library newline defect is now treated as a repeatable review gate,
not just a one-off regression. The durable rules are in
`docs/DEVELOPMENT_PRINCIPLES.md` section 10, with explicit checks for output
format, consumer-boundary inspection, real versus escaped control characters,
section spacing, indentation, and serialization round-trips.

Expanded `tools/oneflow_gui/test_mesh_generation_dialog.py` to assert the
actual `QPlainTextEdit.toPlainText()` output has real line boundaries for
Definition, Provenance, and Representations, preserves section spacing and
indentation, and contains no unintended literal backslash escape sequences.

The test remains in the existing Python GUI test area; the C++ `tests/`
tree is unchanged. No local test or CI result is claimed for this new commit
until the focused test and the exact commit's CI are checked.

Next action: run the focused Geometry Library GUI test, then the registered
Python GUI suite and Windows/Linux CI. Apply the same consumer-boundary review
to future human-readable reports and serialization changes.

---

## 2026-11-16 continuation: resizable Mesh-to-CFD selection and 3-D cylinder input

Starting `hexin` from `d29a2f5cb95b36b543fa680707335d648def1d95`.

- The Mesh-to-CFD Case tree now gives the `Run` and `Mesh Case` columns
  interactive resize handles with useful initial widths. The result tree's
  first two columns are also resizable. The dialog starts wider, and the
  Select all / Select none buttons use a compact 26 px height.
- The cylinder is stored under the catalog's top-level `mesh_validation_inputs`
  collection rather than `cases`. The general Case Catalog validator and
  Run Development Cases therefore continue to see only executable Cases;
  Mesh-to-CFD Validation explicitly merges the two collections for its own
  selector and workflow lookup.
- Added the 3-D Cylinder Internal Flow generated MSH as an explicit
  existing-mesh validation entry. It resolves the generated file below
  `UserDataPaths.mesh_generation/cylinder_internal_flow/results/`, not in
  the repository source tree. The file is copied into the project's
  `validation/` workspace before downstream processing.
- Generic closed-surface and internal-flow cylinder validation now run the
  complete four-stage graph through `oneflow_cfd_solve`. The existing
  laminar flat-plate solver controls are reused as a smoke setup, with the
  runtime dimension overridden to 3 for 3-D meshes; this does not claim
  internal-flow physical accuracy.
- MSH4 inspection additionally requires `wall`, `inflow`, `outflow` (2-D)
  and `fluid_domain` (3-D) Physical Groups where declared. Existing-mesh
  paths remain relative paths contained below the user mesh-generation root.
- Tests cover catalog visibility, 3-D grouping, complete CFD stage construction,
  output artifact naming, and user-workspace path containment.

CI and GUI runtime verification are pending for this slice. In particular,
the Qt column drag handles should be checked interactively after pulling.

---

## 2026-11-16 continuation: Mesh-to-CFD result panel

Starting hexin HEAD: cbff9c452722e577dde6db05a822b68b1a95f56a.

Added a compact result tree to Mesh-to-CFD Validation. The worker reads the
machine-readable run report after each process exits and emits its stage
records to the dialog. Each selected Case appears as a parent row with
PASS/FAIL/NOT_RUN/NOT_CHECKED child rows and the stage message. The live log
remains available separately.

Added a pure report-row adapter and tests for the GUI data contract. The
dialog still treats the subprocess exit code as authoritative for the
overall process result; report data supplies stage-level detail.

No local test or CI result is claimed until the corresponding workflow run
for the commit is checked.

---

## 2026-11-16 continuation: shared conversion and Mesh-to-CFD run reports

Starting hexin HEAD: f173038a364fa1443c87f52a7431ef32d36c74ad.

Extended the shared oneflow.run-report version 1 envelope beyond STL-to-Gmsh:

- Gmsh-to-CGNS writes a per-mesh run-report JSON, plus an explicit terminal
  SUCCESS summary and a human Markdown heading. It distinguishes successful
  MSH reading / CGNS writing from CGNS read-back, mesh quality, and CFD checks
  that are not performed by this command.
- Mesh-to-CFD Validation maps workflow graph results into the common
  PASS/FAIL/NOT_RUN/NOT_CHECKED vocabulary and writes the same report envelope.
  The report records mesh generation, Gmsh-to-CGNS, CGNS-to-OneFLOW, and CFD
  smoke stages, with quality and physical accuracy left NOT_CHECKED.
- The workflow report keeps per-step messages and metadata; the CLI prints
  the same stage states, which are visible in the GUI's captured output.
- Added focused Python graph-to-report tests and C++ conversion report
  assertions. Updated the run-result contract, Mesh-to-CFD documentation,
  and Gmsh-to-CGNS README.

No claim of local execution or CI success until the new commit's tests and
workflow results have been checked.

Next action: add a compact structured result panel to Mesh Generation GUI,
while preserving detailed logs and paths.

---

## 2026-11-16 continuation: human-first mesh run reports

The verified starting hexin HEAD was
ebdd38891004c29c79180c3502f864213381ef67.

Implemented the first adapter of a versioned run-result contract for
grid/stl_to_gmsh/generate_volume_mesh.py:

- concise terminal verdict and stage results instead of dumping the full JSON;
- explicit PASS, FAIL, NOT_RUN, and NOT_CHECKED stage states;
- process status and exit code in the JSON report;
- failure reports with the failed stage and actionable error text;
- stale report invalidation before each run and atomic report replacement;
- preserve the legacy validated and mesh detail fields for compatibility;
- explicitly mark tetrahedron mesh-quality acceptance as NOT_CHECKED.

Added the run-result contract document and focused success/failure tests.
The Python tooling workflow runs the new test on Linux and Windows. This
record describes implementation scope; test and CI outcomes must be updated
only after checking the exact resulting commit.

Changed files:
- grid/stl_to_gmsh/run_report.py (new)
- grid/stl_to_gmsh/generate_volume_mesh.py
- grid/tests/python/stl_to_gmsh/test_run_report.py (new)
- .github/workflows/python-tools.yml
- grid/stl_to_gmsh/README.md
- docs/source/run_result_reporting.rst (new)
- docs/source/index.rst
- docs/reports/README.md
- docs/AI_CONTEXT.md

Focused validation:
python -m unittest grid.tests.python.stl_to_gmsh.test_run_report
and the existing STL-to-Gmsh Python suites. CI status for the resulting
commit must be checked before claiming platform validation.

Next action: apply the same envelope to Gmsh-to-CGNS and Mesh-to-CFD
Validation, keeping mesh-quality and physical-validation claims distinct
from successful conversion execution.

---

## 2026-11-07 continuation: mesh boundary algorithm note and contract references

The user reported 1269/1269 tests passing before this slice. Documentation and
contract metadata only; no claim of new solver verification.

The verified `hexin` HEAD at the start of this slice was
`11808345aae617b4553b8f48378931c2397aefe9`.

Priority-1 follow-through after the conversion-boundary subsection:

1. Document the triangle area / signed-XY orientation diagnostic used in Gmsh
   conversion QA reports with explicit formulae, limits (not a read failure,
   not a flux-orientation contract), and pointers to computational-geometry
   and CGNS interchange practice.
2. Point `mesh/unstructured-cgns-writer` references at the boundary subsection
   and at CGNS SIDS / Gmsh MSH manuals so Workbench Reference navigation and
   Sphinx stay aligned.

Changed files:

- `docs/source/mesh_architecture.rst`
- `tools/verification/contracts/mesh/unstructured-cgns-writer.json`
- `docs/AI_CONTEXT.md`

No C++ behavior change. Focused check: confirm JSON still loads in the
contract catalog if convenient.

Next action: bind or refresh executable evidence for the mesh architecture
tests without opening a new input format; or add one more topology Case that
exercises the same boundary.

---

## 2026-11-07 continuation: shared unstructured mesh conversion boundary (docs)

The user reported 1269/1269 tests passing before this slice. That is a
pre-change baseline only; this slice is documentation consolidation and does
not claim new executable verification.

The verified `hexin` HEAD at the start of this slice was
`026295060c20606be62166fa2656896e2ad96ab8`.

Priority-1 consolidation: document the shared unstructured mesh conversion
boundary as a stable architectural contract so further Gmsh/SU2/CGNS local
work does not drift into ad-hoc coupling.

Added a dedicated subsection in `docs/source/mesh_architecture.rst`:

- boundary statement (format identity ≠ internal mesh model);
- ownership table (readers / staging / writer / Plot3D / BC map);
- proves vs does_not_prove aligned with
  `mesh/unstructured-cgns-writer`;
- pointer to the machine-readable contract and architecture tests;
- external references (CGNS SIDS, Gmsh MSH, VTK cell types as staging only).

`docs/source/grid_conversion_cases.rst` now points Case authors at that
subsection so runnable Cases exercise the boundary without redefining it.

No C++ or Python executable behavior was changed in this slice.

Changed files:

- `docs/source/mesh_architecture.rst`
- `docs/source/grid_conversion_cases.rst`
- `docs/AI_CONTEXT.md`

Focused validation: Sphinx build of the mesh pages if available; no new
unittest module is required for pure documentation.

Next action after review: keep mesh code changes attached to this boundary
(contract + tests + this page). Prefer one more verified route or evidence
binding over new format readers.

---

## 2026-11-06 continuation: Case Contract Workbench residual runner linkage

The user reported 1259/1259 tests passing before this slice. That is a
pre-change baseline only; do not claim the new slice passed locally.

The verified `hexin` HEAD at the start of this slice was
`9f8b35753db804e6acaab24ec3007f30aa9749ab`.

Wired the Case Contract Workbench action **Run in case runner...** so it opens
`CaseContractRunDialog` with an explicit `contract_ids=(summary.id,)` link.
The dialog launches the residual runner (`test/test.py`) for the single case
declared by the contract, then calls `capture_case_execution`.

Pure helpers live in `tools/oneflow_gui/case_contract_run.py`:

- suite entry mapping from repository-relative case paths;
- residual-runner argv construction;
- single-case suite file preparation;
- subprocess launch + durable log + explicit contract capture.

Contract links are never inferred from case names or directory paths. A zero
process exit code is treated as residual/file success only when the residual
runner itself returns success; capture still records comparison failure
semantics via the Case execution capture boundary.

Changed files:

- `tools/oneflow_gui/case_contract_run.py` (new)
- `tools/oneflow_gui/case_contract_run_dialog.py` (new)
- `tools/oneflow_gui/contract_workbench_dialog.py`
- `tools/oneflow_gui/test_case_contract_run.py` (new)
- `tools/oneflow_gui/test_contract_workbench_dialog.py`
- `tools/oneflow_gui/test_runner.py`
- `docs/AI_CONTEXT.md`

Focused validation required:

```
python -m unittest tools.oneflow_gui.test_case_contract_run
python -m unittest tools.oneflow_gui.test_case_execution_capture
python -m unittest tools.oneflow_gui.test_contract_workbench_dialog
python -m unittest tools.oneflow_gui.test_test_inventory
```

No full CFD residual suite was executed by the assistant. The 1259/1259 result
predates these changes. Validate focused tests and full local suite on Windows
before treating the Workbench action as production evidence.

Next action after validation: optionally surface linked Case ExecutionRecords
in the Case Verification tab with the same linked/unlinked split already used
for Workflow, without adding a second runner.

---

## 2026-11-06 continuation: Case contract execution evidence linkage

The user reported 1259/1259 tests passing before this slice. That is a
pre-change baseline only; do not claim the new slice passed locally.

The verified `hexin` HEAD at the start of this slice was
`3809c0bce0ffc0bd0e0c934ea33e4db502ec7294`.

Added `capture_case_execution` as the Case-domain counterpart of
`capture_workflow_execution`. It accepts an explicit residual-runner style
run payload (command, return code, files_ok / residual_ok /
required_outputs_ok, working directory, timestamps, optional artifacts and
residual baseline path) and appends a single schema-v1 ExecutionRecord.

Contract links are accepted only when the caller passes `contract_ids`
explicitly. Matching case names, directory paths, or residual baseline
entries never create a contract link. A process exit code of zero does not
override a failed file or residual comparison.

Focused unit coverage lives in
`tools/oneflow_gui/test_case_execution_capture.py` and exercises:

- successful launch with explicit contract ID and hashed artifacts;
- refusal to record unlaunched / skipped cases;
- comparison failure recorded as failed even when exit code is zero;
- empty contract_ids remaining empty (no name/path inference).

This slice does not yet wire a Contract Workbench "Run in case runner..."
action or modify `test/test.py`. The capture function is the durable
evidence boundary; UI and residual-runner integration follow after local
validation of this capture contract.

Changed files:

- `tools/oneflow_gui/execution_capture.py`
- `tools/oneflow_gui/test_case_execution_capture.py` (new)
- `tools/oneflow_gui/test_runner.py` (register Case execution evidence tests)
- `docs/AI_CONTEXT.md`

Focused validation required:

```
python -m unittest tools.oneflow_gui.test_case_execution_capture
python -m unittest tools.oneflow_gui.test_test_inventory
python -m unittest tools.oneflow_gui.test_workflow_execution_capture
python -m unittest tools.verification.test_contract_catalog
```

No local full suite was run by the assistant. The 1259/1259 result
predates these changes. The slice remains unverified until focused tests
and full Windows/Debug CTest pass.

Next action after validation: wire an explicit Case Contract Workbench
action that launches the residual runner (or reuses the existing case
database runner) and passes the stable Case contract ID into
`capture_case_execution`. Do not infer the link from case names or paths.

---

## 2026-11-02 continuation: workflow execution evidence linkage

The user reported 1156/1156 tests passing before this slice. That is a
pre-change baseline only; do not claim the new slice passed locally.

The verified `hexin` HEAD at the start of this slice was
`d48264bfb53d2b0d442529f58d4c2be220bbdb9a`.

Added an explicit `Run in workflow runner...` action to the Workflow
Contract Workbench. It loads the checked-in RAE2822 workflow definition and
passes the stable contract ID to the existing WorkflowDialog. It does not
auto-run: the user must choose the executable/base directory and press Run.

The workflow process worker now retains per-step command, source directory,
working directory, timestamps, exit code, and declared output paths.
`capture_workflow_execution` appends immutable schema-v1 ExecutionRecords
for launched processes. It links the contract only when the runner was opened
from that contract action. Blocked or pre-launch steps remain in
WorkflowRunRecord history and are not fabricated as process runs. A process
exit code of zero does not override a failed declared-output check.

The existing Contract Workbench Verification view already separates linked
from unlinked execution history and displays revision freshness. Each step
record now carries the parent workflow run ID as an additive optional
invocation_id, preserving stable test_id semantics and backward compatibility.
The local record is not a signed SLSA provenance attestation. This slice
connects actual Workflow runs to that existing view; it does not add a second
workflow runner.

Changed files:
- `tools/oneflow_gui/execution_capture.py`
- `tools/oneflow_gui/workflow_dialog.py`
- `tools/oneflow_gui/contract_workbench_dialog.py`
- `tools/oneflow_gui/test_workflow_execution_capture.py` (new)
- `tools/oneflow_gui/test_contract_workbench_dialog.py`
- `tools/oneflow_gui/test_test_inventory.py`
- `tools/oneflow_gui/test_runner.py` (explicit Python unittest registry)
- `.github/workflows/python-tools.yml`
- `docs/plans/verification-contract-workbench.md`
- `docs/source/workbench_architecture.rst`
- `tools/verification/README.md`

Focused validation required:
`python -m unittest tools.oneflow_gui.test_workflow_execution_capture`
`python -m unittest tools.oneflow_gui.test_contract_workbench_dialog`
`python -m unittest tools.oneflow_gui.test_workflow_repository`
`python -m unittest tools.oneflow_gui.test_workflow_graph_runner`
`python -m unittest tools.oneflow_gui.test_test_inventory`

No local test suite was run by the assistant. The 1156/1156 result
predates these changes. The slice remains unverified until Windows focused
and full tests pass.

Next action after validation: add comparable explicit execution linkage for
Case contracts, using the existing case database/regression runner records.
Do not infer a contract link from matching case names or paths alone.

---

## 2026-11-02 continuation: first typed Workflow contract

The user reported 1156/1156 tests passing before this slice. This is the
pre-change baseline only; no local test result is claimed for the changes
below.

Inspected the actual `hexin` HEAD:
`e8369e5b09cfab84cb88c324df3b62a6b33731df`.

Added the first Workflow-domain contract using the checked-in
`tools/oneflow_gui/examples/rae2822_multicase.json` example. The typed payload
records the mesh producer, Roe-SA consumer, direct dependency, stable artifact
ID, producer output path, and consumer `gridFileName` parameter binding.

The Qt-independent catalog now validates safe relative paths, unique step and
artifact IDs, producer resolution, direct dependency edges, and consistency
between the typed payload and the checked-in workflow definition. It does not
duplicate topological sorting or runner behavior. Those remain owned by the
existing workflow planning and graph execution services.

The Contract Workbench domain hub now exposes Workflow. Its Workflow Graph tab
shows the declared steps and artifact bindings and provides read-only access to
the source definition. Linked Python plan/runner tests remain
`linked_not_executed`; no workflow or CFD execution is inferred.

Changed files:
- `tools/verification/contract_catalog.py`
- `tools/verification/test_contract_catalog.py`
- `tools/verification/contracts/workflow/rae2822_grid_to_solver.json`
- `tools/oneflow_gui/contract_workbench_dialog.py`
- `tools/oneflow_gui/test_contract_workbench_dialog.py`
- `tools/oneflow_gui/test_test_inventory.py`
- `docs/plans/verification-contract-workbench.md`
- `docs/source/workbench_architecture.rst`

Focused validation required:
`python -m unittest tools.verification.test_contract_catalog`
`python -m unittest tools.oneflow_gui.test_contract_workbench_dialog`
`python -m unittest tools.oneflow_gui.test_workflow_plan`
`python -m unittest tools.oneflow_gui.test_workflow_graph_runner`
`python -m unittest tools.oneflow_gui.test_test_inventory`

The assistant has not run the Windows test suite. The 1156/1156 result
predates this slice. The workflow contract is implemented but unverified until
these focused tests and the full suite pass on the resulting revision.

Next single action: validate this slice on Windows, then add execution-record
linkage only when a real workflow run can retain exact revision, command,
configuration, outcome, and artifact references. Do not add a generic runner.

---

# AI and Developer Project Context

## 2026-11-01 continuation: first typed CFD Case contract

The user reported 1126/1126 tests passing before this slice. That is the
baseline only; no local test result is claimed for the changes below.

The active architecture workstream remains the cross-domain Contract Workbench.
The repository-root `gui/` directory remains temporarily out of scope. The
latest hexin HEAD before handoff is
`e0d315a46f63c49a7af0487a753b95a63739219b`.

Added `tools/verification/contracts/case/laminar_flat_plate_slau2.json`,
a real Case-domain definition for `test/cfd/plateuns2dslau2`. It is already
selected by `test/suites/cpu-serial.txt`. The definition records:
- 2-D laminar compressible Navier-Stokes, `NsSolver`, SLAU2, 50 steps;
- control scripts and grid inputs;
- the exact five paths from `autotest/compare.txt`;
- `results/res.dat` as the residual output;
- `test/baselines/residual-baseline.json` with absolute tolerance 1e-15;
- retained Blasius Cf/u/v references, explicitly marked as not automatically
  compared by the current runner.

`contract_catalog.py` now has immutable `CaseContractData` as a typed
domain-specific payload attached optionally to `ContractSummary`. It checks
that case paths and input/reference files exist, the case is selected by the
declared suite, the output list exactly matches `autotest/compare.txt`, and
the residual database:
- has the expected schema;
- contains the named case;
- contains every declared residual output;
- contains iteration columns `iter` and `sub-iter`;
- has the configured number of residual rows;
- uses the declared absolute tolerance.

Tests cover Case payload adaptation, missing payload, combined catalog
discovery, tolerance drift, and residual-history length drift. The catalog
does not launch CFD and does not mark the case as executed. A baseline match
is regression reproducibility, not independent physical validation. Blasius
reference files remain declared-only evidence until an explicit comparison
is implemented and scientifically reviewed.

Documentation updated:
- `tools/verification/README.md`
- `test/README.md`
- `docs/plans/verification-contract-workbench.md`

Important commits in this slice:
- typed payload: `253c51948cf94e88f96ca71deb68795a1574e043`
- Case definition: `c6410ec05bb4558b7db637faa43d7e27a22f4450`
- catalog checks: `80f4c46aa62237c5b45628ed384095b074e22a5d`,
  `3c8882f4e3afd2f685f2ef06dab539bd98504098`,
  `811b36cbb6451bcaed0c71debc1152d2aeb64320`
- test coverage: `5b6d854085e0efbefbe71f8527518300a0b830ad`,
  `6607bb791706765cf81b6da39ff3ef76aab2efc4`,
  `177e7e2b9688f29427ee4a808bbefc6736b2ebe7`,
  `be6ea51bb09e0fc4cd91e1401e07d0394de88ae1`
- documentation: `bb4300822edae9f3286aae5b906f176347947327`,
  `2c3125f4c943de8c44af672d242cc59b3a4cd4e8`,
  `a7c5451343d924c93605efe848443b2925004f47`,
  `003947f073853491983752c8f4bd69de2f1d9fc4`,
  `e0d315a46f63c49a7af0487a753b95a63739219b`.

Focused validation required:
`python -m unittest tools.verification.test_contract_catalog`.
The previous 1126/1126 result predates this slice. Next, run focused tests
and full Python tests. Once validated, add a second Case/CFD contract only if
it exercises a genuinely different payload (e.g. turbulence or grid-only
conversion), then use a Workflow contract to test the same shared evidence
model. Do not add a generic runner or GUI.

## 2026-11-01 continuation: Contract Workbench becomes cross-domain data

The user reports 1126/1126 tests passing before this slice. That result is the
baseline only; it does not validate the changes below.

The Contract Workbench direction is an active architecture workstream, not a
GUI-only feature. The repository root `gui/` remains out of active scope, and
do not spend effort expanding `tools/oneflow_gui` while the C++ and contract
foundations need attention.

Implemented the first declared Runtime contract:
- `tools/verification/contracts/runtime/process_lifecycle.json`
- `tools/verification/contract_catalog.py`: `ContractSummary` now exposes
  common architecture/status fields; `adapt_declared_contract` loads schema
  version 1; `load_contract_catalog` discovers declared contracts alongside
  Numerical and Geometry compatibility adapters.
- `tools/verification/test_contract_catalog.py`: tests the declared runtime
  contract, schema-version rejection, evidence status, and reference validity.
- `tools/verification/README.md` and
  `docs/plans/verification-contract-workbench.md` describe the vertical slice.

The runtime contract links exact production implementation paths and three
GoogleTest declarations. They remain `linked_not_executed`; catalog loading
checks source declarations but never infers a pass. Contract status
`implemented` is not a verification result. Its claims explicitly exclude
physical CUDA/HIP driver behavior, multi-rank MPI teardown, all solver resource
release paths, and CFD numerical correctness.

Commits:
- catalog model: `ffe646c4bfb82d33f3b5121d8eeb0d3c2d9d4aa7`
- runtime contract definition: `76934c00585ed7245035ffe674505afcf39f4546`
- tests: `170293fbd9f90269df2cf3882efb435a09be119d`
- verification README: `3ed2596e16d409a7db7dc23458d1770fd79c70eb`
- architecture proposal: `7fec4524fd6df556de8f445543becebbc94970be`

Focused local validation required:
`python -m unittest tools.verification.test_contract_catalog`.
No assistant-side Windows build or test result is claimed.

Next architectural decision: use a second genuinely different domain
(prefer a Case/CFD regression contract, with workflow as another candidate) to
test whether the shared envelope is sufficient. Do not introduce a generic
runner, plugin framework, or wholesale JSON migration yet. Case definitions
should normally remain evidence fixtures linked to multiple contracts, not
become one contract per case. Keep claims, evidence scope, exact command,
revision, backend/platform, outcome, and artifacts distinct. Once two real
domains exercise the same extension point, consider a typed evidence payload
or adapter interface.

## 2026-11-01 continuation: production process-level accelerator retry

The user reports all 41 registered Python command groups passed. The root
`gui/` directory is temporarily out of active development scope; do not spend
the next slices expanding its legacy test inventory. Keep the existing
`tools/oneflow_gui` infrastructure stable, but prioritize C++ core,
numerical algorithms, runtime architecture, documentation, and CFD regression.

Added a production-linked lifecycle test:
`SimuImpCaseLifecycleIntegration.FailedAcceleratorFinalizationKeepsProcessRuntimeActiveForRetry`.
It injects a retryable backend under the HIP backend kind, forces the first
`AccelRuntime::Finalize()` call to throw through the real
`SimuImp::FinalizeEnvironment()` entry point, and verifies the process
lifecycle remains Active and the backend remains initialized. A second
finalization succeeds and commits the lifecycle transition.

Design record: `docs/plans/accelerator-runtime-shutdown-order.md`, section 8.
Implementation commit: `5e38b60444c6090e372a77326e987bfdad4da99d`.
Documentation commit: `f111469cac3458701f9a1a2a2e9ef4902db6d75e`.

Status: implemented, not yet validated on the user's Windows build. The fake
HIP-kind backend verifies process-level retry ordering without requiring HIP
hardware; it does not replace HIP driver or multi-rank MPI validation.

Next validation: build and run the focused
`SimuImpCaseLifecycleIntegration.FailedAcceleratorFinalizationKeepsProcessRuntimeActiveForRetry`,
then `AccelRuntimeTest.FailedFinalizationPreservesBackendForRetry`, followed
by full Debug CTest. If they pass, proceed to the remaining case-teardown
failure boundaries and representative CFD regressions.

Last updated: 2026-11-01
Working branch: `hexin` only. Latest inspected baseline for the shutdown-order slice: `6e550260578a7ad3490793791f9a26feb1e670ae`. Current hexin HEAD after fixture correction and handoff updates: see the latest commits in this section.
User-reported local validation on the pre-change baseline: **1123/1123 tests passed**. This does not validate the shutdown-order change added afterward.

## 2026-11-01 continuation: lifecycle integration test fixture correction

The user reported 1123/1124 tests passing after the accelerator shutdown-order
change. The sole failure was
`SimuImpCaseLifecycleIntegration.ProcessFinalizationReleasesContextBackendStatesBeforeRuntime`,
which threw in `Prj::ResolveCaseDir()` during `SimuImp` construction. The
test passed the relative placeholder `unused-case` before initializing
`Prj::current_dir`; therefore it never reached process runtime setup or the
shutdown-order assertions.

Corrected the test fixture on `hexin`:
- Call production `Prj::Init()` before constructing `SimuImp`.
- Reuse the existing RAII `TemporaryCase` fixture and pass its absolute
  directory to the constructor.
- Document why the test requires an initialized project environment and an
  absolute case path.

Updated design record:
[Accelerator runtime shutdown order](plans/accelerator-runtime-shutdown-order.md).

Correction commits:
- Test fixture: [aeae2fb](https://github.com/eric2003/OneFLOW/commit/aeae2fb51e719d0d6a1a8a9786f22f18dfb9230b).
- Design/validation record: [298e022](https://github.com/eric2003/OneFLOW/commit/298e022c8feddf4fea1f46fec05ccca4031e74d5).

Status: **Fixture corrected; rerun not yet verified**. The 1123/1124 result
belongs to the pre-correction revision. First rebuild and run the focused
integration test, then the full Debug CTest suite. If the focused test passes,
inspect any remaining failures before proceeding to the next runtime
finalization exception-safety slice.

## 2026-11-01 continuation: retryable accelerator shutdown

The user reports **1124/1124 tests passed** on the preceding hexin revision
after the process-finalization test fixture was corrected. This is the
pre-change baseline for the current slice.

Starting revision: `ba067226fcfefad896648d24bd7daa75b49b3a20`.

Source review found a dependency bug in the previous shutdown sequence:
`ExecuteAllCleanupSteps(ClearAccelStates, ReleaseShared, FinalizeAccelRuntime,
HXFinalize)` treats all four operations as independent. They are not.
`HXFinalize()` must not run when accelerator finalization fails, because the
backend may still require the process/parallel runtime. The previous helper
would continue into HXFinalize after a failed FinalizeAccelRuntime.

Implemented on `hexin`:
- Split independent pre-runtime releases from dependent runtime finalization
  in `SimuContext::FinalizeEnvironment()`.
- Clear context-owned accelerator states and release the shared HIP backend
  together; attempt both, then stop if either reports failure.
- Call `FinalizeAccelRuntime()` separately. If it throws, skip
  `HXFinalize()` and leave the process lifecycle phase Active.
- Call `HXFinalize()` and mark the process finalized only after accelerator
  shutdown succeeds.
- Documented the backend contract: if `AccelBackend::Finalize()` throws,
  the backend must remain valid and safe to retry. `AccelRuntime::Finalize()`
  already retains its backend unique_ptr and initialized flag when the virtual
  call throws.
- Added `AccelRuntimeTest.FailedFinalizationPreservesBackendForRetry`, which
  injects one backend finalization failure, verifies the backend remains
  accessible/initialized, then verifies a successful retry.

Design and architecture records:
- [Accelerator runtime shutdown order](plans/accelerator-runtime-shutdown-order.md)
- [Runtime architecture](source/runtime_architecture.rst)

Industry basis: C++ Core Guidelines E.4/E.17 (invariants and exception
propagation) and C.36/C.37 (non-throwing destructors). The important design
distinction is between independent cleanup steps, which should all be
attempted, and dependent lifecycle transitions, which must stop when a
precondition has not been established.

Status: **Implemented, unverified**. The user's 1124/1124 result predates
these changes. Run the focused accelerator runtime test, the production
SimuImp lifecycle integration test, and full Debug CTest on the exact updated
hexin HEAD. Also check Windows/Linux and documentation CI. HIP hardware failure
behavior and multi-rank MPI remain separate validation items.

## Current follow-on: accelerator runtime shutdown ordering

The user reports **1123/1123 tests passed** on baseline hexin HEAD
6e550260578a7ad3490793791f9a26feb1e670ae. The current slice addresses a lifecycle
gap discovered while tracing SimuContext, EulerDomainStateRegistry, DeviceBuffer,
and AccelRuntime ownership.

- SimuContext owns EulerDomainStateRegistry; registered backend states may own
  device allocations.
- TeardownCase() already clears context states and releases the shared HIP flux
  backend before process finalization.
- FinalizeEnvironment() was independently callable but did not clear any
  remaining context-owned states before FinalizeAccelRuntime(). A caller that
  skipped TeardownCase() could therefore destroy backend state after runtime
  shutdown.
- FinalizeEnvironment() now clears the registry and releases HipFluxBackend's
  shared instance (when HIP is enabled) before FinalizeAccelRuntime(), then
  calls HXFinalize(). This is defensive process cleanup, not a replacement for
  full TeardownCase() of solver/global case state.
- A production-linked integration test inserts a state whose destructor
  records whether AccelRuntime is still initialized, then finalizes without
  TeardownCase() and checks destruction order.
- Design record: [Accelerator runtime shutdown order](plans/accelerator-runtime-shutdown-order.md).
- Runtime architecture guide updated in source/runtime_architecture.rst.

Industry references: C++ Core Guidelines R.1, C.31, C.36, C.37, E.4 and E.7.
The important distinction is that RAII manages each object's lifetime, while
the owning context must still order that lifetime before the allocator runtime
it depends on.

Status: **Implemented, unverified**. The user-reported 1123/1123 result predates
this slice. Build/run the production integration target, full Debug CTest,
and representative CPU regressions on the exact latest hexin HEAD. Also check
Windows/Linux CI. HIP-enabled compile/runtime coverage remains distinct from
the CPU ownership-ordering test.


## Previous mainline: R1 case configuration rollback and lifecycle

The mainline is to make the production case bootstrap exception-safe without confusing configuration rollback with full solver teardown.

Production path: `SimuImp::Run() -> RunCase() -> PreProcess() -> InitSimu() -> SimuContext::SetupCaseEnvironment() -> InitializeCaseConfiguration(caseDir) -> ReadControlInfo(caseDir) -> ReadCaseIOSettings() -> ApplyCaseIOSettings()`.

Current implementation:
- `codes/main/src/SimuContextCaseEnvironment.cpp` now wraps the production configuration bootstrap in `SimuCaseLifecycleDetail::ExecuteWithRollback()`.
- On bootstrap failure, `SimuContextDetail::ClearCaseConfigurationState()` clears partial DataField/DataPara state, the case log binding, and the project-root binding. The rollback helper preserves the original bootstrap exception if rollback itself throws.
- `IsEnvironmentReady()` remains false until the entire bootstrap succeeds.
- `SimuImp::RunCase()` still owns full `PostProcess() -> TeardownCase()` cleanup for solver/runtime resources on both setup and task failures. The new rollback is a narrower guarantee for callers of the public Context setup API; it does not replace full teardown.
- `tests/io/control_configuration_ingestion_test.cpp` now exercises the production Context setup path: the first script commits a value, the second script is missing, and the test verifies the partial value and project binding are cleared. It then creates the missing script and retries successfully on the same context.
- The separate two-case bootstrap test covers configured roots on one case and default-root rebinding on the next. It still uses the production configuration composition and real control reader.

System-level reason: case configuration now has a strong failure boundary independent of whether the caller is `SimuImp` or another Context consumer. This prevents partially ingested global configuration from leaking after a failed bootstrap. It does not yet prove full solver/device resource release through the actual `SimuImp::RunCase()` callback wiring.

## Validation status

- User reports 1096/1096 local tests passed on the pre-change baseline. No local build or CTest run is available in this environment for this slice.
- Runtime implementation commit: [6a325f7](https://github.com/eric2003/OneFLOW/commit/6a325f71ede48251df3d50e9e65d3a98f8b5dafe).
- Integration assertions and retry test: [4de3f86](https://github.com/eric2003/OneFLOW/commit/4de3f869affe58a5ac495a4cb90f12024bb3a6f7), [729811b](https://github.com/eric2003/OneFLOW/commit/729811b0996c929ec9b566bee643ab13b0897b75).
- Runtime architecture guide update: [abf2bd2](https://github.com/eric2003/OneFLOW/commit/abf2bd241d2139177630a2a99e7bb21d531e591a).
- Exact-HEAD Sphinx check succeeded; Windows and Linux CI were in progress at the last poll: [Sphinx](https://github.com/eric2003/OneFLOW/actions/runs/41280382266), [Windows](https://github.com/eric2003/OneFLOW/actions/runs/41280382252), [Linux](https://github.com/eric2003/OneFLOW/actions/runs/41280382250).
- This environment has no mounted OneFLOW Windows checkout, so no local VS2022/MSBuild/CTest result can be produced here.
- C++ source files remain ASCII-only by default; Python and mathematical presentation may retain useful Unicode characters.

## Remaining R1 gap

R1 remains **Partial**. The production integration target exercises the real `SimuImp::RunCase() -> PostProcess() -> TeardownCase()` wiring after a setup failure. A new success-path integration test is now implemented but unverified: it runs two separate `SimuImp` cases through the production `RunCasesWithProcessLifecycle()` orchestration, overrides `ToyModel` with a marker task, and checks case-state cleanup plus process-runtime continuity between cases. Remaining gaps are injected failures at individual solver/device release points, multi-rank MPI behavior, and representative full CFD regressions. The shared `OneFLOW_RuntimeObjects` CMake object collection now lets the executable and integration target consume the same production translation units without creating a static-library boundary. Do not substitute fake teardown and call it end-to-end.

The earlier investigation record remains `docs/plans/setup-case-environment-integration-test.md`. Its original findings are historical; this handoff and `docs/source/runtime_architecture.rst` record the newer rollback behavior.

Next single action: build and run the focused production lifecycle integration target on the exact latest commit, then run the full Debug CTest suite and representative grid/CFD regressions. If those pass, update the R1 evidence; keep teardown fault injection and multi-rank MPI as explicit remaining gaps. Detailed findings are in `docs/plans/setup-case-environment-integration-test.md`.
## Previous follow-on: accelerator buffer ownership

The latest branch focus has moved to accelerator resource reliability after the recent
transactional backend initialization work. Inspected starting HEAD: d9e25a7b671e6104c0d116ae5c561e5d12ba09d0 (Register accelerator runtime tests). The user reports 1119/1119 local tests passed on that pre-change baseline.

- DeviceBuffer<T>::Resize() previously leaked its replacement allocation if device-to-device copy failed.
- Its destructor and noexcept move assignment called a backend deallocator that may throw.
- The implementation now guards candidate allocations, preserves the old buffer on allocation/copy failure, rejects byte-count overflow and out-of-capacity host copies, commits replacement ownership before releasing the old allocation, and uses non-throwing cleanup from destruction/move assignment.
- Explicit Reset() reports release errors but clears object ownership first. Buffers must still be released before accelerator runtime finalization; a destructor cannot free through a backend that has already been finalized.
- Focused fake-backend tests cover failed growth cleanup/original-buffer preservation and non-throwing destruction.
- Design record: [DeviceBuffer resource lifecycle](plans/device-buffer-resource-lifecycle.md).

Implementation: [9728e46](https://github.com/eric2003/OneFLOW/commit/9728e46f97204a04a0bc188e770fde2e3d453e23). Focused test coverage and tracking backend: [df8dd00](https://github.com/eric2003/OneFLOW/commit/df8dd0008356e85ff0021cbb221535d9045069fd), [3bd2bf8](https://github.com/eric2003/OneFLOW/commit/3bd2bf84ca4f7b2abd71be94e2e77faf513ffffa), [e6d3e90](https://github.com/eric2003/OneFLOW/commit/e6d3e902e2f64dacb9ec1cb9a27cfbc3ca4cd2e5), [c19ef29](https://github.com/eric2003/OneFLOW/commit/c19ef29558f5a62ebe34e595d40976ad2af59aac), [a48c2b6](https://github.com/eric2003/OneFLOW/commit/a48c2b6f79651ec24e98d979a6a900d61a43dbf8), [74de922](https://github.com/eric2003/OneFLOW/commit/74de9222c90c7bce19602c209d4ddbdd1ab10b21).
Status at the time of that slice: implemented. The subsequent 1123/1123 local test report covers the DeviceBuffer changes, not the newer shutdown-order change. No local compiler/CTest execution is available in this environment. Next action is to build and run accel_runtime_test, then the full Debug CTest suite and CPU regression cases on the exact updated HEAD.

## 1. Read this first

For a quick restart, follow this order:

1. **This page** — repository constraints, current focus, known gaps, and the next useful action.
2. [Whole-system architecture review](source/architecture_review.rst) — common CFD/CAE concerns, OneFLOW's cross-system risks, and the required zoom-out review at milestones.
3. [Runtime architecture and development guide](source/runtime_architecture.rst) — source-backed entry points, runtime lifecycle, configuration, and current boundaries.
4. [Runtime refactoring roadmap](plans/runtime-refactoring-roadmap.md) — staged plan, acceptance criteria, and per-slice findings.
5. [Documentation consolidation plan](plans/oneflow-documentation-consolidation-plan.md) — canonical documentation locations and maintenance rules.
6. The relevant focused tests and source files named below; then check CI for the exact commit being assessed.

Do not start by reading the whole repository. Use the architecture map to identify a concrete path, then inspect its callers, implementation, tests, and evidence.

## 2. Repository and collaboration constraints

- Repository: [`eric2003/OneFLOW`](https://github.com/eric2003/OneFLOW).
- Default working branch for this continuing effort: `hexin`. Base changes on the latest `hexin` HEAD, not `master`, unless the user explicitly changes this instruction.
- Keep changes merge-compatible with `hexin`; do not push or submit this work to `master`.
- Prefer small, evidence-backed changes that solve a real behavior or maintenance problem. Do not refactor merely to introduce a pattern.
- Follow direct call paths and state/resource ownership before changing interfaces.
- Preserve compatibility unless an intentional behavior change is stated and tested.
- Keep C++ source files ASCII-only.
- Do not claim a test ran, passed, or a CI job succeeded without evidence for the exact relevant revision.
- Keep public documentation aligned with current behavior. Distinguish implemented behavior, partial work, planned work, and unverified assumptions.
- The user values architecture discussion, meaningful tests, concise reasoning, and exact commit links.

## 3. Whole-system review checkpoint

The published [architecture review](source/architecture_review.rst) is now the common checklist for substantial AI-assisted changes. It deliberately separates general CFD/CAE concerns from verified OneFLOW behavior. Keep these cross-system risks visible while working locally: implicit global runtime state, configuration parsing versus validation/application, mutable mesh data and derived connectivity, workflow artifact provenance and execution locations, repeated/failed-run cleanup, and the gap between documented plans and actual test/CI evidence. At each meaningful milestone, state which system-level concern improved, what remains untouched, and whether the priority order should change.

## 4. Current focus: R1 case configuration and lifecycle

Source and tests:
- `codes/main/src/SimuContextCaseEnvironment.cpp`
- `codes/main/src/SimuContextBootstrap.cpp`
- `codes/main/src/SimuContextCaseState.cpp`
- `codes/main/include/SimuCaseLifecycle.h`
- `tests/io/control_configuration_ingestion_test.cpp`
- `tests/main/simu_case_lifecycle_test.cpp`
- `tests/main/simu_imp_case_lifecycle_integration_test.cpp`
- `docs/source/runtime_architecture.rst`
- `docs/plans/runtime-refactoring-roadmap.md`

Verified contracts:
- Case setup publishes readiness only after the complete production bootstrap succeeds.
- A bootstrap failure rolls back partial DataField/DataPara state, case log binding, and project-root binding; the original setup exception is preserved.
- The same Context can retry after the failed manifest is repaired.
- `SimuImp::RunCase()` remains responsible for full case teardown; process finalization remains a separate owner.

Verified by production-linked integration: a real setup failure through `SimuImp::RunCase()` resets context-owned case state and leaves process runtime active until explicit finalization. Implemented, unverified: a successful two-case sequence using separate production `SimuImp` instances, checking per-case reset and process runtime continuity. Still open: injected teardown failures in the concrete release chain, multi-rank MPI, and full numerical regressions.
## 5. Next actions, in priority order

1. Check exact-HEAD Windows/Linux CI for the current `hexin` revision; distinguish queued, in-progress, and completed jobs.
2. Build and run the new successful sequential-case integration contract on the exact commit.
3. Run the full Debug CTest suite and representative grid/CFD regression cases.
4. If successful, update R1 evidence; then investigate teardown fault injection at concrete solver/device release points.
5. Keep multi-rank MPI validation as a separate acceptance item and reassess R1 status only against the required evidence.

Suggested next mainline: validate production sequential-case isolation, then close the remaining concrete cleanup-failure and MPI gaps—not another generic lifecycle helper or unrelated local refactor. The whole-project investment ranking is documented in `docs/source/architecture_priority_roadmap.rst`.
## 6. Status vocabulary

Use these labels consistently in this page and related records:

- **Verified** — confirmed by source inspection, a named test, or a successful CI check; state which evidence.
- **Implemented, unverified** — code exists, but required test/build/CI evidence is not yet available.
- **Partial** — some behavior is covered, but an acceptance criterion remains open.
- **Planned** — not implemented.
- **Blocked** — progress depends on a named missing capability, test seam, or external condition.
- **Deferred** — intentionally postponed, with the reason recorded.

A green unrelated test suite is not evidence that a changed contract is correct. A queued or in-progress workflow is not a pass.

## 7. Reusable stage records

For a substantial refactoring stage, use the [refactoring stage record template](plans/templates/refactoring-stage-record.md). Put detailed stage-specific problem statements, acceptance criteria, source paths, tests, decisions, and evidence in that record. Keep this page as a concise index of the overall current state and highest-priority next actions; link to detailed records rather than duplicating them.

## 8. How to maintain this handoff

Update this page when a milestone materially changes the state of the project, not after every command or minor edit.

For each meaningful update, record:

- inspected branch and base commit;
- the behavior or architecture question being addressed;
- current source path and relevant tests;
- what changed and what deliberately did not change;
- exact validation evidence, including failures and unavailable checks;
- unresolved gaps and the next recommended action;
- links to implementation and documentation commits.

Keep detailed reasoning and acceptance criteria in the relevant architecture page or roadmap. Keep reusable build/test commands in runbooks. Keep CI or runtime evidence in evidence records when a durable standalone record is useful. Avoid duplicating entire documents here; this page should point to them.

When starting a new AI session, first compare the current `hexin` HEAD with the implementation commit recorded above, inspect any changes since that commit, and then update this status snapshot only after verifying the new state.


## Evolutionary architecture

The new design page `docs/source/evolutionary_computation_architecture.rst` defines the long-term target: small computation units with explicit typed ports, preconditions/postconditions, side effects, lifecycle, failure policy, provenance, and verification evidence. The JSON Schema starter is `docs/specs/computation-unit.schema.json`. Both are proposals; no general plugin ABI or automatic pipeline runtime is claimed. The intended sequence is configuration ingestion first, then mesh/topology/boundary/result intermediate representations, and only later composable solver pipelines if real use cases justify them.


Latest source slice (implemented, unverified): `ReadOneFLOWScriptFile` overloads moved from `ParaFile.cpp` to `ControlScriptParser.cpp`; `GetParameterArraySize` moved to `ControlParameterResolver.cpp`. This makes the injected resolver seam in `ConfigLoader` explicit: parser tests can supply deterministic array-size resolution, while production uses the real database-backed resolver. The legacy `ParaFile.cpp` now retains inspection helpers. See `docs/plans/setup-case-environment-integration-test.md` for expected failure modes, partial-commit/transaction design question, and validation boundaries.

A focused `tests/io/control_parameter_resolver_test.cpp` and CMake target now cover literal array lengths, named lengths through the real DataBase, and missing-name failure. This is component evidence for the resolver only; full `ReadControlInfo(caseDir)` ingestion and parallel/database-dump integration remain open.


## Architecture investment and documentation policy

The ranked system-wide investment sequence is recorded in
`docs/source/architecture_priority_roadmap.rst`: (1) runtime lifecycle and
case isolation, (2) mesh core/topology/boundary lifecycle, (3) numerical
algorithm verification, (4) computation-unit contracts and dataflow
composition, (5) workflow/GUI, and (6) documentation automation. This is a
priority order, not a claim that lower-ranked work is unimportant.

Use source comments for stable API contracts and generate API reference pages
from Doxygen-compatible comments where practical. Comments should describe
intent, units, ownership/lifetime, invariants, preconditions, postconditions,
side effects, and failure semantics. Keep cross-file architecture, mathematical
derivations, numerical assumptions, experimental results, diagrams, and
reference comparisons in curated `docs/source` pages. Generated API docs
complement these guides; they do not replace them.

The architecture priority roadmap uses Sphinx math and text diagrams to make
the ranking, configuration transformation path, mesh representation layers,
and numerical verification chain explicit. Continue using equations, figures,
and diagrams where they explain actual algorithms or boundaries, and label
planned designs as proposals rather than implemented behavior.


## Documentation structure and source-comment policy

Keep `docs/plans/` separate from `docs/source/`. Plans record intended changes,
sequencing, acceptance criteria, risks, hypotheses, and unresolved questions.
The Sphinx source manual records current architecture, verified contracts,
algorithm derivations, scientific assumptions, figures, and stable design
knowledge. Promote completed plan conclusions into the relevant source page;
retain only useful decision history and remaining work in the plan. The policy
and directory map are described in `docs/README.md`.

Use Doxygen-compatible source comments for stable API contracts: purpose,
units, ownership/lifetime, invariants, preconditions, postconditions, side
effects, and failure semantics. Generate API reference pages from those
comments where practical. Keep cross-file architecture, derivations, formulas,
numerical verification, and conceptual diagrams in curated `docs/source`
pages. Source-generated API documentation complements, but does not replace,
the system and algorithm guides.

The 2026-10-30 IO adapter test adds two contracts: typed values reach the real
DataBase, and repeated declarations are committed in document order with the
later value replacing the earlier value. The adapter is incremental, not
transactional; changing that behavior requires separate compatibility analysis.

## 2026-10-30 continuation after the 976/976 baseline

The latest inspected `hexin` starting HEAD was
`d00d86c64cf940f57106a68f62f406c8b6b36fc5`. The user reports 976/976 local
tests passed before this continuation; no new local test run is available here.
Windows and Linux CI for that exact HEAD were still in progress at inspection:
[Windows](https://github.com/eric2003/OneFLOW/actions/runs/41055632631),
[Linux](https://github.com/eric2003/OneFLOW/actions/runs/41055632649). Do not
report them as passing until their exact-run conclusions are checked.

The source review reconfirmed the production reader sequence:
manifest/script parsing -> process greeting/collection -> database broadcast
(one-process broadcast is a no-op after valid parallel setup) ->
`log/database.log` dump. A real serial integration test must call
`SetUpParallelEnvironment()`; static-zero parallel fields are not a valid
fixture. The smallest checked-in manifest fixture is
`test/grid/rae2822convert` and it selects the Grid task, which must not be
executed by a setup-only test.

CMake review found that `codes/CMakeLists.txt` recursively collects the
production code into the `OneFLOW` executable with global compile definitions
and dependencies, while IO tests select individual source files. No shared
configuration-runtime library currently exists. Do not copy the whole
executable source list into a test. Map the true dependency closure first and
create a shared production target only if a cohesive reusable boundary emerges.

Two documentation commits on `hexin` record this continuation:
- `cd806307af0566a889ba89c5da2baa3f1ae7d495` corrects the adapter source
  boundary: `ControlScriptParser.cpp` invokes the adapter implemented in
  `ConfigDatabaseAdapter.cpp`.
- `baea9f4e5342c84bde7e276b21a7f9ecefaeed45` records the reader execution
  sequence, serial initialization contract, CMake target boundary, and fixture.

Next action remains a real multi-file `ReadControlInfo(caseDir)` integration
test, following dependency closure mapping. R1 remains Partial; no evidence yet
for full reader integration, effective path application, sequential-case
isolation, or setup-failure cleanup.
## 2026-10-30 continuation: manifest discovery seam

Starting from the user-reported 976/976 local baseline, the latest `hexin`
source slice is `edacedd47f38c10b114f72c330af9243e16b5b8b`. No local build or
CTest run was performed in this environment. Exact-HEAD CI is queued:
[documentation](https://github.com/eric2003/OneFLOW/actions/runs/41057437914),
[Linux](https://github.com/eric2003/OneFLOW/actions/runs/41057437918),
[Windows](https://github.com/eric2003/OneFLOW/actions/runs/41057437955).

A narrow production extraction moved both `ReadScriptFileNameList` overloads
from `ControlFileReader.cpp` into `ControlManifestReader.cpp`. The public
contract in `ParaFile.h` now states that manifest paths are appended and their
order is preserved. `tests/io/control_manifest_reader_test.cpp` exercises the
case-directory overload using a temporary manifest and verifies blank-line
handling, case-root resolution, and order; it is registered with
`TextFileParser_test`. The new translation unit is also discovered by the
recursive production source collector.

This is component-level coverage for manifest discovery only. It does not
invoke script parsing/commit, `ReadMultiScriptFiles`, parallel coordination,
`ReadControlInfo(caseDir)`, or database dumping. R1 remains Partial. The
architecture rationale and exact boundary are in
`docs/plans/setup-case-environment-integration-test.md` and
`docs/source/case_parameter_design.rst`.

Next: inspect exact-HEAD Windows/Linux CI. If the new test target builds, map
the dependency closure from `ReadMultiScriptFiles` and
`ReadControlInfo(caseDir)`; then decide whether a production-shared
configuration-runtime target is justified. Do not broaden the test target by
copying the entire executable source list.


## 2026-10-30 continuation: manifest append contract

The user reports a new local baseline of 977/977 tests passed. This is the
pre-change baseline for the current continuation; it is not evidence for the
following GitHub edits.

Starting from `hexin` HEAD
`4cb14c0b28af7dd319cdc62e23075c8df1f066d9`, the manifest reader test was
strengthened to initialize its destination vector with an existing entry,
then assert that the entry remains at index zero while the three manifest
entries are appended in source order. This pins both parts of the public
contract: append semantics and stable manifest ordering. The production
reader is unchanged. Commit:
`13ce812c50b813b94afded7dbb1257a370876eaa`.

No local compiler or CTest run was available in this environment. The test
change must be validated on the user's Windows build and exact-HEAD CI before
being treated as verified.

System-level interpretation: manifest discovery is now a better specified
boundary, but it remains only the first stage of the R1 configuration path.
Do not expand this seam into a generic configuration framework. The next
high-value step remains mapping the real dependency closure for
`ReadMultiScriptFiles` and `ReadControlInfo(caseDir)`, then exercising
production parsing, typed database commit, serial coordination, diagnostic
output, sequential-case isolation, and failure cleanup.

Documentation direction: keep source comments focused on API contracts,
units, ownership, preconditions, postconditions, side effects, and stable
algorithm identifiers. Keep derivations, equations, assumptions, diagrams,
comparisons, and curated references in `docs/source`. Doxygen API output
should complement Sphinx rather than replace curated theory and architecture
pages. Prefer a small pilot on one stable module before adding Breathe or a
larger documentation toolchain.


## 2026-10-30 continuation: standardized engineering task specification

The user reports a pre-change local baseline of 977/977 tests passed. This is
user-reported evidence for the baseline, not a post-change result.

The task-expression requirements have been consolidated into maintained
specifications:
- `docs/AI_TASK_TEMPLATE.md`: canonical English engineering task specification.
- `docs/AI_TASK_TEMPLATE_zh_CN.md`: Chinese version for direct task preparation.
- `docs/README.md` and `docs/README_zh_CN.md`: documentation entry points.
- `docs/source/architecture_review.rst`: points to the task specification rather
  than maintaining a second, partially duplicated prompt.

The specification defines project context and exact base revision, observable
objectives, system-wide ROI prioritization, source-backed pre-change
investigation, implementation constraints, verification evidence levels,
documentation and scientific provenance, traceability, scope control,
acceptance criteria, and delivery records. The architecture review remains the
system-level priority framework; the task template governs individual task
execution; this file remains the current-state handoff.

R1 investigation reconfirmed that `ReadControlInfo(caseDir)` is a production
pipeline with ordered manifest discovery, multi-file parsing, typed database
commit, process coordination, database broadcast, and diagnostic output. A
valid serial fixture must initialize the existing parallel state explicitly;
static-zero fields are not a valid runtime contract. The existing focused
targets compile selected source files and do not yet provide a cohesive target
for the complete reader path. Do not copy the entire executable source list
into a test target. Continue mapping the dependency closure and identify the
smallest production-cohesive integration target.

Current implementation status remains:
- Manifest discovery has component-level coverage, including append and order
  semantics.
- R1 remains Partial: production multi-file reader integration, effective
  `SetupCaseEnvironment()` path application, sequential-case isolation, and
  failure cleanup remain unverified.
- No local build or CTest run was performed in this environment for the latest
  documentation and test changes. The 977/977 result is the user's pre-change
  baseline only.

Next action: inspect exact-HEAD CI for the test-contract change; then map the
production source/dependency closure for `ReadMultiScriptFiles` and
`ReadControlInfo(caseDir)`. Add an integration target only when its source
set and runtime initialization represent a real reusable boundary. Keep the
whole-system priority review active: runtime lifecycle first, mesh topology
and derived-data validity next, then numerical verification and documentation
automation as enabling work.


## 2026-10-30 continuation: ingestion dependency boundary and CI checkpoint

Starting revision: `4b2e5d496ed359c1e3c3645413c4541dc81122f7` on `hexin`. The user reports 977/977 local tests passed before this continuation; this is a pre-change baseline only.

The source-level dependency map and revised test layering are recorded in [the R1 integration investigation](plans/setup-case-environment-integration-test.md#2026-10-30-follow-up-source-level-dependency-graph-checkpoint), committed as `10a21b46b3f071f233dcae854d24dad09c1c91c2`. The key decision is to test the real configuration-ingestion composition first (manifest -> multiple production script parsers -> typed DataBase commit), separately from the broader `ReadControlInfo(caseDir)` orchestration (parallel coordination, broadcast, logging, PIO and database dump). This avoids turning the first test into an improvised miniature of the full executable.

Exact-HEAD CI observed for starting revision `4b2e5d496ed359c1e3c3645413c4541dc81122f7`:
- Sphinx build: **success** — [job](https://github.com/eric2003/OneFLOW/actions/runs/41059549136/job/124075558246).
- Linux OneFLOW Actions: **success** — [job](https://github.com/eric2003/OneFLOW/actions/runs/41059549091/job/124075553594).
- Windows OneFLOW Actions: **in progress** at the time of inspection — [job](https://github.com/eric2003/OneFLOW/actions/runs/41059549210/job/124075554479).

No source code or tests were changed in this continuation; no local build or CTest was run. The documentation-only dependency-map update is now at `10a21b46b3f071f233dcae854d24dad09c1c91c2`. R1 remains **Partial**. Next: implement the real multi-file configuration-ingestion integration target with RAII-managed temporary fixtures, actual DataBase commits, typed assertions, and explicit failure semantics. Then add the broader `ReadControlInfo(caseDir)` orchestration test with a correctly initialized serial/MPI runtime and diagnostic output. Recheck CI on the new exact HEAD before claiming validation.


## 2026-10-30 continuation: production configuration-ingestion composition

Starting `hexin` revision: `4b359903f4ffbf3bf6c595f066d920bf6b26e5b3`. User-reported local baseline: 977/977 tests passed before this change; do not present it as post-change validation.

Implemented on `hexin`:
- Moved `ReadMultiScriptFiles` from `ControlFileReader.cpp` into `ControlScriptParser.cpp`, separating ordered parsing/commit from runtime parallel orchestration and database dumping.
- Changed its input to `const std::vector<std::string>&` and documented ordering plus per-file incremental commit semantics in `ParaFile.h`.
- Added `tests/io/control_configuration_ingestion_test.cpp`: a unique temporary case with a real manifest and two scripts is read through the production manifest reader and multi-file parser, then typed values and later-file replacement are asserted against the actual global DataBase.
- Expanded and renamed the combined CMake target to `control_configuration_test`; existing resolver/adapter tests remain included. The target links the production parser, manifest, resolver, adapter, database and low-level support files, but deliberately excludes `ControlFileReader.cpp` and its process/broadcast/dump dependencies.
- Detailed implementation scope and limitations are recorded in `docs/plans/setup-case-environment-integration-test.md` (commit `8ef8c740fbb27e85d1ea5eb9f83950da8a2097b6`).

Validation status: **Implemented, unverified**. No local compiler/CTest run was available here. The 977/977 result is the pre-change baseline. This test does not cover `ReadControlInfo(caseDir)`, parallel initialization, broadcast, database diagnostic output, `SetupCaseEnvironment`, sequential-case isolation, or failure cleanup. R1 remains **Partial**. Next: inspect exact-HEAD Windows/Linux CI, resolve any CMake/link errors, request and record the user's post-change local test result, then add a separate faithful orchestration test only after its runtime dependency closure is explicit.


## 2026-10-30 continuation: CI regression diagnosis and CMake correction

Starting revision: `326a576e9271ed00efaca30a769d70b87f18ebe5`. User-reported local result remains 977/977 from before the changes; it is not post-change evidence.

Exact-HEAD CI for `326a576e...` exposed the same configuration failure on both platforms, before compilation or tests:
- Windows configure failed at `tests/io/CMakeLists.txt:59`: CMake could not find `control_configuration_test.cpp`, then reported no sources for `control_configuration_test`.
- Linux configure failed for the identical reason.
- Sphinx build passed.

The source inventory confirms the existing resolver/adapter test file is still named `tests/io/control_parameter_resolver_test.cpp`; the target had been renamed but its source path had not. Corrected the CMake source entry to the existing filename in commit `d9180818eed6946130cfdd29a96477ff8c932e7d`. No production C++ behavior was changed by this correction.

At the time this handoff was written, Windows and Linux CI for `d9180818...` were both in progress:
- [Windows job](https://github.com/eric2003/OneFLOW/actions/runs/41063294279/job/124088158630)
- [Linux job](https://github.com/eric2003/OneFLOW/actions/runs/41063294280/job/124088158905)

The new integration test currently verifies the successful two-file manifest -> production parser -> typed global DataBase path. It does not yet verify missing-file failure semantics, `ReadControlInfo(caseDir)`, MPI/serial orchestration, diagnostic output, case path application, sequential-case isolation, or cleanup at the real case runtime boundary. R1 remains **Partial**. Next action: wait for exact-HEAD CI, inspect any subsequent compile/link/test failures, and only then extend the integration behavior. Avoid treating a successful CMake configure as proof that the expanded source target compiles or runs.


## 2026-10-30 continuation: const DataObject lookup compile fix

User-reported MSVC diagnostic while compiling `control_configuration_ingestion_test.cpp`: `DataBase.h:152` could not resolve `GetDataValue<T>(&data)` when `data` was `const DataObject&`.

Root cause verified in the declarations:
- `DataObject*` overload declared `int iElement = 0`.
- `const DataObject*` overload declared `int iElement` with no default, although its definition takes the same two parameters.
- The const-DataBase `GetDataValue` implementation passes only the `const DataObject*`, so overload resolution fails.

Corrected `codes/database/include/DataObject.h` by giving the const overload the same default element index (`= 0`). This preserves const correctness and aligns the two scalar lookup APIs; it does not cast away constness or change runtime behavior. Commit: `e8fa80ec66ed78790e7e9b13b62e22503823cf94`.

The ingestion integration test's `const DataBase&` lookup now exercises this const overload directly. This is useful API-contract coverage: const database access must support scalar element-zero reads just as mutable database access does.

Validation: source-level fix only at this point. No local MSVC build or CTest has been run by the assistant. The 977/977 result remains the pre-change baseline. Next: verify exact-HEAD Windows/Linux CI; inspect any compile/link/runtime failures before expanding R1. R1 remains **Partial**.


## 2026-10-30 continuation: database contracts and documentation

User-reported local validation before this continuation: 978/978 passed. The previous exact HEAD `cc73e947ceb0c9b9b88477f81aa0578012ba827b` had successful Windows, Linux, and Sphinx checks.

Changes made:
- Added API-level documentation to `DataObject.h` for the type-erased value boundary, borrowed raw storage access, and the preconditions of mutable/const `GetDataValue<T>` (non-null object, exact stored type, valid index). The two overloads have matching default index zero.
- Documented `DataEntry`/`DataPara` ownership, borrowed lookup lifetimes, and same-key update behavior in `DataPara.h`.
- Documented `DataBase` ownership of parameter and field registries, and mutable/const named lookup contracts in `DataBase.h`.
- Extended the real configuration-ingestion test to exercise both mutable and const `DataBase` scalar reads.
- Added `docs/source/database_architecture.rst` and linked it from the Sphinx index. It explains ownership, type erasure, parameter replacement, constness, field pointer registration, serialization, and the boundary between ingestion integration and full runtime integration.

Commits in this documentation/API slice: `e1e3a231226635709156b939f686f47661268ffb`, `8504f6a5c2e85efe146823216f6b19d4ed7fef03`, `afe134cc5a5451a94341fb7b05f458aebbcb3999`, `c4b816cbd865223360f685a23ccd96dd4344d993`, `a6abebde9dc3120240ef2edf713b14a2c8ea8bc5`, `eb8590aef26e2ac0a47c9cb4ed85aa5ef5ca48ed`.

Validation status: these changes have not yet been validated by a new local run or exact-HEAD CI. The 978/978 result is the pre-change baseline for this slice. R1 remains Partial. Next inspect exact-HEAD CI, then continue with explicit missing-file/parse-failure semantics and the separate runtime orchestration layer. Avoid implying the database guide proves unsupported behavior; it records current source-backed contracts and clearly separates remaining gaps.


## 2026-10-30 continuation: configuration-ingestion failure semantics

The user reports a pre-change local baseline of 978/978 tests passed. Do not
treat this as validation of the following commits.

Starting `hexin` HEAD was
`3fadcbacafee01081b65bc889218045566dc6a46`. Sphinx passed on that exact
revision; Windows and Linux build/test jobs were still in progress when
inspected.

Source review of `ConfigLoader`, `ControlScriptParser`,
`ConfigDatabaseAdapter`, and `Prj::OpenFile` established the following
current behavior:

- The multi-file reader is sequential and incremental across files.
- Each file is fully parsed into a fresh `ConfigDocument` before its adapter
  commit begins.
- Missing-file failure occurs during file open and leaves prior file commits
  intact.
- A parse-time failure prevents the current file's document from reaching the
  adapter, so declarations parsed earlier in that same file are not committed.
- The adapter's commit is itself not atomic across entries; a later entry
  failure can leave earlier entries from the same document committed.

Added tests for the first two failure boundaries in
`tests/io/control_configuration_ingestion_test.cpp`, committed as
`7c3d488665a35cd5aa293822c64ce9f8b5b91cd3`. The investigation plan was
updated in `docs/plans/setup-case-environment-integration-test.md`, committed
as `df4391a13de37950b24e3889df36eeb7dec5b65b`.

The tests intentionally specify current behavior; they do not introduce
whole-manifest rollback. No local build or CTest was run in this environment.
The user's 978/978 result is the pre-change baseline only. Recheck exact-HEAD
Windows, Linux, and Sphinx CI after the latest documentation commit.

R1 remains Partial. The next larger boundary is still the real
`ReadControlInfo(caseDir)` orchestration, including initialized serial
parallel state, broadcast path, and `log/database.log`; after that, verify
`SetupCaseEnvironment` path application, sequential-case isolation, and
failure cleanup. Do not expand the test target by copying the full executable
source list.


## 2026-10-30 latest continuation: script reader boundary

User-reported local baseline before this slice: 981/981 passed. The starting
`hexin` HEAD was `0e0054d658db092e1cfbc54195ac87d6ef3caf84`; do not treat
that baseline as validation of this slice.

The case-level ingestion test now calls the production
`ReadPrjScript(caseDir)` composition rather than manually invoking manifest
discovery and multi-file parsing. To keep this production entry point
independently linkable, `ReadPrjScript` overloads were moved from
`ControlFileReader.cpp` into the new
`codes/io/src/ControlScriptReader.cpp`. `ControlFileReader.cpp` now retains
the `ReadControlInfo` orchestration boundary (parallel greeting, broadcast,
and database dump). The new source is included by recursive production source
collection and explicitly by `control_configuration_test`.

This separation is an intentional dependency boundary: script ingestion is
distinct from process orchestration. It does not claim full
`ReadControlInfo(caseDir)` coverage. Exact-HEAD Windows/Linux CI and local
CTest are required; no local build was run here. The 981/981 report predates
these edits.

Next: inspect the exact link dependency closure of `ReadControlInfo` and
consider a cohesive production target only if it is useful to both executable
and tests. Preserve real serial/MPI initialization, DataBook broadcast,
logging, PIO, and database dump semantics. R1 remains Partial until
`ReadControlInfo`, effective Case path application, sequential-case
isolation, and failure cleanup are verified.


## 2026-10-30 continuation: production reader orchestration slice

The user reports 981/981 tests passed before this slice. This is a pre-change
baseline only. Starting `hexin` revision:
`144cde3f472fc73d2a8633f84b5eaea874308de8`.

Implemented source changes:
- Corrected the case database dump to use `PIO::OpenCaseFile` rather than
  calling `Prj::OpenCaseFile` directly. The latter performs path resolution
  and file creation but no parallel-rank filtering; the old case dump could
  therefore open/truncate the same output on every MPI rank while its close
  operation was owner-filtered.
- Split explicit path-based PIO operations into
  `codes/io/src/PIOFileAccess.cpp`. The remaining `PIO.cpp` operations are
  task-state-bound convenience entry points. This is a real dependency
  boundary, not a duplicate test implementation.
- Extended `control_configuration_test` to compile the production
  `ControlFileReader.cpp`, `ControlDatabaseIO.cpp`, `PIOFileAccess.cpp`,
  and `LogFile.cpp`.
- Added a serial integration test that initializes the production serial
  parallel state, invokes `ReadControlInfo(caseDir)`, and checks manifest
  ordering/override, typed global DataBase values, `log/database.log`
  contents, and the case-bound diagnostic log.

The new test covers the real serial reader orchestration and the serial
broadcast short circuit. It does not establish MPI collective correctness or
multi-rank file ownership at runtime. Full `SetupCaseEnvironment()`,
effective path application through that entry point, sequential-case
isolation, and exception cleanup remain unverified. R1 remains Partial.

The source-backed dependency and ownership analysis is recorded in
`docs/plans/setup-case-environment-integration-test.md`.

Validation: no local compiler or CTest run was performed here. The user's
981/981 result predates this slice. Inspect exact-HEAD Windows/Linux CI and
request a fresh local test result before claiming the new integration test
passes.


## 2026-10-30 continuation: geometry-core PIO link dependency

The user reported MSVC linker errors from `GridSummaryAdapterTest.exe`:
`OneFLOW_GeometryCore.lib(Zone.obj)` and `GridGroup.obj` referenced
explicit-path PIO methods that were no longer defined in `PIO.cpp`.

Root cause: `tests/geometry/CMakeLists.txt` builds the shared
`OneFLOW_GeometryCore` static library from an explicit source list. After
explicit-path PIO methods were moved to `codes/io/src/PIOFileAccess.cpp`,
this target still listed only `PIO.cpp`. The production executable's
recursive source collection was not affected, and the IO ingestion test
already listed the new source; the geometry test core was the missing
consumer.

Added `PIOFileAccess.cpp` beside `PIO.cpp` in the geometry-core source list.
This fixes the shared library dependency for all geometry tests linking
`OneFLOW_GeometryCore`, rather than patching only `GridSummaryAdapterTest`.

Commit: `eab78cbcc4a0b9ee1fb59a439844a67c6bf7a687`.
No local build or CTest was run here. Reconfigure/rebuild the Windows Debug
geometry test target and run the full suite; this commit is not yet validated
by the user's local test result. Also inspect exact-HEAD CI before treating
the branch as green.


## 2026-10-30 continuation: Case lifecycle integration boundary

The user reports 982/982 local tests passed before this continuation. A fresh
source review mapped the real production path across
`Simulation::RunImpl`, `SimuImp::RunCase`, `SimuContext::SetupCaseEnvironment`,
`TeardownCase`, and process finalization.

Important ownership result: one process context owns parallel/accelerator
initialization and finalization; each case gets a distinct `SimuImp` /
`SimuContext`; case setup and teardown run inside the case cleanup boundary.
A failure in `SetupCaseEnvironment` still reaches `PostProcess` /
`TeardownCase`, after which the outer process lifecycle finalizes the shared
runtime.

The IO path reset contract already has a component test:
`PrjIOPaths.DomainRootsResetWhenBindingNextCase`. It configures project and
domain-specific roots on one case, rebinds a second case, and verifies all
mesh/flow roots resolve under the second case. This proves the `Prj` path
component reset, not the complete `SetupCaseEnvironment` composition.

The remaining R1 gap is therefore not missing isolated tests for each
operation: the real `ReadControlInfo`, IO settings application, and
`Prj` root reset are individually exercised. What remains untested is their
production composition inside `SimuContext::SetupCaseEnvironment`, plus
cleanup after failure at that boundary. The investigation and next extraction
proposal are recorded in
`docs/plans/setup-case-environment-integration-test.md`.

No source code or post-982 test result is claimed in this slice. The latest
hexin revision for this note is recorded by its commit history; check exact
HEAD CI before declaring the preceding PIO source-list fix green.


## 2026-11-01 continuation: shared production runtime and SimuImp integration

The user reports 1096/1096 local tests passed before this slice. This is a
pre-change baseline only.

Starting `hexin` HEAD: `0da2d68deeb7216c174e82630d75dab792103722`.

Implemented on `hexin`:
- `codes/CMakeLists.txt` now builds the recursively collected production
  source set as static `OneFLOW_Runtime`; `OneFlow.cpp` remains the sole
  executable entry point. The runtime target publishes the prior executable
  compile and link requirements so production consumers share one source graph.
- `SimuContext::IsProcessEnvironmentActive()` exposes a read-only process
  lifecycle observation.
- `simu_imp_case_lifecycle_integration_test` links the production runtime and
  invokes real `SimuImp::RunCase()` with a temporary case whose second control
  script is missing. It checks the full Context teardown through seeded task
  and solver-name state, configuration rollback, and process-runtime lifetime.
- Runtime architecture, lifecycle investigation, roadmap, and this handoff
  document the target boundary and acceptance gaps.

Important test contract: after the failed case, task resolution and expanded
solver names must be reset, partial configuration and project-root binding
must be absent, and process runtime must remain active until explicit
`FinalizeEnvironment()`.

No local build or CTest was run here. The 1096/1096 report is pre-change
baseline only. Exact-HEAD Windows/Linux CI and a fresh local build/test are
required because the executable was moved behind a new static-library target.

R1 is improved with real production `RunCase() -> PostProcess() ->
TeardownCase()` integration coverage, but remains Partial. Remaining:
individual teardown-step failure injection in the concrete chain, successful
repeated full SimuImp cases, multi-rank MPI, and CFD numerical regression.
Next action: inspect exact-HEAD CI and fix any build/link regressions before
expanding the integration suite.


Latest validation poll for `db7439f55c9b230004e09640f12f31fa860bcfad`:
- Windows CI queued: https://github.com/eric2003/OneFLOW/actions/runs/41281608533
- Linux CI queued: https://github.com/eric2003/OneFLOW/actions/runs/41281608515
- Earlier CI runs for the preceding C++ commits were still in progress; none had completed at this poll.
- No local CMake configure, build, or CTest was run in this environment. The user's 1096/1096 report remains the pre-change baseline.


## 2026-11-01 continuation: Verification Contract Workbench proposal

The user reports **1125/1125 local tests passed** on the preceding revision. The latest inspected hexin baseline before this documentation slice was the merge commit `74baec02d1e170340224c6e320b02412f184947d`.

The current branch already contains two useful foundations:
- Numerical Contract Workbench: `tools/verification/curve_catalog.py` and `tools/oneflow_gui/verification_curve_dialog.py`, with formula/principle/reference/source/API/documentation/code-sketch/curve data and explicit proves/does-not-prove statements.
- Geometry Contract Workbench: `tools/geometry_workbench` and `tools/oneflow_gui/geometry_contract_dialog.py`, with editable fixture-backed scenarios. Its current stub does not execute the production geometry algorithm; keep that limitation visible.

Added a discussion proposal:
- `docs/plans/verification-contract-workbench.md`
- Indexed from `docs/source/index.rst`.

The proposal recommends a shared contract envelope with domain-specific typed payloads and evidence adapters. Candidate domains include numerical formulas/methods, geometry/mesh, runtime lifecycle, workflows, case regressions, I/O/configuration, and performance. Common navigation is Overview, Principle, References, Architecture, Implementation, Code, Documentation, and Verification, with optional type-specific visualizers such as Formula/Curve, Scenario, Case, Workflow Graph, Mesh View, Benchmark, and Run Artifacts.

Important design decisions proposed (not yet implemented):
- A Case is normally an evidence fixture linked to multiple contracts, not itself the contract.
- Definitions remain versioned and reviewable in the repository; generated run evidence/artifacts live under user data paths.
- Begin read-only and preserve existing source catalogs; do not immediately migrate everything to JSON/YAML.
- Keep catalog/schema/evidence resolution Qt-independent.
- Do not add generic dynamic plugin execution. Use typed, allow-listed adapters that invoke existing test and case systems.
- Preserve the explicit evidence scope: a passing unit test does not establish full physical validation.
- Keep geometry fixture-backed results distinct from production algorithm results.

Industry practices to borrow selectively: requirements traceability, V&V separation, reproducible run manifests, layered testing with production-path integration, ADRs, schema evolution, and explicit claim limits.

Status: **Proposal committed; no runtime or Workbench implementation changes in this slice.** User-reported 1125/1125 is the baseline, not validation of new executable code. Next step is to discuss the five open design questions in the proposal, then inventory current numerical and geometry metadata before Stage 1. Do not start a broad rewrite.


## 2026-11-01 decision: incremental Contract Workbench evolution

The user agrees with a gradual migration: **keep the existing workbenches running first, then abstract and refactor incrementally**. Do not pause working functionality for a broad rewrite.

Working rules:
- Preserve the current Numerical Contract Workbench and Geometry Contract Workbench entry points and behavior while adding shared capabilities.
- Start with read-only compatibility/adaptation; do not migrate their source data formats prematurely.
- Extract shared abstractions only after at least two real consumers demonstrate the same stable need.
- Keep execution in authoritative existing systems (GoogleTest/CTest, geometry native tests, CFD regressions, workflow runners). The Workbench organizes and presents evidence; it must not duplicate solver algorithms or become a competing test engine.
- Keep the shared catalog/validation core Qt-independent and test it headlessly.
- For each migration step, maintain old-path/new-path equivalence tests and a runnable fallback until the new path is established.
- No large-bang GUI, catalog, or runner rewrite.

User-reported validation baseline for this continuation: **1125/1125 local tests passed**. This validates the preceding user-tested revision, not any future implementation work.

Recommended first implementation slice after the design review:
1. Inventory current Numerical entries and Geometry scenario metadata.
2. Define the smallest read-only common view/protocol needed to list a contract's stable ID, title, domain/kind, overview/principle, references, implementation/documentation links, and evidence links.
3. Adapt one existing numerical entry and one geometry scenario without changing either source format or current UI.
4. Add headless tests for adaptation, missing references, and explicit fixture-vs-production evidence labeling.
5. Only then add a shared read-only browser surface or common navigation shell.


## 2026-11-01 implementation: first read-only Contract adapters

The user confirmed the migration strategy: keep existing workbenches working,
then abstract and refactor incrementally. The first executable-code slice now
exists on `hexin`:

- `tools/verification/contract_catalog.py`
  - Immutable, Qt-independent `ContractSummary` and `ContractEvidence`.
  - `adapt_theory_entry` adapts the current numerical dataclass without
    changing `curve_catalog.py`.
  - `adapt_geometry_scenario` adapts an already loaded geometry scenario
    without changing its JSON format or running either the fixture pipeline
    or production C++.
  - `validate_contract_summaries` checks duplicate IDs, path containment,
    and existence of source, documentation, theory CSV, and linked-test
    source files.
- `tools/verification/test_contract_catalog.py`
  - Covers both adapters, evidence-status semantics, invalid/duplicate IDs,
    missing and escaping paths, and repository references.
- `tools/verification/README.md` and
  `docs/plans/verification-contract-workbench.md` describe the compatibility
  layer and focused validation commands.

Evidence semantics are deliberately conservative:
- numerical API names and theory CSV are `declared_not_executed`;
- a geometry fixture is `fixture_available`, not production verification;
- linked GoogleTest declarations are `linked_not_executed`;
- a non-null scenario result is `result_recorded_unverified` until a
  trustworthy runner/provenance model exists.

No existing GUI entry point or source data format has changed. This slice
does not add a generic runner, JSON/YAML migration, or shared GUI shell.

Assistant has not run the new Python tests or full CTest in the user's
Windows/MSVC environment. The user's 1125/1125 result remains the
pre-implementation baseline. First run:

```powershell
python -m unittest tools.verification.test_contract_catalog
python -m unittest tools.verification.test_curve_catalog
```

Then run the full existing suite. Resolve any failures before adding more
consumers. Next likely increment: make the adapter inventory all current
numerical entries and geometry scenarios, report invalid/stale links, and
only then expose a read-only combined browser view. Do not change the two
existing GUI flows yet.

## 2026-11-01 implementation: combined contract inventory

The next incremental slice extends the read-only compatibility model:

- `load_contract_catalog(repository_root)` enumerates all current Numerical
  `TheoryEntry` records and all Geometry scenario JSON files through their
  existing source loaders.
- Canonical IDs are namespaced as `numerical/<source-id>` and
  `geometry/<source-id>`; `source_id` retains the original identifier.
- Geometry fixture evidence records the repository-relative JSON path.
- Validation checks duplicate IDs, repository-relative path containment,
  source/document/data file existence, and whether each linked GoogleTest
  declaration is actually present in its declared C++ source.
- `tools/oneflow_gui/test_test_inventory.py` explicitly verifies that the
  new `tools/verification/test_contract_catalog.py` methods are discovered
  by the existing Workbench test inventory.

This remains read-only discovery. It does not invoke GoogleTest, CTest,
geometry production algorithms, or persist execution results. The test
inventory's discovery of a Python test is not evidence that the test passed.

Focused commands:

```powershell
python -m unittest tools.verification.test_contract_catalog
python -m unittest tools.oneflow_gui.test_test_inventory
python -m unittest tools.verification.test_curve_catalog
```

The assistant has not run these commands in the user's Windows/MSVC
environment. The last user-reported 1125/1125 remains a pre-change baseline.
Do not add GUI integration until these checks pass. The next design step after
validation is to inspect the generated catalog and decide which traceability
fields are genuinely missing before introducing Runtime/Workflow contracts.

The combined loader also reuses the existing Numerical catalog's pure-API
reference validator. It checks that declared API references resolve to
repository symbols, in addition to validating source/data/document paths and
linked Geometry GoogleTest declarations. This reuses established validation
logic rather than creating a second parser for the Numerical catalog.


## 2026-11-01 implementation: Contract Workbench tests in GUI Unit Tests

The user reported 1125/1125 local CTest tests passed before this slice and
confirmed these focused Python modules pass locally:
- `tools.verification.test_curve_catalog`: 5 tests.
- `tools.verification.test_contract_catalog`: 9 tests.
- `tools.oneflow_gui.test_test_inventory`: 6 tests.

Reviewed the current `hexin` GUI test architecture:
- `test_inventory.py` performs read-only source discovery of GoogleTest
  declarations under `tests/` and Python unittest methods under `tools/`.
  It can attach Geometry scenario input/expected metadata only when the
  scenario explicitly links a test. Its result field remains unset.
- `repository_test_inventory_dialog.py` presents that catalog; it does not
  execute tests.
- `test_runner.py` owns an explicit Python command registry plus the CTest
  command. `test_dialog.py` executes these commands sequentially.
- The GUI's Unit Tests action therefore differs from the Repository Test
  Inventory: one executes registered commands; the other reports declarations.

Changes on `hexin`:
- Added the three passing modules to `_PYTHON_UNIT_TESTS` in
  `tools/oneflow_gui/test_runner.py`.
- Extended `tools/oneflow_gui/test_test_runner.py` to assert that all three
  module paths remain registered in the GUI unit-test command list.
- Added `docs/plans/testing-architecture.md` and linked it from the Workbench
  README. The document describes test-layer ownership, each module's purpose,
  discovery-versus-execution semantics, evidence limitations, and industry
  practices.

Design decision:
- Unify the GUI entry point and command/result presentation, not the underlying
  test frameworks. CTest remains authoritative for CMake-registered native
  tests; Python unittest remains authoritative for Python tests; the CFD
  regression harness and Development Test case runner retain their own
  execution semantics.
- Keep the source inventory broader than the execution allow-list. Do not
  automatically execute every AST-discovered `test_*.py`: commands may need
  specific arguments, dependencies, or working directories.
- Contract fixture metadata and linked-test declarations remain unexecuted
  until an actual runner reports a result.

Commits:
- `22201a1a23cf7eac91689fe87bd3e2f549b3b894`: register the three modules.
- `c3d5c50709770bde07ea6aefcf2bd4fd07a0a0f0`: test the command registry.
- `1ff595bf6d338231511bccd68a133bfc966b930d`: add testing architecture doc.

No tests were executed by the assistant in the user's Windows environment.
The user's 1125/1125 result and 5/9/6 focused Python results are pre-change
validation for the code/documentation slice. Next validation:
```powershell
python -m unittest tools.oneflow_gui.test_test_runner
python -m unittest tools.verification.test_curve_catalog
python -m unittest tools.verification.test_contract_catalog
python -m unittest tools.oneflow_gui.test_test_inventory
ctest --test-dir build -C Debug --output-on-failure
```


## 2026-11-01 follow-up: split CTest and Python Unit Tests in GUI

User requested separate GUI selections for CTest and Python tests.

Changes on `hexin`:
- Added `build_ctest_test_commands()` and
  `build_python_test_commands()` to `tools/oneflow_gui/test_runner.py`.
  The legacy combined `build_unit_test_commands()` remains for callers that
  need the combined sequence.
- Replaced the single "Unit Tests (CTest and Python tests)" checkbox in
  `test_dialog.py` with independent "C++ Unit Tests (CTest)" and
  "Python Unit Tests (unittest)" checkboxes. Both default to checked, but
  either can now run independently.
- If CTest is selected but `build/CTestTestfile.cmake` is absent, the GUI
  reports that the CMake build tree must be configured; it does not silently
  skip the selected test group.
- Added command-builder tests for independent command construction and
  unconfigured CTest handling.
- Updated GUI and testing architecture documentation.

Commits:
- `87c393d41c3b25f4bfd348f8d4640774b3204817`: add independent command builders.
- `d15565aab3e5e47021bb10b33cd194f38a50bfeb`: split GUI test selections.
- `7d178caa3f7c7906b11471d1e3a4ed41a3ad8348`: remove combined builder from GUI path.
- `f6f280e7e1a74e0c9f3f6e28299a3d12e282aa44`: test independent command construction.

Assistant has not run tests in the user's Windows environment. Next validation:
```powershell
python -m unittest tools.oneflow_gui.test_test_runner
python -m unittest tools.oneflow_gui.test_test_inventory
python -m unittest tools.verification.test_curve_catalog
python -m unittest tools.verification.test_contract_catalog
```
Then open the GUI Tests dialog and run CTest and Python Unit Tests separately.

## Python test inventory and execution-registry audit (2026-11-01)

The Workbench Python test command registry was expanded from 24 to 41
commands. Newly registered coverage includes the mesh-layout editor document
and rectangle compiler, Geometry Workbench analytic/scenario tests, background
task services, project/template inventory, SA closure curves, and the standalone
Tkinter runner test.

tools/oneflow_gui/test_inventory.py now discovers Python unittest methods
under tools/, tests/, and gui/python/tkinter/. Its
audit_python_test_registry() compares discovered test source files with
explicit module, discovery, and script commands in
tools/oneflow_gui/test_runner.py. The audit reports discovered, registered,
excluded, unregistered, and stale-exclusion paths. Every discovered module
must be registered or have a documented exclusion.

Current intentional exclusions:
- Qt widget/queue and dialog tests pending a dedicated headless GUI test policy.
- LaTeX preview tests pending the optional Matplotlib rendering environment.

The audit is exercised by
tools.oneflow_gui.test_test_inventory, including a negative test proving
that an unregistered unittest module is detected. Example-local/tutorial
verification scripts are outside the generic unit-test roots; they retain
their own case-specific execution contracts.

Validation still required on the user's Windows checkout:

    python -m unittest tools.oneflow_gui.test_test_runner
    python -m unittest tools.oneflow_gui.test_test_inventory
    python -m unittest tools.oneflow_gui.test_test_runner tools.oneflow_gui.test_test_inventory

Run the full Python Unit Tests group in the GUI after pulling the changes.
The assistant did not execute the updated suite in the user's Windows
environment.

Follow-up cleanup from the user's GUI test output:
- workflow_process.run_process() now closes the captured subprocess stdout
  stream when the reader thread reaches EOF, preventing an unclosed-file
  ResourceWarning. The Windows process test now uses io.StringIO so the
  mocked stream follows the same closeable-file contract.

## Background task stop-state correction (2026-11-01)

The user's Windows run exposed a failure in
test_background_task_host.test_host_stops_active_process_when_stop_file_appears:
the task ended as failed instead of stopped. The host now latches the stop
request as soon as the stop file is observed, performs process-tree termination
and fallback cleanup, and finalizes as stopped when the requested process has
been reaped. The test explicitly verifies that its stop-request thread delivered
the request before asserting the persisted terminal state.

Validation required on Windows:

    python -m unittest tools.oneflow_gui.test_background_task_host
    python -m unittest tools.oneflow_gui.test_background_task_manager


Follow-up hardening on the same slice:
- Contract JSON sections are shape-checked before adaptation.
- Declared IDs must use their domain as the namespace.
- Declared evidence statuses are validated against explicit semantics
  (`linked_not_executed`, `fixture_available`, `passed`, `failed`,
  `blocked`, `stale`, etc.); arbitrary labels such as `green` are rejected.
- Test fixtures were updated for the common `architecture` and `status`
  fields.
- Latest focused-test source commits:
  `69e362b50a28efa1c95a783f0ba300c6006082b8`,
  `b19040a57bb6338a6f95ef12bf7379ddb48353ce`.
- Latest catalog validation commits:
  `e0dc99728de0cad69244005c01a80b11de7a3033`,
  `2bb1d6af8ec65156245c346b211726c8cf661bf8`,
  `70230b22886f4ce9fbf69af4d29bea9a9f33e48c`,
  `7f23f44ab972506bb1e3c8da6b64a8611edb19de`.

The user's 1126/1126 result was reported before these Contract Workbench
changes. Re-run the focused catalog tests and full suite; do not mark this
slice verified until then.


Final evidence-link correction: declared `google_test` records are now
validated by the same source-declaration checker as Geometry
`linked_test` records. This ensures the Runtime contract's three test links
are not merely path-checked; each named GoogleTest suite/case must be present
in its declared C++ source. Commit:
`1f28288bfa88cf87d1d86bbb9eb76d346bcfab8a`.


Case-contract follow-up hardening after the initial handoff entry:
- `CaseContractData` now explicitly declares residual output channels.
- The catalog requires residual outputs to be a subset of the compared outputs.
- It validates that the output manifest and contract output lists match exactly.
- It checks that each residual output exists in the canonical residual database,
  has `iter` and `sub-iter` columns, and has exactly `max_steps` rows.
- It rejects unsupported Case kinds and malformed residual database roots.
- Tests include tolerance drift and residual-history length drift.
- Documentation records these additional invariants.

Latest focused-slice commits include:
`3c8882f4e3afd2f685f2ef06dab539bd98504098`,
`fe471a278ec9d08e9812c5302719ff9b8053268a`,
`be6ea51bb09e0fc4cd91e1401e07d0394de88ae1`,
`8674ede4725e12e0cd769244fb455ab04295e9fa`,
`f5657d890e718cc3ecc63f7a625f7fed3e239056`,
`bd8bf7ef0cb1fb881307c10f7f00630906a05c3b`.

The exact latest hexin HEAD at this handoff is
`bd8bf7ef0cb1fb881307c10f7f00630906a05c3b`. No CI status was reported for
this direct branch commit and no local Windows test run is claimed.


## 2026-11-01: visible cross-domain Contract Workbench entry

The user explicitly requested that the Contract Workbench be visible in the
desktop interface, with distinct entry points for Formula/Knowledge, Geometry,
Case, and Runtime. This request supersedes the earlier temporary instruction
to avoid expanding `tools/oneflow_gui` for this specific feature. The repository
root `gui/` remains out of scope.

Implemented on `hexin`:
- Added `tools/oneflow_gui/contract_workbench_dialog.py`.
- Added a domain hub with Formula & Knowledge, Geometry, Case, and Runtime
  buttons.
- Formula & Knowledge routes to the existing
  `VerificationCurveDialog` (the existing title already identifies it as
  Contract Workbench — Formula knowledge).
- Geometry routes to the existing `GeometryContractDialog`.
- Case and Runtime open a shared read-only `ContractDomainDialog` driven by
  `load_contract_catalog()`.
- Case view adds a typed Case Setup tab for suite, solver, physics, mesh/input,
  compared outputs, residual policy, and analytical reference paths.
- Runtime uses the shared Overview, Principle, Architecture,
  Implementation/Code, Documentation/References, and Verification tabs.
- Replaced the two separate home-page Geometry Contracts and Verification
  Curves buttons with one **Contract Workbench...** entry.
- Added `test_contract_workbench_dialog.py` for domain buttons and Case/Runtime
  navigation, and registered it as the 42nd Python command in
  `test_runner.py`.
- Updated `tools/oneflow_gui/README.md` and the Chinese
  `docs/source/workbench_user_guide_zh.rst`.

The new UI is a presentation layer only. It does not execute C++ tests, run CFD,
or upgrade evidence statuses. Existing Formula and Geometry domain tools remain
in place; this is an incremental integration rather than a rewrite. Workflow
and Performance buttons are intentionally deferred until their typed contracts
have grounded repository content.

Focused validation to run locally:
```powershell
python -m unittest tools.oneflow_gui.test_contract_workbench_dialog
python -m unittest tools.verification.test_contract_catalog
python -m unittest tools.verification.test_curve_catalog
```
Then run all registered Python commands and the full CTest suite. The previous
1126/1126 and 41-command pass results predate this UI integration; no local
Windows test result is claimed for these commits.

The new UI test is registered as the 42nd Python test command. The latest
`hexin` HEAD for this handoff is
`246b1f72ff91af7c7352ec73e5b63309ba4ee876`.


## 2026-11-01: Case Contract artifact navigation

Extended the visible Case Contract view in
`tools/oneflow_gui/contract_workbench_dialog.py`:
- **Open case directory...** opens the declared repository case folder.
- **Open suite and references...** opens the declared suite manifest, residual
  baseline, and retained Blasius reference files.
- Both actions resolve declared paths under the repository root. Directory
  navigation rejects a path that escapes the repository; file navigation uses
  the existing containment-checked `_open_paths` helper.
- These are read-only navigation actions; they do not run CFD or mutate
  reference data.

Extended `test_contract_workbench_dialog.py` to mock the desktop URL-opening
boundary and assert the exact case directory and all five suite/reference
targets. The test remains in the explicit Python command registry (42 commands).
Updated the English Workbench README, Chinese user guide, and Contract Workbench
design plan.

Focused validation:
```powershell
python -m unittest tools.oneflow_gui.test_contract_workbench_dialog
python -m unittest tools.verification.test_contract_catalog
```
The latest user-reported 1126/1126 baseline predates these changes. No local
Windows test execution is claimed.


The desktop-open tests replace the module-level `QDesktopServices` dependency
with a mock object rather than patching a method on the PySide C++ extension
type. This keeps the test independent of Qt's type mutability and the host
desktop shell.

Latest `hexin` HEAD after this slice:
`925a8c779b6944eecbf4f880af46730bc5e2eafb`.


## 2026-11-02 continuation: repository CFD case setup-only integration

The R1 production integration target now declares a setup-only smoke test for
the checked-in test/grid/rae2822convert control scripts. The test copies the
script directory to a temporary case, uses the production Context setup and
teardown methods, asserts typed database values and generated diagnostics,
and does not resolve or execute the Grid task. This avoids source-tree output
pollution and keeps control ingestion separate from grid conversion.

The case's grid.txt and part.txt retain legacy asset names that do not all
match the case's checked-in files. Consequently, successful setup is not
evidence that the Grid task or conversion output is valid. A separate task
execution/output contract is required for that claim.

CMake defines ONEFLOW_SOURCE_DIR for the production runtime integration
test. The contract declaration links the exact GoogleTest name as
linked_not_executed. Static catalog resolution, CMake target declaration,
CTest discovery, actual execution, and pass outcome remain distinct evidence
states. The assistant has not run the user's Windows build or CTest.


## 2026-11-03 continuation: formula preview layout and CFL ramp contract

Based on the current `hexin` source after the 2026-11-02 integration slice:

- Moved the Parameter Formula tab's preview below the symbol definitions, LaTeX source, and formula actions. The GUI test asserts the widget order so this remains an intentional layout contract.
- Extracted `CflAtIteration` as a pure policy from `TimeStep::CalcCfl`. The caller still selects `outerSteps`, or `innerSteps` when `dualtime == 1`.
- Added six focused GoogleTests for ramp start, interpolation, boundary, post-ramp behavior, descending schedules, and a zero-length ramp at iteration zero.
- Added the `parameter/cfl-ramp` Contract Workbench entry and numerical documentation. The source trace distinguishes CFL scheduling from `global_dt`: the local branch uses CFL-scaled cell spectral radii; the global branch uses `ctrl.pdt`; the local-global branch reduces local steps to a common minimum. The supported HIP fast path is restricted to local inviscid stepping.
- Added the CFL ramp to the Run Control group and updated the catalog and GUI search tests.

Validation status: test declarations and source links are checked into the catalog, but they remain `linked_not_executed`. No local Windows/MSVC build, CTest, or Python GUI/catalog test run is claimed for this slice. The latest queried GitHub combined status and PR-associated workflow list did not yet expose checks for the exact final commit. Re-run the focused policy test, Contract Workbench/catalog tests, and full Debug CTest on the exact `hexin` revision before promoting execution evidence.

## 2026-12-21 continuation: keep optional METIS types out of CPU-only builds

Starting `hexin` HEAD: `9123cf5cbd9fc01f81537aba8fd97c3b703b023d`.

- The macOS CI configured with `METIS_ENABLE=OFF` and
  `CGNS_ENABLE=OFF`, then failed while compiling
  `GridWorkflow.cpp`: `Partition.h` exposed `std::vector<idx_t>`
  even though `idx_t` was only declared by the conditionally included
  METIS header. This was an optional-dependency type leak, not a path-contract
  failure.
- `PartitionIndex` now aliases METIS `idx_t` when METIS is enabled and
  uses the project-independent integer representation otherwise. The
  structured partition path uses this type in both configurations.
- METIS-only headers and graph-partition calls are guarded by
  `ENABLE_METIS`. A build without METIS now emits a clear runtime error if
  graph partitioning is requested, while structured partitioning remains
  available.
- Regression evidence: the existing macOS CPU-only GeometryCore build is the
  discriminating compile test; it previously failed at `Partition.h`.
  The 449 Python tests in the same workflow had passed before the native build
  step. The fix itself still requires a new macOS build/CI result.

Mainline relation: this is a cross-platform build-contract correction needed
to keep the macOS workflow aligned with the Windows/Linux CPU build and to
allow the Mesh-to-CFD native geometry/CLI checks to execute on macOS. It does
not change the path comparison behavior tested by the triggering commit.

Next action: validate the exact fix commit with the macOS CPU-only build and
the existing Windows/Linux workflows; then resume the shared Mesh-to-CFD
implementation-contract checks.

## 2026-12-21 continuation: isolate CGNS-only conversion code from CPU-only builds

Starting `hexin` HEAD: `41ba639852044e4f3b6d828deda086003d33e523`.

- The macOS run `50804331940` passed Python package compilation, shared GUI/runtime
  contracts, Qt Workbench initialization, and CMake configuration. The native build
  then failed in `GridConversion.cpp`: CGNS BC enum constants were unavailable and
  CGNS classes were only forward-declared because `CGNS_ENABLE=OFF`.
- The failure exposed a wider source-boundary issue: the GeometryCore test target
  unconditionally compiled the legacy CGNS conversion dispatcher, SU2/Plot3D CGNS
  adapters, CGNS unstructured writer/model, and CGNS test utility even when CGNS was
  disabled. These sources are not needed by the independent native geometry library
  and CLI.
- The correction makes those translation units conditional on `CGNS_ENABLE`. A
  dedicated no-CGNS conversion entry point remains linkable and reports that legacy
  grid conversion requires CGNS. CGNS boundary mapping APIs now fail explicitly or
  return their unavailable sentinel in a no-CGNS build; they no longer reference
  CGNS enums unconditionally. The CGNS-only BC mapping test is registered only when
  CGNS is enabled.
- The follow-up source audit also isolated the CGNS-backed `GridElem` importer and
  the `ScalarGrid`/`ScalarZone` adapter chain (which requires both CGNS and METIS).
  `GridGroup` keeps its normal grid path and reports a clear error if its optional
  scalar test-grid path is requested without both dependencies. The Plot3D-only cavity
  output path remains available when CGNS is disabled. Core element-topology code uses
  project-owned element identifiers with the stable CGNS 4.4 numeric mapping; this
  preserves topology registry behavior without importing CGNS I/O types.
- CPU-only regression tests verify the unavailable conversion diagnostic, unavailable
  boundary mapping, and stable element IDs. The macOS workflow is the discriminating
  build because it deliberately disables both METIS and CGNS while still building
  the native geometry/CLI targets.

Mainline relation: this is the next cross-platform build-contract fix after the
METIS optional-type leak. It keeps macOS CPU-only validation aligned with Windows
and Linux configurations and is required before the OECD/NEA four-route native
C++ acceptance stages can run. It does not alter mesh algorithms or CFD behavior.

Validation status: the exact CPU-only build still needs CI execution; no local macOS
build is claimed. Verify that native CLI smoke, Mesh-to-CFD implementation contracts,
OECD route catalog, CTest, and documentation tests execute rather than being skipped.



## 2026-12-21 continuation: apply optional CGNS/METIS boundaries to production targets

Starting `hexin` HEAD: `060902395780bf8c5c6430b5f8b672330b0a907a`.

The completed macOS run `50807268971` exposed a remaining no-CGNS compile leak:
`ClassicGridGeneration.cpp` included `CgnsTest.h` unconditionally, and that
public header names CGNS's `cgsize_t`. The classic generator dispatch now
includes and invokes the CGNS test implementation only when `ENABLE_CGNS`
is defined. The stable generation ID remains in the dispatch table; in a
no-CGNS build it fails explicitly with a diagnostic. A focused regression test
covers that disabled path.

The completed Linux run `50807268967` exposed a separate target-boundary error:
source discovery placed both `GridConversion.cpp` and
`GridConversionUnavailable.cpp` in `OneFLOW_RuntimeObjects`, producing a
duplicate definition of `ONEFLOW::ConvertGrid`. The production source list
now selects exactly one implementation: the real dispatcher when CGNS is
enabled, or the unavailable stub when CGNS is disabled. It also excludes the
known CGNS adapters outside `codes/cgns` and the legacy scalar partition
chain when its CGNS/METIS pair is incomplete.

This is a production-target correction, not just a GeometryCore test fix.
The prior change had conditioned several test sources but had not applied the
same boundary to the dynamically discovered production source list.

Mainline relation: this closes the next cross-platform build-contract gap
required before macOS can proceed from native CLI compilation to Mesh-to-CFD
and OECD/NEA route acceptance. It does not change mesh-generation algorithms
or CFD numerics.

Validation evidence before this fix:
- macOS `50807268971`: GUI/runtime contracts and CMake configure passed;
  native build failed at `ClassicGridGeneration.cpp` due to `cgsize_t`.
- Linux `50807268967`: CMake build reached link and failed because both
  `ConvertGrid` implementations were linked.
- Windows `50807268851` was still running when inspected; its result is not
  inferred from the macOS/Linux failures.

Validation after this fix is pending new CI runs. Do not mark the optional
CGNS/METIS build matrix verified until the production build and relevant
GeometryCore tests pass with the optional libraries disabled and enabled.

## 2026-12-22 continuation: use native volume meshing for S-bend STL routes

Starting `hexin` HEAD: `82f48233e`.

- The S-bend CPP `manual_stl` and `generic_planar_cut` routes now send their STL
  and region manifest to the existing `mesh-stl-volume` C++ command with
  `--triangle-provenance`, report/events paths, and the standard implementation
  identity/stage contract. Python Reference and Hybrid route behavior is retained.
- The report must say `validated: true` and `status: success`; the resulting MSH
  is inspected for the route report. The route stage event now identifies C++ as
  the volume mesh generator.
- Verified: the opt-in Gmsh integration test
  `grid.tests.python.stl_to_gmsh.test_s_bend_geometry.SBendGeometryTest.test_all_s_bend_native_cpp_routes_generate_valid_volume_meshes`
  passed (1 test, 26.159 s), including real Gmsh execution for both changed routes.
  The Manual STL case produced and validated its mesh. This is local evidence,
  not exact-commit CI evidence.
- Remaining gap: add an independently rotated oblique-port fixture to prove the
  orientation-independent classification contract, then check cross-case OECD
  compatibility with the legacy option disabled.

Next: add and run the rotated-port regression fixture against the shared C++
pipeline before broadening this route pattern to other cases.

---

## 2026-12-22 continuation: move S-bend OCC mesh validation into C++

Starting `hexin` HEAD: `82f48233e` (the preceding local S-bend changes remain
uncommitted in the same delivery batch).

- The `occ_native` path previously ran Gmsh from Python and then called
  `_validate_native_mesh`. The 90-degree pipe-bend route already demonstrates the
  shared `mesh-volume` command, including exact required Physical Groups.
- S-bend OCC Native now uses `mesh-volume` to generate and validate the mesh in
  one C++ pipeline call. It requires `wall:2`, `inflow:2`, `outflow:2`, and
  `fluid_domain:3`, checks the C++ report, and records detailed C++ events under
  `mesh_validation.events.jsonl`. Python-only invocations retain their previous
  route behavior.
- Verified with real Gmsh: the opt-in
  `test_all_s_bend_native_cpp_routes_generate_valid_volume_meshes` passed (1 test,
  25.637 s). It covers the OCC Native change and the previously converted Manual
  STL and Generic Planar Cut routes. `git diff --check` remains clean.

Next: add an independently rotated oblique-port regression fixture; this is still
needed to establish arbitrary-orientation classification beyond the current cases.

---

## 2026-12-22 continuation: use native volume meshing for S-bend OCC-to-STL

Starting `hexin` HEAD: `e0f881b85`.

- The `occ_to_stl` route had retained Python volume generation and a separate
  Python mesh-validation stage although it already produced the STL and region
  manifest accepted by the shared native STL volume pipeline.
- Added `_run_native_stl_volume_mesh` as the shared adapter for all three S-bend
  STL routes. It passes each manifest to `mesh-stl-volume` with triangle
  provenance, validates the C++ report, and records C++ stage events.
- Verified with real Gmsh: the opt-in all-route integration test passed (1 test,
  25.720 s). It confirms OCC-to-STL volume generation is CPP and no Python mesh
  validation event is emitted for that route.

Next: complete the independently rotated oblique-port regression fixture; it is
still needed to verify arbitrary-orientation classification independently.

---

## 2026-12-22 continuation: move S-bend OCC surface export into shared C++

Starting `hexin` HEAD: `e0f881b85`.

- Reused `ExportNamedSurfaceMesh` from `TjunctionSurfaceExporter` through a new
  generic CLI operation, `export-named-surface-msh`. The command accepts MSH 2.2
  or 4.1 input, maps named Physical Groups to regions/subregions, and emits the
  implementation stage events from C++.
- S-bend OCC-to-STL now uses that command to write the closed STL, region STLs,
  and `region_manifest.json`. Python still writes the case-specific geometry
  metadata sidecar after export; it no longer performs surface CORE export.
- The command-line build initially hit MSVC C1902 (Program database manager
  mismatch). The subsequent user-reported Visual Studio build completed; the
  rebuilt CLI timestamp is newer than the source, and `--help` lists the new
  command.
- Verified with the rebuilt CLI and real Gmsh:
  `test_all_s_bend_native_cpp_routes_generate_valid_volume_meshes` passed (1 test,
  28.554 s). The integration test checks that OCC-to-STL export and volume mesh
  generation are CPP stages and validates the resulting Physical Groups.
- Python regression `grid.tests.python.stl_to_gmsh.test_s_bend_geometry` passed
  31 tests with 5 opt-in Gmsh tests skipped in its non-integration run.

Next: add the independently rotated oblique-port regression fixture, then verify
the OECD route with the legacy provenance option disabled.

---

## 2026-12-22 continuation: expose the S-bend Manual STL CPP route

Starting `hexin` HEAD: `843420295`.

- A user event trace showed C++ Manual STL source generation followed by Python
  volume meshing. The CPP adapter existed, but `grid/case_catalog.json` still
  registered `native_cpp_geometry` to `run_pipe_geometry_case.py`, which is the
  C++ source plus Python volume-meshing route. This differed from 90-degree Pipe
  Bend Manual STL, whose catalog points at `run_pipe_geometry_native_cpp_case.py`.
- Corrected the S-bend catalog to select its dedicated
  `manual_stl/automatic_tetrahedra/cpp/run_case.py` adapter. Added catalog
  regression coverage for all four S-bend CPP routes and retained the adapter
  contract test. The opt-in all-route real-Gmsh test invokes the Manual STL CPP
  adapter and verifies its CPP volume-stage events.
- Verified: all-route Gmsh integration passed (1 test, 29.499 s); adapter
  contract test passed; Python compile and diff checks passed. The ordinary
  S-bend suite also passed 31 tests with 5 opt-in integration tests skipped.

Next: add the independent rotated oblique-port regression fixture.

---

## 2026-12-23 continuation: move Hexagonal Duct Manual STL volume work to C++

Starting `hexin` HEAD: `10d5c1324`.

- The Hexagonal Duct Manual STL catalog's Native C++ adapter previously generated
  the STL through OneFLOW_Geometry_CLI but then called the Python region-aware
  volume mesher and Python MSH validator. Its Hybrid adapter shared the same
  `main()` entry point, so the migration now uses an explicit CPP-only flag;
  Hybrid and Python Reference retain their existing meshing path.
- The CPP Manual STL route sends its generated STL and checksum-bound region
  manifest to the existing `mesh-stl-volume` command, writes report and event
  artifacts, requires `validated: true` and `status: success`, and uses the
  native report for the route mesh summary. The native pipeline checks named
  Physical Groups and tetrahedral mesh topology. The axis-aligned cap selector
  remains suitable for this straight X-axis duct; this change does not expand
  the pipeline's port-plane selection contract.
- Verified: `test_straight_hexagonal_duct` passed (11 tests). A direct Windows
  end-to-end run with the built Debug CLI and Gmsh 4.15.2 passed; source STL
  generation and volume mesh events both report `language=cpp`, and the native
  report has `status=success` and `validated=true`. This did not rebuild the CLI
  because only Python and Markdown changed.
- The Mesh-to-CFD Tests dialog uses the same `native_cpp_geometry` implementation
  ID. Its command builder resolves the catalog to the `cpp/run_case.py` adapter
  and passes `--geometry-executable`; a regression assertion now covers this
  GUI producer-command boundary. A user log still showing the old Python volume
  stage and `run_hexagonal_duct_route` module does not match the current command
  contract and should be treated as evidence from an older/different runtime
  until a fresh GUI run records its launched command.

Next: inspect another Manual STL case with the same runner/manifest contract and
only generalize shared code when its geometry-specific needs fit the established
pipeline.

---

## 2026-12-23 continuation: reuse native STL meshing for Rectangular Duct Manual STL

Starting `hexin` HEAD: `e25455874`.

- Straight Rectangular Duct had the same gap as Hexagonal Duct: its Native C++
  Manual STL adapter generated the named-region STL in C++, then used Python for
  volume meshing and mesh validation. Its Hybrid implementation remains separate.
- Added `grid/stl_to_gmsh/native_cpp_stl_volume_mesh.py` as the shared adapter
  for `mesh-stl-volume`, report/status checking, implementation events, and the
  route-compatible mesh summary. Both straight-duct Manual STL C++ routes now
  use it. The rectangular route retains its four-wall-patch report contract.
- Added real-route event/report assertions and updated the rectangular duct
  route documentation. This reuses the established classified-shell pipeline;
  it does not extend arbitrary oblique port selection.
- Verified on Windows with the existing Debug CLI and Gmsh 4.15.2: Hexagonal
  Manual STL reported 1,319 TETRA_4 elements and Rectangular Manual STL reported
  1,230; both emitted C++ source and volume events and native success/validated
  reports. The combined `test_straight_hexagonal_duct` and
  `test_straight_rectangular_duct` suites passed (22 tests). No C++ rebuild was
  needed; changes are Python, test, and Markdown only.

Next: run the targeted rectangular and hexagonal duct suites plus native CLI/Gmsh
Manual STL integrations, then record exact outcomes.

---

## 2026-12-23 continuation: migrate diffuser Manual STL meshing to native C++

Starting `hexin` HEAD: `a9a41d519`.

- The Straight Circular Diffuser C++ Manual STL migration generated the
  cosine-profile shell through OneFLOW_Geometry_CLI and checked its geometry
  against a Python reference, but still invoked Python volume meshing and MSH
  validation. It now uses the shared native C++ STL pipeline. Runtime Python
  parity was moved into the regression test, so this Manual STL entry is now a
  true Native C++ producer in the catalog.
- The CPP migration adapter now routes only its Manual STL volume stage through
  the shared native C++ STL helper. Python Reference and Hybrid continue using
  the Python mesher. Source generation and volume generation emit CPP stage
  events; native status and mesh metrics feed the existing route report.
- Verified with the Debug CLI and Gmsh 4.15.2: Manual STL passed Python surface
  parity and C++ volume validation with 4,701 TETRA_4 elements. Both event files
  report CPP PASS; no Python mesh-validation event is emitted. Targeted unit
  and route integration tests passed: 16 tests, including all four native C++
  Gmsh routes. The expanded run exposed and fixed geometry-module imports that
  leaked the geometry directory into global `sys.path`; imports now load from
  their owning files without contaminating other route tests.
- The GUI categorizes each runnable option by the catalog `kind`; migration
  progress is separate metadata. In-progress C++ routes were incorrectly
  tagged `hybrid`, so the GUI placed them beside the real Hybrid option and
  left the C++ category empty. Kept the completed Manual STL route as `cpp`
  and changed the seven in-progress C++ targets to `kind: cpp`, labeled
  `C++ (migration in progress)`. Each target stays runnable, its actual
  Hybrid counterpart stays in Hybrid, and event logs continue to show which
  stages run in C++ or Python. No special GUI filtering is needed.
- Verified the Tests dialog registration contract: the diffuser Manual STL now
  exposes exactly Python, Hybrid and Native C++ choices. The full
  `tools.oneflow_gui.test_mesh_validation` suite passed (138 tests, 1 skipped).
  Diffuser route registration checks now require each in-progress C++ target
  to appear alongside Python and Hybrid. Inventory tests preserve the
  intentional native mesher split for rectangular and hexagonal Manual STL
  routes. `py_compile` and `git diff --check` passed. The previously recorded
  real-Gmsh diffuser route suite passed 18 tests; the catalog/UI correction
  does not alter those runners.

Next: continue the native migration one coherent Manual STL route at a time;
keep its C++ catalog option visible throughout and use stage events to record
which work remains Python-backed.

---

## 2026-12-23 continuation: verify C-bend and finish rectangular diffuser Manual STL C++

Starting `hexin` HEAD: `1ebc4854a`.

- Verified the rectangular C-bend diffuser's existing native C++ route with
  real Gmsh. `grid.tests.python.stl_to_gmsh.test_rectangular_c_bend_diffuser_geometry`
  passed all 13 tests, including its opt-in integration test across all four
  native C++ route adapters and exact boundary Physical Groups.
- The Straight Rectangular Diffuser Manual STL C++ adapter still shared the
  Hybrid entry point and used Python volume meshing. Added an explicit
  CPP-only native-volume flag to its shared runner, routed that path through
  `run_native_cpp_stl_volume_mesh`, and retained Python meshing for Hybrid.
  The C++ catalog entry now reports only `cpp` work and no longer carries an
  in-progress migration marker. Source and volume stages emit CPP events; the
  route report records the validated native volume report.
- Verified with the existing Windows Debug CLI and Gmsh 4.15.2:
  `grid.tests.python.stl_to_gmsh.test_rectangular_diffuser_cpp` passed all 9
  tests. Its real-Gmsh route test ran all four CPP routes; the Manual STL
  route emitted CPP PASS events for source generation and volume meshing and
  produced a validated mesh with the expected Physical Groups. No C++ rebuild
  was needed because this slice changes Python, catalog, tests, and docs.

Next: inspect and verify the circular-duct and OECD/NEA/Vattenfall pipe-tee
Manual STL native CLI routes, keeping the circular duct's temporary OCC-to-STL
alias explicit in any success claim.

---

## 2026-12-22 continuation: share the 90-degree and S-bend native runner

Starting `hexin` HEAD: `843420295`.

- After correcting the S-bend catalog target, compared the route contracts with
  the 90-degree Manual STL implementation. The geometries need different names
  and only S-bend needs triangle-provenance mapping; generation and native volume
  meshing use the same CLI contract.
- Extended `run_pipe_geometry_native_cpp_case.py` to accept `s-bend` and enable
  `--triangle-provenance` for that geometry. The S-bend catalog now points to
  this shared runner with `geometry: "s-bend"`; removed the temporary dedicated
  adapter so both Manual STL cases use the same interface.
- Verified with real Gmsh: the all-route S-bend integration passed (1 test,
  25.301 s). Its Manual STL stage log shows C++ source generation and C++ native
  volume meshing; the volume report validates four Physical Groups and 2,247
  TETRA_4 elements. Catalog/adapter regression tests and `git diff --check` pass.

Next: add the independent rotated oblique-port regression fixture.

---


---

## 2026-12-23 continuation: close Square T-junction Manual STL C++ evidence gap

Starting `hexin` HEAD: `002154fc6`.

- The Square Duct Manual STL route already used native C++ for analytic surface
  construction, shared named-region export, `mesh-stl-volume`, and analytic
  MSH boundary validation. Unlike the straight-duct and diffuser migrations,
  its route adapter did not pass an implementation-event contract to the native
  volume command and did not record source/validation stage events.
- The native route now refreshes its case-level event directory once, records
  `source_stl_generation` and `mesh_validation` as CPP CORE lifecycles, and
  passes `--implementation-events`, `--implementation-id`, and
  `--stage-id volume_mesh_generation` to the native C++ volume pipeline. The
  native report must explicitly return `status=success` and
  `validated=true`; the route report preserves that report for acceptance.
- Added a real-Gmsh integration test that checks MSH4 tetrahedra, exact
  mode-specific Physical Groups, native volume and analytic-boundary reports,
  and CPP START/END PASS evidence for all three CORE stages.
- This change is committed, but its new integration test has not yet been run
  against the local Windows Debug CLI or exact-commit CI. Do not mark Square
  Manual STL accepted until that test passes.

### Manual STL CPP migration ledger (the ten requested examples)

| Case | Current implementation/evidence state |
|---|---|
| `rectangular_c_bend_diffuser` | C++ source plus the new CPP-only native C++ volume path; the previous 13-test suite did not prove CPP-only volume execution, so the new stage-event integration must pass before acceptance. |
| `rectangular_straight_diffuser` | CPP-only adapter selects native C++ volume pipeline; prior real-Gmsh four-route suite passed (9 tests). |
| `straight_circular_diffuser` | CPP-only native STL volume path; prior real-Gmsh route/parity suite passed (16 tests). |
| `hexagonal_duct` | CPP-only native STL volume path; prior Windows Debug/Gmsh integration and 11-test suite passed. |
| `rectangular_duct` | CPP-only native STL volume path; prior Windows Debug/Gmsh integration and combined 22-test straight-duct suite passed. |
| `pipe_bend/90_degree` | Shared native Pipe Bend C++ runner; prior Manual STL source/volume event contract and integration coverage recorded. |
| `pipe_bend/s_bend` | Shared native C++ runner with triangle-provenance handling; prior real-Gmsh all-route integration passed. |
| `pipe_tee/circular_duct` | Native C++ OCC-to-STL alias by explicit design; Manual STL is not an independent analytic source. Native volume/Physical Group test exists; exact-current-commit rerun remains required. |
| `pipe_tee/oecd_nea_vattenfall` | Native C++ OCC-to-STL alias by explicit benchmark-specific design; native composite CLI and real-Gmsh regression test exist; exact-current-commit rerun remains required. |
| `pipe_tee/square_duct` | Native C++ Manual STL, volume, and analytic validation paths; complete three-stage event test added in this change; execution pending. |

The two circular T-junction aliases are not counted as independent Manual STL
geometry implementations. Their acceptance is limited to the agreed native
C++ OCC-to-STL alias contract. Python Reference and Hybrid implementations are
unchanged by this batch.


---

## 2026-12-23 follow-up: complete the C-bend Manual STL CPP volume migration

Starting `hexin` HEAD: `c8448eef8`.

- Re-inspection of the actual route call chain found that, at the starting
  revision for this migration step, the C-bend `cpp` and `hybrid` adapters
  had identical source and both called the shared runner with a C++ geometry
  executable, but `manual_stl` still called Python `generate_volume_mesh`.
  This is a historical observation, not a requirement to keep CPP and Hybrid
  files identical. The earlier four-route integration test therefore proved
  mesh correctness, not a pure-C++ Manual STL route.
- Added an explicit `native_cpp_volume_mesh` selection to the shared C-bend
  runner. Only the `cpp` adapter enables it; Hybrid keeps the Python volume
  mesher. The CPP path now uses `run_native_cpp_stl_volume_mesh`, emits the
  native `volume_mesh_generation` lifecycle, and does not execute Python
  `mesh_validation`.
- Added a C-bend integration assertion for CPP source/volume events and native
  report status, and recorded `work_languages=["cpp"]` for the CPP Manual
  STL implementation while Hybrid remains `["cpp", "python"]`.
- The source changes and tests are committed. Exact-commit Gmsh/CI execution is
  still pending; do not mark the corrected C-bend CPP path accepted until the
  updated integration test passes.


## 2026-12-24 continuation: remove standalone Existing Gmsh Mesh choices

- Mesh-to-CFD Validation now lists geometry-producing Python, Hybrid and C++
  Cases only. The former standalone Existing Gmsh Mesh selector entries are
  retained as internal catalog profiles for project-scoped handoff, but are
  classified as `execution.kind: existing_mesh` and are not shown in the selector.
- An already generated mesh is validated only through its opened mesh project;
  the project-scoped action passes the exact MSH path explicitly. The GUI and
  CLI no longer search `UserDataPaths.mesh_generation` for an implicit MSH.
- This removes the accidental dependency on stale files under
  `~/.oneflow/mesh-generation` when selecting Python-only geometry producers.


## 2026-12-26 continuation: first independent Crawford Y-junction Python OCC route

Starting `hexin` HEAD: `663bc2b8e75d853eb66f75f127fe59f6795083a1`.

- Replaced the Y-junction's old geometric port labels `inlet/outlet_1/outlet_2`
  with stable geometry identities `leg_1/leg_2/leg_3`. Dividing/combining
  flow roles remain in the benchmark's separate configuration mappings.
- Added a benchmark-driven Python OCC model. It constructs three equal-radius
  cylinders in the XY plane, with legs 1 and 2 symmetric about leg 3 and a
  60-degree included angle between legs 1 and 2. The sharp junction is a
  BooleanUnion; no fillet is introduced.
- The same geometry model resolves the source-documented 50D/70D extents per
  selected flow configuration: dividing = leg 3 upstream, legs 1/2 downstream;
  combining = legs 1/2 upstream, leg 3 downstream.
- Added an independent `occ_native/python/run_case.py` that writes all
  generated artifacts outside the source tree, invokes Gmsh with MSH 4.1,
  validates the named geometric Physical Groups plus TRI_3/TETRA_4 elements,
  and records Python CORE stage START/END events including failures.
- Added focused tests for the angle, configuration-dependent lengths, GEO
  contract, and successful/failed event lifecycle. These tests mock Gmsh and
  mesh inspection; they do not replace a real Gmsh geometry/mesh run.
- The route is intentionally not in `grid/case_catalog.json` yet. A real Gmsh
  run must still prove that the BooleanUnion produces one connected volume,
  all three cap selectors are correct, and the MSH groups are non-empty.
- Validation status: implementation and tests committed; local test execution
  and exact-commit CI are pending. The other 11 route/language slots remain
  scaffold-only.

Next action: run the focused Python test and an isolated Gmsh integration case,
inspect the generated geometry/mesh and stage evidence, then fix any actual
geometry or meshing defect before implementing the remaining Python routes.


## 2026-12-26 continuation: schedule real Y-junction Gmsh verification

- Added the new Y-junction route test to the explicit Python Tooling test list
  for both Windows and Ubuntu.
- Added two isolated real-Gmsh integration invocations to the existing
  cross-platform Gmsh job: one dividing mesh and one combining mesh. Each run
  writes to a separate runner-temporary workspace and checks the MSH 4.1
  groups/elements in the route itself; the job then verifies the report and
  Python CORE stage-event classification for both configurations.
- Gmsh diagnostics and generated route evidence are included in the job's
  diagnostic artifact. This integration has been scheduled, not yet verified;
  exact-commit Actions results and actual mesh output still determine whether
  the OCC geometry is accepted.


## 2026-12-26 continuation: enforce OCC topology cardinality before meshing

- Tightened the generated GEO contract: the OCC BooleanUnion must yield exactly
  one volume, and each geometric port selector must resolve to exactly one
  terminal cap surface. Gmsh now stops with a specific error before meshing if
  either topological condition is violated.
- Extended the pure contract test to assert these guards are present. The
  real dividing/combining Gmsh integration queued in the preceding commit will
  exercise the guards against the actual OCC kernel and mesh.


## 2026-12-26 continuation: ensure the three OCC legs overlap by volume

- Corrected the OCC construction after tracing the cylinder solids: starting
  all three cylinders exactly at the centerline intersection would leave
  their one-sided interiors touching only at the origin, not sharing a
  finite-volume overlap. That is not a sound BooleanUnion input.
- Each cylinder now begins one diameter behind the junction intersection and
  ends at its exact benchmark terminal plane. The added length is internal
  construction overlap only; it does not change the 50D/70D CFD domain extents.
- The focused tests assert the overlap amount and exact leg-3 endpoint vector.
  The generated GEO also rejects a BooleanUnion result other than one volume
  and rejects any port selector other than one cap surface.
- Real Gmsh integration remains the decisive verification and is queued in
  the cross-platform Gmsh workflow for both dividing and combining setups.


## 2026-12-26 continuation: use a common-bore OCC junction core

- Superseded the simpler axial-overlap construction. Extending each port
  cylinder behind the junction could still leave exposed portions of internal
  planar end caps; it was not sufficient evidence for a clean fluid junction.
- The current OCC construction first intersects three full equal-radius
  cylinders to create their common central bore volume, then unions that core
  with the three one-sided port cylinders. The port terminal planes remain
  exactly at the benchmark 50D/70D extents. The core is construction-only and
  creates no fillet: its boundary is formed by the intersecting cylindrical
  surfaces.
- Added an explicit one-core-volume guard before the final union and retained
  the one-fluid-volume and one-cap-per-port guards. Pure tests check the core
  extent and generated Boolean sequence; the real Gmsh integration remains
  necessary to establish that OCC produces the expected topology.


## 2026-12-26 continuation: make the Y-junction plane convention explicit

- Clarified the benchmark orientation convention: all three centerlines lie in
  the XY geometry plane; reflection symmetry is across the XZ plane, which
  contains the leg_3 +X reference axis. The earlier `symmetry_plane: XY`
  label conflated the geometry plane with the mirror plane and is superseded.
- The OCC model now validates the benchmark port identities, branch direction
  rule, geometry plane and reflection plane before generating geometry.


## 2026-12-26 continuation: align Y-junction length reader with benchmark schema

- The first cross-platform real-Gmsh run exposed a configuration contract bug
  before OCC startup: the benchmark's documented fields are
  `upstream_legs` and `downstream_legs`, while the model reader incorrectly
  looked for `upstream` and `downstream`. The reader now consumes the exact
  benchmark field names; the 50D/70D values and flow-role mapping are unchanged.
- Strengthened the focused length test to assert the exact source schema and
  reject the shortened aliases, preventing this mismatch from recurring.
- Registered the new Y-junction unittest module in the GUI's explicit Python
  test execution registry. The change-aware verification gate had correctly
  rejected the unregistered test file.


## 2026-12-26 continuation: register verified Crawford Y-junction Python route

- The Python OCC Native Y-junction route passed real Gmsh 4.15.2 integration
  on Linux and Windows for both dividing and combining configurations.
  Both configurations produced validated MSH 4.1 meshes, the expected named
  Physical Groups, and non-empty TRI_3/TETRA_4 elements. This is mesh-generation
  evidence, not tetrahedron-quality, CGNS, or CFD physical validation.
- Registered the verified OCC Native Python implementation in
  `grid/case_catalog.json` for the OneFLOW GUI. The GUI's single invocation
  defaults to generating both flow configurations; direct CLI selection of
  either configuration remains supported.
- Added catalog-driven GUI command coverage and a regression test for the
  both-configurations default. Updated the case status and source documentation
  so the other three Python routes and all Hybrid/C++ slots remain explicitly
  scaffold-only and unregistered.
- Windows workflow completion is not a gate for this continuation; Linux
  integration evidence was sufficient for the current GUI registration.
- Still open: implement the remaining Python routes, then Hybrid and Native C++;
  add the CFD boundary adapter, mesh-quality acceptance, CGNS handoff and
  experimental CFD validation before claiming those capabilities.
