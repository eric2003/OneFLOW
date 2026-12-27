# Contract Workbench knowledge catalog

Structured numerical knowledge for developers:

- taxonomy: family / genus (SA, SST, NS-...) / section
- plain formula + LaTeX source + optional mathtext preview
- principle, background, references
- Sphinx excerpt + open `.rst` / source files
- gated code sketch (checkbox required before copy)
- optional theory curve PNG from repo-relative CSV

All paths resolve from Workbench `repository_root`.

## Writable cache (do not use the source tree)

Rendered formula/curve previews are written under the user data root, never under
``tools/verification/data/``:

* default: ``~/.oneflow/contract-workbench/preview/``
* override root: environment variable ``ONEFLOW_HOME``

See ``tools/oneflow_gui/user_data_paths.py``.

## Plot style (axis labels)

Theory curve PNG generators under ``tools/verification/plot_*.py`` must:

* use descriptive **xlabel** / **ylabel** expressions with Matplotlib mathtext;
* put the governing **formula** in the title or subtitle;
* keep expressions within Matplotlib mathtext support; the preview is not a full LaTeX engine;
* call ``plot_style.apply_theory_style`` / ``save_figure``.

Do not commit bare-line plots without axes text. Runtime GUI previews still write under
user data paths (``~/.oneflow/contract-workbench/preview``), not the source tree.


## Case implementation selection audit

`case_implementation_audit.py` is the deterministic static gate for Case
producer selection. It rejects default markers on multi-implementation
catalog entries, detects known first-choice/default fallbacks in selection
code, and checks that the Case repository and Mesh-to-CFD execution/workspace
boundaries use the shared implementation resolver.

Run it and its negative fixtures from the repository root:

```powershell
python -m tools.verification.case_implementation_audit
python -m unittest tools.verification.test_case_implementation_audit tools.oneflow_gui.test_implementation_selection
```

The resolver contract is intentionally strict: a sole implementation is
unambiguous; multiple implementations require an explicit ID. Workspace
inspection may return a shared parent directory without choosing an
implementation, but execution cannot use that unresolved selection.

## Generalized contract direction

This directory currently implements the numerical/formula specialization of the
Contract Workbench. A broader cross-domain model is under discussion in
[Verification Contract Workbench proposal](../../docs/plans/verification-contract-workbench.md).
Do not migrate the numerical catalog or add a generic runner until the shared
contract envelope, evidence semantics, and migration path have been reviewed.


## Read-only shared contract model (incremental migration)

`contract_catalog.py` is the first Qt-independent compatibility layer:

- `adapt_theory_entry(entry)` adapts the existing numerical `TheoryEntry`.
- `adapt_geometry_scenario(scenario)` adapts an already loaded Geometry
  scenario dictionary.
- `validate_contract_summaries(root, summaries)` checks stable IDs and
  repository-relative implementation, documentation, theory-data, and
  linked-test source paths.

The adapters do not modify either source catalog, execute tests, or persist
results. Evidence statuses such as `declared_not_executed` and
`linked_not_executed` are intentional: a reference to an API or GoogleTest
declaration is not proof that the test ran.

Run the headless compatibility tests from the repository root:

```powershell
python -m unittest tools.verification.test_contract_catalog
```

See [the staged architecture proposal](../../docs/plans/verification-contract-workbench.md).

## Candidate preflight and promotion protocol

AI-assisted direct updates to `hexin` must use a temporary candidate branch
under `preflight/` rather than committing directly to `hexin`. Create the
branch from the current `hexin` commit, then push the candidate commit(s) to
that branch. Multiple repair commits may be pushed to the same candidate
branch; each push starts a new validation run. The branch name is descriptive
and must retain the `preflight/` prefix.

Each run of `.github/workflows/preflight-gate.yml` checks out the exact event
commit and verifies that the remote candidate branch still points to that
commit. It then runs:

```bash
python -m tools.verification.preflight
```

The workflow also runs focused Python STL contract tests when relevant STL
Python source or test files changed. A changed STL Python implementation must
include a corresponding focused contract test. This is a narrow, deterministic
gate: it does not compile the OneFLOW C++ runtime, launch Gmsh/CGNS, generate
production meshes, or run CFD.

A candidate may be promoted only after its exact commit has passed the
candidate workflow. The promotion job fetches the latest `hexin`, verifies
that it is an ancestor of the candidate, and updates `hexin` with
`force=false`. This is a fast-forward-only update: a stale or non-fast-forward
candidate is rejected rather than overwriting newer mainline work. The job
also verifies that the candidate branch has not moved since the validated
event commit.

The candidate branch is deleted only after promotion succeeds. If preflight
or promotion fails, the branch is retained so the candidate can be inspected,
repaired, and pushed again. After promotion, the workflow dispatches the
normal Linux, Windows, Python Tooling, and Documentation CI workflows against
`hexin`. The promoted base SHA is passed to Python Tooling so its automatic
dispatch uses change-aware verification; a manual dispatch without a base
SHA still runs the complete Change Gate.

This protocol does not create a pull request or require human review. Local
Git users may also use the opt-in pre-commit hook.

The candidate workflow is an agent submission protocol, not a repository-wide
server-side write restriction: an actor with direct write permission can still
bypass it unless GitHub branch protection or a ruleset requires an appropriate
status check. Do not describe this workflow alone as protection against every
possible direct push.

## Combined read-only catalog

`contract_catalog.py` now exposes `load_contract_catalog(repository_root)`,
which adapts all existing Numerical entries and Geometry scenario JSON files
into namespaced immutable summaries:

- `numerical/<source-id>`
- `geometry/<source-id>`
- declared `runtime/<source-id>` and `case/<source-id>` contracts

The original ID is retained as `source_id`. The loader uses the existing
catalog/scenario readers, preserves the source formats, and returns diagnostics
for duplicate IDs, missing or escaping paths, stale linked GoogleTest
declarations, and unresolved Numerical API references (using the existing
Numerical validator). It does not execute tests or record results.

The Python test inventory discovers the new tests under
`tools/verification/test_contract_catalog.py`; this is covered by
`tools/oneflow_gui/test_test_inventory.py`.

Run focused checks:

```powershell
python -m unittest tools.verification.test_contract_catalog
python -m unittest tools.oneflow_gui.test_test_inventory
```

## Versioned cross-domain contract definitions

The first declared Runtime contract is stored at
`contracts/runtime/process_lifecycle.json`. It uses schema version 1 and
demonstrates that the common navigation envelope is not limited to numerical
formulas or geometry fixtures. Its payload describes a lifecycle state
transition, ownership boundaries, implementation paths, architecture, claims,
limitations, and typed GoogleTest evidence links.

`adapt_declared_contract` loads these versioned definitions into the same
immutable `ContractSummary` model. `load_contract_catalog` now combines:

- existing Numerical `TheoryEntry` adapters;
- existing Geometry scenario adapters;
- explicitly declared cross-domain JSON contracts.

A linked test remains `linked_not_executed`; catalog loading checks that its
GoogleTest declaration exists in the declared source file but does not run it
or infer a passing result. The runtime contract status `implemented` describes
implementation maturity, not verification completion. Its claims and
`does_not_prove` boundaries are part of the definition.

Run the headless catalog tests:

```powershell
python -m unittest tools.verification.test_contract_catalog
```

This is an initial runtime example, not a general runner or an invitation to
migrate all existing catalogs at once.

## Configured CTest evidence

`ctest_evidence.py` joins exact GoogleTest evidence identities to the actual
test list from a configured build tree after that build has run CTest at least
once. It invokes CTest's list-only JSON mode
(`ctest -N --show-only=json-v1`), then checks the test name together with
target provenance from the executable path or CMake backtrace. Since this
repository uses CMake's PRE_TEST discovery mode, the first CTest run must have
materialized the individual test list. The query itself never runs tests and
does not update contract status.

Example:

```powershell
python -m tools.verification.ctest_evidence --build-dir build --configuration Debug
```

The native Linux and Windows CI workflows run this query after CTest, preserving
the distinction between the discovered test registry and execution outcomes.

An absent test on a `PRE_TEST` target is reported as `discovery_deferred` until
CTest has materialized its test list; it is not treated as a confirmed missing
registration. Use `--require-all` only for build configurations where every declared test
is expected to be enabled. Optional external-tool and hardware tests may not
be present in every build. A discovered test is registered in that configured
CTest tree, not yet executed; successful execution remains a separate
ExecutionRecord/CI fact.

## First typed CFD case contract

The first Case-domain definition is
`contracts/case/laminar_flat_plate_slau2.json`. It describes the existing
`test/cfd/plateuns2dslau2` case selected by `test/suites/cpu-serial.txt`.
It records the solver, dimension, laminar Navier-Stokes model, SLAU2 flux,
50-step setup, input files, output comparison manifest, residual baseline,
and retained Blasius reference profiles.

The shared envelope remains common, while the case-specific fields are parsed
into the immutable `CaseContractData` payload. In addition to path and suite
checks, the catalog requires exact equality between the contract's output list
and `autotest/compare.txt`, checks that residual output channels exist in the
baseline, verifies the iteration columns and configured row count, and checks
the residual tolerance. The catalog validates that:

- the suite and referenced input/reference files exist;
- the case directory exists and is selected by the declared suite;
- every declared comparison output appears in the case's
  `autotest/compare.txt`;
- the residual database uses the supported schema, contains this case, and
  agrees with the declared absolute tolerance.

The analytical Blasius files are explicitly marked as references that the
current regression runner does not automatically compare. They must not be
mistaken for executed validation evidence. Likewise, the checked-in regression
baseline establishes reproducibility against an accepted result, not
independent physical validation or grid-convergence evidence.

This is the first domain-specific typed payload. It does not turn every case
into a contract: one case may provide evidence for several numerical,
geometry, boundary-condition, and runtime contracts. Nor does the catalog
launch `test.py`; execution remains with the established regression runner.

## Evidence kind schema

Versioned contract definitions validate both evidence status and evidence kind.
The current schema-v1 kind vocabulary is:

- `pure_api`, `theory_data`: numerical API and reference data declarations;
- `fixture`, `linked_test`: geometry fixture and linked test declarations;
- `google_test`: explicit GoogleTest declaration;
- `case_suite`, `output_manifest`, `residual_baseline`,
  `analytical_reference`: typed CFD case artifacts.

Unknown kinds are rejected during adaptation instead of being silently accepted
and skipped by path or test validation. Adding a new evidence kind therefore
requires an intentional schema/catalog change and corresponding tests. A known
kind still does not imply execution: status remains a separate, explicit field.



### Repository-path evidence validation

The shared validator resolves artifact evidence references against the repository
root for `theory_data`, `case_suite`, `output_manifest`,
`residual_baseline`, and `analytical_reference`. Geometry `fixture`
references are validated when they are path-shaped; opaque scenario IDs remain
valid identifiers. Paths must remain inside the repository and point to files.
This checks declaration integrity only: it does not execute or pass the evidence.


### GoogleTest declaration matching

Linked-test validation recognizes `TEST`, `TEST_F`, `TEST_P`,
`TYPED_TEST`, and `TYPED_TEST_P` declarations. This is a source-declaration
check only: it does not prove that the test is registered in a built test
binary or that it has executed.


### C++ declaration scanning boundary

Linked GoogleTest matching masks C++ line/block comments and ordinary, character, and raw string literals before searching for declaration macros. This prevents example text from satisfying a contract link. The scanner is intentionally a lightweight source check, not a full C++ parser: it does not prove macro expansion, template instantiation, test registration, compilation, runtime discovery, or execution. Those remain separate build and execution evidence.


### Static evidence resolution

`resolve_contract_evidence` returns one immutable resolution record per declared evidence item. Its status is independent of the declaration's existing status: `declared` means this resolver has no applicable artifact check, `resolved` means the supported path or source declaration was found, and `stale` means the supported reference is missing, invalid, unreadable, or no longer declared in source. A resolved GoogleTest source declaration remains `linked_not_executed`; this API does not inspect build registration, test discovery, or execution results.

### Static CMake test-target linkage

The Contract Workbench also maps a resolved GoogleTest source file to direct
`add_executable` source declarations under `tests/**/CMakeLists.txt`. When a
matching target also has a `gtest_discover_tests` declaration, the view reports
that declaration and its configured discovery mode.

These are static CMake declarations only. They do not prove that CMake was
configured successfully, the target was built, CTest executed its discovery
step, or the individual test ran. The reader supports direct source lists and simple local function/macro wrappers
whose arguments are literal at the call site (including the repository's
`add_oneflow_gtest` helper). It intentionally does not evaluate arbitrary
CMake variables, conditions, `target_sources()`, generated lists, or general
function semantics. Missing mappings therefore remain unresolved rather than
being inferred from a nearby target name.
The Change Preflight checks a mapped GoogleTest source for an explicit
`gtest_discover_tests` declaration. This is a static registration check only;
it does not replace configured-build CTest discovery or execution evidence.

Focused validation:

```powershell
python -m unittest tools.verification.test_cmake_test_catalog
python -m unittest tools.oneflow_gui.test_contract_workbench_dialog
```


## Structured test failure diagnostics

The Workbench test runner now parses failed Python unittest and GoogleTest
output into immutable `TestDiagnostic` records. Each record keeps the task
label, framework, test identity, source file and line when present, exception
type/message when present, build configuration, resolved working directory,
UTC start/finish timestamps, process exit code, explicit contract IDs, and a
verification-impact classification.

The parser is deliberately conservative:

- absent source locations, exception details, and configurations remain
  unknown rather than being guessed;
- only failed tests produce records; a successful command does not manufacture
  per-test evidence;
- contract IDs are accepted only when a caller supplies an explicit mapping;
  the current runner therefore reports contract links as unresolved rather
  than associating tests by similar names;
- a linked failure is marked `requires_review`; it does not silently rewrite
  a contract's declared status or assert that every claim in the contract is
  disproved.

The Tests dialog renders these fields in a structured failure section while
retaining the original process output and command summary.

Focused validation:

```powershell
python -m unittest tools.oneflow_gui.test_test_diagnostics
python -m unittest tools.oneflow_gui.test_test_runner
python -m unittest tools.oneflow_gui.test_test_inventory
```

This is the diagnostic parsing and presentation foundation. Persisted
execution records, explicit test-to-contract mapping, and Verification Results
aggregation remain subsequent integration steps; until then, the UI does not
claim a durable cross-session evidence link.


### Failed-case summary behavior

The command worker also emits a final `Failed test cases` section from the
structured records it parsed during the failed command. Each entry includes
the failed unittest/GoogleTest identity, source location, and concise cause.
This is separate from the streamed test output: the detailed traceback or
framework assertion text remains in the earlier execution log, while the final
summary provides a CTest-style index of the failures. The worker avoids
printing a second, duplicate unittest case list when structured records are
available.

Diagnostic working-directory strings use forward slashes for stable display
and serialization across Windows and POSIX hosts. They still identify the
resolved execution directory; this is a representation normalization, not a
change to the process working directory.


## Cross-platform test workbench commands

The test workbench keeps argument vectors as the source of truth and passes
them directly to subprocess execution. Command text shown in the log uses the
host's quoting convention: Windows command-line quoting on Windows and POSIX
shell quoting on Linux/macOS.

CMake configuration no longer forces a developer-specific Windows install
prefix. CMake selects its platform default unless the user configures another
prefix. The default test runner distinguishes Windows multi-configuration
outputs (`build/bin/Debug/OneFLOW.exe` or `Release`) from the conventional
single-configuration POSIX output (`build/bin/OneFLOW`) and also handles
POSIX multi-configuration generators that place the selected configuration
under `build/bin/Debug` or `Release`. Executable discovery
also checks conventional POSIX install locations and the current `PATH`.

Platform branches are covered by unit tests that can run on either host. These
tests validate path and command construction; they do not replace a real Linux
CMake configure/build/CTest/regression run.

## Python unittest contract evidence

Versioned contracts declare `python_test` evidence using a stable semantic
reference, `test-id:<id>`, and a repository-relative source path in the evidence
scope. The corresponding unittest method carries the same ID in its docstring
as `oneflow-contract-evidence: <id>`. The catalog parses the module with
Python's AST and requires exactly one discoverable test method carrying that
marker. Renaming a method does not break the link; deleting the test or its
marker, or duplicating the ID, makes the evidence stale.

The marker lives beside the behavior it identifies. There is no external test
registry and no dynamic import. Legacy class/method references remain readable
for compatibility. Static discovery does not execute tests or promote
`linked_not_executed` to a passing result; execution records remain separate
evidence.

For process-backed workflow graphs, a successful child exit is not sufficient
to mark a case successful when its structured cleanup result reports a failed
cleanup operation. The graph converts that contradictory outcome to
`failed`, preserves the return code and cleanup evidence, and blocks dependent
cases. A successful but incomplete ownership boundary (for example,
`direct_child_only`) remains distinguishable from a cleanup operation failure;
it is preserved as a limitation rather than silently relabeled as complete.

Focused validation:

```powershell
python -m unittest tools.verification.test_contract_catalog
python -m unittest tools.oneflow_gui.test_test_inventory
```

## Process-tree cancellation in the test workbench

The GUI test worker, Case Database runner, and workflow process runner start
each command in an isolated process group. On POSIX systems they create a new
session and terminate the process group when Stop is requested. On Windows
they create a new process group and use `taskkill /PID <pid> /T /F` to stop the
process tree. The Windows command is invoked with an argument list, never
through a shell.

On Windows, the `taskkill /T /F` request has a 10-second subprocess timeout.
If the command is unavailable or exceeds that budget, termination continues
through the Job Object and direct-parent fallbacks. The shared
`terminate_and_reap` operation then waits for the direct child, retries
process-tree termination if the wait times out, and finally kills/reaps the
direct child as a last resort. The Python Tooling CI process-tree test has a
3-minute step limit so a regression cannot leave that step waiting indefinitely.
The GUI test worker, Case Database runner, and workflow runner use this same
escalation policy.
The process-tree helper itself remains a platform boundary; callers retain
ownership of their task-specific result records and output presentation.

This boundary matters for CFD regression: the Python regression runner can
launch a shell command that in turn starts MPI and OneFLOW. Stopping only the
Python process can leave those descendants running. The process-control
module centralizes the host-specific behavior while command construction and
test execution remain platform-neutral.

The focused tests exercise a real parent/child process tree on both native
platforms: POSIX process groups on Linux/macOS and `taskkill /T` on Windows.
The Windows-specific command fallback is also tested with a controlled fake
process. The Ubuntu and Windows CI matrix runs the same test module. A real MPI
regression stop should still be checked on each supported host because MPI
launchers may have implementation-specific process management behavior.

## Durable verification execution records

`execution_records.py` defines the first persisted execution-evidence model.
It is deliberately separate from GUI `TaskRunResult` and workflow run history:
those models describe task scheduling and user-facing task outcomes, while an
execution record captures one test invocation and its provenance.

Schema version 1 records include:

- stable record and test identities, framework, source path, and optional line;
- repository revision, branch, build configuration, platform, and runtime version;
- exact command, working directory, start/finish timestamps, exit code, and outcome;
- explicit contract IDs, structured artifact references, and diagnostics.

Unknown metadata remains empty rather than being inferred. Contract links are
explicit only. `freshness(current_commit)` returns `current`, `stale`, or
`unknown`; missing revision data is never treated as current. The JSON Lines
store is append-only and reports malformed records with their line number
instead of silently discarding evidence.

The default user-data location is
`~/.oneflow/verification/execution-records.jsonl`, exposed by
`UserDataPaths.verification_execution_records`. The store accepts an explicit
path so tests and future services can inject isolated locations.

## Python unittest execution adapter

`tools/oneflow_gui/execution_capture.py` captures a completed Python
`unittest` subprocess from the existing `TestCommandWorker`. The record is
written only after a process was successfully launched and has returned an
exit code. Commands cancelled before launch and process-launch failures do not
create execution evidence. A process stopped after launch is recorded as
`cancelled`, even if its eventual exit code is nonzero.

Each record preserves the command argument vector, working directory,
timestamps, configuration, available Git revision/branch/remote metadata,
Python/platform versions, and a SHA-256-addressed stdout log under
`~/.oneflow/verification/logs`. Missing Git metadata stays empty. Contract
IDs remain empty until an explicit test-to-contract mapping is defined; the
adapter never guesses links from labels or module names.

Persistence errors are reported in the test dialog without replacing the
actual test process result. CTest/GoogleTest and CFD regression execution use separate adapters so each
framework can preserve its own per-test identity and outcome semantics. The
Contract Workbench reads the shared records without treating unlinked records
as proof for a selected contract.

Run the focused model and adapter tests:

```powershell
python -m unittest tools.verification.test_execution_records
python -m unittest tools.oneflow_gui.test_execution_capture
python -m unittest tools.oneflow_gui.test_test_dialog_execution_capture
```



## Per-test CTest execution records

The GUI test command builder invokes CTest with
`--output-junit build/ctest-results.xml`. The repository requires CMake 3.30,
and CTest has supported this option since 3.21. The report is written inside
the existing build directory. After CTest exits, the worker parses each JUnit
`testcase` and appends one schema-v1 `ExecutionRecord` per case to
`~/.oneflow/verification/execution-records.jsonl` (or the configured
`ONEFLOW_HOME`). The JUnit report and captured command output are retained as
checksummed artifacts under the build tree and user-data test logs.

Completed cases map to `passed` or `failed`; CTest `notrun` and `disabled`
cases map to `blocked`, preserving the skip reason. Records retain the exact
CTest name, test source path for explicitly linked Contract evidence, and
CMake registration backtrace source/line for unlinked cases, command,
configuration, repository revision, platform, and shared invocation ID. The
JUnit duration is validated, while start/finish timestamps represent the
enclosing CTest command interval because JUnit does not provide an independent
timestamp for each testcase.

Contract IDs are attached only when the configured-CTest audit confirms the
exact JUnit test name and CMake target provenance. Name similarity alone is
never used. Other tests remain unlinked records; unavailable discovery or an
evidence-audit error is recorded as a diagnostic. If CTest fails before
producing a valid JUnit report, the worker warns and does not manufacture
per-test records from the console summary.

Focused validation:

```powershell
python -m unittest tools.oneflow_gui.test_ctest_execution_capture
python -m unittest tools.oneflow_gui.test_test_dialog_execution_capture
python -m unittest tools.oneflow_gui.test_test_runner
```

## Recorded execution history in the Workbench

The domain Verification tab now reads the append-only execution JSONL store from
`UserDataPaths.verification_execution_records`. Records are associated with a
contract only when their `contract_ids` explicitly contain that contract ID.
Records without contract IDs are shown in a separate unlinked section and are
never presented as proof for the selected contract.

Each entry displays its outcome, revision freshness, command, timestamp, and
recorded artifact paths. Freshness is current only for an exact match with the
checked-out Git commit; missing revision metadata is unknown. This is a
read-only view and does not launch tests or mutate execution records.

The focused GUI test covers explicit association, unlinked records, stale/current
revision labeling, and artifact visibility:

```powershell
python -m unittest tools.oneflow_gui.test_contract_workbench_dialog
```


## Contract-to-test navigation

The Contract Workbench exposes **Open declared test sources** for the selected
contract. It opens only existing repository files returned by the static
evidence resolver for declared python_test, google_test, or linked_test
evidence. Missing, stale, or out-of-repository paths are not opened. This is
navigation to a test declaration, not test execution and not proof that the
test is registered, built, or passed.

The next integration step is to invoke these tests through the existing typed
test runner. The Workbench must not create a second subprocess lifecycle or
silently infer commands from arbitrary contract text.


## Workflow execution evidence

The existing workflow runner records real process executions in the shared
append-only verification store at
`~/.oneflow/verification/execution-records.jsonl` (or under
`ONEFLOW_HOME`). A workflow launched from a Workflow contract in the
Contract Workbench carries that contract's stable ID into each launched-step
record. Runs launched elsewhere remain unlinked.

One record is written per launched process, with its exact argument vector,
source case, working directory, revision, platform/configuration metadata,
outcome, and checksummed output/log files. Dependency-blocked cases are kept
in workflow run history and are not presented as process executions.


## Case contract declaration invariants

Case contract adaptation validates the declared setup before repository
resolution: dimensions are restricted to 1-D, 2-D, or 3-D; iteration counts
must be positive; residual tolerances must be finite and non-negative; and
suite, case, baseline, input, output, and analytical-reference paths must be
relative and remain within the repository namespace. Repeated path declarations
are rejected rather than silently collapsed.

These checks protect the contract boundary from malformed or ambiguous
metadata. They do not validate the physical correctness of a case, execute the
solver, or establish that expected output values are scientifically valid.
The focused cases are part of the existing Python contract catalog test module,
which is discovered by the Python test inventory and run by Python Tooling CI.

Run:

```powershell
python -m unittest tools.verification.test_contract_catalog
```


## Case comparison policy traceability

Case contracts carry separate policies for ordinary output files and residual
histories. The output absolute tolerance is checked against the
`FLOAT_ABS_TOLERANCE` constant in `test/test.py`, parsed from the source AST
without importing the executable test runner. Residual absolute/relative
tolerances and the NaN policy are checked against the selected residual
baseline database.

This keeps declaration, implementation, and baseline policy aligned without
making the Workbench execute CFD cases. Ordinary text comparison uses an
absolute token tolerance; residual comparison uses
`max(abs_tol, rel_tol * scale)`, compares iteration columns exactly, and
rejects non-finite values. These are regression-consistency rules, not
estimates of discretization error or independent physical validation.


## Time-integration knowledge entry

Formula & Knowledge includes `time_integral_rk_stage_weight`, linking `time_integral` and `rk_stage` declarations to the four solver-control initializers, `TimeIntegral::Init`, the finest-grid stage loop, and the resident Euler backend eligibility checks. The entry has no theory curve because the current source establishes a coefficient schedule, not a complete Butcher tableau or a verified temporal order. See `docs/source/numerical/time_integral_control.rst`.

Validate the source links with:

```powershell
python -m unittest tools.oneflow_gui.test_parameter_consumer_catalog
python -m unittest tools.verification.test_curve_catalog
```


## Vencat analytic reference profile

The former codes/test runtime task generated a multi-zone Vencat profile
file but was not used by any checked-in simu.txt case. Its formulas and
reference-data writer are now isolated here, outside the production solver
source set.

The retained functions are:

- vencat(x) = (1 + 2x) / (1 + x + 2x^2);
- vencat_c(x,c) = (1 + cx) / (1 + x + cx^2);
- vencat_eric(x) = (1 + 3x) / (1 + x + 2x^2).

Generate the legacy-style ten-zone profile (101 points per zone, with
c = 2, ..., 11) by choosing an explicit output path:

```powershell
python -m tools.verification.vencat_reference .\build\verification\vencat.dat
```

The writer creates parent directories and writes only to the requested path.
Its unit tests use a temporary directory and verify formula values, zone
structure, point counts, and endpoint values. This is an analytic reference
profile generator, not evidence that a CFD discretization or solver converges
to the profile.


## Repository change preflight

Run `python -m tools.verification.preflight` before committing a functional
slice. The read-only command reuses the Contract Catalog and Python test
inventory to check contract schema and paths, supported evidence declarations,
duplicate evidence identities, Python unittest source declarations, and
coverage by the existing Python execution registry. When a Python evidence
source is missing, it searches for the exact unittest class/method identity
and reports matching source-path candidates. It also searches C++ test source
files for exact GoogleTest macro identities when linked evidence paths are
stale. C++ comments and string literals are masked before matching. Build and
cache directories are excluded; multiple matches are listed for manual
disambiguation. The tool never edits Contract evidence automatically.

Use `python -m tools.verification.preflight --changed` to include a summary of
staged, unstaged, and untracked paths. The check remains repository-wide so
that changes are not validated in isolation from their contract and test
relationships. It is also executed by Python Tooling CI.

A PASS is a declaration-consistency result, not a test execution result. The
tool does not claim that C++ targets build, CTest discovers every GoogleTest,
Python tests pass, or CFD results are physically validated. See
`docs/source/change_preflight.rst` for the command contract, boundaries, and
recommended workflow.


## Change Gate

The Change Gate extends the existing read-only preflight with change-aware
Python test execution. It reuses `_PYTHON_UNIT_TESTS` from
`tools/oneflow_gui/test_runner.py`; no second test-module inventory is
maintained.

Run `python -m tools.verification.change_gate --changed` locally to check repository
consistency and execute the registered tests selected for staged, unstaged,
and untracked paths. Add `--dry-run` to inspect the exact commands without
executing them, or use `--all` to execute the complete registered Python
suite. Documentation-only changes select no Python tests. Known STL, mesh
layout, GUI, and verification areas select their related registered tests.
Unknown implementation paths conservatively select the full registered
Python suite rather than being silently skipped. CI uses
`python -m tools.verification.change_gate --base <base-commit-sha>` so that
it evaluates the commit diff rather than the clean checkout state; manual
workflow dispatch uses `--all`.

The gate stops before test execution when repository-wide preflight fails.
Its PASS is limited to the preflight and selected Python commands in the
current environment. Native build/CTest, external-tool integration, and
cross-platform CI remain required where applicable. See
`docs/source/change_preflight.rst` for selection rules, exit codes, and
verification boundaries.

## Contract verification status

`contract_verification.py` is a Qt-independent, read-only evaluator for
execution evidence. It keeps the declared Contract status separate from the
computed execution status and only considers explicit Contract IDs plus exact
CTest identities (or the exact declared Python test source module).

Outcomes are `passed`, `failed`, `blocked`, `partially_verified`,
`stale`, `not_run`, or `unknown`. The evaluator never treats a discovery
result as an execution, never infers links from matching names alone, and
never changes Contract declarations. Debug/Release and platform contexts are
reported independently; no expected CI matrix is invented. A pass means all
declared executable test evidence was observed passing in each reported
context, not that every possible platform/configuration has been exercised.

Run:

```powershell
python -m unittest tools.verification.test_contract_verification
```

The Contract Workbench Verification / Evidence view displays the computed
execution status and per-context evidence coverage alongside the unchanged
declared status and the detailed execution history.


## Geometry implementation compatibility policy

\`geometry_implementation_audit.py\` is strict for newly introduced geometry cases
and newly introduced backend implementations. The baseline snapshot in
\`geometry_legacy_allowlist.json\` records the geometry cases and implementation
(kind + runner path) that existed at the migration boundary. A backend added
later to an old case is therefore classified \`STRICT_NEW\`; the case's legacy
classification does not flow down to new implementations.

The \`entries\` array is the exception allowlist. Each entry must identify a
\`case_id\`, optionally an \`implementation_id\` (\`*\` is reserved for a
case-level declaration gap), a non-empty reason, an introduction date, and
one or more explicit rule IDs, `review_required: true`, and a concrete
`migration_target`. Supported exemptions are deliberately narrow:

- \`IMPLEMENTATION_DECLARATION\`
- \`RUNNER_LAYOUT\`
- \`CPP_NATIVE_DISPATCH\`
- \`CASE_ROUTE_DECLARATION\`

An allowlist entry never suppresses path safety, missing files, CMake source
registration, shared-kernel definition checks, runtime failures, or mesh
topology/physical-group validation. Do not add a broad "skip all" rule.
New backends on legacy cases must pass strict checks unless separately reviewed
and explicitly allowlisted. Even an allowlist entry can only apply to an
implementation identity present in the baseline; it cannot grant an exemption
to a newly added backend.

Run the audit and policy tests from the repository root:

\`\`\`powershell
python -m tools.verification.geometry_implementation_audit --format text
python -m tools.verification.geometry_implementation_audit --strict
python -m unittest tools.verification.test_geometry_compatibility_policy
\`\`\`

The report separates legacy and strict-new cases and implementations, and
prints allowlist entry and configured-exemption counts. If a synthetic or standalone
repository has no baseline file, the audit fails closed into strict mode with
zero exemptions. Legacy compatibility is a migration aid, not a correctness
claim; functional checks remain mandatory.


## Shared process terminal-state semantics

The shared subprocess result exposes one terminal-state decision: cleanup
operation failure yields `failed` before cancellation is considered; otherwise
cancellation yields `cancelled`, a zero exit code yields `succeeded`, and a
non-zero exit code yields `failed`. Case Runner and Workflow Process consume
this same result instead of maintaining separate state mappings. Contextual
messages remain local to each caller, while structured cleanup details and the
original return code remain attached to the result.


## Background task cancellation propagation

Background task stop requests are persistent task signals shared by the task
registry, detached host, and project runner. The host first allows a cooperative
child to observe the signal and cancel its own supervised process group; only
after the bounded grace period does the host fall back to terminating the host
process tree. This matters on POSIX, where nested process groups are independent
and terminating only the project-runner group does not guarantee that a
separately isolated solver group is stopped.


## Process output stream is part of execution success

The shared process result records stdout read and close failures as structured
output errors. Either condition makes the process execution fail even when the
child returns exit code zero. Runner and Workflow Process preserve this
terminal state while retaining the original exit code and cleanup evidence.


## Structured process output failures

The shared process lifecycle reports stdout reader and stream-close failures as
`ProcessExecution.output_errors`. Workflow process results, graph case results,
persisted workflow step records, and `ExecutionRecord.diagnostics` preserve these
errors as structured data in addition to the human-readable message. An output
failure is terminally `failed` even when the child process exits with code zero;
the workflow graph therefore blocks dependent cases. Background project execution
also returns a failing process status rather than treating exit code zero alone as
success when output supervision failed.


## Independent Case implementation and verification status

Case Catalog implementation records use two independent fields:

- `implementation_status`: `Implemented`, `Not Implemented`, or
  `Not Applicable`.
- `verification_status`: `Not Assessed`, `Not Verified`, `Verified`,
  `Failed`, `Blocked`, or `Not Applicable`.

`Implemented + Not Verified` is a valid and executable state. Verification
maturity never implies whether implementation code exists. A verified record
must include `verification_evidence`; pending, failed, or blocked verification
must include `verification_reason`. Unimplemented and not-applicable records
must use verification status `Not Applicable` and explain their
implementation status with `reason`.

The shared semantics live in `tools/implementation_status.py`. Mesh
Validation uses that model for option labels and availability. The Preflight
status audit validates every Case Catalog implementation and checks that the
GUI and Crawford GUI registration test consume the two fields rather than
maintain a duplicate route-status mapping. The old combined `status` field
is a blocking schema error.

## Deterministic engineering contract preflight

Run the repository's read-only engineering checks before committing:

```bash
python -m tools.verification.preflight
```

The preflight reuses the authoritative Case Catalog and existing verification
auditors. It checks verification evidence references and test registration,
Case Catalog entries and lifecycle files, case implementation-selection wiring,
and geometry implementation declarations and runner layout. It does not launch
Gmsh, generate meshes, compile the solver, or run CFD.

A structural mismatch or missing required declaration is a blocking failure.
An implementation explicitly recorded as `Not Implemented` with a reason is
reported as a warning: the catalog is honest, although the capability remains
unfinished. The same preflight is used by the change gate before it selects
affected Python tests. The immutable candidate gate also runs the focused
Case Catalog, status-contract, and geometry-audit unit suites. These tests are
deliberately limited to deterministic metadata and filesystem contracts; they
do not launch Gmsh, generate meshes, compile the solver, or run CFD.


## Local pre-commit compliance gate

A repository-owned Git hook can prevent an ordinary local commit when the
read-only engineering preflight reports blocking contract errors.

Install it once per checkout:

```bash
python scripts/install_git_hooks.py
```

The installer sets the local Git configuration
`core.hooksPath=.githooks`. The hook runs:

```bash
python -m tools.verification.preflight
```

It does not build the solver, launch Gmsh/CGNS, generate meshes, or run CFD.
Warnings for explicitly declared unfinished implementations remain non-blocking.
The hook is opt-in and local to the checkout; it is not a security boundary and
can be bypassed by Git's explicit hook-skipping options. The normal development
protocol still requires the Change Gate and relevant technical tests.
