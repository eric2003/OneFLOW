# Geometry Audit

The geometry audit is a deterministic, read-only repository check. It catches
broken geometry-asset and executable-case declarations before a generator or
mesher is launched. It does not replace Gmsh, mesh validation, CFD smoke tests,
or numerical verification.

## Run

From the repository root:

```bash
python -m tools.verification.geometry_audit
python -m tools.verification.geometry_audit --geometry pipe_bend
python -m tools.verification.geometry_audit --format json --output geometry-audit.json
python -m unittest tools.verification.test_geometry_audit
```

Exit status is `0` when the static checks pass and `1` when repository
contract issues are found. Invalid invocation or an unexpected interpreter
failure uses the normal Python CLI error behavior.

## First-stage checks

- Geometry asset IDs and executable case IDs are present and unique.
- Every Case entry under `grid/stl_to_gmsh/2d/` and
  `grid/stl_to_gmsh/3d/` declares non-empty `geometry_asset_ids`; every
  referenced ID resolves to exactly one Geometry Catalog asset.
- All declared singular and plural generator source paths, source
  representation paths, and tutorial references resolve inside the repository.
- Parametric asset definitions declare a parameter object.
- Cases without an `execution` declaration are treated as non-executable
  catalog/navigation records and reported separately as skipped.
- Executable case directories and runner paths resolve inside the repository.
- Legacy single-runner declarations remain valid without an implementation ID.
- Explicit `execution.implementations` entries have unique, non-empty IDs.
- Python runners parse successfully with Python's AST parser.
- An optional `implementation` field on a script runner is a lower-level
  dispatch mode (`python` or `cpp`), not the catalog implementation kind.
  For example, a frozen `kind: hybrid` workflow may intentionally dispatch its
  C++ branch with `implementation: cpp`.

Implementation entries may declare one of the lifecycle statuses
`Not Implemented`, `Implemented`, `Not Verified`, `Blocked`, `Ready`,
or `Not Applicable`. A `Not Implemented` or `Not Applicable` entry must
not provide an executable script and must include a non-empty `reason`.
Other statuses require a real runner. The GUI displays these states; entries
marked `Not Implemented`, `Blocked`, or `Not Applicable` are visible but
cannot be selected for execution.

A case may declare `required_implementation_kinds`, for example
`["python", "cpp"]`, to state which implementation routes the case provides.
An implementation `kind` is its declared route category and GUI identity,
not evidence of the languages actually executed. `target_kind`, when present,
records the migration destination and determines `workspace_component`.
`work_languages` describes the declared CORE language inventory and may remain
`["cpp", "python"]` while a CPP-target route is migrating. The separate
`runner` field is `script` or `native_cli`; a script may be only a thin launcher
for native C++. Actual runtime classification is established from CORE event
records.

When a route's declared `kind` differs from its `target_kind`, the mismatch
is accepted only when the target is `cpp` and the exact case/implementation
pair is listed in `cpp_migration_exemptions` in
`geometry_legacy_allowlist.json`. The exemption covers the declared route-kind
transition only; it does not alter the required target workspace or substitute
for runtime event evidence. Python and Hybrid targets receive no general
exemption. Once the migration declaration is promoted, remove the exemption.

Required route completeness may count a declared `target_kind` as the intended
route being migrated toward, while reports retain the implementation's current
classification. The target also determines `workspace_component` at creation:
CPP targets use `cpp/`, Hybrid targets use `hybrid/`, and Python targets use
`python/`. A CPP target stays in `cpp/` while its current implementation is
still mixed. Runner-layout validation must use this target workspace, not infer
the directory from the current execution `kind`. The target directory is not
evidence of runtime language; CORE event records remain authoritative.

A shared Python adapter may serve Python and C++ implementation entries only
when it is explicitly declared as a shared runner, exposes `--implementation`
choices for both modes, accepts an `implementation` argument, and dispatches
the C++ branch through `subprocess.run`. A CPP-target route must not borrow a
runner from the sibling `python/` or `hybrid/` workspace; its own route
entrypoint remains in `cpp/`. A shared runner with a C++ catalog label but no detectable
C++ dispatch is rejected. This is a source-level check, not proof that the
native command exists, compiles, or succeeds.

## CI and test inventory

The Python Tooling workflow runs the audit as a required static check and runs
its failure-detection tests. The tests are also registered in the Workbench's
explicit Python test command registry, so test discovery and test execution
remain separate, inspectable facts.

## Evidence boundary

A static PASS means only that the declarations and paths checked here are
internally consistent. It does not mean that a generator or C++ binary has
executed, that a C++ target is registered in CMake, or that a generated mesh
is valid. Native command registration, CMake target tracing, Gmsh generation,
CGNS conversion, CFD smoke, and numerical validation remain separate evidence
layers.
