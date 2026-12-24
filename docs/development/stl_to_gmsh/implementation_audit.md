# 3D STL-to-Gmsh Implementation Audit

## Purpose

This document is the persistent entry point for auditing and changing the
implementation registrations and execution routes under
`grid/stl_to_gmsh/3d/`. Read it before changing the related Catalog entries,
route runners, implementation directories, shared adapters, or audit tests.

The source of truth for Case and implementation registration is
`grid/case_catalog.json`. The existing static audit implementation is
`tools/verification/geometry_implementation_audit.py`; extend that audit
instead of creating a parallel scanner.

## Scope and baseline

The current `hexin` baseline contains 64 Catalog entries whose directory is
under `grid/stl_to_gmsh/3d/`:

- 43 entries have the modern `execution.implementations` registration.
- 21 entries use the legacy or earlier registration shape.
- The count is by Catalog entry, not by top-level geometry family. A single
  geometry can have multiple route-specific entries.

These counts are an inventory baseline, not a pass/fail result. Refresh them
from the current branch before using them as a completion claim.

## Registration and route interpretation

1. Audit each concrete Catalog entry and route independently. Do not infer
   that every geometry must expose all four routes or all three languages.
2. Keep top-level reference/baseline entries separate from route-specific
   entries. For example, a top-level S-bend Python baseline is not itself one
   of the four route implementations.
3. Treat `kind`, `target_kind`, `workspace_component`, `work_languages`,
   `runner`, `script`, and `command` as distinct fields:
   - `kind` identifies the declared implementation category.
   - `target_kind` records a migration destination where applicable.
   - `workspace_component` identifies the intended implementation directory.
   - `work_languages` declares substantive OneFLOW-owned CORE work.
   - `runner` selects the launch adapter; it does not determine language.
4. A `runner: native_cli` implementation must declare a valid `command` and
   must not declare a Python `script`. Verify command dispatch in
   `tools/geometry_cli/OneFLOW_Geometry_CLI.cpp`. Do not report a missing
   Python runner for a valid native CLI implementation. OECD native CLI
   registrations are examples of this valid shape.
5. A script outside the route's implementation directory is not automatically
   defective. Classify it as a shared adapter only after checking the complete
   call chain and its purpose. Distinguish intentional shared orchestration
   from a route that delegates substantive route CORE work to a generic public
   script contrary to its declared implementation.
6. Directory names and static declarations do not prove runtime language.
   Confirm CPP/Hybrid classification from implementation CORE events. A thin
   Python launcher that only starts a native C++ process does not make the
   route Hybrid.
7. Do not require CPP and Hybrid directories to have matching files or
   contents. Their initial copy history is not a continuing parity contract.
8. Do not change an implementation status to `Implemented` as a substitute
   for verifying its entry, execution path, and evidence.
9. Keep legacy registrations visible in the audit. Report their shape and
   migration status separately; do not silently drop them or treat every
   legacy entry as a confirmed defect.
10. Check path containment as well as file existence. A declared path must not
    escape the repository root.

## Required audit dimensions

For every applicable implementation, report these dimensions independently:

- Catalog registration shape and stable implementation ID.
- Declared implementation kind and migration target.
- Workspace component and actual directory presence.
- Entry mechanism: script, native CLI command, or other explicitly supported
  adapter.
- Entry existence and repository path containment.
- Route-local versus shared runner classification, with evidence.
- Native dispatch/build registration where CPP or Hybrid is declared.
- Runtime CORE language evidence, when execution evidence is available.
- Stage-level migration progress and remaining Python CORE work.
- Explicit Not Implemented, Not Verified, Blocked, and Not Applicable states.

Use these result meanings; do not collapse them into one boolean:

- `REGISTERED`: declared in the Catalog.
- `ENTRY_VALID`: declared entry exists and satisfies its adapter contract.
- `EXECUTABLE`: the registered route can actually be launched.
- `CORE_CPP`: the relevant CORE work is evidenced as C++.
- `PURE_CPP`: every required OneFLOW-owned CORE stage is C++ PASS, no
  Python CORE stages remain, and route acceptance has passed.

Static source inspection can establish registration and some entry/build
relationships. It cannot by itself establish successful execution, runtime
CORE language, numerical correctness, or route acceptance.

## Existing commands

Run from the repository root:

```bash
python -m tools.verification.geometry_implementation_audit
python -m tools.verification.geometry_implementation_audit --format json
python -m unittest tools.verification.test_geometry_implementation_audit
```

Use `--strict` only when intentionally applying the release gate that rejects
incomplete implementation declarations. Review the audit's legacy
compatibility policy and exemptions; exemptions must be exact, justified, and
must not hide new failures.

## Working procedure

1. Read this document and the current Catalog before making changes.
2. Run the existing audit and its tests on the current `hexin` checkout.
3. Reconcile each reported issue against the concrete route and actual call
   chain. Separate genuine defects from valid native CLI, top-level baseline,
   shared adapter, and legacy cases.
4. Fix common registration/dispatch/audit logic before applying case-specific
   changes. Do not duplicate shared CORE merely to make paths look local.
5. Update the Catalog, implementation, tests, and documentation together.
6. Re-run the full audit and negative tests; run route execution tests where
   the required native build and external tools are available.
7. Record verified stage-level CPP progress from event evidence. Never infer
   completion from a Catalog label or directory name.

## Initial audit checkpoint

The current inventory snapshot is 64 entries: 43 modern implementation
registrations and 21 legacy/earlier registrations. The following are
classification rules, not findings of failure:

- OECD `native_cli + command` entries are valid entry types and must not be
  flagged for lacking a Python runner.
- A top-level S-bend Python baseline is not a concrete route and must not be
  forced into three route implementation directories.
- Shared runner references require call-chain review; their presence alone is
  neither proof of a defect nor proof of a valid shared abstraction.

The initial full audit is not marked complete until the scanner and its tests
have been executed against the current `hexin` checkout and the findings have
been reconciled. Do not copy unverified findings into a completion ledger.

## Historical fixture scope

The historical 3-D reference assets are grouped in
`grid/stl_to_gmsh/3d/fixtures/` and marked with `fixture: true` in
`grid/case_catalog.json`. Their existing GUI `group` values are preserved. Their case
IDs are explicitly listed as `fixture_case_ids` in
`tools/verification/geometry_legacy_allowlist.json`.

Fixture classification is not a test bypass. Catalog paths, declared runner
locations, and applicable geometry/mesh regression tests remain checked.
Fixtures are not required to provide the four production generation routes
(Manual STL, OCC Native, OCC-to-STL, and Generic Planar Cut).

The runtime workspace `.oneflow/mesh-validation/` is outside the source
fixture tree and is not an input to the 3-D source implementation inventory.
