# CPP-target Manual STL migration

## Scope

This batch migrates only the `manual_stl` route of cases whose intended
implementation is CPP. It does not change cases whose intended implementation
is Python or Hybrid, and it does not include OCC Native, OCC-to-STL, or Generic
Planar Cut routes.

The authoritative case list and current progress are maintained in
`tools/verification/data/cpp_manual_stl_migration.json`. The ledger does not
infer route completion from directory names, source-code presence, or a single
top-level PASS event.

## Two independent acceptance states

Each case has two separate fields:

- `status` is the technical migration state: `NOT_ASSESSED`, `PARTIAL`, or
  `VERIFIED`.
- `approval_status` is the human acceptance state: `PENDING` or
  `APPROVED`.

Automated checks may establish technical evidence and validate the ledger, but
they must never set `approval_status=APPROVED`, populate approval metadata, or
promote the batch to `COMPLETED`. A human approval requires all of
`approved_by`, an ISO-8601 `approved_at` timestamp, and the Git
`evidence_commit` that was reviewed. Approval is valid only after the case is
technically `VERIFIED`.

The batch may be marked `COMPLETED` only when all ten cases are both
`VERIFIED` and `APPROVED`. CI only rejects inconsistent state; it does not
write back to the ledger.

## Technical acceptance

A case can be marked `VERIFIED` only after all of the following are
established:

1. The actual Manual STL CORE stage inventory has been identified for that case.
2. Every required CORE stage has a valid C++ START/END lifecycle ending in
   PASS; there are no Python CORE stages, failed stages, interrupted stages,
   or missing required stages.
3. The generated mesh is valid, uses MSH 4.1, contains the required Physical
   Groups and non-empty elements, and passes the route's native validation
   report checks.
4. The runtime evidence and result report belong to the same fresh execution.
5. The case's ledger entry records the accepted stage evidence and validation.

A Python launcher or orchestration layer is allowed. It does not make the route
Hybrid when all actual CORE stages are C++.

## Evidence and output layout

Runtime evidence is generated output and must not be committed to the source
tree. For each selected implementation, keep all implementation logs together:

- The selected case route workspace / cpp / stl_to_gmsh / events / implementation_execution.log
- JSONL event files for the same execution also belong in that events directory.

Meshes and native validation reports belong under the sibling results directory.
Do not put implementation logs or event JSONL files in results, and do not
create nested cpp, hybrid, or python implementation directories below the
selected cpp implementation.

The existing implementation detector remains the source of runtime language
classification. It must inspect actual event fields (language and role), not
infer language from paths. The required CORE stage set is route-specific and
must be compared with the observed stage set during route acceptance.

## CI policy and repeat testing

The regular cross-platform Python Tooling CI validates the ledger's schema,
case inventory, technical states, approval metadata, and batch consistency.
It also runs lightweight event-contract tests. It intentionally does not run
the ten full Manual STL mesh-generation workflows on every commit.

During migration, run the affected case's Manual STL route and its relevant
shared-module tests, then record the evidence and technical result. Once a case
is accepted, ordinary CI should use lightweight contracts and targeted
regression tests rather than regenerating every mesh on every commit.

A full ten-case acceptance run remains an explicit, occasional regression
activity. Run it when the batch is first proposed for completion or when a
change to shared CORE code can materially affect multiple accepted routes.
The migration ledger and report command are read-only to CI; human approval
remains an explicit review action.

## Progress report

Run:

```bash
python -m tools.verification.cpp_manual_stl_migration
```

The command prints a read-only ten-case report and validates the ledger. It
does not modify any status or approval field.

## Initial baseline

The ledger starts with two partial evidence entries:

- `pipe_tee/oecd_nea_vattenfall`: user-provided events show CPP/PASS for the
  recorded Manual STL producer and native volume-mesh stages. Mesh and native
  report acceptance still need confirmation.
- `pipe_tee/square_duct`: user-provided evidence shows CPP/PASS for
  `stl_to_gmsh`. Commit `a2df718` normalizes the legacy event destination; a
  fresh execution is still required to confirm the new `events/` location.

The other eight cases remain `NOT_ASSESSED`. All ten cases begin with
`approval_status=PENDING`; this is intentional. Existing geometry generators,
route registrations, or tests do not prove that the complete Manual STL CORE
call chain is already pure C++.

## Updating the ledger

After each case is examined, record the actual CORE stages and promote its
technical status only when the corresponding evidence exists:

- `NOT_ASSESSED`: no complete route-level audit has been performed.
- `PARTIAL`: some CPP/PASS evidence exists, but one or more acceptance
  requirements remain unverified or incomplete.
- `VERIFIED`: all technical acceptance requirements above have been met.

Only after technical verification should a human reviewer populate the
approval metadata and set `approval_status=APPROVED`. Set the batch status to
`COMPLETED` only after all ten cases satisfy both conditions.
