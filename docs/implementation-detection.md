# Runtime implementation detection

Run the diagnostic against a validation output directory (or any project output
root containing native volume-mesh event logs):

```powershell
python -m tools.verification.implementation_detection .oneflow/mesh-validation
python -m tools.verification.implementation_detection .oneflow/mesh-validation --json
```

The detector scans `*.events.jsonl` recursively. C++ multi-stage pipelines may
append sequential stage lifecycles to one `implementation.events.jsonl` file;
Python stage writers may use one file per stage. Both layouts are discoverable
because they share the `.events.jsonl` suffix. Event directories are persistent
output locations: a route must not delete the whole directory before writing,
since that can erase evidence from other stages or active readers. Directory
names are used only
to group event files; they are never used as language evidence. For legacy logs
without execution-graph identities, the first `cpp`, `hybrid`, or `python`
path component below the scan root defines the implementation directory.
Later components with those names are nested stage/component folders, not a
second implementation level (for example, `cpp/stl_to_gmsh/hybrid/events`
still belongs to the `cpp` implementation). Only events with
`role: "core"` contribute to the implementation language. Python orchestration
and external dependencies such as Gmsh do not turn a native C++ route into Hybrid.

Every event must carry the shared event schema/version, language, role,
implementation_id, stage (or stage_id), and status. Existing event files without
those fields are treated as legacy/incomplete evidence rather than guessed.
Malformed JSON, unsupported schemas, and conflicting implementation identities
are reported as Invalid with file and line diagnostics.

Native C++ route orchestrators and their stage-level CLI pipelines emit the
same JSONL event schema. Route setup uses one shared directory-refresh helper:
it removes only direct `*.events.jsonl` files and the direct
`implementation_execution.log` from the previous invocation. It never removes
the `events` directory, nested stage/component directories, or nested evidence.
This prevents stale top-level records without erasing evidence owned by another
producer. Python and C++ core events are classified from their recorded
`language` and `role`, never from launcher language or directory names.

A PASS means the discovered logs contain valid language evidence; it does not
by itself certify that every expected workflow stage ran. Route acceptance must
also compare the observed stage set with that route's declared stage contract.


### Route event-directory lifecycle

Python route orchestrators use
`prepare_implementation_event_directory()` before starting CORE stages. It
creates the stable `events/` directory and removes only direct files owned by
the previous invocation (`*.events.jsonl` and
`implementation_execution.log`). It does not remove the directory, nested
component evidence, or unrelated files. Native C++ route entry points follow
the same lifecycle contract through `refresh_route_event_directory()`.

The shared native volume-mesh pipeline also canonicalizes legacy event paths
that point directly into the stl_to_gmsh/results directory: its JSONL event
file and implementation_execution.log are redirected together into the sibling
stl_to_gmsh/events directory. The Mesh-to-CFD GUI applies a final route-boundary
normalization after the producer exits: it always ensures the case-level
events/ directory exists and moves any direct *.events.jsonl files or
implementation_execution.log left in input/ or results/ into that directory.
If a same-named event stream already exists, records are appended rather than
overwritten. Meshes and reports remain in results; input artifacts remain in
input. This keeps the event location consistent even when an older route
adapter still supplies a result-directory event path.

This setup is performed once at the route boundary, not by each stage writer:
all stage START/END records from the current invocation therefore remain
append-only and visible together. The lifecycle is independent of whether the
route is launched by Python or by the native CLI.


## Declaring required route stages

Language detection and route completeness are separate checks. Callers that know
the route contract can now pass required CORE stages to
`scan_implementation_logs(root, expected_stages={...})`, or repeat
`--expected-stage` on the command line:

```powershell
python -m tools.verification.implementation_detection .oneflow/mesh-validation \
  --expected-stage source_geometry_generation \
  --expected-stage surface_export \
  --expected-stage surface_validation \
  --expected-stage volume_mesh_generation
```

A route remains classified from observed CORE language events, but its status
becomes `INCOMPLETE` when any declared stage has no event evidence. The report
includes `required_stages`, `observed_stages`, and `missing_stages`.
No universal stage list is imposed: callers must declare the stages appropriate
to the selected route, since manual STL, OCC Native, OCC-to-STL, and Generic
Planar Cut have different stage compositions. Omitting the contract preserves
the existing language-evidence-only behavior.



## Failed and interrupted CORE stages

A syntactically complete START/END pair is not sufficient for route acceptance.
The END status must be `PASS`: a `FAIL` or `INTERRUPTED` CORE stage is
reported as `INCOMPLETE`, with the affected stage listed in diagnostics.
Language classification remains based on observed CORE events, so a failed
C++ stage is still identified as C++ while the route itself is not accepted.
This prevents a failed or interrupted geometry/mesh stage from being mistaken
for a successful C++ implementation merely because its event file is well formed.


## Pipe Bend OCC route evidence

The 90-degree Pipe Bend OCC Native C++ entry point uses the native CLI to
write the OCC GEO and the shared `mesh-volume` / `NativeVolumeMeshPipeline`
to generate and validate the MSH. Both CORE stages emit C++ events. The
volume command requires the exact `wall:2`, `inflow:2`, `outflow:2`, and
`fluid_domain:3` Physical Groups and the route runner accepts its report only
when `validated` is true and `status` is `success`.

The Python reference entry point retains its Python mesh inspection and is
classified as Python. The C++ OCC-to-STL CLI keeps its own C++ surface-export
and volume-mesh lifecycle records. Gmsh remains an external dependency, not a
CORE implementation language.

The route event directory is always rooted at the selected
`stl_to_gmsh` case workspace (`<case>/events`). Tests exercise the actual
route entry point with external geometry/meshing processes isolated, then
assert both the emitted stage records and the detector's resulting
classification.


### Pipe Bend event-test registration

The Pipe Bend route event contract is part of the registered Python test
inventory. The OCC-to-STL integration expectation includes the
`surface_validation.events.jsonl` record emitted by the shared route runner.
This keeps the targeted change-aware gate and the full Gmsh integration
assertions aligned with the runtime lifecycle contract.


## Pipe Bend Manual STL route evidence

The 90-degree Manual STL route has two intentionally distinct execution contracts. The native C++ adapter records `source_stl_generation` from the geometry CLI and passes the event file, implementation identity, and `volume_mesh_generation` stage identity to the native `mesh-stl-volume` CLI. Both stages are therefore C++ CORE evidence; the Python process is only the launcher/orchestrator. The Hybrid adapter shares the C++ geometry producer but runs the shared Python volume mesher, so its stage evidence must classify as Hybrid rather than CPP.

The registered Manual STL event tests exercise both adapters with external processes isolated. They assert the emitted stage set and verify that the native CLI receives its event contract while the Hybrid volume stage remains recorded as Python. This complements the OCC route tests without conflating their different stage compositions.


Lifecycle status validation is strict: every `stage_start` must use
`status: "RUNNING"`; every `stage_end` must use exactly `PASS`, `FAIL`, or
`INTERRUPTED`. A terminal event without a matching start, an invalid status,
or a missing end cannot be accepted as complete evidence. Invalid status
combinations are reported as `INVALID`; absent or unfinished lifecycle pairs
are `INCOMPLETE`.


## CPP-target Manual STL migration

The CPP-target Manual STL batch scope, per-case status, and acceptance policy
are maintained in docs/cpp-manual-stl-migration.md. The regular Python Tooling
CI validates the ledger contract; it does not rerun the full mesh-generation
workflows for all cases. Runtime implementation logs and JSONL event files must
remain in each selected implementation's stl_to_gmsh/events/ directory,
separate from mesh and report files in results/.

## Event stream organization is intentionally open-ended

The event protocol is the stable contract; the number and names of JSONL files
are not. A route may write all stage lifecycles to one
`implementation.events.jsonl`, split stages across several files, or add
further event streams when a producer boundary becomes useful. File names are
descriptive only and must not be interpreted as stage inventories or language
classifications.

All event streams for the selected implementation's `stl_to_gmsh` workflow
belong directly under its `events/` directory. Every event stream uses the
same schema and lifecycle rules. A complete stage lifecycle (START and END)
must remain together in one JSONL file; different stages may be placed in the
same file or in separate files. The detector discovers every
`*.events.jsonl` file recursively and aggregates the evidence, so adding,
removing, or renaming a stream does not require detector changes.

`implementation_execution.log` is the human-readable execution summary
written alongside the event streams. It is a convenient chronological view,
not an independent source of truth: language classification and stage
acceptance are derived from validated JSONL events. The summary must include
the START/END records emitted by all participating producers for that
execution.

Do not enforce a fixed count such as two JSONL files, and do not hardcode
stream names in acceptance code. Acceptance must instead validate the shared
event schema, lifecycle pairing, CORE language, terminal status, and the
route-specific required stage set.
