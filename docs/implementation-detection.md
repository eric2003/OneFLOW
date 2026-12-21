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

Current C++ volume-mesh events are emitted by
`NativeVolumeMeshPipeline.cpp`; until that writer is upgraded and Python core
stages emit the same contract, the diagnostic intentionally reports old logs as
legacy/incomplete. A PASS means the logs contain valid language evidence; it
does not certify that all expected workflow stages ran. Expected-stage coverage
must be supplied by the workflow/run report before claiming completeness.
