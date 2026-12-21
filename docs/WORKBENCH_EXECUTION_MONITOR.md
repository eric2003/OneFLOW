# Workbench Execution Monitor

The Mesh-to-CFD Validation dialog provides an **Execution** tab separate from
**Console**. Console remains focused on ordinary diagnostic output. Structured
progress events are retained in the durable execution log and run report,
without flooding the Console view.

## Event protocol

Workflow adapters emit one JSON object per line prefixed with
`@@ONEFLOW_PROGRESS `. Version 1 uses the schema `oneflow.execution-progress`
and includes workflow, case and stage identifiers, status, completed and total
stage counts, overall percentage, message, and optional UTC timestamp.

The current implementation reports progress at workflow-stage boundaries.
The percentage is the proportion of successfully completed graph stages, not
an estimate of work within a running stage. It remains unchanged while a stage
is running. Do not synthesize intermediate percentages when a backend does
not expose measurable work.

C++ executables and Gmsh backends can adopt the same event prefix and schema
when they can report their own stage or measurable work. The GUI worker
recognizes events from child-process output, so nested processes can report
progress without coupling their implementation to Qt.

## Limitations

This first integration reports workflow stages, not internal OCC/Gmsh algorithm
progress. A long-running native geometry or Gmsh operation remains visibly
marked as running until that stage completes. Add finer-grained events only
where the underlying implementation can report real milestones or counts.
The complete raw process output remains available in the durable execution log.


## Native C++ substage milestones

The OECD/NEA native C++ geometry producer emits the same JSONL protocol with
`progress_scope: "substage"`. The Execution tab displays these milestones in a
separate backend progress indicator; they do not overwrite the workflow-level
percentage. The first instrumented path reports six real boundaries: geometry
script preparation, Gmsh surface meshing, MSH surface reading, analytic geometry
validation, STL region export, and geometry-manifest writing. The indicator is a
completed-milestone fraction, not a time estimate or an intra-Gmsh progress
estimate. A failed active substage is reported as failed.
