
Native C++ mesh validation contract
====================================

Purpose and scope
-----------------

The native Gmsh volume-mesh pipeline accepts an ordered list of
INativeMeshValidator implementations. The pipeline owns execution, MSH
parsing, physical-group checks, validator dispatch, and report/event
persistence. Each validator owns its declared domain assertions and evidence.

The implemented interface is declared in
codes/geometry/gmsh/include/NativeMeshValidation.h and
codes/geometry/gmsh/include/NativeVolumeMeshPipeline.h; dispatch and
persistence are implemented in
codes/geometry/gmsh/src/NativeVolumeMeshPipeline.cpp.

The focused unit tests are registered as NativeMeshValidationTest in
tests/geometry/CMakeLists.txt. This page describes the implemented boundary,
not a promise that every consumer already renders every field.

Interface ownership
-------------------

INativeMeshValidator is a read-only strategy interface:

.. code-block:: cpp

   class INativeMeshValidator {
   public:
       virtual ~INativeMeshValidator() = default;
       virtual NativeMeshValidationResult Validate(
           const GmshMesh&, const InputPrecisionMetadata&) const = 0;
   };

The pipeline passes the parsed Gmsh mesh and input precision metadata by
const reference. A validator returns a value object; it must not mutate the
shared mesh or write directly into pipeline-owned report files.

NativeMeshValidationResult contains:

.. list-table::
   :header-rows: 1

   * - Field
     - Contract
   * - validatorId
     - Non-empty stable identifier. Duplicate IDs in one invocation are rejected.
   * - status
     - Exactly PASS, WARN, or FAIL.
   * - message
     - Human-readable diagnostic explanation.
   * - evidence
     - JSON object containing structured, machine-readable evidence.
   * - legacyReportKey
     - Optional top-level report key retained for an existing consumer.
   * - legacyReport
     - JSON object written under legacyReportKey when that key is supplied.
   * - eventStage
     - Optional event stage name; otherwise mesh_validator_completed is used.

Status and failure semantics
----------------------------

.. list-table::
   :header-rows: 1

   * - Status
     - Pipeline behavior
     - Meaning
   * - PASS
     - Continue to the next validator and subsequent topology checks.
     - The validator's declared assertions passed.
   * - WARN
     - Continue; do not throw.
     - A condition should be surfaced, but it is not a blocking failure.
   * - FAIL
     - Record the result, emit its event, then throw std::runtime_error.
     - The pipeline cannot report success.

An unsupported status, empty validator ID, non-object evidence, or
non-object legacy report (when a legacy key is supplied) is a contract error
and throws std::invalid_argument. A FAIL result throws std::runtime_error;
its message includes the validator ID and diagnostic message.

Validation order is the order of NativeVolumeMeshOptions::validators.
The pipeline does not sort validators or infer dependencies between them.
Callers must provide a deterministic order. A null validator and duplicate
validator ID are rejected.

Report and event persistence
----------------------------

The native volume-mesh JSON report uses schema
oneflow.native-volume-mesh-report, version 1. Completed validator records
are appended to validations in execution order:

.. code-block:: json

   {
     "validations": [
       {
         "validator_id": "geometry.containment",
         "status": "WARN",
         "message": "A non-blocking condition was detected.",
         "evidence": {"checked_entities": 12}
       }
     ]
   }

Each record is persisted to the report document immediately after the
validator returns and before its status is enforced. Therefore a FAIL record
is retained in the failure report, along with all earlier completed records.
A validator that throws before returning has no result record. Legacy report
data is copied to its declared top-level key when supplied.

The JSONL event stream uses oneflow.execution-stage-event, version 1. For a
validator completion, the event carries the configured stage (or the default
stage), status, timestamp, and message. It is a compact lifecycle stream, not
a duplicate of the structured validation evidence. The JSON report is
authoritative for validator_id, evidence, and compatibility report payloads.
Consumers must not reconstruct structured evidence by parsing event messages.

Compatibility and current limitations
--------------------------------------

The native report retains its existing top-level status and validated fields.
A WARN is non-blocking and is retained in validations, while the current
implementation can still finish with status = "success" and validated = true.
These legacy summary fields therefore mean that the pipeline completed its
blocking checks; they do not mean that every validator returned PASS.

Until a versioned aggregate warning summary is introduced, GUI and automation
consumers that need to distinguish warning-free success from success with
warnings must inspect every entry in validations. Do not reinterpret the
top-level fields or change their meaning in an isolated consumer.

The generic pipeline deliberately does not know OECD/NEA geometry names,
T-junction parameters, or validator-specific evidence schemas. Those belong
to the validator and its configuration. Adding a validator must not require
a domain-specific branch in the generic pipeline.

Verification
------------

Run the focused test target through the repository's normal CMake/CTest
workflow. The contract tests cover accepted PASS/WARN results, blocking FAIL,
unsupported states, missing IDs, and malformed evidence/report objects.
Windows and Linux CI exercise the registered C++ test target.

Related contracts
-----------------

* :doc:`run_result_reporting` — shared run-result status and evidence rules.
* :doc:`mesh_architecture` — mesh data and adapter boundaries.
* :doc:`verification_evidence_lifecycle` — claims, checks, runs, and evidence.


GUI consumption
---------------

The Mesh-to-CFD result tree discovers native reports through the shared run
report's ``artifacts.files`` manifest. It opens only safe relative paths
contained beneath the declared run directory, then accepts the
``oneflow.native-volume-mesh-report`` version 1 schema. Each validator appears
with its stable ID, PASS/WARN/FAIL state, diagnostic message, and expandable
structured Evidence. Multiple native reports and multiple validator records
are supported.

Older shared run reports without native report artifacts remain compatible.
Malformed, unsupported, or path-escaping native report artifacts are shown as
INVALID diagnostics and do not prevent the shared run report, stages, or other
artifacts from being displayed. The GUI is a read-only consumer: the native
JSON report remains authoritative and the GUI does not rerun validation.


Implementation identity and execution method are separate catalog dimensions.
``kind`` is one of ``python``, ``hybrid``, or ``cpp`` and describes the
implementation composition. ``runner`` is either ``script`` or ``native_cli``
and describes how that implementation is launched. A ``hybrid`` implementation
is displayed as ``C++ & Python``; it remains ``hybrid`` in run metadata even
when its entry point is a Python script. A native CLI runner is valid only for
``kind = cpp`` and declares ``command`` rather than ``script``.

When an existing MSH is staged for downstream Mesh-to-CFD validation, its
native report sidecar is staged alongside it. If the Case catalog declares
multiple producer implementations, the caller must still select the intended
implementation explicitly with ``--implementation-id``; supplying an existing
MSH does not remove the Case's implementation-selection contract. The selected
ID is retained in run metadata, while the existing mesh remains the input to
the downstream stages. Both the explicit
``<stem>.report.json`` form used by the OECD/NEA geometry runner and the default
``<mesh>.report.json`` form are preserved. This transfers existing evidence;
it does not rerun the native validator.

The Windows and Linux GUI evidence integration checks use the native C++ OCC-generated STL
and its STL-reimported volume mesh. Its project identity is therefore
``occ_to_stl`` (not ``occ_native``): the mesh contains aggregate ``wall``,
``inflow``, and ``outflow`` Physical Groups, while the checksum-bound region
manifest retains the three named ports as subregions. The ``occ_native`` route
identity is reserved for a mesh generated directly from the OCC geometry and
must retain its explicit per-port Physical Groups. Both platform workflows invoke the same platform-neutral Python integration runner (tools.oneflow_gui.native_mesh_evidence_integration). The runner stages the native report sidecar, executes the downstream Mesh-to-CFD stages, and asserts route identity and GUI discovery of native C++ validator evidence. Platform-specific workflow code is limited to executable discovery and native library environment setup. The initial macOS CI contract separately runs the shared GUI/runtime unit-test subset and builds the native geometry CLI with the platform Clang toolchain. The OneFLOW C++ runtime requires OpenMP C++ support because runtime sources include ``omp.h`` and call OpenMP APIs. CMake links the ``OpenMP::OpenMP_CXX`` imported target to the runtime object target so compiler options, header search paths, and runtime linkage are propagated together. Dependency provisioning is platform-specific: GCC normally supplies OpenMP on Ubuntu, MSVC supplies it on Windows, and the macOS workflow installs Homebrew ``libomp`` for Apple Clang. It does not yet claim full OECD/NEA Mesh-to-CFD integration on macOS; that extension depends on verifying the native Gmsh, CGNS, and OneFLOW runtime dependency chain.

Missing native reports listed in the manifest are displayed as MISSING. If the
native pipeline itself failed before validators ran, the result tree preserves
the pipeline error alongside the NO_VALIDATIONS state rather than hiding the
original failure behind a generic empty-record message.
