OneFLOW Python / Hybrid / C++ Architecture
==============================================

Purpose and status
------------------

This document defines the target architecture for OneFLOW algorithms that
currently have Python implementations, C++ implementations, or mixed
implementations. It establishes three explicit implementation routes:

* **Python**: an independently executable route in which all OneFLOW-owned algorithms in scope are implemented in Python.
* **Hybrid**: a separately registered, frozen implementation baseline for workflows whose intended target is Hybrid. It may be seeded from a historical implementation, but it is independently maintained and is not automatically updated when CPP changes.
* **C++**: the implementation route whose intended target is pure native C++ CORE. Its workspace is `cpp/` from the moment it is created, including while Python CORE stages remain during migration. It evolves independently toward a fully native C++ implementation.

The three routes are an architectural target and migration policy. They do
not imply that every existing workflow already supports all three routes.
Implementation status must be established from code, tests, and execution
evidence for the selected revision.

Hybrid is an independent implementation line, not a moving composition. Where a Hybrid counterpart is part of a Case's declared scope, it has its own ``hybrid/`` workspace and ``(Hybrid)`` display entry. A CPP-target route has its own ``cpp/`` workspace and keeps that location from initial creation, even if its first implementation still delegates some CORE work to Python. Choose the workspace from the intended target, not from the current ``kind``, launcher language, or observed migration progress. The two routes may be seeded from the same historical code when useful, but neither source equivalence nor a particular initial file layout is required. After creation, changes to either route must not flow into the other automatically.

CPP and Hybrid workspaces are independent from the moment they are created. They may have different file names, file inventories, directory structures, runners, dependencies, and source contents; they may also temporarily contain some identical files. No test, audit, or CI job may require either equality or inequality of their source files or file inventories. Validate each route through its own declared target workspace and runner. Compare their externally observable behavior only where a shared algorithm/data contract requires it, using semantic outputs and documented quality tolerances. Correct a frozen Hybrid baseline only for an explicitly identified defect, with the correction and evidence documented; do not update it merely to match CPP.

This policy applies to the complete existing C++ Case inventory, not only the
four OECD/NEA–Vattenfall Circular Duct T-Junction routes. It includes existing
STL cases, 2-D/3-D STL-to-Gmsh cases, pipe bends, T-junctions, ducts, diffusers,
and every other catalogued C++ item. Existing validated behavior remains
protected during the split.

At the current catalog split, route-specific runners and case directories
have separate Hybrid copies. The shared ``OneFLOW_Geometry_CLI`` target and
Python volume-meshing helper are still common runtime dependencies. They must
be snapshotted into Hybrid-specific targets/modules before the C++ route
changes their algorithms; until that isolation is complete, Hybrid is a
separate route baseline but not yet fully runtime-independent.

Core decision
-------------

**One algorithm contract, three implementation routes.**

Python and C++ are two independent implementation tracks for the same
documented algorithm contracts. Hybrid is not a third algorithm
implementation: it is an independently registered baseline that records the
historical workflow at the split point. It may share source files with CPP
initially, but source equivalence and file-layout parity are not required.
After the split, each route evolves independently.

The CPP route keeps its stable Case ID and ``cpp/`` workspace from initial
creation, even while Python-owned steps remain. Catalog ``kind`` identifies
the declared route/GUI category; it is not proof of the languages actually
executed. A CPP-target route may therefore be declared ``kind: cpp`` while
``work_languages`` still lists ``["cpp", "python"]`` and its migration label
shows that native conversion is in progress. When all Python-owned CORE steps
have been replaced, update ``work_languages`` to ``["cpp"]`` and complete the
migration metadata. An existing Hybrid route being converted may temporarily
retain ``kind: hybrid`` with ``target_kind: cpp``; its ``workspace_component``
must still be ``cpp``. Runtime language classification is always verified
from CORE implementation events, not inferred from ``kind`` or directory.

Catalog migration fields make the distinction explicit:

* ``kind`` is the catalogued route category used for route identity and GUI
  presentation. It is not evidence of the languages actually executed.
* ``target_kind`` is an optional migration destination. When present, it
  determines ``workspace_component`` and may satisfy the intended target-route
  inventory, but it does not replace the declared ``kind`` or runtime evidence.
* ``work_languages`` records the declared CORE language inventory for the
  current route implementation. A CPP-target route may list both ``cpp`` and
  ``python`` while migration is in progress; this does not move it into
  ``hybrid/`` or require it to be declared as a Hybrid target.
* A CPP-target route uses ``cpp/`` from its creation. An existing Hybrid route
  being migrated to CPP may temporarily retain ``kind: hybrid`` with
  ``target_kind: cpp``, but its workspace is still ``cpp/``.
* Actual runtime classification is established from CORE START/END event
  records. Directory names, catalog ``kind``, launcher language, and static
  ``work_languages`` declarations are not substitutes for those events.

The C++ migration is complete only when all required OneFLOW-owned CORE stages
have C++ PASS evidence, no Python CORE stages remain, and route acceptance has
passed. A CPP label or directory alone cannot establish completion.

Terminology and route identity
------------------------------

Catalog identity and execution adapters
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Keep implementation identity separate from the mechanism used to launch it.
For catalogued implementations:

* ``id`` is a stable selection/reporting key. Existing identifiers such as
  ``native_cpp_geometry`` are compatibility identifiers, not implementation
  kinds and not directory names. Do not rename them as part of a runner or
  directory cleanup without an explicit migration of saved selections and
  persisted reports.
* ``work_languages`` explicitly lists the languages declared to perform
  substantive OneFLOW-owned algorithms or data/workflow processing in this
  implementation. Third-party tools and libraries (Gmsh, OCC, CGNS, HDF5,
  etc.) are not included. This inventory may be mixed while a CPP-target route
  is being migrated.
* ``kind`` identifies the declared route category and GUI identity; it is not
  derived from ``work_languages`` and is not proof of the language actually
  executed. A CPP-target route remains ``kind: cpp`` while its inventory is
  ``["cpp", "python"]``; a route intended to remain Hybrid is ``kind: hybrid``.
* A Python script that only prepares paths/arguments and starts an independent
  C++ process belongs to the CPP route. A script that performs substantive
  Python CORE work alongside C++ may appear in a Hybrid route, but the actual
  classification of each run must be verified from its CORE event records.
* ``workspace_component`` identifies the on-disk implementation folder and must match the intended target: ``cpp`` for CPP, ``hybrid`` for Hybrid, and ``python`` for Python. When ``target_kind`` is present it determines this component; otherwise use the declared route target. It is not evidence of the language actually executed. A CPP-target route remains in ``cpp/`` even while its current CORE implementation is mixed.
* ``runner`` identifies only the execution adapter. The default
  ``script`` runner uses a declared script; ``native_cli`` invokes a
  prebuilt native command. Neither runner choice determines ``kind``.
  A native CLI may be ``cpp``, or ``hybrid`` if it also performs substantive
  Python work (for example through an embedded Python runtime).
* ``command`` is the command identifier consumed by the ``native_cli``
  runner. It does not create a separate implementation route.
Do not use ``native_cpp_cli`` as an implementation ``kind``. That spelling
combined language and launch mechanism and caused catalog validation,
workspace selection, and command dispatch to treat unlike concepts as one.
Runtime command dispatch branches on ``runner`` while GUI selection and
implementation inventories branch on ``kind`` and stable ``id``.

Do not infer ``kind`` from an implementation ID, historical lineage,
directory name, script extension, or runner. IDs remain stable selection and
reporting keys; the declared kind must reflect the actual Python/C++ work
performed by the complete execution call chain, including imported modules.

"Pure Python" and "pure C++" describe ownership of OneFLOW algorithms and
substantive workflow work, not the implementation language of every dependency
or launch adapter. Using Gmsh, CGNS, HDF5, OCC, or another declared third-party
library does not make a route Hybrid. Likewise, a Python GUI or thin launcher
does not make an otherwise independent C++ implementation Hybrid. Hybrid
requires actual Python and C++ contributions to the route's work.

Architectural layers
--------------------

Keep the following concerns separate:

1. **Algorithm contract** — mathematical meaning, ordered operations,
   tolerances, preconditions, postconditions, failure semantics, and
   algorithm version.
2. **Typed data contract** — language-neutral request/result meaning,
   identifiers, units, coordinate conventions, topology, and serialization.
3. **Implementations** — independent Python and C++ algorithms conforming to
   the contracts.
4. **Workflow composition** — chooses and sequences implementations for a
   route; it does not duplicate geometric or numerical algorithms.
5. **Adapters** — CLI, GUI, Case Catalog, file formats, Gmsh, CGNS, and
   external-process integration.
6. **Verification and evidence** — contract tests, cross-implementation
   comparisons, integration runs, and recorded artifacts.

The dependency direction is:

.. code-block:: text

   Algorithm + Data Contracts
          |                 |
          v                 v
   Python     C++
          |                 |
          +------ Hybrid ---+
                    |
             Workflow / Adapters
                    |
          STL / MSH / CGNS / Reports

This diagram describes ownership, not a requirement that Python and C++
share source code or class hierarchies. The contract is shared; the algorithm
implementations remain independent so that cross-validation is meaningful.

Algorithm contract requirements
--------------------------------

Every algorithm selected for dual-language implementation must document:

* stable algorithm ID and semantic version;
* input fields, units, coordinate frame, defaults, and validation rules;
* preconditions and supported topology/geometry classes;
* ordered algorithm stages where order affects behavior;
* numerical tolerances, comparison operators, and scale dependence;
* deterministic ordering requirements and permitted nondeterminism;
* output fields, identity rules, orientation, and region semantics;
* postconditions and quality invariants;
* failure categories and whether partial output is allowed;
* reference fixtures and measurable acceptance criteria.

A contract is not merely a list of matching function signatures. It must
describe the behavior that callers and downstream algorithms rely on.

Versioning policy
-----------------

Track contract and algorithm versions independently:

.. code-block:: yaml

   algorithm_id: oneflow.t_junction.surface_export
   contract_version: 1
   algorithm_version: 1
   implementations:
     - python
     - hybrid
     - cpp

A contract version changes when the meaning or shape of exchanged data
changes incompatibly. An algorithm version changes when the algorithm's
behavior changes in a way that requires renewed qualification, even if the
request/result schema remains compatible.

Every implementation declares the versions it supports. A change to a
reference algorithm does not silently certify the C++ implementation. C++
changes require requalification against the frozen Hybrid baseline and the
Python reference. Hybrid source, runners, and case assets must not be silently
updated to follow C++; an incompatible shared-contract change requires an
explicit compatibility decision and recorded evidence.

Typed data and process boundaries
---------------------------------

The canonical request/result meaning must be language-neutral. Python
dataclasses/typed models and C++ structs may have different layouts, but must
map to the same fields and semantics.

* Use typed objects inside each language's algorithm layer.
* Use versioned JSON or another documented interchange format at process
  boundaries; do not use untyped dictionaries as the internal algorithm API.
* Keep file paths, GUI state, process handles, Gmsh handles, and serialization
  library types out of geometry algorithm data structures.
* State units, ID base, ID scope, coordinate frame, and orientation
  conventions explicitly.
* Preserve unknown optional metadata only where the contract permits it;
  never silently reinterpret an unknown required field.

Hybrid preserves the executable/process adapters and language handoffs that
exist in the original C++ workflow at the split point. Do not refactor those
adapters as part of the C++ native rewrite; keep them independently runnable
and testable.

During C++ migration, any remaining Python algorithm dependency must be an
explicit, temporary part of the C++ implementation record. The target C++
state must not import, launch, or require OneFLOW Python algorithm modules for
algorithms claimed as native. Do not introduce embedded Python merely to hide
a migration seam. If an in-process language bridge is ever justified by
measured requirements, it must remain an explicit adapter with its own
lifecycle, error, packaging, and test contract. Build-time documentation
generators and optional developer tools are outside that runtime scope.

Three route definitions
-----------------------

Python
~~~~~~

* Runs the Python implementation without calling the C++ implementation of
  the same algorithm.
* Acts as an independently executable reference and research environment.
* Keeps validated behavior available while C++ implementations evolve.
* Uses the same contract fixtures, configuration values, and acceptance
  criteria as the other routes.
* Must not be deleted merely because C++ reaches production readiness.

Hybrid
~~~~~~

* Has a separate ``hybrid/`` workspace and an independently declared runner.
* May be initialized from an existing implementation as a convenience, but no matching file names, file contents, dependency graph, or runner structure are required.
* Is independently selectable, executable, testable, and reportable.
* Remains unchanged when the C++ route is refactored or made fully native.
* Must not be silently redirected to the evolving C++ implementation.
* Keeps its original dependencies and orchestration so it remains a stable
  historical comparison baseline.
* Must not share a mutable algorithm executable or Python algorithm module
  with the evolving C++ route. Before C++ changes a shared dependency, create
  a Hybrid-specific frozen target/module and redirect Hybrid to that snapshot.

C++
~~~

* Uses the ``cpp/`` workspace from initial creation for every CPP-target route, including routes that are not yet pure C++.
* May be bootstrapped from existing code, but is not required to mirror the Hybrid files or runner.
* Evolves independently, replacing Python-owned CORE steps with native C++ implementations one bounded module at a time.
* Must not invoke or require OneFLOW Python algorithm modules for algorithms
  already claimed as native C++.
* Uses the same algorithm contracts, input fixtures, semantic region names,
  and acceptance rules as Hybrid and Python.
* Is promoted toward fully native C++ only after parity evidence is recorded.

Cross-implementation verification
----------------------------------

Use three levels of conformance. Passing one level does not imply passing the
next.

**Level 1 — Contract conformance**

* identical logical input values, defaults, units, and validation rules;
* identical required output fields, identifiers, and semantic labels;
* matching error categories for equivalent invalid inputs.

**Level 2 — Algorithm conformance**

* equivalent mathematical operations and documented stage ordering;
* equivalent clipping, welding, topology, orientation, and classification
  rules where those operations apply;
* matching tolerance semantics, including strict versus inclusive tests;
* no hidden route-specific parameter substitutions.

**Level 3 — Result and quality conformance**

* geometric deviation and conserved-measure comparisons;
* topology and manifold checks;
* surface element count and size/quality distributions;
* region membership, names, areas, and orientation;
* volume mesh validity and quality;
* downstream conversion and CFD smoke evidence where applicable.

Do not require byte-identical output unless the contract explicitly promises
canonical serialization and deterministic ordering. Floating-point operation
order, container iteration, and mesh entity numbering can differ between
languages. In those cases compare semantic identity, geometry within
documented tolerances, topology, and quality metrics. If exact deterministic
output is a requirement for a particular algorithm, state and test it
explicitly.

A comparison report must record the input fixture fingerprint, effective
configuration, contract/algorithm versions, implementation identity, tool
versions, output artifact fingerprints, comparison metrics, and pass/fail
decision.

Migration policy
----------------

The initial route split is repository-wide across the existing C++ Case
inventory; the subsequent native rewrite is incremental and algorithm-based.

For the initial split:

#. Inventory every catalogued C++ Case and every existing ``cpp/`` case
   directory, including items not currently exposed in Mesh-to-CFD Validation.
#. Determine each route's intended target before creating its workspace.
#. Place CPP-target implementations in ``cpp/``, Hybrid-target implementations in ``hybrid/``, and Python references in ``python/`` from the outset, regardless of current CORE-language progress.
#. Register each route with its own stable identity, workspace component, and runner.
#. Where a Hybrid baseline is required, register it separately in ``hybrid/``; do not make it a live copy or a file-parity constraint on CPP.
#. Validate each route against its declared algorithm/data contracts and route-specific acceptance checks; use semantic comparisons where cross-implementation conformance is required.
#. Add inventory checks so a newly added C++ Case cannot silently omit its
   Hybrid counterpart.

For the later C++ native rewrite:

#. Freeze the Hybrid baseline and its regression fixtures; do not edit it as
   part of C++ implementation work.
#. Identify one C++ algorithm module and its callers.
#. Complete the language-neutral algorithm and data contract.
#. Implement or refine that module in C++ without changing Hybrid.
#. Run the same fixtures through Hybrid and C++ and review geometry,
   topology, quality, and failure behavior.
#. Keep Python runnable as an independent reference where it exists.
#. Update the C++ implementation manifest, catalog metadata, documentation,
   and evidence. Hybrid metadata changes only when correcting an explicitly
   identified defect in the frozen baseline, with that correction documented.

Do not translate a large Python module wholesale. Prefer small, meaningful
algorithm boundaries with measurable outputs. A C++ implementation may use
different internal data structures when the contract and behavior remain
equivalent.

A failed behavioral conformance test must not be resolved by weakening a reference baseline, changing only one route's parameters, or silently accepting a lower-quality result. First determine whether the discrepancy is an implementation defect, an underspecified contract, or a legitimate numerical difference. Update the contract only through an explicit reviewed decision. Source-file equality or inequality is never a conformance criterion.

First application: T-Junction
-----------------------------

T-Junction is the first migration target because it already has meaningful
Python and C++ routes, shared STL/region-export responsibilities, and
important known-good regression cases.

The baseline-copy scope includes every existing C++ Case in the repository.
The first native-rewrite target may remain T-Junction, but that does not limit
which existing C++ Cases receive a Hybrid counterpart.

Initial module inventory:

* geometry parameters and effective configuration;
* OCC geometry construction and source STL generation;
* STL loading and surface representation;
* generic planar cutting of a closed STL;
* surface and topology validation;
* region assignment and export;
* Gmsh reconstruction and MSH 4.1 output;
* downstream CGNS/CFD handoff, where included in the selected workflow.

This is an inventory for review, not a claim that every item already has a
matching independent implementation. Record actual implementation ownership
per module before changing it.

The region contract must preserve semantic names independently of the
geometry route. For the current four-port T-Junction validation fixture, the
expected names include ``wall``, ``main_left_inflow``,
``branch_inflow``, and ``main_right_outflow``. The generic cutter itself
must remain source-agnostic and must not assume that every future geometry
has exactly these four regions or exactly two inlets and one outlet.

Regression protection
---------------------

* Keep the known-good OECD/NEA–Vattenfall behavior as an explicit regression
  baseline. Do not infer that a Square Duct fix is safe for OECD/NEA, or vice
  versa.
* Keep Square Duct and Circular Duct validation cases separately identifiable.
* Do not replace a validated Python or C++ route with a new implementation
  before the new route has its own evidence.
* Keep source-tree outputs clean; generated meshes, reports, and temporary
  files belong under the established user output roots.
* Preserve Gmsh MSH 4.1 as the normal output target unless a specific
  compatibility test requires another format.
* Make long-running external-tool tests conditional on an available or
  cached dependency. A missing Gmsh download must not block unrelated
  contract and unit tests.
* Gmsh setup must expose an explicit availability result to CI. A transient
  package-source/network outage produces a visible ``SKIP / NOT RUN`` for
  dependent integration tests while unrelated checks continue. A skipped
  integration test is never reported as a pass.
* A restored Gmsh cache is still subject to the pinned executable-version
  check. Checksum mismatches and invalid binaries are integrity/correctness
  failures, not optional network outages, and must fail visibly.
* The shared cross-platform setup action owns the pinned Gmsh version and
  availability output. Platform-native installation methods may differ:
  Linux/Windows use their verified distribution archives, while macOS may
  use a cached Homebrew bottle first and the pinned official DMG as fallback.
  Installation differences must not alter the mesh-test acceptance contract.

CI and evidence model
---------------------

Use layered CI so that fast checks remain useful even when an external tool
cannot be downloaded:

* **Contract CI** — schema validation, static architecture checks, and
  lightweight Python/C++ unit tests.
* **Cross-validation CI** — same-fixture Python/C++ comparisons for modules
  that have both implementations.
* **Integration CI** — Gmsh, OCC, CGNS, and file conversion tests when
  dependencies are available.
* **Workflow CI** — selected Mesh-to-CFD smoke cases and numerical checks.

Each layer must report SKIP with a reason when a declared optional dependency
is unavailable; a skipped integration test is not a passed integration test.
Keep the distinction visible in summaries.

Architecture guardrails
-----------------------

The following are architecture violations:

* labeling a C++ entry point as C++ while it launches Python to execute
  an algorithm in the declared C++ scope;
* maintaining separate Python and C++ parameter defaults without an explicit
  contract rule;
* changing the frozen Hybrid snapshot as a side effect of C++ refactoring;
* redirecting Hybrid to newly native C++ modules instead of preserving its
  split-point behavior;
* deleting the Python implementation as a shortcut to make the
  C++ route appear complete;
* using different fixtures or quality thresholds to claim parity;
* changing a known-good baseline without recording the reason and new
  evidence;
* claiming full parity from successful file creation or process exit alone.

The following are permitted:

* different internal data structures in Python and C++;
* declared third-party libraries used by both implementations;
* preserving the explicit Python/C++ handoffs in the frozen Hybrid baseline;
* temporarily retaining declared Python dependencies in C++ during migration,
  provided their status is visible and the native-C++ target remains explicit;
* numerical output differences within predeclared geometric and quality
  tolerances;
* Python-based test orchestration that invokes and independently verifies a
  C++ executable.

Completion criteria for the first T-Junction phase
--------------------------------------------------

The architecture sample is established when:

* every original C++ Case has a separate Hybrid counterpart, directory,
  runner/workspace where applicable, and GUI/catalog entry;
* the initial CPP and Hybrid routes preserve the relevant external behavior,
  parameters, commands, inputs, outputs, and acceptance contracts where they
  represent the same workflow; this is behavioral evidence, not a source-file
  or file-inventory equality requirement;
* Python remains independently runnable as a reference where available;
* Hybrid has its own regression checks to protect its baseline; those checks
  do not compare its source files or file inventory with CPP;
* at least one bounded algorithm module has independent Python and C++
  implementations using the same fixtures;
* cross-validation checks contract, algorithm, and result/quality behavior;
* the known-good OECD/NEA and Square/Circular regression cases remain
  independently observable;
* GUI/catalog labels and CI reports distinguish all three route identities;
* documentation states what is implemented, what is transitional, and what
  remains planned.

The first phase does not require converting every T-Junction algorithm to C++.
It establishes a repeatable, evidence-based path for doing so without losing
the working Python reference or destabilizing validated behavior.


Initial T-Junction implementation audit
----------------------------------------

The source audit below records the implementation composition present at the
split point. That starting C++ workflow is copied into Hybrid and retained
there. The audit distinguishes Python orchestration, Python-owned algorithms,
C++ algorithms, and third-party tools so the C++ route can replace its Python
steps incrementally. These implementation details do not reclassify the
frozen Hybrid baseline or rename the evolving C++ route.

The audit below is based on the current ``hexin`` source and catalog. It is a
source-level classification; it is not a claim that every listed route has
been freshly executed in this audit.

**OECD/NEA–Vattenfall:**

.. list-table::
   :header-rows: 1
   :widths: 22 24 34 20

   * - Case route
     - C++-owned work at split point
     - Python-owned work at split point
     - Split-point behavior copied into Hybrid
   * - OCC Native
     - OCC geometry script generation and Gmsh invocation in
       ``geometry/cpp/generate_pipe_tee.cpp``.
     - Python MSH4.1-to-STL extraction/region export (MSH2.2 retained for legacy input) through
       ``geometry/python/generate_pipe_tee.py``; Python direct-OCC
       volume-mesh workflow through ``mesh_occ_volume``.
     - **Mixed C++/Python baseline**
   * - OCC → STL
     - C++ OCC geometry generation.
     - Python extraction, analytic validation, shared region-aware STL
       export, and ``generate_volume_mesh``.
     - **Mixed C++/Python baseline**
   * - Manual STL
     - No independent Manual STL algorithm in this C++ entry: it delegates
       to the same C++ OCC-to-STL runner.
     - Same Python exporter and volume-meshing pipeline as OCC → STL.
     - **Baseline alias retained in Hybrid**
   * - Generic Planar Cut
     - C++ OCC source generation and native three-plane blind-input cutter.
     - Python STL reading/analysis, public export-request handling,
       region-aware STL serialization, and volume meshing.
     - **Mixed C++/Python baseline**

The OECD C++ geometry driver explicitly receives a Python executable and
extractor path. The C++ driver writes the OCC geometry script and invokes
Gmsh, then launches the Python extractor. The shared C++-entry runner also
calls Python volume-meshing functions. This is the split-point behavior copied
into Hybrid; the evolving C++ route replaces those Python-owned steps
independently. The Manual STL C++ entry is explicitly documented as a
temporary OCC-to-STL alias; Hybrid preserves that alias and it must not be
counted as an independent Manual STL implementation.

**Circular Duct:**

.. list-table::
   :header-rows: 1
   :widths: 22 25 33 20

   * - Case route
     - C++-owned work at split point
     - Python-owned work at split point
     - Split-point behavior copied into Hybrid
   * - OCC Native
     - ``RunCircularTeeOccNativeCommand`` in
       ``tools/geometry_cli/CircularTeeGeometryCLI.cpp`` writes the OCC GEO
       model, defines the BooleanUnion and named Physical Groups, invokes the
       external Gmsh executable for 3-D MSH 4.1 generation, and checks that the
       output file is non-empty. No OneFLOW Python geometry or meshing
       algorithm is launched by this CLI command.
     - The Python ``run_cpp_case.py`` adapter invokes the CLI, calls the
       narrow ``route_validation.validate_mesh`` MSH4 acceptance check, and
       writes the route report. This is verification/orchestration, not the
       geometry or volume-meshing algorithm. The validator imports only the
       MSH4 reader and shared operating-mode contract; it does not import the
       broad ``run_routes.py`` module or any Circular route-generation
       algorithm.
     - **C++ algorithm with Python verification adapter; Hybrid preserves it**
   * - OCC → STL
     - C++ OCC source-surface generation.
     - Python source-surface export, public T-junction exporter, and
       region-aware volume meshing.
     - **Mixed C++/Python baseline**
   * - Manual STL
     - Current C++ entry generates the OCC source surface; it does not
       implement an independent analytic Manual STL generator.
     - Python export and shared region-aware volume meshing.
     - **Baseline alias retained in Hybrid**
   * - Generic Planar Cut
     - C++ OCC source-surface generation and native three-plane cutter.
     - Python public exporter and region-aware volume meshing.
     - **Mixed C++/Python baseline**

Circular Duct OCC Native has now been checked through its concrete
implementation. ``RunCircularTeeOccNativeCommand`` writes the OCC BooleanUnion
model and all mode-dependent physical-group declarations in C++, then invokes
Gmsh as a third-party meshing backend to produce the volume MSH4 file. The
Python adapter does not construct geometry, generate the mesh, or call a
Python volume-meshing algorithm; its MSH inspection and acceptance checks are
verification work, which may remain Python-orchestrated for a C++ algorithm
route.

The dependency-hygiene cleanup is complete. The side-effect-free MSH4
acceptance check now lives in
``circular_duct/automatic_tetrahedra/route_validation.py``. Both the
OCC Native adapter and the C++-entry STL route adapter import this narrow
module instead of importing ``run_routes.py``. The validator owns the exact
mode-specific Physical Group checks, non-empty group checks, and TRI_3 /
TETRA_4 element checks. Its focused unit tests cover all operating modes and
all three STL route identities without requiring Gmsh or a native executable.

OCC Native therefore remains a **C++ algorithm route**. Python performs
verification and report orchestration only; it does not execute the C++
geometry or volume-meshing algorithms. The route's independent C++ identity
still requires its normal integration evidence and does not follow merely
from successful adapter tests.

The C++ route acceptance evidence remains distinct from its algorithm
identity: a successful CLI process and non-empty MSH4 are not sufficient by
themselves. The Python acceptance check must continue to verify the exact
mode-specific Physical Groups, non-empty boundary groups, TRI_3 boundary
elements, and TETRA_4 volume elements. This check is verification evidence,
not a replacement for a future C++ algorithm-conformance test.

**Shared algorithm boundary now visible:**

* The public request/response adapter is
  ``grid/stl_to_gmsh/pipe_tee_surface_export_contract.py``.
* Region-aware STL serialization is delegated to
  ``grid/stl_to_gmsh/pipe_tee_surface_regions.py``.
* OECD/NEA Python extraction is in
  ``grid/stl_to_gmsh/3d/pipe_tee/oecd_nea_vattenfall/geometry/python/generate_pipe_tee.py``.
* Circular route composition is in
  ``grid/stl_to_gmsh/3d/pipe_tee/circular_duct/automatic_tetrahedra/run_cpp_route.py``.
* The OECD generic cutter runner composes the native cutter with Python
  validation, export, and volume meshing in
  ``.../oecd_nea_vattenfall/automatic_tetrahedra/generic_planar_cut/run_cpp_case.py``.

The first suitable shared replacement boundary for the C++ native rewrite is
the **T-Junction public surface exporter**, not a wholesale rewrite of each
route runner. Its request contract and region serialization should remain
stable while a C++ implementation is added and tested against both the frozen
Hybrid baseline and Python reference. This gives OCC → STL, Manual STL aliases,
and Generic Planar Cut a common migration seam without changing the validated
geometry construction and cutter algorithms prematurely.

The route identity split is now registered in the catalog and GUI. The next
source-audit task is to verify the Circular OCC Native CLI's complete
algorithm scope and then migrate one bounded C++ algorithm at a time. Preserve
all original C++ IDs, names, directories, and runners; do not redirect Hybrid
to the evolving C++ implementation.


Naming and compatibility decision
---------------------------------

The public route names are exactly **Python**, **Hybrid**, and **C++**. The
short stable route identifiers are ``python``, ``hybrid``, and ``cpp``.
The Python implementation also serves as the independent reference for
cross-validation; this role is not part of the GUI route name. Likewise,
"Native" is not part of the C++ route name. C++ identifies the evolving route;
its native-completion status must be reported separately until every declared
OneFLOW algorithm in scope is implemented without Python execution.

Existing Case IDs, implementation IDs, runner paths, output directories,
and historical result locations are compatibility-sensitive identifiers.
The original C++ identifiers remain unchanged; the Hybrid counterparts are
additional entries with isolated ``hybrid/`` paths. Existing C++-entry-point
workflows that invoke OneFLOW Python algorithms are transitional C++
implementations at the split point. Their current mixed behavior is preserved
by the separate Hybrid baseline; the C++ route then replaces those Python-owned
steps independently.

Circular Duct consumer inventory (source-level; original C++ identifiers preserved)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The following consumers were confirmed for the four Circular Duct Case IDs:

* ``grid/case_catalog.json`` declares the Case IDs, directories, runner
  scripts, implementation IDs, runtime arguments, required physical groups,
  and geometry provenance.
* ``tools/oneflow_gui/mesh_validation.py`` resolves the selected catalog
  implementation and launches its Python workflow adapter. Its current
  execution metadata intentionally retains the adapter as the process entry.
* ``tools/oneflow_gui/mesh_project.py`` maps generated geometry manifests and
  ``geometry_source`` values to the existing Circular Duct Case IDs.
* ``tools/oneflow_gui/mesh_generation_dialog.py`` maps the GUI geometry/source
  selection to those same Case IDs and displays the selected route.
* ``tools/verification/geometry_legacy_allowlist.json`` retains the Circular
  Duct Case IDs as legacy compatibility entries.
* ``tools/oneflow_gui/test_mesh_validation.py`` asserts the Circular Duct
  family membership, geometry variant, route grouping, implementation
  metadata, and physical-group contracts.
* ``tools/oneflow_gui/test_mesh_generation_dialog.py`` asserts GUI selection,
  Case ID resolution, parameters, and command construction.
* ``grid/stl_to_gmsh/3d/pipe_tee/circular_duct/automatic_tetrahedra/`` contains
  the route adapters and shared route runners. Their reports retain fields
  such as ``route`` and ``implementation``; these are evidence metadata and
  must not be silently rewritten as part of a GUI naming change.
* GitHub Actions workflow steps and generated ``.oneflow`` project/workspace
  records may also retain Case IDs, implementation IDs, runner paths, and
  output locations. The source search is not sufficient to prove that every
  user-created or historical saved workspace has been inventoried.

Compatibility decision: preserve every existing C++ Case ID, implementation
ID, title, ``cpp/`` directory, runner path, output filename, and report field.
Add a separate Hybrid counterpart for every original C++ item, with its own
``hybrid/`` directory/workspace and ``(Hybrid)`` GUI identity. Route-based
Cases use a distinct ``hybrid`` implementation entry; standalone catalogued
C++ cases use a separate Hybrid Case entry. In particular,
``native_cpp_geometry`` remains a legacy C++ implementation selector where
it already exists; it is not renamed. Never infer or overwrite a saved
workspace's original C++ selection.

Do not relabel a workflow as C++ until every OneFLOW-owned algorithm in its
declared scope has an independent C++ implementation and passes the required
cross-validation and integration evidence.

For the initial T-Junction migration, this naming correction is deliberately
low-risk: clarify the architecture and audit implementation ownership first;
do not change execution behavior, Case IDs, parameters, output paths, or
validated baselines as part of the naming change.
