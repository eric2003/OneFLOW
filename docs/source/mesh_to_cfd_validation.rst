Mesh-to-CFD Validation
======================

Mesh-to-CFD Validation is available from the Workbench home screen, the Mesh
Generation hub, and the OneFLOW Tests dialog. It is separate from **Run
Development Cases**, which continues to execute individual preconfigured
Cases. The STL-to-Gmsh project page also opens this workbench for its current
MSH file; this project-scoped route does not regenerate the mesh.

The initial conversion route is:

.. code-block:: text

   selected STL-to-Gmsh Case -> Gmsh MSH -> Gmsh-to-CGNS Case
       -> CGNS-to-OneFLOW Case -> selected CFD template

The mesh producer can be a Python, Hybrid, or C++ implementation. The
original C++ route and its Hybrid counterpart are separate, independently
selectable implementations with isolated workspaces. Both publish the same
Case-specific MSH artifact contract. Native Cases declare the artifact path
in ``script/grid.txt``; Python Cases declare the mesh filename in
``expected.json``. The selected implementation is declared in the Case
Catalog, while the downstream conversion and validation graph is shared.

For the four OECD/NEA–Vattenfall C++ producer routes, the native C++ volume
mesher also writes a sidecar validation report. The shared workflow consumes
that report for MSH structure, tetrahedral topology, Physical Group, and
Boolean-union containment evidence; it does not parse the same MSH again with
the Python reader. Python and Hybrid routes continue to use the existing
Python MSH inspection path.

The four OECD/NEA–Vattenfall C++ choices are dispatched directly through
benchmark-specific commands in the shared ``OneFLOW_Geometry_CLI`` executable:
``oecd-nea-vattenfall-occ-native-case``,
``oecd-nea-vattenfall-occ-to-stl-case``,
``oecd-nea-vattenfall-manual-stl-alias-case``, and
``oecd-nea-vattenfall-generic-planar-cut-case``. These commands read the
benchmark geometry parameters from ``benchmark.json`` and orchestrate the
native C++ geometry producer, STL cutter where applicable, and native volume
mesher in one process. The GUI does not invoke a Python runner or compile a
case-specific executable for these C++ choices. Python and Hybrid selections
retain their existing runner paths and behavior. The Manual STL choice remains
an explicitly temporary alias of OCC-to-STL, not an independent Manual STL
algorithm.
Mesh Case labels use the full geometry, construction route, and volume-mesh
method (for example, ``90-Degree Pipe Bend OCC Native with Automatic TETRA_4
Volume Mesh``). When a Case has multiple producers, the GUI lists Python,
Hybrid, and C++ as separate implementation groups. Original C++ names and
``cpp/`` directories remain unchanged. Standalone catalogued C++ cases also
receive a separate ``(Hybrid)`` Case with its own ``hybrid/`` directory.

The first CFD consumer is the existing ``test/cfd/plateuns2dslau2`` Laminar
Flat Plate Case. Each source Case is copied into a unique directory under
``~/.oneflow/mesh-validation`` (or the equivalent user-home directory on
Windows). Runtime parameter changes are applied only to those copies. Every
producer and consumer process runs with its own staged Case directory as its
working directory. Users do not edit workflow JSON or manually copy
intermediate files.

The default solver smoke test advances two steps. A square mesh with the
flat-plate template tests conversion, native-grid ingestion, initialization,
and short time advancement; it is not a physical flat-plate validation.
Each stage writes a log, and the run writes ``mesh-validation-report.json``.
Additional CFD templates, including a turbulent flat plate, can be registered
as this mode evolves.

The 6:1 prolate spheroid is registered as a native C++ Development Case and
an independent Python reference Case. Both appear in the same 3-D Mesh-to-CFD
selection tree. Its wall-only Physical Group makes this a conversion and
runtime smoke test, not an external-flow accuracy benchmark.


CI validation policy
--------------------

The Windows per-commit CI keeps one representative generic curved-shell
STL-to-Gmsh-to-CGNS-to-OneFLOW-to-CFD chain as an end-to-end sentinel. This
checks the shared artifact handoff without repeating the same conversion and
solver work for every geometry variant.

The extended geometry matrix (including the OECD/NEA T-junction, OCC-to-STL
re-import, square-duct variants and alternate STL sources) is retained as an
opt-in validation path. Start the Windows workflow manually and enable
``run_extended_mesh_validation`` to execute it. The input defaults to false,
so normal pushes and pull requests run only the representative handoff case.
The extended matrix is intended for changes to mesh reconstruction, region
preservation, geometry generation or T-junction workflows, and for targeted
investigation; it is not repeated on every commit.

This split is intentional: conversion unit tests cover parser and mapping
contracts on every commit; one generic end-to-end sentinel covers the shared
handoff; geometry-specific full chains run when the affected geometry or
meshing route needs them. A passing two-step CFD smoke remains a software
pipeline check, not a physical-accuracy claim.

Generic imported 3-D STL projects
---------------------------------

A mesh project imported from an arbitrary STL uses the geometry-neutral
``stl_to_gmsh_generic_3d_mesh_handoff`` validation profile internally. It is
not a standalone selector option; the opened project supplies its MSH path
explicitly. After MSH4 inspection,
Gmsh-to-CGNS conversion and CGNS-to-OneFLOW native-grid ingestion, it continues
into ``oneflow_cfd_solve``. The existing ``laminar_flat_plate`` CFD control
Case is reused as the generic solver smoke setup, with ``dimension`` overridden
to ``3`` in the isolated runtime Case. When the project carries a
checksum-verified ``region_manifest.json``, its named regions become required
MSH Physical Groups for that run.

The generated 90-degree pipe-bend Case shares the geometry-neutral
region-aware converter and declares the complete Mesh-to-CFD smoke lifecycle.
The lifecycle contract, rather than a geometry-specific workflow branch,
selects the stages to execute. Geometry and mesh-quality diagnostics are
advisory; they do not gate CGNS conversion, OneFLOW ingestion, or CFD smoke.
Physical CFD validation remains a separate future milestone.

90-degree pipe bend
-------------------

The parameterized 90-degree pipe bend is registered as a generated
Python-reference Case in the 3-D **Mesh-to-CFD Validation** tree. The producer
runs the parameterized geometry generator and the shared region-aware Gmsh
volume mesher, then copies the resulting MSH into an isolated validation run.
Its lifecycle contract covers geometry, named surface regions, tetrahedral
volume meshing, Gmsh-to-CGNS conversion, CGNS-to-OneFLOW ingestion, and a
bounded native CFD smoke run. The four required MSH Physical Groups are
dimension-2 ``wall``, ``inflow`` and ``outflow``, plus dimension-3
``fluid_domain``.

The workflow verifies software geometry/mesh/format handoff and solver
execution only. The CFD stage is a short smoke test, not a physical validation
of pressure loss, secondary-flow accuracy, or mesh independence. Mesh-quality
and geometry-domain diagnostics are advisory: warnings are recorded for
engineering review but do not prevent CGNS conversion, OneFLOW ingestion, or
the CFD smoke stage. Actual tool failures and missing required artifacts still
fail their dependent stages.

When a generated mesh project is opened directly, the project-scoped
**Mesh-to-CFD Validation...** action validates that exact project. Its workflow
scope remains governed by the selected Case lifecycle contract.

3-D variable-section circular pipe
----------------------------------

The **Straight Circular Diffuser** is registered as four independent 3-D
Mesh-to-CFD Validation Cases. Its analytic profile is aligned with the X axis:
the inlet diameter is 1.0 m, the outlet diameter is 2.0 m, the inlet and
outlet straight sections are each 2.0 m long, and the 4.0 m expansion uses a
cosine radius law with zero slope at both ends.

The four selectable geometry/meshing routes are:

* **OCC Native**: construct the fluid solid with OpenCASCADE
  ``ThruSections`` and mesh its volume directly.
* **OCC → STL**: construct the same OCC solid, export its named boundary
  patches to STL, then generate the volume mesh from that surface.
* **Manual STL**: independently sweep the analytic cosine profile into a
  closed triangulated shell without using OCC, then use the shared STL volume
  mesher.
* **Generic Planar Cut**: cut the independent closed Manual STL with two
  transverse planes using the geometry-neutral planar cutter, then generate
  the volume mesh from the resulting closed shell and named regions.

Each route is a separate selectable Case and writes to its own validation
workspace. All four require dimension-2 ``wall``, ``inflow`` and
``outflow`` Physical Groups and dimension-3 ``fluid_domain``. Each
Case declares the ``cfd_smoke`` lifecycle and therefore uses the same
Gmsh-to-CGNS, CGNS-to-OneFLOW and native solver smoke stages as the S-bend.
The default solver run is bounded to two steps; this confirms software
handoff and execution, not diffuser flow accuracy or mesh independence.

The geometry's debug/smoke mesh is intentionally coarse. It is used to check
closed-domain topology, non-empty and correctly named boundary groups,
tetrahedral volume meshing, format conversion and solver startup. It is not a
production mesh-density recommendation. The four routes remain separate
evidence so a successful route cannot mask a failure in another.



3-D Y-junction internal flow
----------------------------

The Crawford (2005) 60-degree circular Y-junction is registered in the 3-D
**Mesh-to-CFD Validation** selector as **Y-Junction — Crawford (2005), 60°
Circular (Dividing + Combining)**. The current selectable producer is the
verified Python OpenCASCADE native route. One GUI run generates both the
dividing and combining configurations while retaining the three geometric
port identities as separate dimension-2 Physical Groups: ``leg_1``,
``leg_2`` and ``leg_3``. The dimension-3 fluid volume is registered as
``fluid_domain``.

The Y-junction is a distinct benchmark geometry family
(``pipe_y_junction``), not a T-junction variant. Its GUI entry, geometry
asset identity and implementation selection are catalog-driven. The other
Y-junction construction routes remain unselectable until their implementations
are independently verified; registering this entry does not imply parity
across Python, Hybrid and C++.

The selected mesh continues through the shared Gmsh-to-CGNS,
CGNS-to-OneFLOW and bounded Laminar Flat Plate CFD smoke stages. This confirms
the software handoff and solver execution only; it is not a validation of
Y-junction flow accuracy or mesh independence.


3-D T-junction internal flow
-----------------------------

The OECD/NEA-Vattenfall T-junction is available in Mesh-to-CFD Validation
with three explicit port-assignment modes. **Main-left and branch inlets ->
main-right outlet** assigns the left main-pipe end and vertical branch as inlets,
with the right main-pipe end as outlet. **Two main-pipe inlets -> branch
outlet** assigns both ends of the straight pipe as separate inlet Physical
Groups. **Branch inlet -> two main-pipe outlets** reverses those roles.

The selected mode is passed to the mesh producer, and the MSH validation
requires the corresponding mode-specific Physical Groups before conversion.
The left and right main-pipe ports are deliberately kept as separate groups;
they are not merged just because they currently share the same boundary type.
This preserves the ability to specify independent flow rates, temperatures or
other boundary-state data in a future boundary-condition contract.

Each operating mode has its own validation output directory under
``~/.oneflow/mesh-validation/pipe_tee/``. The canonical hierarchy is
``<geometry_variant>/<geometry_source>/<volume_mesh_method>/<operating_mode>/``;
for example, ``circular_duct/occ_native/automatic_tetrahedra/main_left_branch_inlets/``.
The Case ID remains report metadata and does not create another directory
level. Both the circular-comparison and OECD/NEA–Vattenfall geometry variants
now expose four parallel routes: ``occ_native``, ``occ_to_stl``,
``manual_stl`` and ``generic_planar_cut``. Each has an independently
isolated workspace. OCC-to-STL and Generic Planar Cut use the shared
region-aware ``reparametrize`` policy. For the circular-duct comparison,
Manual STL is currently a temporary OCC-to-STL alias: it uses the same OCC
surface export and shared region-aware volume mesher. The independent analytic
Manual STL generator is deferred for this unequal-radius circular T-junction.
Generic Planar Cut uses the same OCC source surface as a blind STL input and
cuts the three exact terminal planes, retaining the three named port subregions.
Changing either the route or port assignment therefore cannot silently reuse
or overwrite another run's generated mesh and CFD evidence.

The GUI distinguishes three implementation branches for the OECD/NEA
circular-duct routes: **Python**, **Hybrid**, and **C++**. Python remains the
independent Python reference. Hybrid preserves the historical mixed workflow
under its separate ``hybrid/`` runner and workspace; it is not automatically
updated when C++ changes. The C++ choices are now native CLI implementations:
the catalog declares ``runner: native_cli`` and a command identifier, and the
GUI invokes the prebuilt ``OneFLOW_Geometry_CLI`` directly. It does not invoke
a per-case Python runner or compile a case-specific executable.

The four OECD/NEA C++ commands are
``oecd-nea-vattenfall-occ-native-case``,
``oecd-nea-vattenfall-occ-to-stl-case``,
``oecd-nea-vattenfall-manual-stl-alias-case``, and
``oecd-nea-vattenfall-generic-planar-cut-case``. The native CLI owns source
geometry generation, the Generic Planar Cut operation where selected, region
manifest production, and Gmsh volume meshing. The shared Mesh-to-CFD workflow
then validates and consumes the generated MSH before the existing
Gmsh-to-CGNS, CGNS-to-OneFLOW, and bounded CFD smoke stages. Python and Hybrid
selections retain their existing runner paths and behavior.

The OECD/NEA Manual STL entry is explicitly a temporary alias of OCC-to-STL;
it reuses that validated native C++ producer and is not an independent
analytic Manual STL algorithm. This preserves the selected GUI route while
avoiding a false claim that a separate Manual STL algorithm has been completed.
The four C++ choices, their Python references, and their frozen Hybrid
counterparts remain separately selectable and separately evidenced.

The square-duct T-junction now exposes the same four-way comparison in
Mesh-to-CFD Validation: ``occ_native``, ``occ_to_stl``, ``manual_stl``
and ``generic_planar_cut``. Its Generic Planar Cut Python route starts from
the coarse OCC source STL but treats that STL as blind input during cutting.
It applies the three exact terminal planes without extending the geometry,
reuses the complete coplanar source caps, and rebuilds the named
``wall``, ``inflow`` and ``outflow`` regions. The source-surface and
volume-mesh targets both remain 0.75 m. Its cut tolerance is derived from the
source bounds, edge-length distribution, local triangle altitudes and
binary-STL float32 precision, then checked against the smallest protected
feature. The route is intended for topology and workflow smoke validation, not
mesh-quality or physical-accuracy acceptance.

The circular-duct **Manual STL** route is currently a temporary alias of
OCC → STL. It uses the same OCC source surface, public T-junction exporter,
checksum-bound wall/inflow/outflow regions and named port subregions, followed
by the shared region-aware ``reparametrize`` volume mesher. It does not run
the deferred independent analytic Manual STL generator or the former
wall-only parametrizable-patch remeshing experiment.

The four circular-duct routes therefore have these distinct pipelines:

* **OCC Native** constructs and meshes the Boolean-unioned OCC fluid volume
  directly; there is no STL surface-remeshing stage.
* **OCC → STL** constructs the OCC fluid volume, discretizes and exports its
  named surface patches through the public T-junction exporter, then uses the
  shared region-aware STL volume-meshing pipeline.
* **Manual STL** currently follows the same OCC → STL pipeline as a temporary
  alias. The independent analytic STL generator remains deferred.
* **Generic Planar Cut** starts from the same OCC-exported closed STL, treats
  it as blind input, and cuts the three exact terminal planes while reusing
  complete coplanar source caps.

Generic Planar Cut is the fourth, geometry-neutral route: it exports an OCC
source shell to STL, then applies the shared three-plane cutter without using
analytic cylinder metadata. For the circular-duct comparison geometry, the
source is the same OCC-to-STL shell with its original terminal caps; the cutter
uses the exact terminal planes and reuses the complete coplanar caps without
extending the source geometry. For the OECD/NEA–Vattenfall variant, the source
uses the benchmark's 140 mm and 100 mm bore diameters and
1.220 m / 1.220 m / 0.693 m terminal locations. Its case-specific terminal
planes and tolerances remain defined by that benchmark's cut contract. The
OECD route's default mesh size is deliberately coarse at 0.030 m, and its
output is validated through the same region-aware STL-to-volume-mesh contract.

The Manual STL route uses a 1.5 mm source-wall maximum edge length and a
0.75 mm target edge length for the dedicated wall reparametrization. Its
tetrahedral volume-mesh size follows the selected Case mesh-size control and
is capped at 3 mm, matching the canonical OCC Case scale. These are
deliberately recorded as separate surface and volume controls: the same
physical geometry and port assignment do not imply identical surface
discretization strategies. All
four circular-duct routes retain the same operating-mode choices, named port identities,
Physical Group contract, and downstream CFD smoke lifecycle.

The current solver stage remains a short smoke test. Successful generation,
CGNS conversion, OneFLOW ingestion or a few solver steps do not establish
T-junction flow accuracy or reproduce the experimental benchmark.


3-D internal-flow cylinder
--------------------------

Previously generated MSH files are not selectable as standalone
**Existing Gmsh Mesh** entries in the Mesh-to-CFD selector. To validate an
existing mesh, open its mesh project and invoke the project-scoped
**Mesh-to-CFD Validation...** action. The GUI passes that project's exact MSH
path explicitly, copies it into the isolated ``validation/`` workspace, and
runs the MSH4 inspection,
Gmsh-to-CGNS conversion, and CGNS-to-OneFLOW ingestion stages. It does not
rerun STL/Gmsh generation or modify the source project mesh.

Its MSH check requires the two-dimensional Physical Surfaces ``wall``,
``inflow`` and ``outflow``, plus the three-dimensional Physical Volume
``fluid_domain``. Missing groups or groups declared with the wrong dimension
fail the mesh-generation stage before conversion. The validation then runs
the same four-stage graph used by other 3-D mesh Cases, including
``oneflow_cfd_solve``. The existing laminar flat-plate solver controls are
reused, but the runtime ``dimension.txt`` is overridden to ``3``; the native
grid and boundary-region map are passed into the solver stage in the
project-local validation workspace. This is deliberately a short solver
smoke test, not a claim that the flat-plate physical model represents a
validated internal-flow experiment. Mesh quality and physical accuracy remain
``NOT_CHECKED``. The per-commit Windows CI workflow exercises one generic curved two-loop
STL through the complete CFD smoke stage and keeps all run data under the
runner temporary directory. The larger T-junction and alternate-geometry
matrix is available through the Windows workflow's manual
``run_extended_mesh_validation`` input; it is not repeated on every push or
pull request.

Boundary type mapping
---------------------

The Gmsh-to-CGNS adapter maps common Physical Group name aliases to CGNS
``BCType_t`` values. Matching is case-insensitive and ignores punctuation;
the original Physical Group name is retained as the boundary patch name.

.. list-table::
   :header-rows: 1

   * - Gmsh Physical Group name
     - CGNS ``BCType_t``
     - OneFLOW boundary category
   * - ``Inlet``, ``Inflow``, ``VelocityInlet``, ``MassFlowInlet``, ``PressureInlet``,
     ``MainInflow``, ``BranchInflow``, ``MainInlet``, ``BranchInlet``
     - ``BCInflow``
     - ``BC::INFLOW``
   * - ``Outlet``, ``Outflow``, ``PressureOutlet``
     - ``BCOutflow``
     - ``BC::OUTFLOW``
   * - ``Wall``, ``LowerWall``, ``UpperWall``, ``BodyWall``
     - ``BCWall``
     - ``BC::SOLID_SURFACE``
   * - ``NoSlipWall``, ``ViscousWall``
     - ``BCWallViscous``
     - ``BC::SOLID_SURFACE``
   * - ``SlipWall``, ``InviscidWall``
     - ``BCWallInviscid``
     - ``BC::SOLID_SURFACE``
   * - ``Symmetry``, ``SymmetryPlane``
     - ``BCSymmetryPlane``
     - ``BC::SYMMETRY``
   * - ``Farfield``, ``Freestream``
     - ``BCFarfield``
     - ``BC::FARFIELD``
   * - unrecognized names
     - ``BCTypeUserDefined``
     - ``BC::GENERIC_2`` (existing fallback)

This mapping is deliberately a boundary-type mapping, not a complete
physical boundary-state definition. ``BCInflow`` does not specify velocity,
mass flow, temperature or turbulence quantities. ``BCOutflow`` does not
specify a target pressure. Mapping ``NoSlipWall`` to the broad OneFLOW
``SOLID_SURFACE`` category does not prove that a particular viscous wall
treatment is configured. The original name and CGNS type are retained for
diagnostics and later richer contracts.

Periodic connectivity is not inferred from a name such as ``Periodic``:
CGNS periodic interfaces are represented through zone connectivity metadata,
not as a ``BCType_t`` member in the enum. Neumann, Dirichlet, degenerate
and other CGNS types remain unmapped until their OneFLOW semantics and
numerical treatment are explicitly defined.

The Mesh-to-CFD dialog displays this common mapping as a quick reference.
It is not a compatibility approval: physical problem type, required boundary
state data and solver support must still be checked before a CFD template runs.


Run-result reporting
--------------------

Every Mesh-to-CFD run writes mesh-validation-report.json using the shared
oneflow.run-report version 1 envelope. The top-level status and exit_code
give the overall verdict; stages separates mesh generation, Gmsh-to-CGNS
conversion, CGNS-to-OneFLOW ingestion and the CFD smoke run. Blocked stages
are NOT_RUN, while mesh quality and physical CFD accuracy are NOT_CHECKED
until explicit acceptance criteria exist. The report also retains the
workflow's selected Case, input mode, run directory, per-stage messages
and compatibility metadata.

The command prints a short SUCCESS/FAILED summary with stage states, mesh
counts, output locations and the report path. A successful short solver
smoke run is not a physical-accuracy validation.


The dialog also presents a compact per-Case result tree: one row for each
workflow stage, its status, and its short diagnostic message. The full
terminal log remains available separately from that summary.

Geometry lineage
----------------

Each run report includes a ``geometry_lineage`` record. When a companion
``.geometry.json`` is present, its asset ID, definition hash and generator
metadata are accepted only if the manifest schema is recognized and its STL
SHA-256 matches the actual source bytes. The report records the source STL
checksum and the derived MSH checksum, with the MSH linked to the source
representation. When produced, the CGNS conversion and OneFLOW native-grid
artifacts are also recorded with their own checksums and parent links. A
missing or mismatched manifest is not silently trusted.

Historical cube STL Cases currently have no verified original source or
generator record. Their Case Catalog entries explicitly declare provenance
``unknown``; the validation result still records the actual checked-in STL
path and checksum and the produced MSH path and checksum. A checksum proves
which bytes were used, not who authored the geometry or which tool originally
created it. The GUI shows these lineage rows alongside the workflow stages.

Persistent geometry lineage sidecars
-------------------------------------

Each generated CGNS volume mesh is accompanied by
``<mesh.cgns>.geometry-lineage.json``. It records the geometry provenance,
verified source STL (when available), derived Gmsh MSH, and a SHA-256 checksum
of the CGNS file itself. The following CGNS-to-OneFLOW stage verifies that
checksum before consuming the record and writes the inherited lineage beside
the native grid as ``<mesh.oneflow.grid>.geometry-lineage.json``. The native
grid sidecar links back to the CGNS filename and checksum.

These JSON files are companion metadata; they do not modify the CGNS or
native-grid binary formats. A missing, malformed, or checksum-mismatched
upstream record causes the lineage handoff stage to fail rather than silently
claiming an unverified chain. The geometry source may still be explicitly
``unknown``; persistence does not manufacture historical provenance.

Artifact inventory and report recovery
---------------------------------------

The run report also contains ``artifacts.files``, a deterministic inventory of
files that actually existed when the report was finalized. Each entry stores a
run-relative POSIX path, stage, display name, category, byte size and SHA-256 digest.
The report itself is excluded from this list to avoid a self-referential
checksum. Temporary atomic-write files and symlinks are not followed.

The inventory categories are Geometry, Volume Mesh, CFD Results, Reports,
Logs and Other. The GUI groups the entries by category and checks whether each
recorded file is present when the report is opened. A missing file remains
visible as Missing; the UI does not silently discard it. Paths are relative to
the report directory, so moving the complete run directory preserves the
artifact links. The console-log reference is also run-relative when the log
is stored inside the run directory. When a report is reopened, the GUI
re-bases its run directory on the report's current location, so moving the
complete run directory does not leave stale absolute paths in the result view.
The worker refreshes the inventory after writing the durable console log,
ensuring that the final report includes that log as well.

Reports created before ``artifacts.files`` was introduced remain readable:
their existing artifact fields and geometry lineage continue to be displayed.
The raw JSON report remains available for complete machine-readable evidence.


Recovering a run when its JSON report is missing
-------------------------------------------------

Each run now writes a small ``mesh-validation-run.json`` metadata record
before executing its stages. It preserves the Case ID, implementation, input
mode, CFD template, step limit, source paths, run ID, start time and planned
stage directories. This makes interrupted runs identifiable even when no
final report was written.

Use **Recover Folder...** and select the run directory when
``mesh-validation-report.json`` is missing or unreadable. Recovery reads
the per-stage ``results/mesh-validation.log`` records, the optional
``stl_to_gmsh/results/mesh-validation.json`` evidence, the durable
``mesh-validation-console.log``, and checksum-bound geometry lineage
sidecars. For older runs whose stage logs predate terminal-status recording,
the durable console log is used as a fallback source for the exact
``[stage] succeeded/failed/cancelled`` records.

A stage is marked PASS, FAIL or NOT RUN only when its own log contains the
terminal status line written by the stage runner. A mesh file, CGNS file, CFD
result or partial log alone never proves that its producing stage completed
successfully; such stages remain NOT CHECKED. Verified geometry sidecars are
accepted only when their artifact checksum still matches.

The recovered view is explicitly labelled RECOVERED. It does not invent the
original overall exit code, run completion time, missing stage outcomes, or
physical-accuracy verdict. The reconstructed report is an in-memory evidence
view; recovery does not overwrite or recreate the missing original report.


Run history and retention
-------------------------

Each new validation execution is stored in its own timestamped run directory below the Case validation workspace. Starting a new run no longer deletes previous reports, logs, meshes or solver outputs. The **Run History** tab lists completed reports and interrupted runs with readable run metadata; double-clicking an entry opens the recorded report or reconstructs an evidence-only view from its durable stage logs.

The history list is a filesystem view, not a second source of truth. It is rebuilt by scanning run directories, so deleting or corrupting an optional index cannot orphan a run. A completed report determines its recorded status; a directory with metadata or stage logs but no readable report is labelled ``RECOVERABLE`` until opened and reconstructed. Older runs stored directly in the validation workspace remain discoverable. Run directories are retained until the user explicitly removes them outside the application; automatic cleanup is intentionally not performed.


Python, Hybrid and C++ producer trees
---------------------------------------

The Mesh-to-CFD Validation Case tree groups geometry producers into three
implementation branches: **Python**, **Hybrid**, and **C++**. Each leaf is one
registered Case and one implementation. The four OECD/NEA–Vattenfall circular
duct routes appear in all three branches. Python remains the independent
reference implementation; Hybrid preserves the historical mixed workflow;
C++ uses the native ``OneFLOW_Geometry_CLI`` commands declared by each
catalog entry. The C++ choices do not require per-case Python runner scripts.
Their catalog entries and validation workspaces are separate, so selecting
or running one does not overwrite another implementation's evidence.

The **Python only**, **Hybrid only**, and **C++ only** shortcuts select exactly
the corresponding branch. **All implementations** selects all available
branches. Existing MSH files are not selector entries; open a mesh
project to invoke its project-scoped validation action with the exact MSH path.
All three producer branches continue to use the shared downstream MSH4 inspection,
Gmsh-to-CGNS conversion, CGNS-to-OneFLOW ingestion, and bounded CFD smoke
stages.

For the four OECD/NEA routes, the Hybrid runner remains the frozen historical
baseline while the C++ branch has migrated to native CLI dispatch. The Manual
STL C++ choice is still a documented OCC-to-STL alias, not a distinct
algorithm. Python and Hybrid execution paths are unchanged by this migration.
The Case tree uses concise names without redundant category prefixes or long
mesh-element/milestone annotations. Distinct reference geometries retain
identifying names: the OECD/NEA–Vattenfall circular-duct T-junction remains
explicitly distinguishable from general circular-duct T-junction cases.
Verification milestone scope and lifecycle-stage details belong in case
documentation and structured run reports, not in the Case tree.


Pipeline composition and execution identity
--------------------------------------------

The Mesh-to-CFD Validation workflow remains the integration path for the
OECD/NEA--Vattenfall routes. Pipeline composition is an implementation
mechanism inside that scope, not a second workflow engine or a replacement
for the four route implementations.

The following seven constraints define the initial Pipeline contract:

* Standard and composite pipelines implement one common Pipeline interface.
* A composite references component Pipeline definitions; it does not copy
  their implementation.
* A composite owns its component declarations, input/output mappings and
  scheduling decisions. Each referenced component owns its implementation
  and local execution contract.
* Definition dependencies form a directed acyclic graph (DAG). Cycles are
  rejected before execution.
* Each component invocation creates a distinct execution instance, even when
  the same definition is invoked more than once. Each instance records its
  parent execution and root execution.
* Implementation language is derived from recursively collected runtime
  CORE evidence, not from the parent language, GUI language, directory name
  or launcher language.
* DEVELOPING definitions may have explicitly incomplete components and
  contracts. COMPLETED definitions must have resolvable components and
  complete composition contracts. A successful execution additionally
  requires all required child executions, outputs and validations to pass.

A Pipeline Definition is immutable descriptive configuration for a pipeline;
a Pipeline Execution is one runtime instance of that definition. Definition
status (DEVELOPING or COMPLETED) is separate from execution status
(PENDING, RUNNING, SUCCEEDED or FAILED). A COMPLETED definition is not proof
that a particular execution succeeded.

Initial Generic Planar Cut composition map
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The existing C++ route is currently orchestrated by
run_oecd_nea_vattenfall_case(..., "generic_planar_cut") in
tools/geometry_cli/OneFLOW_Geometry_CLI.cpp. Its conceptual component
mapping is:

* The route entry owns the composition and overall acceptance checks.
* The source-geometry producer creates the source STL consumed by the route.
* run_cut_three performs the three-plane STL cut and produces the closed
  shell, region manifest and cut report.
* run_inspect_stl independently inspects the cut shell. Its result is
  consumed by the parent route's closed-shell acceptance checks.
* run_mesh_stl_volume adapts the STL and region manifest into a Gmsh
  geometry and delegates the common volume-mesh work to
  GenerateAndValidateNativeVolumeMesh.
* GenerateAndValidateNativeVolumeMesh owns Gmsh execution, MSH parsing,
  physical-group checks, configured validators and tetrahedral topology
  validation.

The STL-specific adapter and the common native volume-mesh implementation
must remain distinct reusable responsibilities. The adapter prepares the
STL-derived geometry and its region contract; the common volume-mesh
implementation executes and validates the resulting Gmsh volume mesh.
Neither is to be copied into the Generic Planar Cut route.

This mapping describes current responsibilities; it does not claim that
formal Pipeline Definition or Execution objects already exist. In particular,
the existing direct CLI handler calls are not yet persisted as component
execution instances.

Execution-event gap found during the initial audit
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The existing oneflow.execution-stage-event version 1 format already
records language, role, implementation ID, stage ID, lifecycle event and
status. The native volume-mesh implementation writes these events through
its own event writer. The three-plane cutter also supports an implementation
event path through its --events argument.

However, the current Generic Planar Cut route does not pass an event path to
the cut-three invocation. Consequently, the cut CORE stage is not
represented in the route's implementation-language event evidence, even
though the cutter has an event-writing capability. The volume-mesh event
file records the delegated native volume-mesh CORE stage, but does not by
itself establish the parent/child composition relationship.

The next event-contract change must add explicit
pipeline_definition_id, execution_id, parent_execution_id,
root_execution_id and component_id fields while preserving the existing
language, role, implementation and stage fields. Root executions have no
parent and use their own execution ID as the root ID. Child executions
inherit the root ID and identify the parent component invocation.
A missing relationship must be reported as incomplete evidence; it must not
be guessed from file paths or message text.

The first implementation increment is limited to the Generic Planar Cut and
Volume Mesh composition contract, event evidence and focused tests. It must
not change the four OECD/NEA route algorithms or alter existing Python and
Hybrid execution behavior.

Current C++ composition audit: Generic Planar Cut
-------------------------------------------------

The first implementation of the composition contract is deliberately scoped
to the OECD/NEA–Vattenfall Generic Planar Cut route and its native volume-mesh
dependency. The current call graph has been checked against the C++ CLI source:

.. code-block:: text

   Generic Planar Cut route (root orchestrator)
     +-- OECD/NEA source geometry producer
     +-- Three-plane STL cutter
     +-- independent STL shell inspection
     +-- STL-specific volume-mesh adapter
           +-- shared native volume-mesh execution and validation

The route orchestrator owns the component order, input/output paths, operating
mode mapping, and acceptance checks. The cutter owns the cut operation and its
cut artifacts. STL inspection owns its independent shell assessment.
``GenerateAndValidateNativeStlVolumeMesh`` owns STL-specific reconstruction
and region-contract preparation; it delegates Gmsh execution, MSH parsing,
Physical Group checks, configured validators, and tetrahedral topology
validation to ``GenerateAndValidateNativeVolumeMesh``. These are separate
responsibilities and must remain separate components; the Generic Planar Cut
route must not copy either volume-mesh implementation.

This call graph describes current code responsibilities. It does **not** mean
that persistent Pipeline Definition or Execution Instance objects already
exist. Calls made by the route orchestrator in one process are not, by
themselves, proof of parent/child execution identity.

Execution-event gaps found in the current implementation
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

* The native three-plane cutter accepts an event-file argument and can emit
  C++ CORE stage events, but the OECD/NEA Generic Planar Cut orchestrator
  currently does not pass that argument to the cutter.
* The native volume-mesh execution writes its own event file. The STL adapter
  delegates to the shared native volume-mesh implementation, but the emitted
  records do not currently identify the root route invocation or the
  intermediate component invocation.
* The current event records do not carry
  ``pipeline_definition_id``, ``execution_id``,
  ``parent_execution_id``, ``root_execution_id``, or
  ``component_id``. The Generic Planar Cut helper also has a
  route-specific implementation identifier; it is not yet a reusable
  execution-context service.
* The native volume-mesh event writer opens its event file with truncation.
  Parent and child records must therefore not be pointed at the same file
  until the writer contract is changed to a safe append-only stream or a
  deliberate per-execution-file aggregation design is implemented.

The implementation must introduce a root execution identity at the route
boundary and a distinct execution identity for every component invocation.
The STL adapter and shared native volume-mesh execution must be represented as
separate nested invocations. A future event schema may add the execution
identity fields while retaining a reader for existing version-1 records;
missing identity in a legacy record must be reported as unavailable evidence,
not guessed from directory names or message text.

The next code increment is limited to this execution/evidence seam:

* define the smallest reusable C++ execution context carrying definition,
  execution, parent, root, and component identities;
* propagate that context through the Generic Planar Cut cutter and native
  volume-mesh calls, without changing geometry or meshing behavior;
* make event output non-destructive and associate every CORE stage event with
  its actual invocation;
* teach the implementation detector to read legacy records and validate the
  new identity graph, including distinct IDs for repeated component calls;
* add focused tests for root/child linkage, missing identities, duplicate
  invocation IDs, and invalid parent references.

This increment does not reclassify the existing OECD/NEA routes and does not
claim that the four-route C++ delivery is complete. Language classification
continues to come only from observed CORE execution events. The primary
deliverable remains the four independently verified native C++ routes and
their Mesh-to-CFD Validation evidence.

Execution identity implementation status
-----------------------------------------

The first code increment now carries the execution identity through the
Generic Planar Cut C++ route. The reusable
``PipelineExecutionContext`` is defined in
``codes/geometry/gmsh/include/PipelineExecutionContext.h``. It creates a
root invocation and distinct child invocation IDs; children retain the root
ID and record their immediate parent.

For the current Generic Planar Cut execution, the recorded hierarchy is:

.. code-block:: text

   generic_planar_cut (root)
     +-- source_geometry_producer
     +-- three_plane_cut
     +-- stl_shell_inspection
     +-- stl_volume_mesh_adapter
           +-- native_volume_mesh

The root, source producer, cutter, shell inspection, and STL adapter write
their own lifecycle event files. The shared native volume-mesh event writer
records the nested native volume-mesh invocation. Each v2 event carries
``pipeline_definition_id``, ``execution_id``,
``parent_execution_id``, ``root_execution_id``, and
``component_id``. Component event files remain separate: the native
volume-mesh writer currently opens its own file with truncation, so it must
not share a file with the parent or sibling components.

The implementation detector now reads both v1 and v2 events. Legacy v1
records remain readable and are not assigned invented execution identities.
For v2 records, the detector groups evidence by root execution ID and checks
that execution IDs are unique across component files, each child parent
exists, each root exists and references itself, parent/root identities
agree, and the parent chain is acyclic. A missing parent or root is incomplete
evidence; conflicting identity, duplicate execution IDs, or a parent cycle
are invalid evidence. Component-specific
``implementation_id`` values are permitted inside a composed execution;
language classification still uses only observed CORE events.

This is an initial integration, not a declaration that the overall pipeline
contract is finished. The focused Python tests now cover nested identities,
missing parents, and duplicate execution IDs. Build and test execution must
still confirm the C++ changes, and the CI results must be checked before
treating this increment as verified. The next step is to run the targeted
verification tests and compile the Geometry CLI, then close any failures
before extending the same execution contract to other routes.


OECD/NEA route-level execution evidence follow-up
------------------------------------------------

The four benchmark-specific C++ entry points now record the source-geometry
producer as a CORE stage in ``results/source_geometry.events.jsonl``. The
route identity is explicit and stable:

* ``oecd_nea_vattenfall.occ_native``
* ``oecd_nea_vattenfall.occ_to_stl``
* ``oecd_nea_vattenfall.manual_stl``
* ``oecd_nea_vattenfall.generic_planar_cut``

The same route identity is passed to the native volume-mesh event writer and,
for STL routes, to the STL adapter lifecycle. This is important for legacy
(v1) routes: the detector groups event files by their run-output directory
and rejects conflicting route-level ``implementation_id`` values. Component
stage IDs remain distinct and describe the actual work; they are not used as
route identities. The shared volume-mesh event uses the explicit
``native_volume_mesh`` stage ID on all four routes, rather than inheriting a
STL-only default label on the OCC Native path.

Generic Planar Cut additionally retains its v2 root/child execution graph.
Its three-plane cutter and shell inspection use a C++ scope guard: normal
completion writes PASS, an ordinary exception unwinding the stage writes FAIL,
and a process termination that prevents destructors from running remains
INCOMPLETE. The root route records its own failure independently.

This is execution-evidence coverage, not a claim that the four routes have
passed fresh end-to-end runtime validation. The current increment must still
pass C++ CI and real route runs before the language classification is accepted
as final evidence.

Both Linux and Windows OECD/NEA native-route validation jobs now run the
implementation detector against the four completed route output directories.
The CI gate requires exactly the four route identities above, C++ classification
for each, valid lifecycle evidence in every event file, and a valid v2 execution
graph for Generic Planar Cut. This makes the detector part of the route acceptance
rather than a standalone diagnostic that can be forgotten after a successful mesh run.


The Y-junction boundary contract is covered at two independent layers.
Python geometry tests verify the configuration-specific mapping from stable
``leg_1``/``leg_2``/``leg_3`` identities to aggregate ``inflow``
and ``outflow`` surface groups. Gmsh-to-CGNS conversion tests use compact
MSH 4.1 topology fixtures to verify that dividing produces one inflow face and
two outflow faces, while combining produces two inflow faces and one outflow
face. They independently reopen CGNS and check ``BCInflow``, ``BCOutflow``,
``BCWall``, ``FaceCenter`` locations, and complete, non-overlapping
boundary-element point lists. These fixtures isolate the conversion contract;
actual OCC mesh-to-CGNS handoff remains an end-to-end workflow validation.
