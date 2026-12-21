# Geometry Implementation Completeness Audit

Run the repository-wide static inventory from the repository root:

```bash
python -m tools.verification.geometry_implementation_audit
python -m tools.verification.geometry_implementation_audit --format json
python -m unittest tools.verification.test_geometry_implementation_audit
```

## Native C++ CLI implementations

An implementation with kind `native_cpp_cli` declares a `command` rather than a runner script. Both geometry audits classify it as C++ and verify that the command is dispatched by `tools/geometry_cli/OneFLOW_Geometry_CLI.cpp`. The command is executed directly through the prebuilt geometry CLI; it is not required to have a Python adapter.

## Report classifications

- **Formal missing declaration**: a case contract or discovered language layout
  requires Python/C++, but the case catalog does not declare it.
- **Explicitly not implemented**: the catalog declares the language and records
  `status: Not Implemented` with a reason. This is a real implementation gap,
  not a missing declaration.
- **Not applicable**: the implementation kind is intentionally outside this
  Case's contract. It is reported separately and does not count as missing work.
- **Structural failure**: a case directory or declared runner is missing, a
  declared runner-directory contract is inconsistent, a C++ runner has no
  recognizable native dispatch, or the shared native kernel/build registration
  is broken.
- **Build-registration gap**: the C++ adapter is present but compiles a per-case
  source at runtime instead of using a registered shared CMake target. This is
  reported separately from a missing declaration and should be removed from
  production runners.
- **Statically connected**: the runner and native entry are discoverable and
  the shared C++ geometry kernel is registered in CMake. This does not prove
  numerical correctness or successful execution.

The audit scans every Python runner below `grid/stl_to_gmsh/3d` that belongs
for a geometry Case. A runner is considered registered only
when some catalog Case directory is its ancestor; route names and geometry
names are not enumerated. Catalog records whose directory ends in `python`
or `cpp` are audited when an actual route runner is present even if their
`execution` declaration is absent. A solver Case directory containing only
checked-in mesh inputs and OneFLOW runtime scripts is classified separately as
`NATIVE_ONEFLOW_CASE_NO_GEOMETRY_RUNNER`; its `cpp` folder name alone does not
create a false geometry-producer omission.

The audit checks the shared `OneFLOW_Geometry` kernel and its CMake target.
Kernel and CLI source registration is discovered from their shared source
directories. Public `Build...` and `Cut...` algorithms are discovered from
all shared geometry headers and checked against implementation sources.
Public geometry builders are checked against the unified
`OneFLOW_Geometry_CLI` command sources. Adding a new public builder therefore extends the
audit without another geometry-specific rule. Per-case C++ runners are checked
for a recognizable dispatch to the native geometry entry. New Case contracts
may optionally set `runner_directory` to make runner placement machine-checkable.
Optional `geometry`, `generation_method`, and `route` metadata are normalized
and checked against the Case directory, so declared shape/route identity cannot
silently drift from its filesystem layout.

The default CI invocation reports incomplete declarations and implementations
without treating explicitly recorded work as a broken repository. Use
`--strict` for a release gate that rejects incomplete implementations.
Negative tests verify that missing declarations (including records without an
execution object), unregistered nested routes, missing runners, broken native
dispatch, newly declared public builders, mismatched geometry metadata, and
missing CMake registration are detected.


## Cross-language geometry parameter contracts

Static implementation discovery is complemented by runtime contract tests. For
each geometry implemented in both Python and C++, the generated
`.geometry.json` parameter document is compared with the Python contract,
including both defaults and explicit CLI overrides. Geometry-dependent
adapters (for example, S-bend cut-plane construction) must consume that
generated parameter document rather than repeat dimensions or infer defaults.
This catches drift that a static Runner/CMake audit cannot prove.

The S-bend parity test exercises non-default radius, centerline radius, inlet
and outlet lengths, arc angle, and all surface division counts. It then derives
the inlet/outlet cut planes from the C++-generated manifest and checks their
locations against the same parameter set. The test runs in the existing
cross-platform geometry integration job; it does not create a separate build
or compile a case-specific executable.

The Straight Rectangular Duct is the first variable-section sweep-kernel
consumer with a complete Python/C++ implementation matrix. Both languages
read the same `stage.json` geometry parameters and units. Its C++ Builder
calls `BuildStlSweptSurface`; the unified CLI exposes STL and OCC GEO
operations, while Generic Planar Cut reuses the existing native `cut`
operation. Runtime tests compare parameter documents, definition hashes,
triangle/region counts and analytic volume, then run all four C++ routes
through Gmsh volume-mesh validation on Linux and Windows.


## Catalog-driven GUI runtime options

Optional command-line arguments belong in `execution.runtime_arguments`.
Each item declares a `value_key`, CLI `flag`, and optional allowed `choices`.
The validation GUI passes values through `mesh_case_runtime_arguments`; it
does not branch on Case IDs to decide which arguments to append. A Case that
does not declare an option receives no such argument.

## S-bend native C++ routes

The S-bend route Cases expose native C++ implementations for OCC Native,
OCC → STL, and Generic Planar Cut. Their thin adapters call the shared
`run_s_bend_route.py` orchestration layer and the prebuilt
`OneFLOW_Geometry_CLI` executable. `BuildSBendCenterline` is the public C++
centerline algorithm shared by the STL sweep and the generic
`OneFLOW_Geometry_CLI occ-geo --geometry s-bend` operation. The native generic
planar-cut route uses the shared C++ `cut` operation rather than compiling a
case-local source file at runtime.
