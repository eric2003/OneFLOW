# Geometry Implementation Completeness Audit

Run the repository-wide static inventory from the repository root:

```bash
python -m tools.verification.geometry_implementation_audit
python -m tools.verification.geometry_implementation_audit --format json
python -m unittest tools.verification.test_geometry_implementation_audit
```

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

The audit also scans geometry runner directories under `grid/stl_to_gmsh/3d`
and reports route runners that have no corresponding catalog directory. This
catches new geometry routes that were added to the filesystem but never
registered for GUI/Runner discovery.

The audit checks the shared `OneFLOW_Geometry` kernel, its CMake registration,
and the `OneFLOWGeometry` command-line target. Per-case C++ runners are checked
for a recognizable dispatch to the native geometry entry. New case contracts
may optionally set `runner_directory` to make runner placement machine-checkable.

The default CI invocation reports incomplete declarations and implementations
without treating explicitly recorded work as a broken repository. Use
`--strict` for a release gate that rejects incomplete implementations.
Negative tests verify that missing declarations, missing runners, broken native
dispatch, and missing CMake registration are detected.
