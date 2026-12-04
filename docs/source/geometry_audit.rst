# Geometry Audit

The geometry audit is a deterministic, read-only repository check. It is intended
to catch broken declarations before a geometry case is launched; it does not
replace Gmsh, mesh validation, CFD smoke tests, or numerical verification.

## Run

From the repository root:

```bash
python -m tools.verification.geometry_audit
python -m tools.verification.geometry_audit --geometry pipe_bend
python -m tools.verification.geometry_audit --format json --output geometry-audit.json
python -m unittest tools.verification.test_geometry_audit
```

Exit status is `0` when the static checks pass and `1` when repository
contract issues are found. Invalid invocation or an unexpected interpreter
failure uses the normal Python CLI error behavior.

## First-stage checks

- Geometry asset IDs are present and unique.
- Asset generator source and documentation references resolve inside the repository.
- Parametric assets declare a parameter object.
- Mesh case IDs are present and unique.
- Case directories and implementation runner paths exist.
- Python runner files parse successfully.
- A case cannot declare the same runner path as both its Python and C++ implementation.

The C++ check deliberately permits a Python orchestration adapter to invoke a
prebuilt C++ executable. It only rejects a direct duplicate of the Python
reference runner. CMake target tracing and native command registration are not
yet claimed by this first stage.

## Evidence boundary

A static PASS means only that the declarations and paths checked here are
internally consistent. It does not mean the implementation has been executed,
that C++ binaries were built, or that a generated mesh is valid. Dynamic
geometry, Gmsh, CGNS, and CFD checks remain separate evidence.
