# CI Workflow Architecture

## Responsibilities

- `.github/workflows/windows.yml`, `linux.yml`, and `macos.yml` remain the native platform entry points. They own platform-specific toolchains, dependencies, builds, and native tests.
- `.github/workflows/python-tools.yml` owns the shared Ubuntu/Windows/macOS Python Tooling and GUI/Runtime contract matrix. It is not a replacement for native platform builds.
- `.github/actions/` contains reusable setup actions such as Python and Gmsh installation.
- Stable, non-trivial CI scripts should move to `.github/scripts/ci/` as they are extracted from workflow YAML. Keep workflow files focused on triggers, job composition, platform selection, and action/script invocation.

Reusable workflow files, when introduced, must live directly under `.github/workflows/` (for example, `_mesh-validation-case.yml`); GitHub does not discover reusable workflows in nested subdirectories.

## Validation tiers

1. **Routine CI** runs on push and pull request. It should prioritize compilation, unit tests, Python Tooling, GUI contracts, and short integration sentinels.
2. **Single-case validation** is manually dispatched for one selected geometry case and platform. It runs the complete route and records explicit evidence.
3. **Cross-platform regression** periodically rechecks cases that have already passed their single-case acceptance.

A skipped or unselected validation is **NOT RUN**, never PASS. Missing Gmsh must remain an explicit NOT RUN result rather than silently passing the geometry check.

## Current transition

The four-route OECD/NEA–Vattenfall native C++ acceptance block has been made opt-in on the Windows, Linux, and macOS native workflows through the `run_oecd_nea_cpp_validation` dispatch input. Its commands, event-log detector, report checks, and artifact upload remain intact. Routine push/PR runs no longer execute that 45-minute block.

The existing S-bend extended validation remains independently controlled by `run_extended_mesh_validation`. Linux and macOS only restore Gmsh for a manual OECD/NEA or extended-mesh run. Windows retains its normal Gmsh setup because other routine native C++ geometry checks use it.

This is the first isolation step, not the final workflow split. The next structural slice is a dedicated single-case entry beginning with 90-degree Pipe Bend, followed by extraction of genuinely shared CI logic into `.github/scripts/ci/` and reusable workflow files. Platform-specific build differences (MSVC/MPI, GCC/MPICH, Apple Clang/Homebrew) should remain explicit rather than being hidden in one oversized matrix.


## OECD/NEA integration in Python Tooling

The heavier OECD/NEA Python, Hybrid, native C++ runtime integrations, and implementation-evidence checks in `.github/workflows/python-tools.yml` are also controlled by the `run_oecd_nea_cpp_validation` manual input. Lightweight case-catalog, route-contract, and implementation-policy unit tests remain in routine Python Tooling CI.
