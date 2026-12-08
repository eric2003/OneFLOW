# Floating-point build modes

OneFLOW makes relaxed floating-point semantics an explicit build choice. OpenACC
availability must not silently decide whether the application is built with
fast-math assumptions.

## Modes

| Mode | CMake option | Intent | Special-value checks |
|---|---|---|---|
| Strict (default) | `-DONEFLOW_FLOATING_POINT_MODE=STRICT` | Preserve the compiler's strict floating-point semantics for OneFLOW code | NaN and positive/negative infinity input-validation tests are required |
| Fast | `-DONEFLOW_FLOATING_POINT_MODE=FAST` | Prefer throughput and allow compiler-specific relaxed math optimizations | No guarantee that NaN/Inf checks based on ordinary floating-point predicates remain effective |

The selected value is normalized and printed during CMake configuration. The
mode macro is applied to OneFLOW targets and tests, but not to bundled
third-party dependencies.

## OpenACC flags

When OpenACC is detected and `AUTO_ACC=ON`:

- Strict keeps OpenACC enabled but does not add GNU `-Ofast` or NVIDIA HPC
  `-fast` to the project flags.
- Fast adds the compiler-specific relaxed optimization flag used by the
  selected OpenACC toolchain (`-Ofast` for the GNU path, `-fast` for the
  NVIDIA HPC path).

Other optimization flags supplied externally through toolchains or environment
variables remain the caller's responsibility. Strict mode describes the
floating-point flags selected by OneFLOW; it is not a promise of bitwise
reproducibility across compilers, hardware, or parallel execution orders.

## Configure examples

Strict (default):

```bash
cmake -S . -B build -DONEFLOW_FLOATING_POINT_MODE=STRICT
cmake --build build
ctest --test-dir build --output-on-failure
```

Performance-first:

```bash
cmake -S . -B build-fast -DONEFLOW_FLOATING_POINT_MODE=FAST
cmake --build build-fast
ctest --test-dir build-fast --output-on-failure
```

Use separate build directories when comparing modes so cached compiler and
feature-detection results cannot leak between configurations.

## Test contract

Tests that specifically require IEEE NaN/Inf classification are required in
Strict mode. In Fast mode, those tests are reported as skipped with an explicit
reason rather than being treated as failures or silently removed.

Fast mode does **not** disable structural and functional contracts. Geometry
parameter ranges, mesh connectivity, closed-shell topology, orientation,
physical boundary groups, file formats, and output layout remain testable and
must continue to pass. CFD numerical regression in Fast mode is evidence for
that particular compiler, hardware, and configuration; it is not a guarantee
that every exceptional floating-point condition will be detected.

Choose Fast deliberately. A successful Fast-mode test run does not certify
strict IEEE special-value handling.
