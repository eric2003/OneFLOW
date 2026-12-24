# GUI Runtime Platform Boundary Policy

## Purpose

Keep the OneFLOW Workbench portable across Windows, Linux, and macOS without pretending that the operating systems expose identical process, filesystem, or desktop APIs.

Platform differences belong in narrowly scoped capability implementations. UI and workflow code should consume those capabilities rather than introduce new direct operating-system branches or low-level API calls.

## Automated contract

`test_platform_boundary.py` parses production Python modules under this package with the Python AST. It detects direct use of platform selectors and low-level platform-specific APIs, including:

- `os.name` and `sys.platform`;
- Windows process creation flags and POSIX `start_new_session`;
- process-group termination through `os.killpg`;
- Windows API access through `ctypes`;
- platform file-lock modules `msvcrt` and `fcntl`;
- platform-specific command-line rendering and path normalization.

The test compares the observed findings with an explicit, token-level baseline. A new finding fails the test. When an existing exception is removed or migrated, its baseline entry must also be removed. The baseline is therefore a ratchet, not a general permission to add platform code.

Test modules are excluded from the production scan because tests must be able to construct and inspect platform-specific scenarios. The production command-builder service `test_runner.py` is an intentional exception: despite its legacy `test_` filename prefix, it builds and launches application test/regression commands and is production code. The scanner therefore includes it explicitly; its reviewed Windows executable/MPI and command-line conventions remain in the exception baseline.

## Runtime platform selection

`runtime_platform.py` is the single host-platform selector for GUI runtime capabilities. It normalizes Darwin, Linux, and Windows while preserving unknown platform identifiers instead of treating every POSIX host as Linux. Production code obtains the key through `current_platform_key()`; pure normalization and immutable `PlatformProfile` data can be injected in tests. The profile owns executable suffixes, build-output layouts, and conventional Gmsh search locations. This is the only reviewed production location that reads `sys.platform` and `os.name`.

## Process command contract

Workflow and background-task process entry points use `process_control.validate_process_command()`
before changing task state, writing launch configuration, or creating a child
process. The shared contract accepts an argument vector (a sequence of non-empty
strings) and rejects empty vectors, blank arguments, scalar strings, and
non-string values. It returns a list so the validated vector can be passed
unchanged to `subprocess.Popen`.

Commands are always launched as argument vectors with `shell=False`; shell
interpolation is not part of the process contract. Platform-specific quoting in
`command_line.py` is for display/copy previews only and must never be used to
reconstruct the executable argument vector.

## Background task lifecycle

The registry is the serialization boundary for task state. Its update operation
accepts only the declared lifecycle transitions:

| Current state | Allowed next states |
| --- | --- |
| `starting` | `running`, `stopping`, `failed`, `lost` |
| `running` | `stopping`, `succeeded`, `failed`, `stopped`, `lost` |
| `stopping` | `succeeded`, `failed`, `stopped`, `lost` |
| Terminal state | Same state only |

A background host claims a task through one atomic registry update. A claim is
accepted only while the task is `starting` or `stopping` and has no host PID.
This prevents concurrent host processes from both starting a solver or
overwriting each other's ownership record. A stop request made before the host
claims the task remains visible as `stopping`; the host still claims and
supervises the task so it can complete the requested shutdown.

The GUI manager launches only tasks awaiting a host claim. The host owns the
child process and is responsible for moving the task to a terminal state after
the child has been reaped. Registry locking serializes stop requests, host
claims, and terminal updates across processes.

## Current exception inventory

The current baseline records historical implementation sites with narrowly stated responsibilities. Python bytecode cache layout is data in `PlatformProfile`; the process launcher must export `PYTHONPYCACHEPREFIX` before Python starts, while the shared bootstrap validates and reapplies the selected root for subsequent imports.

| Module | Current responsibility |
| --- | --- |
| `oneflow_python_runtime.py`, `grid/__init__.py`, and `tools/__init__.py` | Validate/apply `PYTHONPYCACHEPREFIX` for subsequent imports; process launchers must set it before interpreter startup to redirect the first package bytecode write. Use `ONEFLOW_HOME/python/pycache` or `~/.oneflow/python/pycache`, and reject source-tree cache roots. |\n| `__main__.py` | Reapply the shared Python runtime bootstrap for direct GUI launch; it does not select a separate cache convention. |
| `process_control.py` | Own process-group creation, Windows Job Objects, and process-tree termination. |
| `runtime_platform.py` | Normalize host-platform identifiers for runtime capability services; unknown platforms remain distinct and fail closed. |
| `process_identity.py` | Own stable process-start identity tokens (Linux boot ID + procfs start ticks, Windows process creation FILETIME, and macOS libproc start timestamp); unsupported platforms fail closed. |
| `file_lock.py` | Own Windows and POSIX advisory file-lock implementations. |
| `path_utils.py` | Normalize and compare paths using host filesystem semantics. |
| `executable_discovery.py` | Resolve solver, Geometry CLI, and Gmsh candidates using the immutable profiles supplied by `runtime_platform.py`; it does not inspect the host platform directly. |
| `test_runner.py` | Production command builder: construct test commands and select platform-specific executable/MPI and Windows command-line conventions. Its `test_` prefix does not make it a test module. |
| `command_line.py` | Render argument vectors using Windows or POSIX command-line quoting. |
| `desktop_integration.py` | Open a directory through the native Windows, macOS, or Linux desktop handler, including detached POSIX launcher options. |
| `source_editor.py` | Retain Windows Visual Studio discovery and no-console launch details; workflow execution now uses the shared process-control interface. |
| `mesh_validation_dialog.py` and `stl_surface_remesh_dialog.py` | Render command previews through the shared `command_line.py` capability; they do not select host quoting rules directly. |

Desktop folder opening is routed through the dedicated desktop-integration capability, which selects the native Windows shell association, macOS `open`, or Linux `xdg-open` command.

## Migration rule

When changing platform-sensitive behavior:

1. Prefer an existing capability module when it owns the same responsibility.
2. If no suitable capability exists, add the smallest reusable interface with platform-specific implementation behind it.
3. Keep platform selection injectable in tests where practical; do not make tests depend on the host operating system.
4. Add behavior tests for each supported platform branch.
5. Remove the corresponding exception from the baseline in the same functional change.

Do not create a broad "platform manager" that merely relocates unrelated conditionals. Process ownership, file locking, path identity, executable discovery, and desktop integration are distinct capabilities.

## Scope and limitations

This is a static architectural guard, not proof that every GUI feature works on every desktop. It does not inspect native C++ code, third-party libraries, shell commands assembled outside the scanned package, or runtime behavior. Windows, Ubuntu, and macOS CI remain necessary for execution-level evidence.

## Cross-platform execution coverage

The selected GUI/runtime contract suite is defined once in `tools/oneflow_gui/runtime_contracts.py` and executed by the same Python Tooling matrix on Windows, Ubuntu, and macOS with Python 3.15. The matrix also runs the shared Python tooling, geometry contract, and native geometry CLI checks on all three operating systems; the CLI build uses the common Unix shell path on Ubuntu/macOS and the MSVC path on Windows.

The Gmsh volume-meshing integration job uses the same three operating systems and Python 3.15. Its setup action installs or restores the pinned Gmsh 4.15.2 runtime on each platform, verifies the executable version, and only then enables the integration steps. Linux-only runtime packages and Windows-only MSVC environment setup remain narrowly conditional; they do not change the shared test inventory.

Tool versions are centrally configured in `.github/toolchain-versions.json` using a two-level `profile → tool → version` structure. A profile describes a workflow purpose (for example, `tooling`, `docs`, or `research`); a tool key identifies the software (for example, `python`, `gmsh`, or `cmake`). The shared `.github/scripts/get-toolchain-version.ps1` resolver validates both keys and returns the configured version. Software-specific setup actions call this resolver for their own tool key, so identical profile names cannot collide. The Python setup action currently consumes this shared resolver; Gmsh and CMake entries are centralized for subsequent adoption by their setup steps without changing their existing platform installation behavior in this migration. The `tooling` profile remains the cross-platform application and geometry validation baseline (Python 3.15), while `docs` and `research` retain their separate Python compatibility choices. Updating a profile/tool entry changes all consumers of that entry.

Execution evidence records describe the host using the standard-library `platform.system()`, `platform.release()`, and `platform.machine()` values. These calls are explicitly reviewed in the platform-boundary baseline because they provide descriptive metadata only; they do not select OS behavior or implement a platform capability. They deliberately avoid `platform.architecture()`: Python 3.15's macOS implementation can pass text returned by its executable-inspection subprocess into a bytes-only decode path. The evidence format needs a stable host description, not an executable bitness probe, so this avoids a runtime-specific failure without reducing the recorded platform identity. A regression test asserts that capture does not call `platform.architecture()`.

The Development Case selector's Qt tests run each native-widget scenario in an isolated process so a Qt crash is attributed to one test. Windows retains `QT_FATAL_WARNINGS=1` after pointing Qt at the installed Windows font directory. macOS uses a selective Qt message handler: ownership and object/thread-lifecycle warnings remain fatal, while the benign CoreText `Sans Serif` family-alias diagnostic emitted during first item-view construction is recorded without aborting the process. This is a test-harness portability rule; it does not weaken the selector's layout, delegate, or implementation-selection assertions.

Host-specific integration checks inside the GUI/runtime suite may skip when their native API is unavailable; platform-independent tests inject the target platform explicitly.


## Feature-level contract coverage

The shared suite also includes deterministic feature/service tests that do not create
native windows or require an installed solver. These cover:

- case catalog and implementation selection contracts;
- project-template staging and mesh-layout project creation;
- parameter document parsing, classification, resolution, and safe multi-file updates;
- workflow plan validation, artifact staging, and dependency-ordered graph execution.

These tests exercise the platform-neutral behavior used by the GUI on every CI
operating system. Tests that require a visible desktop, real native dialogs, or
external application installations remain in their dedicated integration workflows
rather than being forced into this shared suite.


## Background process identity and recovery

Background task records retain both host and child PID values together with
process-start identity tokens. macOS tokens use the public Darwin `proc_pidinfo(PROC_PIDTBSDINFO)` interface and the `proc_bsdinfo` process start timestamp. The provider is advertised as supported only when a real identity can be read from the current process; merely running on Darwin is not sufficient. The `proc_bsdinfo` ctypes layout is checked against its expected 136-byte ABI size. Linux tokens combine the kernel boot ID and
`/proc/<pid>/stat` start-time ticks. During liveness checks, procfs states
`Z` (zombie) and `X` (dead) are treated as exited even while their procfs
entries remain. The state and start-time token are extracted from the same
`stat` snapshot to avoid a second-read race between liveness and identity
checks; malformed or racing procfs reads remain unresolved. Windows
tokens use process creation
FILETIME. Older records remain readable because identity fields are optional.
Unknown platforms fail closed rather than using a PID-only guess.

The manager dialog invokes the recovery coordinator during refresh. Identity
scans are throttled to at most once every five seconds per task root. A matching
host identity means the task remains owned by that host, even after GUI restart.
If the host is gone, the manager marks a task `lost` only when the recorded
child is also demonstrably gone, or when no child was recorded. A live child
without its host is reported as unresolved with the machine-readable kind
`orphan_child_alive`; missing or unreadable host/child identities and unsupported
providers have distinct recovery kinds. The task dialog summarizes these kinds
in its status line and exposes per-task reasons in the tooltip. The restarted
manager does not issue
PID-only `kill`/`killpg` operations because it has no retained process handle
with which to close the PID-reuse race safely.

Windows Job Objects with kill-on-close remain the primary child-tree cleanup
mechanism while the host is alive. Closing the host's Job Object handle is
best-effort cleanup and must not prevent the task's terminal registry update;
cleanup failures are written to the task log when possible. POSIX session creation isolates process
groups but does not itself guarantee descendant cleanup after host failure.
Automatic orphan termination on POSIX is intentionally not claimed by this
recovery contract; unresolved tasks remain visible for explicit operator action.
A POSIX integration contract forcibly exits a real host while its isolated child
is running, then verifies that reconciliation reports the task as unresolved
and leaves the identity-verified child alive. The test explicitly cleans up
its own child afterward; it does not weaken the production fail-closed policy.
A Windows integration contract forcibly exits a real host and verifies that
closing its kill-on-close Job Object terminates the child before reconciliation
marks the task lost.

## Path semantics and resolution boundary

Path handling follows one platform-independent semantic model. The path
categories describe what a value means; they do not describe which operating
system happens to be running:

| Semantic category | Meaning | Host-dependent operation |
| --- | --- | --- |
| Relative path | A location that needs an explicit base before it can be resolved | Join with the caller-supplied base, then resolve on the host filesystem |
| POSIX absolute path | An absolute path using POSIX root syntax | Accept only when the host filesystem uses POSIX path syntax |
| Windows absolute path | A drive-qualified or UNC path | Accept only when the host filesystem uses Windows path syntax |
| Invalid/unsupported path | A malformed or foreign absolute path for the selected host | Reject explicitly; never reinterpret it as a different location |

The current `path_utils.py` implementation exposes explicit
`PathSyntaxPolicy` and `HostPathResolver` interfaces. The former performs
host-independent classification and syntax validation; the latter resolves
paths on the actual host filesystem. The legacy functions
`classify_path_style` and `resolve_host_path` remain compatibility
entry points and delegate to these policies. Injecting a platform name can
test syntax rejection rules, but cannot make a Windows path resolve correctly
on Linux or vice versa.

Path identity is a different question from path syntax. `paths_equal`,
`relative_path_within`, and `is_path_within` operate on the actual host
filesystem. They resolve existing symlinks, compare existing objects by file
identity where possible, and use host normalization for missing descendants.
This distinction is required for correct handling of symlink escapes, Windows
case behavior, and 8.3 aliases. A lexical string comparison must not replace
these checks for security-sensitive workspace boundaries.

Any code that needs a relative path after a containment check must use
`relative_path_within(path, root)`, not `Path.relative_to(root)`. The latter
compares path spellings and can fail when one value uses a Windows long path
(for example, `C:\\Users\\runneradmin`) and the other uses its 8.3 alias
(`C:\\Users\\RUNNER~1`). The shared helper walks existing ancestors and
compares filesystem identity, then handles missing descendants using the
host's path normalization. Audit output, diagnostics, and tests follow the
same rule; they must not reintroduce lexical relative-path comparisons.

The existing path utility keeps these responsibilities explicit without
introducing a monolithic platform service:

1. **Path syntax policy** classifies and validates the representation, including
   relative, POSIX-absolute, and Windows-absolute forms. It is deterministic
   and can be tested without filesystem access.
2. **Host path resolver** anchors relative values and resolves accepted paths
   using the real host filesystem. It owns expansion, canonicalization, and
   host-specific failure reporting.
3. **Path identity service** answers equality and containment questions using
   filesystem identity and existing-ancestor semantics. It owns symlink and
   alias behavior; it must fail closed when identity cannot be established for
   a security-sensitive decision.
4. **Persistence policy** decides how a path is stored in a workspace or
   artifact record (prefer stable paths relative to the owning document when
   possible). Persistence format is not the same concern as host path parsing
   or filesystem identity.

These are composable interfaces, not four competing path models. All routes
must preserve the same high-level operations—classify, resolve, compare,
contain, and persist—while concrete syntax, case rules, symlink behavior, and
native APIs remain implementation details of the relevant policy. Existing
module-level functions remain compatibility entry points. The source-artifact audit, geometry implementation audit, implementation
evidence scanner, preflight, and test-inventory discovery use filesystem
identity rather than lexical relative-path checks. Both importlib file loaders
and runpy path loaders must configure the external cache before loading local
modules. The geometry implementation audit uses the same path
identity interface when resolving runner files and local dynamic call chains.
Regression tests exercise real Windows 8.3 aliases when the host filesystem
provides them.

Acceptance requirements for the implementation are: table-driven tests for all
semantic categories; explicit-base tests for relative paths; host-independent
syntax tests; host integration tests for symlinks and aliases; containment tests
that reject symlink escapes; and Windows, Ubuntu, and macOS execution of the
shared path contract suite. Tests that simulate a foreign platform must not
pretend to simulate its filesystem.
