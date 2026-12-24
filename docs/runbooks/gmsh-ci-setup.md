# CI Gmsh Setup

The cross-platform CI setup pins Gmsh to **4.15.2**. The shared installer in
`.github/actions/setup-gmsh/action.yml` restores a platform/architecture-specific
OneFLOW cache first, verifies the executable version, and only then enables
Gmsh-dependent integration tests.

## Platform installation contract

- **Linux:** install the Gmsh runtime library dependency used by the
  Python-tooling integration job, then restore the extracted Gmsh tree from
  the OneFLOW Actions cache. On a cache miss, download the official Linux
  archive from the primary or alternate official hostname, verify its SHA-256
  sidecar, extract it into the runner cache, and verify `gmsh --version`.
  If the optional `libglu1-mesa` setup cannot complete in that integration
  job, its Gmsh validation matrix is reported as SKIP while the separate
  Python-tooling checks continue.
- **Windows:** restore the extracted Gmsh tree from the OneFLOW Actions cache;
  on a cache miss, download the official Windows ZIP and its SHA-256 sidecar,
  verify the archive hash before extraction, then verify `gmsh.exe --version`.
- **macOS:** restore the extracted official Gmsh application from the
  OneFLOW Actions cache first. On a cache miss, try the standard Homebrew
  formula (`brew install gmsh`), but accept it only when both formula
  metadata identifies the installed `homebrew/core` stable release as
  **4.15.2** and the executable itself reports exactly **4.15.2**. A
  `4.15.2-git` build is not the pinned release, even if formula metadata
  reports stable 4.15.2; reject it and fall back to the architecture-matched
  official DMG. The Homebrew download cache at `~/Library/Caches/Homebrew`
  remains separately persisted with an OS/architecture cache key. This cache
  is only for Homebrew downloads; it does not guarantee that build-time
  dependencies remain installed after the Gmsh formula is rejected or
  uninstalled. In particular, Apple Clang does not ship OpenMP headers or a
  runtime. The Python Tooling workflow therefore explicitly installs and
  verifies Homebrew `libomp` immediately before building the native Geometry
  CLI, while the full macOS build installs `libomp` as an explicit third-party
  build dependency and passes its prefix to CMake. These OpenMP checks are
  separate from Gmsh availability and must not be hidden behind the Gmsh
  optional-integration skip.
  Verify the DMG SHA-256 sidecar before attaching it. The DMG embeds a software
  license agreement, so the non-interactive fallback supplies the explicit
  `Y\\n` acceptance response to `hdiutil` with `PAGER=cat`. It then attaches
  the image as a read-only device without automatic mounting, mounts the HFS+
  data partition separately with `diskutil`, copies the `Gmsh.app` bundle
  into the runner cache, and unmounts/ejects before verifying
  `Contents/MacOS/gmsh --version`.

Homebrew remains the normal macOS package-manager acquisition attempt, not a
new OneFLOW runtime dependency. Formula metadata alone is not sufficient:
the executable must report the exact release string **4.15.2**. In particular,
a Homebrew build labelled `4.15.2-git` is not interchangeable with the
official Linux/Windows release binary for cross-platform acceptance. The
official architecture-matched DMG is the fallback when Homebrew does not
provide the exact release. The OneFLOW cache stores the verified standalone
installation; the Homebrew cache stores downloaded bottles and dependencies.
They are distinct caches with distinct purposes.

## Failure behavior

A cache entry is never trusted solely because it exists: the executable must
still report version **4.15.2**. A stale or unusable cache entry is discarded
and the platform installer is attempted.

A network outage, unavailable package source, or inability to mount an
otherwise checksum-verified macOS DMG is an **optional integration dependency
outage**, not a reason to stop unrelated CI. In that case the setup action
completes with `available=false`, emits a warning, and writes an explicit
**SKIP / NOT RUN** explanation to the GitHub Actions step summary.
Every Gmsh-dependent integration step must be guarded by
`steps.gmsh_setup.outputs.available == 'true'`; unrelated contract, unit,
GUI, and static checks continue to run. A skipped integration test is never a
passing integration test.

Integrity and correctness failures are different: a downloaded archive whose
checksum does not match, or an executable that is accepted as the pinned
installation but fails the version check, must not be silently treated as a
network outage. Report a clear error rather than running unverified binaries.

## Cross-platform acceptance

All three platforms share the same pinned version and output contract. The
standalone cache key includes OS, architecture, source family (official),
and version; the Homebrew download cache is separately keyed by OS,
architecture, and source (Homebrew).

- `GMSH_EXECUTABLE` points to the verified executable.
- `available=true` means the exact pinned executable was verified and
  Gmsh-dependent tests may run.
- `available=false` means the setup output state is `UNAVAILABLE`; dependent
  tests must be reported as `SKIP` / NOT RUN with an explicit reason. It does
  not certify mesh generation or validation.
- A discovered executable with a wrong version or a failed version probe is
  `FAIL`, never `UNAVAILABLE`.
- A Gmsh-dependent test failure remains a real CI failure when Gmsh is
  available.

Platform-specific installation mechanics belong only in the corresponding
branch of the shared setup action. Do not weaken mesh acceptance criteria or
mark skipped validation as passed to make a platform workflow green.


## Shared Python and GUI runtime contract

The Python runtime uses `tools.oneflow_gui.gmsh_runtime` as the single
version-probe contract. It consumes the shared executable discovery service
(`GMSH_EXECUTABLE`, `GMSH_HOME`, platform PATH and known installation roots)
and requires the same pinned version, **4.15.2**, as CI.

The probe states are:

- `AVAILABLE`: an executable was discovered, launched successfully, and
  reported exactly version 4.15.2.
- `UNAVAILABLE`: no executable could be discovered. Optional Gmsh-dependent
  tests may be reported as `SKIP` / NOT RUN; unrelated tests continue.
- `FAIL`: a discovered executable could not be launched, returned an error,
  or reported a version other than 4.15.2. This is a validation failure, not
  an optional missing-dependency skip.
- `SKIP` is a test disposition, not an installation state: it records that
  a Gmsh-dependent test was not run because the state was UNAVAILABLE.

The GUI capability snapshot maps these states to its existing presentation
vocabulary (`available`, `not_found`, and `failed`) while retaining the
verified executable path, reported version, and diagnostic detail. This keeps
existing GUI consumers compatible while centralizing the actual Gmsh decision.

The platform installer remains a separate adapter: Linux uses the official
archive, macOS accepts Homebrew only when it provides the exact official
release version and otherwise uses its official DMG, and Windows uses the
official ZIP. Cache identity includes platform, architecture, and pinned
version; the cache is always re-probed before use. The installer exports
the same `GMSH_EXECUTABLE` contract regardless of installation source.

## Mesh-generation CLI preflight

The STL-to-Gmsh volume-mesh CLI also calls `tools.oneflow_gui.gmsh_runtime.probe_gmsh`
before converting the input geometry or launching mesh generation. An explicit
`--gmsh` executable path or command name is resolved first and then passed
through the same pinned-version probe; the default path uses the shared
executable discovery service. A missing executable is a preflight
`UNAVAILABLE` error for this required operation, while an executable that
cannot launch or reports a version other than 4.15.2 is a hard `FAIL`.
The run report records the verified executable path, and the mesh command
never starts with an unverified Gmsh binary.
