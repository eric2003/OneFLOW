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
  on a cache miss, download the official Windows ZIP, extract it into the
  runner cache, and verify `gmsh.exe --version`.
- **macOS:** restore the extracted official Gmsh application from the
  OneFLOW Actions cache first. On a cache miss, try the standard Homebrew
  formula (`brew install gmsh`) and accept it only when its executable
  reports exactly **4.15.2**. The Homebrew download cache at
  `~/Library/Caches/Homebrew` is separately persisted with an OS/architecture
  cache key. If Homebrew is unavailable, fails to install, or provides a
  different version, fall back to the architecture-matched official DMG.
  Verify the DMG SHA-256 sidecar before attaching it. The DMG embeds a software
  license agreement, so the non-interactive fallback supplies the explicit
  `Y\\n` acceptance response to `hdiutil` with `PAGER=cat`. It then attaches
  the image as a read-only device without automatic mounting, mounts the HFS+
  data partition separately with `diskutil`, copies the `Gmsh.app` bundle
  into the runner cache, and unmounts/ejects before verifying
  `Contents/MacOS/gmsh --version`.

Homebrew is the normal macOS package-manager path, not a new OneFLOW runtime
dependency. The exact-version check prevents a moving Homebrew formula from
silently changing the cross-platform Gmsh contract. The official DMG remains
the pinned-version fallback. The OneFLOW cache stores the verified standalone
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

All three platforms share the same pinned version and output contract:

- `GMSH_EXECUTABLE` points to the verified executable.
- `available=true` means the exact pinned executable was verified and
  Gmsh-dependent tests may run.
- `available=false` means dependent tests must be skipped with an explicit
  reason; it does not certify mesh generation or validation.
- A Gmsh-dependent test failure remains a real CI failure when Gmsh is
  available.

Platform-specific installation mechanics belong only in the corresponding
branch of the shared setup action. Do not weaken mesh acceptance criteria or
mark skipped validation as passed to make a platform workflow green.
