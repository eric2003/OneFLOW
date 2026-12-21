# CI Gmsh Setup

The cross-platform CI setup pins Gmsh to **4.15.2**. The installer in
`.github/actions/setup-gmsh/action.yml` must verify the downloaded archive and
the executable version before enabling Gmsh integration tests.

## Platform installation contract

- **Linux:** download the official Linux archive, verify its SHA-256 sidecar,
  extract it into the runner cache, and verify `gmsh --version`.
- **Windows:** download the official Windows ZIP, extract it into the runner
  cache, and verify `gmsh.exe --version`.
- **macOS:** download the architecture-matched official DMG, verify its
  SHA-256 sidecar, attach it as a read-only device without automatic mounting,
  mount the HFS+ data partition separately with `diskutil`, copy the
  `Gmsh.app` bundle into the runner cache, then unmount/eject and verify
  `Contents/MacOS/gmsh --version`.

The macOS attach and filesystem mount operations are deliberately separate.
A valid DMG can be attached even when Disk Arbitration's automatic mount path
fails on a hosted Apple Silicon runner. Keeping the two operations separate
also makes diagnostics identify whether device attachment or filesystem
mounting failed.

## Failure behavior

A missing download, checksum mismatch, attach/mount failure, missing app bundle,
or version mismatch is a hard setup failure. CI must not silently skip mesh
integration tests or substitute an unpinned Homebrew version. Diagnostic output
should include the failing operation and relevant disk-image/device details,
without suppressing the native command's stderr.

The setup action is shared by Linux, Windows, and macOS workflows; platform
specifics belong only in the corresponding installation branch.
