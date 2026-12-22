# CI Gmsh Setup

The cross-platform CI setup pins Gmsh to **4.15.2**. The installer in
`.github/actions/setup-gmsh/action.yml` must verify the downloaded archive and
the executable version before enabling Gmsh integration tests.

## Platform installation contract

- **Linux:** download the official Linux archive, verify its SHA-256 sidecar,
  extract it into the runner cache, and verify `gmsh --version`.
- **Windows:** download the official Windows ZIP, extract it into the runner
  cache, and verify `gmsh.exe --version`.
- **macOS:** download the architecture-matched official DMG and verify its
  SHA-256 sidecar. The DMG embeds a software license agreement, so the
  non-interactive installer supplies the explicit `Y\n` acceptance response
  to `hdiutil` with `PAGER=cat`. It then attaches the image as a read-only
  device without automatic mounting, mounts the HFS+ data partition separately
  with `diskutil`, copies the `Gmsh.app` bundle into the runner cache, and
  unmounts/ejects before verifying `Contents/MacOS/gmsh --version`.

The license response is necessary because an unattended `hdiutil attach`
otherwise waits for interactive acceptance and exits with
`hdiutil: attach canceled`. The device attach and filesystem mount remain
separate so diagnostics can distinguish license/attach failures from
filesystem mount failures.

## Failure behavior

A missing download, checksum mismatch, attach/mount failure, missing app bundle,
or version mismatch is a hard setup failure. CI must not silently skip mesh
integration tests or substitute an unpinned Homebrew version. Diagnostic output
should include the failing operation and relevant disk-image/device details,
without suppressing the native command's stderr.

The setup action is shared by Linux, Windows, and macOS workflows; platform
specifics belong only in the corresponding installation branch.
