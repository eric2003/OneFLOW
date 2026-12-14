"""Native desktop integration helpers for the OneFLOW GUI."""

from __future__ import annotations

import os
import subprocess
import sys
from collections.abc import Callable
from pathlib import Path
from typing import Any


def open_directory(
    path: Path | str,
    *,
    platform_name: str | None = None,
    startfile: Callable[[str], Any] | None = None,
    process_launcher: Callable[..., Any] | None = None,
) -> Any:
    """Open a directory with the operating system's registered file handler.

    Windows uses the shell association, macOS uses `open`, and Linux uses
    `xdg-open`. POSIX launchers are detached from the GUI process.
    """
    target = Path(path).expanduser().resolve()
    platform_value = (platform_name or sys.platform).lower()

    if platform_value in {"win32", "nt", "windows"}:
        opener = startfile or os.startfile
        opener(str(target))
        return None

    command = "open" if platform_value == "darwin" else "xdg-open"
    launcher = process_launcher or subprocess.Popen
    return launcher(
        [command, str(target)],
        stdin=subprocess.DEVNULL,
        stdout=subprocess.DEVNULL,
        stderr=subprocess.DEVNULL,
        start_new_session=True,
    )
