"""Portable command-line rendering for GUI diagnostics and previews."""

from __future__ import annotations

import os
import shlex
import subprocess
from collections.abc import Sequence


def format_command_arguments(
    arguments: Sequence[str],
    *,
    platform_name: str | None = None,
) -> str:
    """Render an argument vector using the selected host command-line syntax."""
    platform_value = (platform_name or os.name).lower()
    if platform_value in {"nt", "windows"}:
        return subprocess.list2cmdline(list(arguments))
    return shlex.join(str(argument) for argument in arguments)
