"""Small host-platform selector shared by GUI runtime capability services."""

from __future__ import annotations

import os
import sys


def platform_key(system_platform: str, os_name: str) -> str:
    """Normalize interpreter platform identifiers without guessing unknown OSes."""
    value = system_platform.lower()
    if value == "darwin":
        return "darwin"
    if value.startswith("linux"):
        return "linux"
    if os_name.lower() == "nt":
        return "windows"
    return value


def current_platform_key() -> str:
    """Return the normalized platform key for the current Python process."""
    return platform_key(sys.platform, os.name)
