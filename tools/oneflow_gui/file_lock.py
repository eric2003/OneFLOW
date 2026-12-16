"""Portable inter-process file locking for GUI runtime services."""

from __future__ import annotations

import os
from contextlib import contextmanager
from pathlib import Path
from typing import Iterator


@contextmanager
def exclusive_file_lock(
    path: Path,
    *,
    platform_name: str | None = None,
) -> Iterator[None]:
    """Hold an exclusive lock on one byte of a persistent lock file.

    The lock is advisory: all participants must use this helper and the same
    lock-file path. The file is retained so processes always coordinate through
    the same filesystem object. platform_name is a test seam only.
    """
    lock_path = Path(path)
    lock_path.parent.mkdir(parents=True, exist_ok=True)
    platform_value = (platform_name or os.name).lower()

    with lock_path.open("a+b") as stream:
        stream.seek(0, os.SEEK_END)
        if stream.tell() == 0:
            stream.write(b"\0")
            stream.flush()
        stream.seek(0)

        if platform_value in {"nt", "windows"}:
            import msvcrt

            msvcrt.locking(stream.fileno(), msvcrt.LK_LOCK, 1)
            try:
                yield
            finally:
                stream.seek(0)
                msvcrt.locking(stream.fileno(), msvcrt.LK_UNLCK, 1)
        else:
            import fcntl

            fcntl.flock(stream.fileno(), fcntl.LOCK_EX)
            try:
                yield
            finally:
                fcntl.flock(stream.fileno(), fcntl.LOCK_UN)

