"""Append-only runtime implementation-stage events shared by core Python routes."""
from __future__ import annotations

from contextlib import AbstractContextManager
import json
from pathlib import Path
import time


EVENT_SCHEMA = "oneflow.execution-stage-event"


def prepare_implementation_event_directory(directory: Path) -> Path:
    """Create the shared event directory without deleting existing evidence.

    This helper is safe for nested stage/component producers. Only the route
    boundary may explicitly refresh an invocation's direct event records.
    """
    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    return directory


def refresh_implementation_event_directory(directory: Path) -> Path:
    """Start a new route invocation by clearing only direct event records.

    Call exactly once at the route boundary, before any stage or child process
    begins writing. Nested evidence and unrelated user files are preserved.
    """
    directory = prepare_implementation_event_directory(directory)
    for entry in directory.iterdir():
        if entry.is_file() and (
            entry.name == "implementation_execution.log"
            or entry.name.endswith(".events.jsonl")
        ):
            entry.unlink()
    return directory


class ImplementationStageEvent(AbstractContextManager):
    """Write one complete stage lifecycle to its own existing-contract JSONL file."""

    def __init__(self, path: Path, stage_id: str, language: str = "python",
                 *, implementation_id: str, module: str,
                 mode: str | None = None, role: str = "core") -> None:
        if language not in {"cpp", "python"}:
            raise ValueError(f"unsupported implementation language: {language}")
        self.path = Path(path)
        self.stage_id = stage_id
        self.language = language
        self.implementation_id = implementation_id
        if not isinstance(module, str) or not module.strip():
            raise ValueError("module must be a non-empty Python module name")
        self.module = module
        if role not in {"core", "orchestration", "verification", "dependency"}:
            raise ValueError(f"unsupported implementation role: {role}")
        self.role = role
        if mode is not None and mode not in {"PYTHON", "HYBRID", "CPP"}:
            raise ValueError(f"unsupported implementation mode: {mode}")
        self.mode = mode
        self._closed = False

    def _emit(self, event_kind: str, status: str, message: str) -> None:
        self.path.parent.mkdir(parents=True, exist_ok=True)
        record = {
            "schema": EVENT_SCHEMA,
            "version": 1,
            "language": self.language,
            **({"mode": self.mode} if self.mode is not None else {}),
            "module": self.module,
            "role": self.role,
            "implementation_id": self.implementation_id,
            "stage_id": self.stage_id,
            "event": event_kind,
            "stage": self.stage_id,
            "status": status,
            "timestamp_unix_ms": time.time_ns() // 1_000_000,
            "message": message,
        }
        with self.path.open("a", encoding="utf-8", newline="\n") as stream:
            stream.write(json.dumps(record, ensure_ascii=False, separators=(",", ":")) + "\n")
            stream.flush()
        label = "START" if event_kind == "stage_start" else "END"
        mode_field = f"mode={self.mode} " if self.mode is not None else ""
        line = (
            f"[IMPLEMENTATION][{label}] {mode_field}language={self.language.upper()} "
            f"role={self.role.upper()} stage={self.stage_id} status={status} "
            f"implementation_id={self.implementation_id} module={self.module} message={message}"
        )
        execution_log = self.path.parent / "implementation_execution.log"
        with execution_log.open("a", encoding="utf-8", newline="\n") as stream:
            stream.write(line + "\n")
            stream.flush()
        print(line, flush=True)

    def __enter__(self) -> "ImplementationStageEvent":
        self.path.parent.mkdir(parents=True, exist_ok=True)
        self._emit("stage_start", "RUNNING", f"{self.stage_id} started.")
        return self

    def __exit__(self, exc_type, exc, traceback) -> bool:
        if not self._closed:
            status = (
                "INTERRUPTED"
                if isinstance(exc, (KeyboardInterrupt, SystemExit))
                else "FAIL" if exc is not None else "PASS"
            )
            message = str(exc) if exc is not None else f"{self.stage_id} completed."
            self._emit("stage_end", status, message)
            self._closed = True
        return False
