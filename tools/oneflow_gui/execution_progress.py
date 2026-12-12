"""Structured progress events shared by workflow adapters and the Qt monitor."""

from __future__ import annotations

import json
from typing import Any

PROGRESS_EVENT_PREFIX = "@@ONEFLOW_PROGRESS "


def parse_progress_event(line: str) -> dict[str, Any] | None:
    """Parse one versioned JSONL progress event; ignore ordinary process output."""
    if not isinstance(line, str) or not line.startswith(PROGRESS_EVENT_PREFIX):
        return None
    try:
        event = json.loads(line[len(PROGRESS_EVENT_PREFIX):])
    except (TypeError, json.JSONDecodeError):
        return None
    if not isinstance(event, dict) or event.get("schema") != "oneflow.execution-progress":
        return None
    if event.get("version") != 1:
        return None
    if not isinstance(event.get("case_id"), str) or not isinstance(event.get("stage_id"), str):
        return None
    if event.get("status") not in {"running", "succeeded", "failed", "cancelled", "skipped"}:
        return None
    return event
