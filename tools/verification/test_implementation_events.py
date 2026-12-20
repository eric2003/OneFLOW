"""Regression tests for append-only implementation stage event streams."""
from __future__ import annotations

import json
import tempfile
import unittest
from pathlib import Path

from tools.verification.implementation_events import ImplementationStageEvent


class ImplementationStageEventTest(unittest.TestCase):
    def test_sequential_stages_append_without_erasing_prior_lifecycle(self):
        with tempfile.TemporaryDirectory() as temporary:
            event_path = Path(temporary) / "events" / "stages.jsonl"
            with ImplementationStageEvent(
                event_path,
                "source_stl_generation",
                implementation_id="square.manual_stl",
                module="square_provider",
            ):
                pass

            with self.assertRaisesRegex(RuntimeError, "deliberate failure"):
                with ImplementationStageEvent(
                    event_path,
                    "surface_validation",
                    implementation_id="square.manual_stl",
                    module="square_provider",
                ):
                    raise RuntimeError("deliberate failure")

            records = [
                json.loads(line)
                for line in event_path.read_text(encoding="utf-8").splitlines()
            ]
            self.assertEqual(
                [(record["stage"], record["event"], record["status"]) for record in records],
                [
                    ("source_stl_generation", "stage_start", "RUNNING"),
                    ("source_stl_generation", "stage_end", "PASS"),
                    ("surface_validation", "stage_start", "RUNNING"),
                    ("surface_validation", "stage_end", "FAIL"),
                ],
            )
            execution_log = event_path.parent / "implementation_execution.log"
            self.assertEqual(
                len(execution_log.read_text(encoding="utf-8").splitlines()), 4
            )


if __name__ == "__main__":
    unittest.main()
