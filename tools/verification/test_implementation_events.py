"""Regression tests for append-only implementation stage event streams."""
from __future__ import annotations

import json
import tempfile
import unittest
from pathlib import Path

from tools.verification.implementation_events import (
    ImplementationStageEvent, prepare_implementation_event_directory,
    refresh_implementation_event_directory,
)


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

    def test_hybrid_mode_keeps_mode_and_core_language_distinct(self):
        with tempfile.TemporaryDirectory() as temporary:
            event_path = Path(temporary) / "events" / "surface_cut.events.jsonl"
            with ImplementationStageEvent(
                event_path,
                "surface_cut",
                language="cpp",
                implementation_id="diffuser.generic_planar_cut.hybrid",
                module="OneFLOW_Geometry_CLI",
                mode="HYBRID",
            ):
                pass
            records = [
                json.loads(line)
                for line in event_path.read_text(encoding="utf-8").splitlines()
            ]
            self.assertEqual({record["mode"] for record in records}, {"HYBRID"})
            self.assertEqual({record["language"] for record in records}, {"cpp"})
            log = (event_path.parent / "implementation_execution.log").read_text(
                encoding="utf-8"
            )
            self.assertIn("mode=HYBRID language=CPP", log)

    def test_keyboard_interrupt_closes_stage_as_interrupted(self):
        with tempfile.TemporaryDirectory() as temporary:
            event_path = Path(temporary) / "events" / "interrupted.events.jsonl"
            with self.assertRaises(KeyboardInterrupt):
                with ImplementationStageEvent(
                    event_path, "volume_mesh_generation",
                    implementation_id="pipe_bend.90_degree.occ_native",
                    module="test_route",
                ):
                    raise KeyboardInterrupt("user interrupted the route")

            records = [
                json.loads(line)
                for line in event_path.read_text(encoding="utf-8").splitlines()
            ]
            self.assertEqual(
                [(record["event"], record["status"]) for record in records],
                [("stage_start", "RUNNING"), ("stage_end", "INTERRUPTED")],
            )

    def test_route_refresh_clears_only_direct_event_records(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary) / "events"
            root.mkdir()
            (root / "old.events.jsonl").write_text("stale\\n", encoding="utf-8")
            (root / "implementation_execution.log").write_text("stale\\n", encoding="utf-8")
            (root / "keep.txt").write_text("keep\\n", encoding="utf-8")
            nested = root / "component"
            nested.mkdir()
            (nested / "component.events.jsonl").write_text("nested evidence\\n", encoding="utf-8")

            prepared = refresh_implementation_event_directory(root)

            self.assertEqual(prepared, root)
            self.assertTrue(root.is_dir())
            self.assertFalse((root / "old.events.jsonl").exists())
            self.assertFalse((root / "implementation_execution.log").exists())
            self.assertEqual((root / "keep.txt").read_text(encoding="utf-8"), "keep\\n")
            self.assertEqual(
                (nested / "component.events.jsonl").read_text(encoding="utf-8"),
                "nested evidence\\n",
            )

    def test_prepared_directory_still_accepts_multiple_stage_lifecycles(self):
        with tempfile.TemporaryDirectory() as temporary:
            events = prepare_implementation_event_directory(Path(temporary) / "events")
            for stage in ("source_geometry_generation", "surface_validation"):
                with ImplementationStageEvent(
                    events / f"{stage}.events.jsonl", stage,
                    implementation_id="pipe_bend.90_degree.occ_native",
                    module="test_route",
                ):
                    pass
            self.assertEqual(
                len((events / "implementation_execution.log").read_text(
                    encoding="utf-8"
                ).splitlines()),
                4,
            )


if __name__ == "__main__":
    unittest.main()
