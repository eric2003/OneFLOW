"""Unit tests for preserve-first adaptive S-bend parametrization selection."""
from __future__ import annotations

import importlib.util
import tempfile
import unittest
from pathlib import Path
from unittest import mock

SCRIPT = (
    Path(__file__).resolve().parents[4]
    / "grid/stl_to_gmsh/3d/pipe_bend/s_bend/parametrization/compare_parametrization.py"
)
SPEC = importlib.util.spec_from_file_location("s_bend_parametrization", SCRIPT)
PARAMETRIZATION = importlib.util.module_from_spec(SPEC)
assert SPEC and SPEC.loader
SPEC.loader.exec_module(PARAMETRIZATION)


class AdaptiveParametrizationSelectionTest(unittest.TestCase):
    def test_only_explicit_gmsh_parametrization_errors_trigger_fallback(self):
        report = {
            "stages": {"gmsh": {"status": "FAIL"}},
            "gmsh_stderr_tail": "Error: Could not create geometry for surface 12",
        }
        self.assertTrue(PARAMETRIZATION._is_parametrization_failure(report))

    def test_generic_gmsh_mesh_failure_does_not_trigger_fallback(self):
        report = {
            "stages": {"gmsh": {"status": "FAIL"}},
            "gmsh_stderr_tail": "Error: 3D mesh generation failed",
        }
        self.assertFalse(PARAMETRIZATION._is_parametrization_failure(report))

    def test_non_gmsh_failure_does_not_trigger_fallback(self):
        report = {
            "stages": {"geometry": {"status": "FAIL"}},
            "gmsh_stderr_tail": "Could not create geometry",
        }
        self.assertFalse(PARAMETRIZATION._is_parametrization_failure(report))

    def _inputs(self, root: Path):
        stl = root / "s_bend.stl"
        manifest = root / "region_manifest_unified.json"
        stl.write_bytes(b"test-stl")
        manifest.write_text("{}", encoding="utf-8")
        return stl, manifest

    def test_successful_whole_region_route_skips_classification(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            stl, manifest = self._inputs(root)
            with (
                mock.patch.object(
                    PARAMETRIZATION, "generate_volume_mesh",
                    return_value={"validated": True, "status": "PASS"},
                ),
                mock.patch.object(PARAMETRIZATION, "_run_classified_patches") as fallback,
            ):
                report = PARAMETRIZATION.run_adaptive(
                    stl, manifest, root / "out", "gmsh", 0.3, 30
                )
            fallback.assert_not_called()
            self.assertEqual(report["status"], "PASS")
            self.assertEqual(
                report["selected_route"], "whole_wall_reparametrization"
            )
            self.assertEqual(
                [attempt["route"] for attempt in report["attempts"]],
                ["whole_wall_reparametrization"],
            )

    def test_parametrization_failure_uses_classified_patch_fallback(self):
        whole_report = {
            "status": "FAIL",
            "stages": {"gmsh": {"status": "FAIL"}},
            "gmsh_stderr_tail": "Could not create geometry for surface 4",
        }
        patch_report = {"status": "PASS", "validated": True}
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            stl, manifest = self._inputs(root)
            with (
                mock.patch.object(
                    PARAMETRIZATION, "generate_volume_mesh",
                    side_effect=RuntimeError("Gmsh parametrization failed"),
                ),
                mock.patch.object(
                    PARAMETRIZATION, "_read_report", return_value=whole_report
                ),
                mock.patch.object(
                    PARAMETRIZATION, "_run_classified_patches",
                    return_value=patch_report,
                ) as fallback,
            ):
                report = PARAMETRIZATION.run_adaptive(
                    stl, manifest, root / "out", "gmsh", 0.3, 30
                )
            fallback.assert_called_once()
            self.assertEqual(report["status"], "PASS")
            self.assertEqual(
                report["selected_route"], "gmsh_classified_wall_patches"
            )
            self.assertEqual(len(report["attempts"]), 2)

    def test_unrelated_whole_region_failure_is_not_hidden_by_fallback(self):
        unrelated_report = {
            "status": "FAIL",
            "stages": {"gmsh": {"status": "FAIL"}},
            "gmsh_stderr_tail": "Error: 3D mesh generation failed",
        }
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            stl, manifest = self._inputs(root)
            with (
                mock.patch.object(
                    PARAMETRIZATION, "generate_volume_mesh",
                    side_effect=RuntimeError("Gmsh mesh generation failed"),
                ),
                mock.patch.object(
                    PARAMETRIZATION, "_read_report", return_value=unrelated_report
                ),
                mock.patch.object(PARAMETRIZATION, "_run_classified_patches") as fallback,
            ):
                report = PARAMETRIZATION.run_adaptive(
                    stl, manifest, root / "out", "gmsh", 0.3, 30
                )
            fallback.assert_not_called()
            self.assertEqual(report["status"], "FAIL")
            self.assertIsNone(report["selected_route"])
            self.assertEqual(len(report["attempts"]), 1)


if __name__ == "__main__":
    unittest.main()
