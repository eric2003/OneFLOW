"""Tests for the registered variable-diameter straight-pipe STL producer."""
from __future__ import annotations

import importlib.util
import json
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[4]
GENERATOR = (
    ROOT / "grid/stl_to_gmsh/3d/pipe/straight_variable_diameter/geometry/python/"
    "generate_variable_diameter_pipe.py"
)
SPEC = importlib.util.spec_from_file_location("oneflow_variable_diameter_pipe_test", GENERATOR)
MODULE = importlib.util.module_from_spec(SPEC)
assert SPEC is not None and SPEC.loader is not None
SPEC.loader.exec_module(MODULE)


class VariableDiameterPipeGeometryTest(unittest.TestCase):
    def test_default_surface_is_closed_oriented_and_has_three_named_regions(self):
        vertices, faces, labels = MODULE.build_surface()
        metrics = MODULE.inspect_surface(vertices, faces)
        self.assertTrue(metrics["watertight"], metrics)
        self.assertGreater(metrics["signed_volume"], 0.0)
        self.assertEqual(metrics["connected_component_count"], 1)
        self.assertEqual(set(labels), {"wall", "inflow", "outflow"})
        self.assertEqual(labels.count("inflow"), 48)
        self.assertEqual(labels.count("outflow"), 48)
        self.assertEqual(labels.count("wall"), 2 * 4 * 48)

    def test_generate_writes_checksum_bound_regions_and_volume_report(self):
        with tempfile.TemporaryDirectory() as directory:
            output = Path(directory) / "variable_diameter_pipe.stl"
            report = MODULE.generate(output)
            self.assertTrue(output.is_file())
            self.assertTrue(report["manifest"].is_file())
            self.assertTrue(report["region_manifest_path"].is_file())
            manifest = json.loads(report["manifest"].read_text(encoding="utf-8"))
            self.assertEqual(manifest["geometry"], "pipe_straight_variable_diameter")
            self.assertEqual(
                set(manifest["patch_triangle_indices"]), {"wall", "inflow", "outflow"}
            )
            self.assertTrue(manifest["surface"]["watertight"])
            self.assertLess(manifest["surface"]["relative_volume_error"], 0.03)
            regions = json.loads(
                report["region_manifest_path"].read_text(encoding="utf-8")
            )
            self.assertEqual(set(regions["regions"]), {"wall", "inflow", "outflow"})
            self.assertEqual(
                regions["closed_surface_sha256"], manifest["stl_sha256"]
            )

    def test_profile_validation_rejects_non_monotonic_or_nonpositive_data(self):
        with self.assertRaisesRegex(ValueError, "strictly increasing"):
            MODULE.validate_profile(((0, 0.5), (2, 0.4), (2, 0.3)))
        with self.assertRaisesRegex(ValueError, "positive"):
            MODULE.validate_profile(((0, 0.5), (10, 0.0)))
        with self.assertRaisesRegex(ValueError, "first profile station"):
            MODULE.validate_profile(((1, 0.5), (10, 0.3)))

    def test_stage_registry_exposes_generator_to_mesh_generation_workbench(self):
        from tools.oneflow_gui.mesh_stage_registry import (
            build_stage_generator_command,
            discover_mesh_stage_cases,
        )

        definition = next(
            case for case in discover_mesh_stage_cases(ROOT)
            if case["id"] == "pipe_straight_variable_diameter"
        )
        self.assertEqual(definition["stages"][0]["status"], "READY")
        script, arguments, output = build_stage_generator_command(
            definition, ROOT, Path("generated")
        )
        self.assertEqual(script, GENERATOR.resolve())
        self.assertEqual(output, Path("generated") / definition["id"] / "variable_diameter_pipe.stl")
        self.assertIn("--profile", arguments)
        self.assertIn("0:0.5,2:0.5,5:0.35,8:0.25,10:0.25", arguments)


if __name__ == "__main__":
    unittest.main()
