"""Structural tests for the straight circular-pipe historical fixture."""
from __future__ import annotations

import json
import os
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

from grid.stl_to_gmsh.converter import inspect_msh4

ROOT = Path(__file__).resolve().parents[4]
FIXTURE = ROOT / "grid/stl_to_gmsh/3d/fixtures/circular_pipe"
AUTO = FIXTURE / "automatic_tetrahedra"
PYTHON = AUTO / "python"


class CircularPipeFixtureTest(unittest.TestCase):
    def test_catalog_registers_one_python_reference_fixture(self):
        catalog = json.loads((ROOT / "grid/case_catalog.json").read_text(encoding="utf-8"))
        entries = [case for case in catalog["cases"] if case["id"].startswith("stl_to_gmsh_circular_pipe")]
        self.assertEqual([case["id"] for case in entries], ["stl_to_gmsh_circular_pipe"])
        case = entries[0]
        self.assertEqual(case["group"], "STL to Gmsh")
        self.assertIs(case["fixture"], True)
        self.assertEqual(case["directory"], "grid/stl_to_gmsh/3d/fixtures/circular_pipe/automatic_tetrahedra")
        self.assertTrue((ROOT / case["directory"] / "expected.json").is_file())
        self.assertEqual(case["execution"]["kind"], "python")
        self.assertEqual(
            case["execution"]["script"],
            "grid/stl_to_gmsh/3d/fixtures/circular_pipe/automatic_tetrahedra/python/run_case.py",
        )

    def test_fixture_preserves_reference_generator_and_python_mesh_runner(self):
        self.assertTrue((FIXTURE / "geometry/python/generate_circular_pipe.py").is_file())
        self.assertTrue((PYTHON / "run_case.py").is_file())
        self.assertTrue((AUTO / "README.md").is_file())
        self.assertTrue((AUTO / "expected.json").is_file())

    def test_fixture_is_not_registered_as_four_method_routes(self):
        for route in ("manual_stl", "occ_native", "occ_to_stl", "generic_planar_cut"):
            self.assertFalse((AUTO / route).exists(), route)
        for implementation in ("cpp", "hybrid"):
            self.assertFalse((AUTO / implementation).exists(), implementation)
        self.assertFalse((AUTO / "case-lifecycle.json").exists())
        self.assertFalse((AUTO / "run_circular_pipe_python_route.py").exists())

    @unittest.skipUnless(
        os.environ.get("ONEFLOW_RUN_GMSH_TESTS") == "1",
        "Gmsh integration tests are enabled by the dedicated CI job",
    )
    def test_python_reference_generates_valid_msh4_and_stage_evidence(self):
        gmsh = shutil.which("gmsh")
        if not gmsh:
            self.skipTest("verified Gmsh runtime is unavailable")
        with tempfile.TemporaryDirectory(prefix="oneflow-circular-pipe-fixture-") as temporary:
            case_directory = Path(temporary) / "case"
            command = [
                sys.executable,
                str(PYTHON / "run_case.py"),
                "--case-directory",
                str(case_directory),
                "--gmsh",
                gmsh,
                "--mesh-size",
                "0.25",
            ]
            result = subprocess.run(
                command,
                cwd=ROOT,
                text=True,
                capture_output=True,
                check=False,
            )
            self.assertEqual(result.returncode, 0, result.stdout + "\\n" + result.stderr)
            mesh = case_directory / "results/circular_pipe.msh"
            self.assertTrue(mesh.is_file())
            summary = inspect_msh4(mesh)
            self.assertGreater(summary["nodes"], 0)
            self.assertGreater(summary["tetrahedron_elements"], 0)
            groups = {
                (item["dimension"], item["name"])
                for item in summary["physical_groups"]
            }
            self.assertEqual(
                groups,
                {
                    (2, "wall"),
                    (2, "inflow"),
                    (2, "outflow"),
                    (3, "fluid_domain"),
                },
            )
            event_names = {
                path.name for path in (case_directory / "events").glob("*.events.jsonl")
            }
            self.assertTrue(
                {
                    "source_stl_generation.events.jsonl",
                    "volume_mesh_generation.events.jsonl",
                }.issubset(event_names),
                event_names,
            )


if __name__ == "__main__":
    unittest.main()
