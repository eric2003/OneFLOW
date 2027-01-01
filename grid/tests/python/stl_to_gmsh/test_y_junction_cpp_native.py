"""Mainline integration contract for the native C++ Crawford OCC geometry CORE."""
from __future__ import annotations

import os
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
import unittest

ROOT = Path(__file__).resolve().parents[4]
CASE_ROOT = ROOT / "grid/stl_to_gmsh/3d/pipe_y_junction/crawford_2005"
BENCHMARK = CASE_ROOT / "automatic_tetrahedra/benchmark.json"


class CrawfordYJunctionCppNativeTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        configured = os.environ.get("ONEFLOW_GEOMETRY_EXECUTABLE", "").strip()
        if not configured:
            raise RuntimeError(
                "ONEFLOW_GEOMETRY_EXECUTABLE must point to the CMake-built "
                "OneFLOW_Geometry_CLI for this integration test."
            )
        cls.executable = Path(configured).expanduser().resolve()
        if not cls.executable.is_file():
            raise FileNotFoundError(cls.executable)

    def test_cpp_cut_request_executes_three_port_core_and_records_cpp_events(self):
        """Exercise the generic native cutter with Y-junction port identities."""
        import json

        source = ROOT / "tests/fixtures/geometry/three_port_rectangular_tee.stl"
        with TemporaryDirectory(prefix="oneflow-yj-cpp-cut-request-") as temporary:
            directory = Path(temporary)
            request = directory / "planes.json"
            output = directory / "cut"
            events = directory / "events" / "surface_cut.events.jsonl"
            planes = [
                {
                    "name": "leg_1", "point": [-2.0, 0.0, 0.0],
                    "normal": [1.0, 0.0, 0.0], "keep_positive": True,
                    "boundary": {"subregion_name": "leg_1_outflow", "parent_region": "outflow"},
                },
                {
                    "name": "leg_2", "point": [0.0, 2.0, 0.0],
                    "normal": [0.0, 1.0, 0.0], "keep_positive": False,
                    "boundary": {"subregion_name": "leg_2_outflow", "parent_region": "outflow"},
                },
                {
                    "name": "leg_3", "point": [2.0, 0.0, 0.0],
                    "normal": [1.0, 0.0, 0.0], "keep_positive": False,
                    "boundary": {"subregion_name": "leg_3_inflow", "parent_region": "inflow"},
                },
            ]
            request.write_text(json.dumps({
                "schema": "oneflow.generic-multi-plane-cut-request",
                "version": 1,
                "planes": planes,
                "tolerance": 1.0e-9,
                "generate_caps": True,
                "regenerate_coincident_caps": True,
            }), encoding="utf-8")
            completed = subprocess.run(
                [
                    str(self.executable), "cut-request",
                    "--input", str(source),
                    "--request", str(request),
                    "--output-directory", str(output),
                    "--events", str(events),
                    "--implementation-id",
                    "pipe_y_junction.crawford_2005.generic_planar_cut.cpp",
                    "--stage-id", "surface_cut",
                ],
                cwd=ROOT, check=True, capture_output=True, text=True, timeout=60,
            )
            self.assertIn("language=CPP role=CORE stage=surface_cut", completed.stdout)
            self.assertIn("status=PASS", completed.stdout)
            self.assertTrue((output / "closed_surface.stl").is_file())
            self.assertTrue((output / "region_manifest.json").is_file())
            report = json.loads((output / "cut_report.json").read_text(encoding="utf-8"))
            self.assertEqual(report["plane_count"], 3)
            self.assertTrue(report["closed_surface_is_closed"])
            manifest = json.loads(
                (output / "region_manifest.json").read_text(encoding="utf-8")
            )
            self.assertEqual(
                set(manifest["subregions"]),
                {"leg_1_outflow", "leg_2_outflow", "leg_3_inflow"},
            )
            self.assertEqual(manifest["subregions"]["leg_3_inflow"]["parent_region"], "inflow")
            self.assertEqual(manifest["subregions"]["leg_1_outflow"]["parent_region"], "outflow")
            self.assertTrue((output / "leg_1_outflow.stl").is_file())
            self.assertTrue((output / "leg_2_outflow.stl").is_file())
            self.assertTrue((output / "leg_3_inflow.stl").is_file())
            records = [
                json.loads(line) for line in events.read_text(encoding="utf-8").splitlines()
            ]
            self.assertEqual([record["event"] for record in records], ["stage_start", "stage_end"])
            self.assertTrue(all(record["language"] == "cpp" for record in records))
            self.assertTrue(all(record["role"] == "core" for record in records))
            self.assertEqual(records[-1]["status"], "PASS")

    def test_cpp_core_generates_both_benchmark_flow_geometries(self):
        expected = {
            "dividing": (
                "Cylinder(3) = {0,0,0,1270,0,0,12.7};",
                'Physical Surface("leg_1_outflow", 2)',
                'Physical Surface("leg_2_outflow", 3)',
                'Physical Surface("leg_3_inflow", 4)',
            ),
            "combining": (
                "Cylinder(3) = {0,0,0,1778,0,0,12.7};",
                'Physical Surface("leg_1_inflow", 2)',
                'Physical Surface("leg_2_inflow", 3)',
                'Physical Surface("leg_3_outflow", 4)',
            ),
        }
        with TemporaryDirectory(prefix="oneflow-crawford-cpp-") as temporary:
            directory = Path(temporary)
            for flow, required in expected.items():
                output = directory / f"{flow}.geo"
                completed = subprocess.run(
                    [
                        str(self.executable), "crawford-y-junction-geometry",
                        "--benchmark", str(BENCHMARK),
                        "--flow-configuration", flow,
                        "--mesh-size-mm", "5.08",
                        "--output", str(output),
                    ],
                    cwd=ROOT, check=True, capture_output=True, text=True, timeout=60,
                )
                self.assertIn("PASS:", completed.stdout)
                self.assertTrue(output.is_file())
                geo = output.read_text(encoding="ascii")
                self.assertIn("Mesh.MshFileVersion = 4.1;", geo)
                self.assertIn("BooleanIntersection", geo)
                self.assertIn("BooleanUnion", geo)
                self.assertIn("If (#core[] != 1)", geo)
                self.assertIn("If (#fluid[] != 1)", geo)
                self.assertIn('Physical Surface("wall",1)', geo)
                self.assertIn('Physical Volume("fluid_domain",1)', geo)
                for fragment in required:
                    self.assertIn(fragment, geo)
                for port in ("leg_1", "leg_2", "leg_3"):
                    self.assertIn(f"If (#{port}[] != 1)", geo)


if __name__ == "__main__":
    unittest.main()
