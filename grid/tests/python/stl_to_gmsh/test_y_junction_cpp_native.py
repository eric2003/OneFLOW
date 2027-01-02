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
            raise unittest.SkipTest(
                "Native C++ integration requires the CMake-built "
                "OneFLOW_Geometry_CLI; run this test from the native CLI build job."
            )
        cls.executable = Path(configured).expanduser().resolve()
        if not cls.executable.is_file():
            raise FileNotFoundError(cls.executable)

    def test_cpp_cut_request_executes_three_port_core_and_records_cpp_events(self):
        """Exercise both flow-role mappings with stable geometric port identities."""
        import json

        source = ROOT / "tests/fixtures/geometry/three_port_rectangular_tee.stl"
        flow_roles = {
            "dividing": {
                "leg_1": "outflow", "leg_2": "outflow", "leg_3": "inflow",
            },
            "combining": {
                "leg_1": "inflow", "leg_2": "inflow", "leg_3": "outflow",
            },
        }
        plane_geometry = (
            ("leg_1", [-2.0, 0.0, 0.0], [1.0, 0.0, 0.0], True),
            ("leg_2", [0.0, 2.0, 0.0], [0.0, 1.0, 0.0], False),
            ("leg_3", [2.0, 0.0, 0.0], [1.0, 0.0, 0.0], False),
        )
        with TemporaryDirectory(prefix="oneflow-yj-cpp-cut-request-") as temporary:
            directory = Path(temporary)
            for flow, roles in flow_roles.items():
                request = directory / f"{flow}.planes.json"
                output = directory / flow / "cut"
                events = directory / flow / "events" / "surface_cut.events.jsonl"
                planes = [
                    {
                        "name": port,
                        "point": point,
                        "normal": normal,
                        "keep_positive": keep_positive,
                        "boundary": {
                            "subregion_name": f"{port}_{roles[port]}",
                            "parent_region": roles[port],
                        },
                    }
                    for port, point, normal, keep_positive in plane_geometry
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
                report = json.loads((output / "cut_report.json").read_text(encoding="utf-8"))
                self.assertEqual(report["plane_count"], 3)
                self.assertTrue(report["closed_surface_is_closed"])
                self.assertTrue(report["generate_caps"])
                self.assertTrue(report["regenerate_coincident_caps"])
                self.assertEqual(report["source_vertex_policy"], "preserve")
                self.assertEqual(
                    set(report["caps"]),
                    {f"{port}_{role}" for port, role in roles.items()},
                )
                manifest = json.loads(
                    (output / "region_manifest.json").read_text(encoding="utf-8")
                )
                expected_subregions = {
                    f"{port}_{role}" for port, role in roles.items()
                }
                self.assertEqual(set(manifest["subregions"]), expected_subregions)
                for port, role in roles.items():
                    record = manifest["subregions"][f"{port}_{role}"]
                    self.assertEqual(record["parent_region"], role)
                    self.assertTrue((output / record["file"]).is_file())
                    cap = manifest["cutting_planes"][port]
                    self.assertGreater(cap["cap_triangle_count"], 0)
                    self.assertIs(cap["cap_reused_from_source"], False)
                    self.assertTrue((output / cap["cap_file"]).is_file())
                    cap_status = report["caps"][f"{port}_{role}"]
                    self.assertIs(cap_status["generated"], True)
                    self.assertIs(cap_status["reused_from_source"], False)
                    self.assertIs(cap_status["omitted"], False)
                records = [
                    json.loads(line)
                    for line in events.read_text(encoding="utf-8").splitlines()
                ]
                self.assertEqual(
                    [record["event"] for record in records],
                    ["stage_start", "stage_end"],
                )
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
