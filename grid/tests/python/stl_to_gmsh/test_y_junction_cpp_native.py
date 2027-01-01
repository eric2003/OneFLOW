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

    def test_cpp_core_generates_both_benchmark_flow_geometries(self):
        expected = {
            "dividing": (
                "Cylinder(3) = {0,0,0,1270,0,0,12.7};",
                'Physical Surface("leg_1_outflow", 2)',
                'Physical Surface("leg_2_outflow", 3)',
                'Physical Surface("leg_3_inflow", 4)',
            ),
            "combining": (
                "Cylinder(3) = {0,0,0,635,-1100.182,0,12.7};",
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
