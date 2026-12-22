from __future__ import annotations

import importlib.util
import hashlib
import json
import os
import shutil
import struct
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[4]
from grid.stl_to_gmsh.converter import inspect_msh4
RUNNER = (
    ROOT / "grid/stl_to_gmsh/3d/pipe_tee/circular_duct/"
    "automatic_tetrahedra/occ_native/run_cpp_case.py"
)
SPEC = importlib.util.spec_from_file_location("circular_tee_occ_native_cpp", RUNNER)
assert SPEC and SPEC.loader
MODULE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(MODULE)

CLI = os.environ.get("ONEFLOW_GEOMETRY_EXECUTABLE", "")
HAS_NATIVE_CLI = bool(CLI and Path(CLI).is_file())
HAS_GMSH = bool(shutil.which("gmsh"))


@unittest.skipUnless(HAS_NATIVE_CLI and HAS_GMSH, "Native geometry CLI and Gmsh are required")
class CircularTeeOccNativeCppTest(unittest.TestCase):
    def test_native_cpp_manual_stl_alias_completes_volume_pipeline(self):
        route_runner = (
            ROOT / "grid/stl_to_gmsh/3d/pipe_tee/circular_duct/"
            "automatic_tetrahedra/run_native_cpp_route.py"
        )
        spec = importlib.util.spec_from_file_location(
            "circular_tee_manual_stl_native_cpp", route_runner
        )
        self.assertIsNotNone(spec)
        self.assertIsNotNone(spec.loader)
        native_route = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(native_route)

        with tempfile.TemporaryDirectory() as temporary:
            mesh = native_route.run_case(
                "manual_stl", Path(temporary), gmsh=shutil.which("gmsh"),
                mesh_size=3.0, operating_mode="main_inlets", executable=Path(CLI),
            )
            summary = inspect_msh4(mesh)
            self.assertGreater(summary["tetrahedron_elements"], 0)
            self.assertEqual(
                {
                    (item["dimension"], item["name"])
                    for item in summary["physical_groups"]
                },
                {
                    (2, "wall"), (2, "main_left_inflow"),
                    (2, "main_right_inflow"), (2, "branch_outflow"),
                    (3, "fluid_domain"),
                },
            )
            native_report = json.loads(
                (Path(temporary) / "results" / "circular_tee.report.json")
                .read_text(encoding="utf-8")
            )
            self.assertEqual(native_report["status"], "success")
            self.assertTrue(native_report["validated"])
            self.assertEqual(native_report["operating_mode"], "main_inlets")
            events = [
                json.loads(line)
                for line in (
                    Path(temporary) / "results" / "circular_tee.events.jsonl"
                ).read_text(encoding="utf-8").splitlines()
            ]
            self.assertTrue(events)
            self.assertIn("PASS", {event["status"] for event in events})

    def test_native_cpp_occ_native_route_matches_all_operating_modes(self):
        expected = {
            "main_left_branch_inlets": {
                (2, "wall"), (2, "main_left_inflow"),
                (2, "branch_inflow"), (2, "main_right_outflow"),
                (3, "fluid_domain"),
            },
            "main_inlets": {
                (2, "wall"), (2, "main_left_inflow"),
                (2, "main_right_inflow"), (2, "branch_outflow"),
                (3, "fluid_domain"),
            },
            "branch_inlet": {
                (2, "wall"), (2, "main_left_outflow"),
                (2, "main_right_outflow"), (2, "branch_inflow"),
                (3, "fluid_domain"),
            },
        }
        for mode, groups in expected.items():
            with self.subTest(operating_mode=mode), tempfile.TemporaryDirectory() as temporary:
                mesh = MODULE.run_case(
                    Path(temporary), gmsh=shutil.which("gmsh"), mesh_size=1.5,
                    operating_mode=mode, executable=Path(CLI),
                )
                summary = inspect_msh4(mesh)
                actual = {
                    (item["dimension"], item["name"])
                    for item in summary["physical_groups"]
                }
                self.assertEqual(actual, groups)
                self.assertGreater(summary["tetrahedron_elements"], 0)
                self.assertGreater(summary["triangle_elements"], 0)
                report = json.loads(
                    mesh.with_suffix(".route-report.json").read_text(encoding="utf-8")
                )
                self.assertEqual(report["implementation"], "native_cpp_geometry")
                self.assertEqual(report["operating_mode"], mode)
                self.assertTrue(report["validated"])

                # Native C++ owns the final STL serialization on this route.
                surface_path = Path(report["surface_file"])
                surface_bytes = surface_path.read_bytes()
                self.assertGreaterEqual(len(surface_bytes), 84)
                triangle_count = struct.unpack_from("<I", surface_bytes, 80)[0]
                self.assertEqual(len(surface_bytes), 84 + 50 * triangle_count)
                manifest_path = Path(report["region_manifest"])
                manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
                self.assertEqual(
                    manifest["closed_surface_sha256"],
                    hashlib.sha256(surface_bytes).hexdigest(),
                )
                for record in (*manifest["regions"].values(),
                               *manifest["subregions"].values()):
                    artifact = manifest_path.parent / record["file"]
                    self.assertTrue(artifact.is_file())
                    self.assertEqual(
                        record["sha256"],
                        hashlib.sha256(artifact.read_bytes()).hexdigest(),
                    )


if __name__ == "__main__":
    unittest.main()
