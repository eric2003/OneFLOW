from __future__ import annotations

import hashlib
import importlib.util
import json
import os
import shutil
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[4]
RUNNER = (
    ROOT / "grid/stl_to_gmsh/3d/pipe_tee/square_duct/"
    "automatic_tetrahedra/run_square_tee_cpp_case.py"
)
SPEC = importlib.util.spec_from_file_location("square_tee_cpp_case", RUNNER)
assert SPEC and SPEC.loader
MODULE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(MODULE)

class SquarePipeTeeJsonRequestContractTest(unittest.TestCase):
    def test_cpp_cut_adapter_writes_geometry_and_region_mapping_separately(self):
        with tempfile.TemporaryDirectory() as temporary:
            output = Path(temporary) / "cut"
            events_file = Path(temporary) / "surface_cut.events.jsonl"
            command = MODULE._cut_command(
                Path("OneFLOW_Geometry_CLI"), Path("source.stl"), output,
                "main_left_branch_inlets", events_file,
            )
            self.assertIn("--request", command)
            self.assertIn("--events", command)
            self.assertEqual(command[command.index("--events") + 1], str(events_file))
            self.assertNotIn("--case", command)
            request = json.loads(
                (output / "generic_plane_request.json").read_text(encoding="utf-8")
            )
            self.assertEqual(
                {plane["name"] for plane in request["planes"]},
                {"main_left", "main_right", "branch"},
            )
            self.assertTrue(all(
                "subregion_name" not in plane and "parent_region" not in plane
                for plane in request["planes"]
            ))
            self.assertEqual(
                {item["plane_name"]: (item["subregion_name"], item["parent_region"])
                 for item in request["region_assignments"]},
                {
                    "main_left": ("main_left_inflow", "inflow"),
                    "main_right": ("main_right_outflow", "outflow"),
                    "branch": ("branch_inflow", "inflow"),
                },
            )
            self.assertNotIn("tolerance", request)

    def test_square_tee_hybrid_adapter_uses_the_same_json_request_contract(self):
        source = (
            ROOT / "grid/stl_to_gmsh/3d/pipe_tee/square_duct/"
            "automatic_tetrahedra/run_square_tee_hybrid_case.py"
        ).read_text(encoding="utf-8")
        self.assertIn('"region_assignments"', source)
        self.assertIn('"--request", str(request_path)', source)
        self.assertIn('command.extend(("--events", str(events_file)))', source)
        self.assertNotIn('"--main-left-point"', source)


CLI = os.environ.get("ONEFLOW_GEOMETRY_EXECUTABLE", "")
HAS_NATIVE_CLI = bool(CLI and Path(CLI).is_file())
HAS_GMSH = bool(shutil.which("gmsh"))


@unittest.skipUnless(HAS_NATIVE_CLI and HAS_GMSH, "Native geometry CLI and Gmsh are required")
class SquarePipeTeeNativeCppTest(unittest.TestCase):
    def _assert_surface_export(self, surface: Path, mode: str) -> None:
        self.assertTrue(surface.is_file(), surface)
        manifest_path = surface.parent / "region_manifest.json"
        self.assertTrue(manifest_path.is_file(), manifest_path)
        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
        self.assertEqual(manifest.get("version"), 1)
        self.assertEqual(
            manifest.get("closed_surface_sha256"),
            hashlib.sha256(surface.read_bytes()).hexdigest(),
        )
        self.assertEqual(set(manifest["regions"]), {"wall", "inflow", "outflow"})
        expected_ports = {
            MODULE.OPERATING_MODES[mode][name][1]
            for name in ("main_left", "main_right", "branch")
        }
        self.assertTrue(expected_ports.issubset(manifest["subregions"]))
        for record in (*manifest["regions"].values(), *manifest["subregions"].values()):
            artifact = surface.parent / record["file"]
            self.assertTrue(artifact.is_file(), artifact)
            self.assertGreater(record["triangle_count"], 0)
            self.assertEqual(
                hashlib.sha256(artifact.read_bytes()).hexdigest(),
                record["sha256"],
                artifact,
            )

    def _run(self, route: str, mode: str) -> Path:
        with tempfile.TemporaryDirectory() as temporary:
            case_root = Path(temporary)
            mesh = MODULE.run_case(
                case_root, gmsh=shutil.which("gmsh"), mesh_size=0.75,
                operating_mode=mode, route=route, executable=Path(CLI),
            )
            report = json.loads(
                mesh.with_suffix(".geometry-validation.json").read_text(encoding="utf-8")
            )
            summary = report["mesh_summary"]
            actual = {
                (item["dimension"], item["name"])
                for item in summary["physical_groups"]
            }
            self.assertEqual(actual, MODULE.expected_physical_groups(mode))
            self.assertGreater(summary["tetrahedron_elements"], 0)
            self.assertGreater(summary["triangle_elements"], 0)
            self.assertEqual(report["implementation"], "native_cpp_geometry")
            self.assertEqual(report["operating_mode"], mode)
            self.assertEqual(report["boundary_geometry"]["status"], "PASS")
            if route in {"manual_stl", "occ_to_stl", "generic_planar_cut"}:
                # All STL-based routes must pass through the same T-junction
                # exporter and produce checksum-bound region/subregion files.
                self._assert_surface_export(
                    case_root / "input" / "square_tee.stl", mode,
                )
            # Keep all assertions within the temporary-directory lifetime.
            return mesh

    def test_native_cpp_manual_stl_route(self):
        self._run("manual_stl", "main_left_branch_inlets")

    def test_native_cpp_occ_native_route(self):
        self._run("occ_native", "main_inlets")

    def test_native_cpp_occ_to_stl_route(self):
        self._run("occ_to_stl", "branch_inlet")

    def test_native_cpp_generic_planar_cut_is_blind_and_preserves_ports(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            mesh = MODULE.run_case(
                root, gmsh=shutil.which("gmsh"), mesh_size=0.75,
                operating_mode="main_left_branch_inlets",
                route="generic_planar_cut", executable=Path(CLI),
            )
            report = json.loads(
                mesh.with_suffix(".geometry-validation.json").read_text(encoding="utf-8")
            )
            summary = report["mesh_summary"]
            self.assertEqual(
                {(item["dimension"], item["name"]) for item in summary["physical_groups"]},
                MODULE.expected_physical_groups("main_left_branch_inlets"),
            )
            cut_report = json.loads(
                (root / "input" / "generic_planar_cut" / "cut_report.json")
                .read_text(encoding="utf-8")
            )
            self.assertFalse(cut_report["analytic_geometry_metadata_read"])
            self.assertFalse(cut_report["source_region_manifest_read"])
            self.assertEqual(
                cut_report["tolerance_derivation"],
                "binary_stl_float32_ulp_and_source_edge_altitude_guard",
            )
            self.assertGreater(cut_report["float32_coordinate_ulp"], 0.0)
            self.assertGreater(cut_report["protected_minimum_feature"], 0.0)
            self.assertAlmostEqual(
                cut_report["arithmetic_scale"],
                max(
                    cut_report["coordinate_magnitude"],
                    cut_report["bounding_box_diagonal"],
                ),
            )
            self.assertAlmostEqual(
                cut_report["tolerance"],
                max(
                    cut_report["representation_error_bound"],
                    cut_report["arithmetic_error_bound"],
                ),
            )
            self.assertLess(
                cut_report["tolerance"],
                0.1 * cut_report["protected_minimum_feature"],
            )
            manifest = json.loads(
                (root / "input" / "generic_planar_cut" / "region_manifest.json")
                .read_text(encoding="utf-8")
            )
            self.assertEqual(
                {name for name in manifest["subregions"] if not name.startswith("wall_")},
                {"main_left_inflow", "main_right_outflow", "branch_inflow"},
            )


if __name__ == "__main__":
    unittest.main()
