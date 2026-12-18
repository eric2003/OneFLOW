"""Contract tests for the OECD/NEA-Vattenfall Generic Planar Cut route."""
from __future__ import annotations

import importlib.util
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest

from grid.stl_to_gmsh.converter import _classification_angles, Stl2DError

ROOT = Path(__file__).resolve().parents[4]
RUNNER = (
    ROOT / "grid/stl_to_gmsh/3d/pipe_tee/oecd_nea_vattenfall/"
    "automatic_tetrahedra/generic_planar_cut/run_case.py"
)
SPEC = importlib.util.spec_from_file_location("oecd_generic_planar_cut", RUNNER)
assert SPEC and SPEC.loader
MODULE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(MODULE)


class OECDGenericPlanarCutTest(unittest.TestCase):
    def test_volume_mesh_remeshes_cut_surface_to_target_density(self):
        contract = MODULE.build_geometry_contract()
        self.assertEqual(MODULE.VOLUME_TOPOLOGY, "classify_reparametrize")
        benchmark = json.loads((ROOT / "grid/stl_to_gmsh/3d/pipe_tee/oecd_nea_vattenfall/automatic_tetrahedra/benchmark.json").read_text(encoding="utf-8"))
        route_contract = benchmark["geometry_sources"]["generic_planar_cut"]
        self.assertEqual(route_contract["surface_topology"], MODULE.VOLUME_TOPOLOGY)
        self.assertIn("same unextended OCC-to-STL source", route_contract["description"])
        self.assertEqual(contract["main_diameter"], 0.14)
        self.assertEqual(contract["branch_diameter"], 0.10)
        self.assertEqual(contract["main_inlet_length"], 1.22)
        self.assertEqual(contract["main_outlet_length"], 1.22)
        self.assertEqual(contract["branch_inlet_length"], 0.693)
        self.assertEqual(contract["containment_tolerance_m"], 1.0e-6)

    def test_python_and_hybrid_surface_validation_are_complete_stage_scopes(self):
        route_directory = (
            ROOT / "grid/stl_to_gmsh/3d/pipe_tee/oecd_nea_vattenfall/"
            "automatic_tetrahedra/generic_planar_cut"
        )
        python_source = (route_directory / "python/run_case.py").read_text(encoding="utf-8")
        hybrid_source = (route_directory / "hybrid/run_cpp_case.py").read_text(encoding="utf-8")
        helper_source = (ROOT / "grid/stl_import/surface_validation.py").read_text(encoding="utf-8")
        for source in (python_source, hybrid_source):
            self.assertIn('"surface_validation"', source)
            self.assertIn("validate_surface_cut_artifacts(", source)
            self.assertIn('language="python"', source)
        self.assertIn('"oneflow.surface-validation-report"', helper_source)
        self.assertIn('"stage_id": "surface_validation"', helper_source)
        self.assertIn('"manifest_validation": "PASS"', helper_source)
        self.assertIn('"plane_request_validation": "PASS"', helper_source)
        self.assertIn("language=\"python\"", python_source)
        self.assertIn("language=\"python\"", hybrid_source)

    def test_native_cpp_generic_planar_cut_has_native_surface_validation_scope(self):
        source = (ROOT / "tools/geometry_cli/OneFLOW_Geometry_CLI.cpp").read_text(encoding="utf-8")
        self.assertIn('"surface_validation.events.jsonl"', source)
        self.assertIn('"surface_validation"', source)
        self.assertIn("ReadAndValidateStlSurfaceRegionManifest", source)
        self.assertIn('"oneflow.surface-validation-report"', source)
        self.assertIn('"stage_id", "surface_validation"', source)
        self.assertIn("Independently reconstruct the requested planes", source)
        self.assertIn('"plane_request_validation", "PASS"', source)

    def test_native_cpp_generic_planar_cut_entry_uses_shared_native_volume_mesher(self):
        route_directory = (
            ROOT / "grid/stl_to_gmsh/3d/pipe_tee/oecd_nea_vattenfall/"
            "automatic_tetrahedra/generic_planar_cut"
        )
        entry_source = (route_directory / "cpp/run_cpp_case.py").read_text(encoding="utf-8")
        shared_source = (route_directory / "run_cpp_case.py").read_text(encoding="utf-8")
        self.assertIn("SHARED_RUNNER", entry_source)
        self.assertIn('parents[1] / "run_cpp_case.py"', entry_source)
        self.assertIn("sys.dont_write_bytecode = True", shared_source)
        self.assertIn('"mesh-stl-volume"', shared_source)
        self.assertIn('"--region-manifest"', shared_source)
        self.assertIn('"--implementation-id", "oecd_nea_vattenfall.generic_planar_cut"', shared_source)
        self.assertIn('"--stage-id", "surface_validation"', shared_source)
        self.assertIn('"surface_validation.events.jsonl"', shared_source)
        self.assertIn('"--tjunction-containment-tolerance"', shared_source)
        self.assertIn('"--main-diameter"', shared_source)
        self.assertIn('"--cut-inset-diameter-factor"', shared_source)
        self.assertNotIn("build_cut_planes", shared_source)
        self.assertNotIn("from run_case import", shared_source)
        self.assertNotIn("generate_volume_mesh", shared_source)
        self.assertIn("def build_geometry_contract(geometry: dict)", shared_source)
        self.assertNotIn('"--main-left-point"', shared_source)
        self.assertIn('cut_report.get("cutting_planes")', shared_source)
        self.assertIn('"native_cpp_cut_report"', shared_source)
        self.assertIn("native_cpp_stl_volume_mesher", shared_source)
        self.assertNotIn("generate_volume_mesh(", shared_source)

    def test_native_oecd_external_workspace_guard_handles_separate_windows_drives(self):
        source = (
            ROOT / "tools/geometry_cli/OneFLOW_Geometry_CLI.cpp"
        ).read_text(encoding="utf-8")
        start = source.index("void require_external_case_directory(")
        end = source.index("\n}\n", start) + 3
        guard = source[start:end]

        # Windows GUI workspaces may be on C: while the repository is on D:.
        # std::filesystem::lexically_relative() returns an empty path for that
        # valid external location; compare volume roots before containment.
        self.assertIn("fs::weakly_canonical(caseDirectory)", guard)
        self.assertIn("fs::weakly_canonical(root)", guard)
        self.assertIn("fs::equivalent(", guard)
        self.assertIn("normalizedCase.root_path()", guard)
        self.assertIn("normalizedRoot.root_path()", guard)
        self.assertIn("if (!rootError && !sameRoot) return;", guard)
        self.assertIn("relative.empty()", guard)

    def test_native_oecd_composite_route_events_keep_route_identity(self):
        source = (
            ROOT / "tools/geometry_cli/OneFLOW_Geometry_CLI.cpp"
        ).read_text(encoding="utf-8")
        start = source.index("int run_oecd_nea_vattenfall_case")
        end = source.index("int main(", start)
        route = source[start:end]

        self.assertIn(
            "append_implementation_event(pipelineEvents, route,",
            route,
        )
        self.assertIn('"stage_end", "PASS"', route)
        self.assertIn('"stage_end", "FAIL"', route)
        self.assertIn(
            '&*pipelineRoot, "oecd_nea_vattenfall." + route);',
            route,
        )
        self.assertNotIn(
            'append_implementation_event(pipelineEvents, "generic_planar_cut"',
            route,
        )

        stl_volume_start = route.index(
            '"OneFLOW_Geometry_CLI", "mesh-stl-volume"'
        )
        stl_volume_end = route.index("};", stl_volume_start)
        stl_volume_arguments = route[stl_volume_start:stl_volume_end]
        self.assertNotIn('"--events"', stl_volume_arguments)
        self.assertIn('"--implementation-events"', route)
        self.assertEqual(route.count('"--events", meshEvents.string()'), 1)

    def test_classification_angles_match_reparametrization_reference(self):
        surface_degrees, curve_degrees, surface_radians, curve_radians = _classification_angles({})
        self.assertEqual(surface_degrees, 40.0)
        self.assertEqual(curve_degrees, 180.0)
        self.assertAlmostEqual(surface_radians, math.radians(40.0))
        self.assertAlmostEqual(curve_radians, math.pi)
        with self.assertRaises(Stl2DError):
            _classification_angles({"surface_angle_degrees": 0.0})

    def test_source_geometry_uses_unmodified_benchmark_terminal_dimensions(self):
        benchmark = json.loads(
            (
                ROOT / "grid/stl_to_gmsh/3d/pipe_tee/oecd_nea_vattenfall/"
                "automatic_tetrahedra/benchmark.json"
            ).read_text(encoding="utf-8")
        )["geometry"]
        parameters = MODULE.build_source_parameters(0.030)
        self.assertEqual(parameters["main_diameter"], benchmark["main_pipe"]["inner_diameter"])
        self.assertEqual(parameters["branch_diameter"], benchmark["branch_pipe"]["inner_diameter"])
        self.assertEqual(parameters["main_inlet_length"], benchmark["main_pipe"]["inlet_length"])
        self.assertEqual(parameters["main_outlet_length"], benchmark["main_pipe"]["outlet_length"])
        self.assertEqual(parameters["branch_inlet_length"], benchmark["branch_pipe"]["inlet_length"])
        self.assertEqual(parameters["source_surface_mesh_size"], 0.030)
        self.assertEqual(MODULE.DEFAULT_SOURCE_SURFACE_MESH_SIZE, 0.030)
        self.assertEqual(MODULE.DEFAULT_VOLUME_MESH_SIZE, 0.060)

    def test_cut_planes_use_inset_locations_and_preserve_exact_end_face_option(self):
        self.assertEqual(MODULE.CUT_TOLERANCE, 1.0e-7)
        self.assertFalse(hasattr(MODULE, "SOURCE_TERMINAL_EXTENSION"))
        inset_points = {
            "main_left": (-1.150, 0.0, 0.0),
            "main_right": (1.150, 0.0, 0.0),
            "branch": (0.0, 0.0, 0.643),
        }
        exact_points = {
            "main_left": (-1.220, 0.0, 0.0),
            "main_right": (1.220, 0.0, 0.0),
            "branch": (0.0, 0.0, 0.693),
        }
        for mode, mapping in MODULE.OPERATING_MODES.items():
            with self.subTest(mode=mode):
                for factor, expected_points in ((0.5, inset_points), (0.0, exact_points)):
                    planes = MODULE.build_cut_planes(mode, inset_diameter_factor=factor)
                    self.assertEqual({plane["name"] for plane in planes}, set(expected_points))
                    for plane in planes:
                        for actual, expected in zip(plane["point"], expected_points[plane["name"]]):
                            self.assertAlmostEqual(actual, expected, places=14)
                        self.assertEqual(plane["subregion"], mapping[plane["name"]][1])
                        self.assertEqual(plane["parent_region"], mapping[plane["name"]][0])
                        self.assertEqual(len(plane["normal"]), 3)
                        self.assertTrue(all(math.isfinite(value) for value in plane["normal"]))

    def test_source_geo_uses_oecd_lengths_and_coarse_mesh_target(self):
        parameters = MODULE.build_source_parameters(0.030)
        source = MODULE._GENERATOR._geo_text(parameters)
        self.assertIn("Cylinder(1) = {-1.22, 0, 0, 2.44, 0, 0, 0.07};", source)
        self.assertIn("Cylinder(2) = {0, 0, 0, 0, 0, 0.693, 0.05};", source)
        self.assertIn("Mesh.MeshSizeMin = 0.03;", source)
        self.assertIn("Mesh.MeshSizeMax = 0.03;", source)
        self.assertIn("Mesh.MeshSizeFromCurvature = 16;", source)
        self.assertIn("BooleanUnion", source)

    def test_native_cpp_cut_cli_owns_parameter_validation_and_plane_construction(self):
        source = (ROOT / "tools/geometry_cli/OneFLOW_Geometry_CLI.cpp").read_text(encoding="utf-8")
        self.assertIn('option == "--main-diameter"', source)
        self.assertIn('option == "--cut-inset-diameter-factor"', source)
        self.assertIn("leftPoint = {-mainInletLength + mainInset, 0.0, 0.0};", source)
        self.assertIn("rightPoint = {mainOutletLength - mainInset, 0.0, 0.0};", source)
        self.assertIn("branchPoint = {0.0, 0.0, branchInletLength - branchInset};", source)
        self.assertIn("native_tjunction_parameters", source)
        self.assertIn("cut inset collapses or reverses", source)

    def test_native_cpp_route_consumes_native_msh_report_without_python_reader(self):
        route_directory = (
            ROOT / "grid/stl_to_gmsh/3d/pipe_tee/oecd_nea_vattenfall/"
            "automatic_tetrahedra/generic_planar_cut"
        )
        shared_source = (route_directory / "run_cpp_case.py").read_text(encoding="utf-8")
        self.assertIn("def _native_mesh_summary(report: dict)", shared_source)
        self.assertIn("_native_mesh_summary(volume_report)", shared_source)
        self.assertNotIn("_validate_mesh", shared_source)
        self.assertNotIn("inspect_msh4", shared_source)
        self.assertNotIn("grid.stl_to_gmsh.converter", shared_source)
        self.assertIn('"tetrahedral_topology"', shared_source)
        self.assertIn('"physical_groups"', shared_source)
        self.assertIn('"geometry_validation"', shared_source)

    def test_native_cpp_route_uses_native_stl_inspector_not_python_mesh_reader(self):
        route_directory = (
            ROOT / "grid/stl_to_gmsh/3d/pipe_tee/oecd_nea_vattenfall/"
            "automatic_tetrahedra/generic_planar_cut"
        )
        shared_source = (route_directory / "run_cpp_case.py").read_text(encoding="utf-8")
        self.assertIn('"inspect-stl"', shared_source)
        self.assertIn('"--events"', shared_source)
        self.assertIn('"--stage-id"', (ROOT / "tools/geometry_cli/OneFLOW_Geometry_CLI.cpp").read_text(encoding="utf-8"))
        self.assertIn('"is_closed_genus_zero_shell"', shared_source)
        self.assertNotIn("grid.stl_import.reader", shared_source)
        self.assertNotIn("grid.stl_import.validation", shared_source)
        self.assertNotIn("analyze_surface(", shared_source)
        self.assertNotIn("read_stl(", shared_source)

    def test_catalog_registers_python_generic_planar_cut_case(self):
        catalog = json.loads((ROOT / "grid/case_catalog.json").read_text(encoding="utf-8"))
        cases = {item["id"]: item for item in catalog["cases"]}
        case = cases["stl_to_gmsh_pipe_tee_oecd_nea_vattenfall_generic_planar_cut"]
        self.assertEqual(case["geometry_variant"], "oecd_nea_vattenfall")
        self.assertEqual(case["geometry_source"], "generic_planar_cut")
        implementation = case["execution"]["implementations"][0]
        self.assertEqual(implementation["kind"], "python")
        self.assertEqual(implementation["label"], "Python")
        self.assertTrue((ROOT / implementation["script"]).is_file())
        expected = json.loads((ROOT / case["directory"] / "expected.json").read_text(encoding="utf-8"))
        self.assertEqual(expected["artifact"]["mesh_file"], "pipe_tee_oecd_nea_vattenfall.msh")
        self.assertEqual(
            case["required_physical_groups"],
            [
                {"name": "wall", "dimension": 2},
                {"name": "inflow", "dimension": 2},
                {"name": "outflow", "dimension": 2},
                {"name": "fluid_domain", "dimension": 3},
            ],
        )


    def test_case1_debug_route_is_not_registered(self):
        catalog = json.loads((ROOT / "grid/case_catalog.json").read_text(encoding="utf-8"))
        case_ids = {item["id"] for item in catalog["cases"]}
        self.assertNotIn(
            "stl_to_gmsh_pipe_tee_oecd_nea_vattenfall_generic_planar_cut_case1",
            case_ids,
        )
        debug_directory = (
            ROOT / "grid/stl_to_gmsh/3d/pipe_tee/oecd_nea_vattenfall/"
            "automatic_tetrahedra/generic_planar_cut_case1"
        )
        self.assertFalse(debug_directory.exists())


CLI = os.environ.get("ONEFLOW_GEOMETRY_EXECUTABLE", "")
HAS_NATIVE_CLI = bool(CLI and Path(CLI).is_file())
GMSH = shutil.which("gmsh")
HAS_GMSH = bool(GMSH)


@unittest.skipUnless(
    HAS_NATIVE_CLI and HAS_GMSH,
    "Native geometry CLI and Gmsh are required for the C++ cut integration test",
)
class OECDGenericPlanarCutNativeRuntimeTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.temporary = tempfile.TemporaryDirectory(prefix="oneflow-oecd-native-cut-")
        cls.case_root = Path(cls.temporary.name)
        configured_source = os.environ.get("ONEFLOW_OECD_SOURCE_STL", "").strip()
        cls.source_stl = Path(configured_source).expanduser().resolve() if configured_source else (
            cls.case_root / "source" / "oecd_nea_vattenfall_source.stl"
        )
        benchmark_path = (
            ROOT / "grid/stl_to_gmsh/3d/pipe_tee/oecd_nea_vattenfall/"
            "automatic_tetrahedra/benchmark.json"
        )
        geometry = json.loads(benchmark_path.read_text(encoding="utf-8"))["geometry"]
        if not cls.source_stl.is_file() or cls.source_stl.stat().st_size == 0:
            cls.source_stl.parent.mkdir(parents=True, exist_ok=True)
            generator_source = (
                ROOT / "grid/stl_to_gmsh/3d/pipe_tee/oecd_nea_vattenfall/"
                "geometry/cpp/generate_pipe_tee.cpp"
            )
            command = [
                CLI, "oecd-nea-vattenfall-tee",
                "--output", str(cls.source_stl),
                "--gmsh", GMSH,
                "--generator-source", str(generator_source),
                "--mesh-size", "0.03",
                "--main-diameter", str(geometry["main_pipe"]["inner_diameter"]),
                "--branch-diameter", str(geometry["branch_pipe"]["inner_diameter"]),
                "--main-inlet-length", str(geometry["main_pipe"]["inlet_length"]),
                "--main-outlet-length", str(geometry["main_pipe"]["outlet_length"]),
                "--branch-inlet-length", str(geometry["branch_pipe"]["inlet_length"]),
                "--operating-mode", "main_left_branch_inlets",
            ]
            result = subprocess.run(
                command, cwd=ROOT, check=True, capture_output=True, text=True, timeout=240,
            )
            if not cls.source_stl.is_file() or cls.source_stl.stat().st_size == 0:
                raise RuntimeError(
                    "Native C++ OECD/NEA source generation did not create an STL: "
                    + result.stdout[-3000:] + result.stderr[-3000:]
                )
        cls.geometry = geometry

    @classmethod
    def tearDownClass(cls):
        cls.temporary.cleanup()

    def test_native_cut_planes_match_exact_terminal_faces_for_all_modes(self):
        expected_points = {
            "main_left": [-self.geometry["main_pipe"]["inlet_length"], 0.0, 0.0],
            "main_right": [self.geometry["main_pipe"]["outlet_length"], 0.0, 0.0],
            "branch": [0.0, 0.0, self.geometry["branch_pipe"]["inlet_length"]],
        }
        expected_subregions = {
            "main_left_branch_inlets": {
                "main_left_inflow": "inflow",
                "main_right_outflow": "outflow",
                "branch_inflow": "inflow",
            },
            "main_inlets": {
                "main_left_inflow": "inflow",
                "main_right_inflow": "inflow",
                "branch_outflow": "outflow",
            },
            "branch_inlet": {
                "main_left_outflow": "outflow",
                "main_right_outflow": "outflow",
                "branch_inflow": "inflow",
            },
        }
        geometry = self.geometry
        for mode, expected_mapping in expected_subregions.items():
            with self.subTest(operating_mode=mode):
                output = self.case_root / mode
                command = [
                    CLI, "cut-three",
                    "--input", str(self.source_stl),
                    "--output-directory", str(output),
                    "--operating-mode", mode,
                    "--tolerance", "1e-7",
                    "--units", "m",
                    "--main-diameter", str(geometry["main_pipe"]["inner_diameter"]),
                    "--branch-diameter", str(geometry["branch_pipe"]["inner_diameter"]),
                    "--main-inlet-length", str(geometry["main_pipe"]["inlet_length"]),
                    "--main-outlet-length", str(geometry["main_pipe"]["outlet_length"]),
                    "--branch-inlet-length", str(geometry["branch_pipe"]["inlet_length"]),
                    "--cut-inset-diameter-factor", "0",
                ]
                subprocess.run(
                    command, cwd=ROOT, check=True, capture_output=True, text=True, timeout=120,
                )
                report = json.loads((output / "cut_report.json").read_text(encoding="utf-8"))
                manifest = json.loads((output / "region_manifest.json").read_text(encoding="utf-8"))
                self.assertEqual(report["cut_plane_definition"], "native_tjunction_parameters")
                self.assertEqual(report["cut_inset_diameter_factor"], 0.0)
                self.assertEqual(report["operating_mode"], mode)
                for port, point in expected_points.items():
                    self.assertEqual(report["cutting_planes"][port]["point"], point)
                actual_mapping = {
                    name: record["parent_region"]
                    for name, record in manifest["subregions"].items()
                }
                self.assertEqual(actual_mapping, expected_mapping)
                self.assertTrue((output / "closed_surface.stl").is_file())
                self.assertGreater((output / "closed_surface.stl").stat().st_size, 84)


if __name__ == "__main__":
    unittest.main()
