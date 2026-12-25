from __future__ import annotations
import importlib.util, json, math, tempfile, unittest
from pathlib import Path
ROOT = Path(__file__).resolve().parents[4]
GENERATOR = ROOT / "grid/stl_to_gmsh/3d/straight_duct/hexagonal_duct/geometry/python/generate_hexagonal_duct.py"
spec = importlib.util.spec_from_file_location("straight_hexagonal_duct_generator", GENERATOR)
module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)

class StraightHexagonalDuctTest(unittest.TestCase):
    def test_regular_hexagonal_sweep_is_watertight_and_matches_analytic_volume(self):
        length, across_flats, divisions = 1.7, 0.6, 5
        with tempfile.TemporaryDirectory() as temporary:
            output = Path(temporary) / "hexagonal.stl"
            result = module.generate(output, length=length, across_flats=across_flats, axial_divisions=divisions)
            self.assertTrue(result["surface"]["watertight"], result["surface"])
            expected_volume = length * math.sqrt(3.0) * across_flats**2 / 2.0
            self.assertAlmostEqual(result["surface"]["signed_volume"], expected_volume, places=9)
            self.assertEqual(result["surface"]["connected_component_count"], 1)
            self.assertEqual(result["surface"]["boundary_or_nonmanifold_edge_count"], 0)
            self.assertEqual(result["surface"]["triangle_count"], 12 * divisions + 8)
            manifest = json.loads(result["manifest"].read_text(encoding="utf-8"))
            self.assertEqual(manifest["asset_id"], "geometry.straight_duct.hexagonal_duct")
            self.assertEqual(manifest["parameters"]["across_flats"], across_flats)
            self.assertEqual(manifest["intended_gmsh_physical_groups"]["surface"], ["wall", "inflow", "outflow"])
            regions = json.loads((output.parent / "region_manifest.json").read_text(encoding="utf-8"))
            self.assertEqual(set(regions["regions"]), {"wall", "inflow", "outflow"})
            self.assertEqual(sum(v["triangle_count"] for v in regions["regions"].values()), result["surface"]["triangle_count"])
            self.assertEqual(regions["regions"]["wall"]["triangle_count"], 12 * divisions)
            self.assertEqual(regions["regions"]["inflow"]["triangle_count"], 4)
            self.assertEqual(regions["regions"]["outflow"]["triangle_count"], 4)
            for record in regions["regions"].values():
                self.assertTrue((output.parent / record["file"]).is_file())

    def test_regular_hexagon_uses_across_flats_as_the_configured_measure(self):
        across_flats = 0.8
        section = module.build_stations(across_flats=across_flats)[0][3]
        side_length = across_flats / math.sqrt(3.0)
        for index, point in enumerate(section):
            following = section[(index + 1) % len(section)]
            self.assertAlmostEqual(math.dist(point, following), side_length, places=12)
        self.assertAlmostEqual(math.sqrt(3.0) * side_length, across_flats, places=12)

    def test_invalid_dimensions_are_rejected(self):
        with self.assertRaisesRegex(ValueError, "across_flats"):
            module.build_stations(across_flats=0.0)
        with self.assertRaisesRegex(ValueError, "axial_divisions"):
            module.build_stations(axial_divisions=0)

    def test_mesh_generation_stage_is_registered_and_ready(self):
        from tools.oneflow_gui.mesh_stage_registry import build_stage_generator_command, discover_mesh_stage_cases
        cases = discover_mesh_stage_cases(ROOT)
        case = next(item for item in cases if item["id"] == "straight_duct_hexagonal_duct")
        self.assertEqual(case["group"], "Straight Ducts")
        self.assertEqual(case["stages"][0]["status"], "READY")
        self.assertEqual(case["stages"][1]["status"], "READY")
        self.assertEqual(case["generator"]["script"], GENERATOR.relative_to(ROOT).as_posix())
        script, arguments, output = build_stage_generator_command(case, ROOT, Path("temporary"))
        self.assertEqual(script, GENERATOR)
        self.assertEqual(output.name, "straight_hexagonal_duct.stl")
        self.assertIn("--across-flats", arguments)
        self.assertIn("1", arguments)


    def test_all_four_gmsh_routes_are_registered_for_mesh_validation(self):
        from unittest.mock import patch
        from tools.oneflow_gui.mesh_validation import (
            _mesh_case_command, build_mesh_validation_cases, mesh_validation_workspace,
            mesh_case_implementation_options,
        )
        catalog = json.loads((ROOT / "grid/case_catalog.json").read_text(encoding="utf-8"))
        routes = {"occ_native", "occ_to_stl", "manual_stl", "generic_planar_cut"}
        entries = [item for item in catalog["cases"] if item.get("geometry_variant") == "hexagonal_duct"]
        self.assertEqual({item["geometry_source"] for item in entries}, routes)
        workspaces = set()
        for entry in entries:
            self.assertEqual(entry["mesh_validation"], "cfd_smoke")
            implementations = entry["execution"]["implementations"]
            self.assertEqual({item["id"] for item in implementations},
                             {"python_reference", "hybrid", "native_cpp_geometry"})
            cpp = next(item for item in implementations if item["id"] == "native_cpp_geometry")
            self.assertEqual(cpp["kind"], "cpp")
            self.assertEqual(cpp["geometry_executable_argument"], "--geometry-executable")
            self.assertTrue((ROOT / cpp["script"]).is_file())
            self.assertEqual(entry["required_implementation_kinds"], ["python", "cpp"])
            self.assertEqual(entry["required_physical_groups"], [
                {"name": "wall", "dimension": 2}, {"name": "inflow", "dimension": 2},
                {"name": "outflow", "dimension": 2}, {"name": "fluid_domain", "dimension": 3},
            ])
            script = ROOT / entry["execution"]["script"]
            self.assertTrue(script.is_file(), script)
            expected_manifest = ROOT / entry["directory"] / "expected.json"
            self.assertTrue(expected_manifest.is_file(), expected_manifest)
            self.assertEqual(
                {item[0] for item in mesh_case_implementation_options(ROOT, entry["id"])},
                {"python_reference", "hybrid", "native_cpp_geometry"},
            )
            for implementation_id in ("python_reference", "hybrid", "native_cpp_geometry"):
                # Multiple implementations are intentionally never selected by
                # catalog order; every validation plan must name its implementation.
                steps = build_mesh_validation_cases(
                    ROOT, entry["id"], "laminar_flat_plate", implementation_id
                )
                self.assertEqual(steps[0]["outputs"][0]["path"], "results/hexagonal_duct.msh")
                self.assertEqual(steps[-1]["id"], "oneflow_cfd_solve")
                workspaces.add(str(mesh_validation_workspace(
                    ROOT, entry["id"], implementation_id=implementation_id
                )))
        # Four routes x three explicit implementations (Python, Hybrid, native C++).
        self.assertEqual(len(workspaces), 12)

        manual = next(
            item for item in entries
            if item["id"] == "stl_to_gmsh_hexagonal_duct_manual_stl"
        )
        cpp_script = next(
            item["script"] for item in manual["execution"]["implementations"]
            if item["id"] == "native_cpp_geometry"
        )
        with patch(
            "tools.oneflow_gui.mesh_validation.discover_geometry_executable",
            return_value=ROOT / "build/bin/Debug/OneFLOW_Geometry_CLI.exe",
        ):
            command = _mesh_case_command(
                ROOT, manual, Path("OneFLOW.exe"), Path("gmsh.exe"),
                Path("case"), implementation_id="native_cpp_geometry",
            )
        self.assertIn(
            str(ROOT / cpp_script), command,
        )
        self.assertIn("--geometry-executable", command)

    @unittest.skipUnless(__import__("shutil").which("gmsh"), "Gmsh integration requires Gmsh")
    def test_all_four_routes_generate_valid_tetrahedral_volume_meshes(self):
        import importlib.util, shutil
        shared = ROOT / "grid/stl_to_gmsh/3d/straight_duct/hexagonal_duct/run_case.py"
        spec = importlib.util.spec_from_file_location("hexagonal_duct_route_runner", shared)
        route_module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(route_module)
        for route in ("occ_native", "occ_to_stl", "manual_stl", "generic_planar_cut"):
            with self.subTest(route=route), tempfile.TemporaryDirectory() as tmp:
                mesh = route_module.run_case(Path(tmp), shutil.which("gmsh"), 0.25, route)
                self.assertTrue(mesh.is_file())
                report = json.loads((mesh.parent / "hexagonal_duct.route-report.json").read_text(encoding="utf-8"))
                self.assertTrue(report["validated"])
                self.assertEqual(report["route"], route)
                self.assertGreater(report["mesh_summary"]["tetrahedron_elements"], 0)
                groups = {(item["dimension"], item["name"]) for item in report["mesh_summary"]["physical_groups"] if item.get("element_count", 0) > 0}
                self.assertEqual(groups, {(2, "wall"), (2, "inflow"), (2, "outflow"), (3, "fluid_domain")})

    def test_generic_cut_planes_follow_stage_length(self):
        import importlib.util
        shared = ROOT / "grid/stl_to_gmsh/3d/straight_duct/hexagonal_duct/run_case.py"
        route_spec = importlib.util.spec_from_file_location("hexagonal_duct_cut_contract", shared)
        route_module = importlib.util.module_from_spec(route_spec)
        route_spec.loader.exec_module(route_module)
        stage = json.loads((ROOT / "grid/stl_to_gmsh/3d/straight_duct/hexagonal_duct/stage.json").read_text(encoding="utf-8"))
        stage["generator"]["parameters"]["length"] = 5.2
        with tempfile.TemporaryDirectory() as temporary:
            config = Path(temporary) / "stage.json"
            config.write_text(json.dumps(stage), encoding="utf-8")
            arguments = route_module.generic_cut_arguments(
                Path(temporary) / "source.stl", Path(temporary) / "cut", config
            )
        self.assertEqual(arguments[arguments.index("--inlet-point") + 1], "0.065")
        self.assertEqual(arguments[arguments.index("--outlet-point") + 1], "5.135")

    def test_cpp_builder_reads_stage_parameters_and_matches_python_geometry(self):
        import subprocess
        from tools.oneflow_gui.executable_discovery import discover_geometry_executable
        try:
            executable = discover_geometry_executable(ROOT)
        except FileNotFoundError:
            self.skipTest("Unified OneFLOWGeometry executable is not built")
        stage = json.loads((ROOT / "grid/stl_to_gmsh/3d/straight_duct/hexagonal_duct/stage.json").read_text(encoding="utf-8"))
        parameters = {"length": 1.7, "across_flats": 0.6, "axial_divisions": 5}
        stage["generator"]["parameters"] = parameters
        with tempfile.TemporaryDirectory() as temporary:
            directory = Path(temporary)
            config = directory / "stage.json"
            config.write_text(json.dumps(stage, indent=2) + "\n", encoding="utf-8")
            cpp_output = directory / "cpp" / "hexagonal.stl"
            python_output = directory / "python" / "hexagonal.stl"
            subprocess.run([str(executable), "hexagonal-duct", "--config", str(config),
                            "--output", str(cpp_output)], cwd=ROOT, check=True,
                           capture_output=True, text=True, timeout=30.0)
            python_result = module.generate(python_output, **parameters)
            cpp_manifest = json.loads(cpp_output.with_suffix(".geometry.json").read_text(encoding="utf-8"))
            python_manifest = json.loads(python_result["manifest"].read_text(encoding="utf-8"))
            expected_parameters = {**parameters, "units": stage["generator"]["units"]}
            self.assertEqual(cpp_manifest["parameters"], expected_parameters)
            self.assertEqual(cpp_manifest["definition_sha256"], python_manifest["definition_sha256"])
            expected_volume = parameters["length"] * math.sqrt(3.0) * parameters["across_flats"] ** 2 / 2.0
            self.assertAlmostEqual(cpp_manifest["surface"]["signed_volume"], expected_volume, places=9)
            self.assertAlmostEqual(cpp_manifest["surface"]["signed_volume"],
                                   python_manifest["surface"]["signed_volume"], places=9)
            self.assertTrue(cpp_manifest["surface"]["watertight"])
            cpp_regions = json.loads((cpp_output.parent / "region_manifest.json").read_text(encoding="utf-8"))
            python_regions = json.loads((python_output.parent / "region_manifest.json").read_text(encoding="utf-8"))
            # Both builders describe the same closed hexagonal solid, but
            # their valid cap triangulations differ: the C++ sweep kernel uses
            # a centroid fan (6 triangles per hexagonal cap), while the Python
            # reference uses ear clipping (4 triangles per cap). Compare the
            # shared wall tessellation and assert each cap contract explicitly;
            # volume, definition hash, and watertightness above establish the
            # geometric equivalence without requiring identical triangulations.
            cpp_counts = {
                name: item["triangle_count"]
                for name, item in cpp_regions["regions"].items()
            }
            python_counts = {
                name: item["triangle_count"]
                for name, item in python_regions["regions"].items()
            }
            self.assertEqual(cpp_counts["wall"], 12 * parameters["axial_divisions"])
            self.assertEqual(python_counts["wall"], cpp_counts["wall"])
            self.assertEqual((cpp_counts["inflow"], cpp_counts["outflow"]), (6, 6))
            self.assertEqual((python_counts["inflow"], python_counts["outflow"]), (4, 4))

    def test_cpp_occ_geo_command_writes_named_physical_groups(self):
        import subprocess
        from tools.oneflow_gui.executable_discovery import discover_geometry_executable
        try:
            executable = discover_geometry_executable(ROOT)
        except FileNotFoundError:
            self.skipTest("Unified OneFLOWGeometry executable is not built")
        stage = ROOT / "grid/stl_to_gmsh/3d/straight_duct/hexagonal_duct/stage.json"
        with tempfile.TemporaryDirectory() as temporary:
            geo = Path(temporary) / "hexagonal.geo"
            subprocess.run([str(executable), "hexagonal-duct-occ-geo", "--config", str(stage),
                            "--output", str(geo), "--mesh-size", "0.25", "--msh-version", "4.1"],
                           cwd=ROOT, check=True, capture_output=True, text=True, timeout=30.0)
            geo_text = geo.read_text(encoding="utf-8")
            for token in ('Physical Surface("wall"', 'Physical Surface("inflow"',
                          'Physical Surface("outflow"', 'Physical Volume("fluid_domain"'):
                self.assertIn(token, geo_text)

    @unittest.skipUnless(__import__("shutil").which("gmsh"), "Gmsh integration requires Gmsh")
    def test_all_four_native_cpp_routes_generate_valid_tetrahedral_volume_meshes(self):
        import shutil
        import subprocess
        import sys
        from tools.oneflow_gui.executable_discovery import discover_geometry_executable
        try:
            executable = discover_geometry_executable(ROOT)
        except FileNotFoundError:
            self.skipTest("Unified OneFLOWGeometry executable is not built")
        case_root = ROOT / "grid/stl_to_gmsh/3d/straight_duct/hexagonal_duct"
        for route in ("occ_native", "occ_to_stl", "manual_stl", "generic_planar_cut"):
            with self.subTest(route=route), tempfile.TemporaryDirectory() as temporary:
                runner = case_root / route / "automatic_tetrahedra" / "cpp" / "run_case.py"
                subprocess.run([sys.executable, str(runner), "--case-directory", temporary,
                                "--gmsh", shutil.which("gmsh"), "--geometry-executable", str(executable)],
                               cwd=ROOT, check=True, capture_output=True, text=True, timeout=300.0)
                mesh = Path(temporary) / "results" / "hexagonal_duct.msh"
                self.assertTrue(mesh.is_file())
                report = json.loads((mesh.parent / "hexagonal_duct.route-report.json").read_text(encoding="utf-8"))
                self.assertTrue(report["validated"])
                self.assertEqual(report["geometry_implementation"], "cpp")
                self.assertEqual(report["route"], route)
                self.assertGreater(report["mesh_summary"]["tetrahedron_elements"], 0)
                if route == "manual_stl":
                    volume_events = [
                        json.loads(line)
                        for line in (Path(temporary) / "events" / "volume_mesh_generation.events.jsonl")
                        .read_text(encoding="utf-8").splitlines()
                    ]
                    self.assertTrue(volume_events)
                    self.assertTrue(all(event["language"] == "cpp" for event in volume_events))
                    self.assertFalse(
                        (Path(temporary) / "events" / "mesh_validation.events.jsonl").exists()
                    )
                    native_report = json.loads(
                        (Path(temporary) / "results" / "hexagonal_duct.volume-mesh.report.json")
                        .read_text(encoding="utf-8")
                    )
                    self.assertTrue(native_report["validated"])
                    self.assertEqual(native_report["status"], "success")

    def test_shared_route_runner_records_actual_core_stage_languages(self):
        runner = ROOT / "grid/stl_to_gmsh/3d/straight_duct/hexagonal_duct/run_case.py"
        source = runner.read_text(encoding="utf-8")
        self.assertIn("ImplementationStageEvent", source)
        self.assertIn('events_dir = case / "events"', source)
        for stage in (
            "source_geometry_generation", "source_stl_generation",
            "surface_stl_export", "surface_cut",
        ):
            self.assertIn(f'events_dir / "{stage}.events.jsonl"', source)
        self.assertIn("generate_and_validate_volume_mesh", source)
        runtime = ROOT / "grid/stl_to_gmsh/straight_duct_runtime.py"
        runtime_source = runtime.read_text(encoding="utf-8")
        for stage in ("volume_mesh_generation", "mesh_validation"):
            self.assertIn(f'events_directory / "{stage}.events.jsonl"', runtime_source)
        self.assertIn('language="python"', runtime_source)
        self.assertIn("run_native_cpp_stl_volume_mesh", runtime_source)
        self.assertIn("native_cpp_volume_mesh", source)


if __name__ == "__main__": unittest.main()
