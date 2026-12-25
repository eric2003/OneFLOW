from __future__ import annotations

import importlib.util
from collections import Counter
import json
import os
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[4]
GEN = ROOT / "grid/stl_to_gmsh/3d/straight_duct/rectangular_duct/geometry/python/generate_rectangular_duct.py"
spec = importlib.util.spec_from_file_location("rectangular_duct_generator_test", GEN)
module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)


class StraightRectangularDuctTest(unittest.TestCase):
    def test_polygon_sweep_generates_watertight_rectangular_shell_and_regions(self):
        with tempfile.TemporaryDirectory() as tmp:
            output = Path(tmp) / "rectangular.stl"
            result = module.generate(output)
            self.assertTrue(result["surface"]["watertight"], result["surface"])
            self.assertAlmostEqual(result["surface"]["signed_volume"], 3.2, places=9)
            manifest = json.loads(result["manifest"].read_text())
            self.assertEqual(manifest["geometry"], "straight_rectangular_duct")
            regions = json.loads((output.parent / "region_manifest.json").read_text())
            self.assertEqual(set(regions["regions"]), {"wall", "inflow", "outflow"})
            self.assertEqual(
                sum(item["triangle_count"] for item in regions["regions"].values()),
                result["surface"]["triangle_count"],
            )
            self.assertNotIn("subregions", regions)
            for record in regions["regions"].values():
                self.assertTrue((output.parent / record["file"]).is_file())

    def test_msh41_reader_extracts_named_triangles_and_sparse_node_tags(self):
        from grid.stl_to_gmsh.gmsh_msh import read_surface_triangles

        fixture = """$MeshFormat
4.1 0 8
$EndMeshFormat
$PhysicalNames
2
2 7 "wall"
2 8 "inflow"
$EndPhysicalNames
$Entities
0 0 2 0
1 0 0 0 1 1 0 1 7 0
2 0 0 1 1 1 1 1 8 0
$EndEntities
$Nodes
2 6 10 60
2 1 0 3
10 20 30
0 0 0 1 0 0 0 1 0
2 2 0 3
40 50 60
0 0 1 1 0 1 0 1 1
$EndNodes
$Elements
2 2 100 101
2 1 2 1
100 10 20 30
2 2 2 1
101 40 50 60
$EndElements
"""
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "surface.msh"
            path.write_text(fixture, encoding="utf-8")
            nodes, groups, version = read_surface_triangles(path)
        self.assertEqual(version, "4.1")
        self.assertEqual(set(nodes), {10, 20, 30, 40, 50, 60})
        self.assertEqual(groups, {"wall": [(10, 20, 30)], "inflow": [(40, 50, 60)]})

    def test_msh2_ascii_reader_remains_compatible(self):
        from grid.stl_to_gmsh.gmsh_msh import read_surface_triangles

        fixture = """$MeshFormat
2.2 0 8
$EndMeshFormat
$PhysicalNames
1
2 7 "wall"
$EndPhysicalNames
$Nodes
4
11 0 0 0
22 1 0 0
33 0 1 0
44 1 1 0
$EndNodes
$Elements
3
1 1 2 9 1 11 22
2 2 2 7 1 11 22 33
3 3 2 7 1 11 22 44 33
$EndElements
"""
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "legacy.msh"
            path.write_text(fixture, encoding="utf-8")
            nodes, groups, version = read_surface_triangles(path)
        self.assertEqual(version, "2.2")
        self.assertEqual(set(nodes), {11, 22, 33, 44})
        self.assertEqual(groups, {"wall": [(11, 22, 33)]})

    def test_all_four_routes_are_registered_for_mesh_to_cfd(self):
        catalog = json.loads((ROOT / "grid/case_catalog.json").read_text())
        routes = {"occ_native", "occ_to_stl", "manual_stl", "generic_planar_cut"}
        entries = [item for item in catalog["cases"] if item.get("geometry_variant") == "rectangular_duct"]
        self.assertEqual(
            {item["id"].replace("stl_to_gmsh_rectangular_duct_", "") for item in entries},
            routes,
        )
        for entry in entries:
            self.assertEqual(entry["mesh_validation"], "cfd_smoke")
            implementations = entry["execution"]["implementations"]
            self.assertEqual(
                {item["id"] for item in implementations},
                {"python_reference", "hybrid", "native_cpp_geometry"},
            )
            cpp = next(item for item in implementations if item["id"] == "native_cpp_geometry")
            self.assertEqual(cpp["kind"], "cpp")
            self.assertEqual(cpp["geometry_executable_argument"], "--geometry-executable")
            self.assertTrue((ROOT / cpp["script"]).is_file())
            self.assertEqual(entry["required_physical_groups"], [
                {"name": "wall", "dimension": 2},
                {"name": "inflow", "dimension": 2},
                {"name": "outflow", "dimension": 2},
                {"name": "fluid_domain", "dimension": 3},
            ])
            script = ROOT / entry["execution"]["script"]
            self.assertTrue(script.is_file(), script)
            self.assertTrue((ROOT / entry["directory"] / "expected.json").is_file())

        from tools.oneflow_gui.mesh_validation import build_mesh_validation_cases, mesh_validation_workspace
        workspaces = set()
        from tools.oneflow_gui.mesh_validation import mesh_case_implementation_options
        for entry in entries:
            self.assertEqual(
                {item[0] for item in mesh_case_implementation_options(ROOT, entry["id"])},
                {"python_reference", "hybrid", "native_cpp_geometry"},
            )
            for implementation_id in ("python_reference", "hybrid", "native_cpp_geometry"):
                steps = build_mesh_validation_cases(
                    ROOT, entry["id"], "laminar_flat_plate", implementation_id
                )
                self.assertEqual(steps[0]["outputs"][0]["path"], "results/rectangular_duct.msh")
                self.assertEqual(steps[-1]["id"], "oneflow_cfd_solve")
                workspaces.add(str(mesh_validation_workspace(
                    ROOT, entry["id"], implementation_id=implementation_id
                )))
        # Four routes x three explicit implementations (Python, Hybrid, native C++).
        self.assertEqual(len(workspaces), 12)
        generic = next(item for item in entries if item["id"].endswith("generic_planar_cut"))
        self.assertEqual(generic["geometry_source"], "generic_planar_cut")
        self.assertNotIn("surface_operation", generic)

    def test_generic_cut_planes_follow_shared_stage_parameters(self):
        shared = ROOT / "grid/stl_to_gmsh/3d/straight_duct/rectangular_duct/run_case.py"
        route_spec = importlib.util.spec_from_file_location("rectangular_duct_cut_contract", shared)
        route_module = importlib.util.module_from_spec(route_spec)
        route_spec.loader.exec_module(route_module)
        stage = json.loads((ROOT / "grid/stl_to_gmsh/3d/straight_duct/rectangular_duct/stage.json").read_text())
        stage["generator"]["parameters"]["length"] = 5.2
        with tempfile.TemporaryDirectory() as tmp:
            config = Path(tmp) / "stage.json"
            config.write_text(json.dumps(stage), encoding="utf-8")
            arguments = route_module.generic_cut_arguments(
                Path(tmp) / "source.stl", Path(tmp) / "cut", config
            )
        self.assertEqual(arguments[arguments.index("--inlet-point") + 1], "0.065")
        self.assertEqual(arguments[arguments.index("--outlet-point") + 1], "5.135")

    def test_cpp_builder_reads_shared_stage_parameters_and_matches_python_contract(self):
        from tools.oneflow_gui.executable_discovery import discover_geometry_executable

        try:
            executable = discover_geometry_executable(ROOT)
        except FileNotFoundError:
            self.skipTest("Unified OneFLOWGeometry executable is not built")

        stage = json.loads((ROOT / "grid/stl_to_gmsh/3d/straight_duct/rectangular_duct/stage.json").read_text())
        parameters = {
            "length": 5.2,
            "width": 1.3,
            "height": 0.6,
            "axial_divisions": 7,
        }
        stage["generator"]["parameters"] = parameters
        with tempfile.TemporaryDirectory() as tmp:
            temporary = Path(tmp)
            config = temporary / "stage.json"
            config.write_text(json.dumps(stage, indent=2) + "\n", encoding="utf-8")
            cpp_output = temporary / "cpp" / "rectangular_duct.stl"
            python_output = temporary / "python" / "rectangular_duct.stl"
            subprocess.run(
                [
                    str(executable), "rectangular-duct",
                    "--config", str(config), "--output", str(cpp_output),
                ],
                cwd=ROOT, check=True, capture_output=True, text=True,
                timeout=30.0,
            )
            python_result = module.generate(python_output, **parameters)
            cpp_manifest = json.loads(cpp_output.with_suffix(".geometry.json").read_text())
            python_manifest = json.loads(python_result["manifest"].read_text())
            expected_parameters = {**parameters, "units": stage["generator"]["units"]}
            self.assertEqual(cpp_manifest["parameters"], expected_parameters)
            self.assertEqual(cpp_manifest["parameters"], python_manifest["parameters"])
            self.assertEqual(
                cpp_manifest["definition_sha256"],
                python_manifest["definition_sha256"],
            )
            self.assertAlmostEqual(
                cpp_manifest["surface"]["signed_volume"],
                python_manifest["surface"]["signed_volume"],
                places=8,
            )
            self.assertAlmostEqual(
                cpp_manifest["surface"]["signed_volume"],
                parameters["length"] * parameters["width"] * parameters["height"],
                places=8,
            )
            self.assertTrue(cpp_manifest["surface"]["watertight"])
            cpp_regions = json.loads((cpp_output.parent / "region_manifest.json").read_text())
            python_regions = json.loads((python_output.parent / "region_manifest.json").read_text())
            self.assertEqual(
                set(cpp_regions["regions"]),
                {"wall", "inflow", "outflow"},
            )
            self.assertEqual(
                cpp_regions["regions"]["wall"]["triangle_count"],
                python_regions["regions"]["wall"]["triangle_count"],
            )
            for name in ("inflow", "outflow"):
                self.assertGreater(cpp_regions["regions"][name]["triangle_count"], 0)
                self.assertGreater(python_regions["regions"][name]["triangle_count"], 0)

    @unittest.skipUnless(shutil.which("gmsh"), "Gmsh integration requires the Gmsh executable")
    def test_all_four_native_cpp_routes_generate_valid_volume_meshes(self):
        from tools.oneflow_gui.executable_discovery import discover_geometry_executable

        try:
            geometry_executable = discover_geometry_executable(ROOT)
        except FileNotFoundError:
            self.skipTest("Unified OneFLOWGeometry executable is not built")
        case_root = ROOT / "grid/stl_to_gmsh/3d/straight_duct/rectangular_duct"
        for route in ("occ_native", "occ_to_stl", "manual_stl", "generic_planar_cut"):
            with self.subTest(route=route), tempfile.TemporaryDirectory() as tmp:
                runner = case_root / route / "automatic_tetrahedra" / "cpp" / "run_case.py"
                subprocess.run(
                    [
                        sys.executable, str(runner),
                        "--case-directory", tmp,
                        "--gmsh", shutil.which("gmsh"),
                        "--geometry-executable", str(geometry_executable),
                    ],
                    cwd=ROOT, check=True, capture_output=True, text=True,
                    timeout=300.0,
                )
                mesh = Path(tmp) / "results" / "rectangular_duct.msh"
                self.assertTrue(mesh.is_file())
                report = json.loads((mesh.parent / "rectangular_duct.route-report.json").read_text())
                self.assertEqual(report["geometry_implementation"], "cpp")
                self.assertTrue(report["validated"])
                self.assertGreater(report["mesh_summary"]["tetrahedron_elements"], 0)
                if route == "manual_stl":
                    volume_events = [
                        json.loads(line)
                        for line in (Path(tmp) / "events" / "volume_mesh_generation.events.jsonl")
                        .read_text(encoding="utf-8").splitlines()
                    ]
                    self.assertTrue(volume_events)
                    self.assertTrue(all(event["language"] == "cpp" for event in volume_events))
                    self.assertFalse((Path(tmp) / "events" / "mesh_validation.events.jsonl").exists())
                    native_report = json.loads(
                        (Path(tmp) / "results" / "rectangular_duct.volume-mesh.report.json")
                        .read_text(encoding="utf-8")
                    )
                    self.assertTrue(native_report["validated"])
                    self.assertEqual(native_report["status"], "success")

    @unittest.skipUnless(shutil.which("gmsh"), "Gmsh integration requires the Gmsh executable")
    def test_manual_stl_delaunay_algorithm_diagnostic(self):
        shared = ROOT / "grid/stl_to_gmsh/3d/straight_duct/rectangular_duct/run_case.py"
        route_spec = importlib.util.spec_from_file_location("rectangular_duct_route_runner_diagnostic", shared)
        route_module = importlib.util.module_from_spec(route_spec)
        route_spec.loader.exec_module(route_module)
        diagnostics_root = os.environ.get("ONEFLOW_GMSH_DIAGNOSTICS_DIR")
        with tempfile.TemporaryDirectory() as tmp:
            try:
                mesh = route_module.run_case(
                    Path(tmp), shutil.which("gmsh"), 0.25, "manual_stl",
                    gmsh_algorithm_3d=1,
                )
                report = json.loads((mesh.parent / "rectangular_duct.route-report.json").read_text())
                self.assertEqual(report["gmsh_algorithm_3d"], 1)
                self.assertGreater(report["mesh_summary"]["tetrahedron_elements"], 0)
            finally:
                if diagnostics_root:
                    destination = Path(diagnostics_root) / "straight_rectangular_duct" / "manual_stl_algorithm_1"
                    shutil.copytree(tmp, destination, dirs_exist_ok=True)

    @unittest.skipUnless(shutil.which("gmsh"), "Gmsh integration requires the Gmsh executable")
    def test_all_four_routes_generate_valid_volume_meshes(self):
        shared = ROOT / "grid/stl_to_gmsh/3d/straight_duct/rectangular_duct/run_case.py"
        route_spec = importlib.util.spec_from_file_location("rectangular_duct_route_runner", shared)
        route_module = importlib.util.module_from_spec(route_spec)
        route_spec.loader.exec_module(route_module)
        diagnostics_root = os.environ.get("ONEFLOW_GMSH_DIAGNOSTICS_DIR")
        for route in ("occ_native", "occ_to_stl", "manual_stl", "generic_planar_cut"):
            with self.subTest(route=route), tempfile.TemporaryDirectory() as tmp:
                try:
                    mesh = route_module.run_case(Path(tmp), shutil.which("gmsh"), 0.25, route)
                    self.assertTrue(mesh.is_file())
                    if route != "occ_native":
                        mesh_report = json.loads((mesh.parent / "rectangular_duct.report.json").read_text())
                        self.assertFalse(mesh_report["gmsh_mesh_only_empty"])
                        self.assertEqual(mesh_report["mesh_size_min"], 0.25)
                        self.assertEqual(mesh_report["mesh_size_max"], 0.25)
                        self.assertEqual(mesh_report["gmsh_timeout_seconds"], 120.0)
                        self.assertEqual(mesh_report["region_surface_topology"], "reparametrize")
                    report = json.loads((mesh.parent / "rectangular_duct.route-report.json").read_text())
                    self.assertEqual(report["gmsh_timeout_seconds"], 120.0)
                    if route != "occ_native":
                        manifest_directory = Path(tmp) / "input"
                        if route == "generic_planar_cut":
                            manifest_directory = manifest_directory / "generic_planar_cut"
                        regions = json.loads((manifest_directory / "region_manifest.json").read_text())
                        self.assertNotIn("subregions", regions)
                        self.assertEqual(
                            report["wall_surface_patches"]["strategy"],
                            "automatic_feature_angle",
                        )
                        self.assertEqual(report["wall_surface_patches"]["patch_count"], 4)
                        generated_geo = mesh.with_suffix(".geo").read_text(encoding="utf-8")
                        self.assertIn("CreateGeometry;", generated_geo)
                        self.assertGreaterEqual(generated_geo.count('Merge "'), 6)

                        from grid.stl_import.reader import read_stl
                        from grid.stl_to_gmsh.gmsh_msh import read_surface_triangles

                        def facet_counter(triangles):
                            return Counter(
                                tuple(sorted(
                                    tuple(round(float(value) / 1.0e-7) for value in point)
                                    for point in triangle
                                ))
                                for triangle in triangles
                            )

                        source_stl = manifest_directory / regions["closed_surface_file"]
                        source_facets = facet_counter(read_stl(source_stl))
                        mesh_nodes, mesh_groups, _ = read_surface_triangles(mesh)
                        generated_triangles = [
                            tuple(mesh_nodes[tag] for tag in triangle)
                            for group_triangles in mesh_groups.values()
                            for triangle in group_triangles
                        ]
                        self.assertNotEqual(
                            facet_counter(generated_triangles),
                            source_facets,
                            "Gmsh must remesh the boundary, not preserve the source STL facets",
                        )
                    if route != "occ_native":
                        source_volume = mesh_report["geometry_validation"]["signed_volume"]
                        mesh_volume = report["mesh_summary"]["tetrahedron_quality"]["total_volume"]
                        relative_error = abs(mesh_volume - source_volume) / source_volume
                        self.assertLess(relative_error, 0.02, {
                            "route": route, "source_volume": source_volume,
                            "mesh_volume": mesh_volume, "relative_error": relative_error,
                        })
                finally:
                    # Keep the exact source STL, region manifest, generated .geo,
                    # and Gmsh attempt report for the two STL-based routes. This
                    # makes platform-specific no-volume failures reproducible.
                    if diagnostics_root and route in {"manual_stl", "generic_planar_cut"}:
                        destination = Path(diagnostics_root) / "straight_rectangular_duct" / route
                        shutil.copytree(tmp, destination, dirs_exist_ok=True)
                self.assertTrue(report["validated"])
                self.assertEqual(report["route"], route)
                groups = {(item["dimension"], item["name"]) for item in report["mesh_summary"]["physical_groups"]}
                self.assertEqual(groups, {
                    (2, "wall"), (2, "inflow"), (2, "outflow"), (3, "fluid_domain"),
                })
                self.assertGreater(report["mesh_summary"]["tetrahedron_elements"], 0)

    def test_geometry_stage_is_registered_for_mesh_generation(self):
        from tools.oneflow_gui.mesh_stage_registry import discover_mesh_stage_cases

        cases = discover_mesh_stage_cases(ROOT)
        case = next(item for item in cases if item["id"] == "straight_duct_rectangular_duct")
        self.assertEqual(case["group"], "Straight Ducts")
        self.assertEqual(
            case["generator"]["script"],
            "grid/stl_to_gmsh/3d/straight_duct/rectangular_duct/geometry/python/generate_rectangular_duct.py",
        )
        self.assertEqual(case["stages"][0]["status"], "READY")


    def test_shared_route_runner_records_actual_core_stage_languages(self):
        runner = ROOT / "grid/stl_to_gmsh/3d/straight_duct/rectangular_duct/run_case.py"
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


if __name__ == "__main__":
    unittest.main()
