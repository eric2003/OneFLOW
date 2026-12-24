"""Regression tests for the 90-degree pipe-bend STL geometry asset."""
from __future__ import annotations

import importlib
import importlib.util
import hashlib
import json
import os
import shutil
import subprocess
import sys
import math
import tempfile
import unittest
from pathlib import Path

from grid.stl_import.reader import read_stl
from grid.stl_import.validation import analyze_surface
from grid.stl_to_gmsh.converter import convert

ROOT = Path(__file__).resolve().parents[4]


def _find_gmsh() -> str | None:
    """Resolve Gmsh consistently for local PATH and CI-provided absolute paths."""
    configured = os.environ.get("GMSH_EXECUTABLE")
    if configured:
        resolved = shutil.which(configured)
        if resolved:
            return resolved
        candidate = Path(configured).expanduser()
        if candidate.is_file():
            return str(candidate.resolve())
    return shutil.which("gmsh") or shutil.which("gmsh.exe")


GENERATOR = (
    ROOT / "grid/stl_to_gmsh/3d/pipe_bend/90_degree"
    / "geometry/python/generate_pipe_bend.py"
)
SPEC = importlib.util.spec_from_file_location("oneflow_pipe_bend_generator", GENERATOR)
assert SPEC and SPEC.loader
MODULE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(MODULE)


class PipeBendGeometryTest(unittest.TestCase):
    def test_default_bend_is_watertight_and_has_three_semantic_patches(self):
        with tempfile.TemporaryDirectory() as temporary:
            result = MODULE.generate(Path(temporary) / "pipe_bend_90_degree.stl")
            surface = result["surface"]
            self.assertTrue(surface["watertight"])
            self.assertEqual(surface["connected_component_count"], 1)
            self.assertEqual(surface["boundary_or_nonmanifold_edge_count"], 0)
            self.assertEqual(surface["inconsistently_oriented_edge_count"], 0)
            self.assertGreater(surface["signed_volume"], 0.0)
            self.assertLess(surface["relative_volume_error"], 0.01)
            patches = result["patch_triangle_indices"]
            self.assertEqual(len(patches["inflow"]), 48)
            self.assertEqual(len(patches["outflow"]), 48)
            self.assertEqual(len(patches["wall"]), 2 * 48 * (12 + 24 + 12))
            self.assertEqual(sum(map(len, patches.values())), surface["triangle_count"])
            manifest = json.loads(result["manifest"].read_text(encoding="utf-8"))
            self.assertEqual(manifest["asset_id"], "geometry.pipe_bend.90_degree")
            self.assertEqual(manifest["definition"]["parameters"]["radius"], 0.5)
            self.assertEqual(len(manifest["definition_sha256"]), 64)
            self.assertEqual(len(manifest["generator"]["source_sha256"]), 64)
            self.assertEqual(
                manifest["intended_gmsh_physical_groups"]["surface"],
                ["wall", "inflow", "outflow"],
            )
            self.assertEqual(
                manifest["intended_gmsh_physical_groups"]["volume"],
                ["fluid_domain"],
            )
            region_manifest_path = Path(temporary) / "region_manifest.json"
            region_manifest = json.loads(region_manifest_path.read_text(encoding="utf-8"))
            self.assertEqual(region_manifest["schema"], "oneflow.stl-surface-regions")
            self.assertEqual(
                region_manifest["closed_surface_sha256"],
                hashlib.sha256(result["stl"].read_bytes()).hexdigest(),
            )
            for name in ("wall", "inflow", "outflow"):
                record = region_manifest["regions"][name]
                region_file = Path(temporary) / record["file"]
                self.assertTrue(region_file.is_file())
                self.assertEqual(len(read_stl(region_file)), record["triangle_count"])
                self.assertEqual(
                    hashlib.sha256(region_file.read_bytes()).hexdigest(), record["sha256"]
                )

            layout = Path(temporary) / "layout.json"
            layout.write_text(json.dumps({
                "mesh_dimension": 3,
                "volume_mesh": "region_aware_closed_surface_automatic_tetrahedra",
                "region_manifest": str(region_manifest_path),
                "mesh_size_min": 0.2,
                "mesh_size_max": 0.2,
            }), encoding="utf-8")
            geo = Path(temporary) / "pipe_bend.geo"
            conversion = convert(result["stl"], layout, geo)
            self.assertEqual(conversion["geometry"], "region_aware_generic_stl")
            self.assertEqual(
                conversion["region_triangle_counts"],
                {"wall": 4608, "inflow": 48, "outflow": 48},
            )
            geometry_text = geo.read_text(encoding="utf-8")
            self.assertIn("Coherence Mesh;", geometry_text)
            self.assertIn("Surface Loop(1) = {wall[], inflow[], outflow[]};", geometry_text)
            self.assertIn('Physical Surface("inflow")', geometry_text)
            self.assertIn('Physical Surface("outflow")', geometry_text)

    def test_analytic_volume_and_turn_angle_are_parameterized(self):
        with tempfile.TemporaryDirectory() as temporary:
            params = {
                "radius": 0.25, "bend_radius": 0.8,
                "inlet_length": 1.0, "outlet_length": 2.0,
                "angle_degrees": 45.0, "circumferential_divisions": 24,
                "bend_divisions": 16, "inlet_divisions": 8, "outlet_divisions": 8,
            }
            result = MODULE.generate(Path(temporary) / "bend45.stl", **params)
            expected = math.pi * params["radius"]**2 * (
                params["inlet_length"] + params["outlet_length"]
                + params["bend_radius"] * math.radians(params["angle_degrees"])
            )
            self.assertAlmostEqual(result["surface"]["analytic_volume"], expected)
            self.assertLess(result["surface"]["relative_volume_error"], 0.02)

    def test_region_manifest_rejects_wrong_patch_geometry_even_when_counts_match(self):
        from grid.stl_to_gmsh.converter import Stl2DError

        with tempfile.TemporaryDirectory() as temporary:
            stl = Path(temporary) / "pipe_bend_90_degree.stl"
            MODULE.generate(stl)
            region_manifest_path = stl.parent / "region_manifest.json"
            manifest = json.loads(region_manifest_path.read_text(encoding="utf-8"))
            inflow = stl.parent / manifest["regions"]["inflow"]["file"]
            outflow = stl.parent / manifest["regions"]["outflow"]["file"]
            shutil.copyfile(outflow, inflow)
            manifest["regions"]["inflow"]["sha256"] = hashlib.sha256(
                inflow.read_bytes()
            ).hexdigest()
            region_manifest_path.write_text(
                json.dumps(manifest, indent=2, sort_keys=True) + "\n",
                encoding="utf-8",
            )
            layout = stl.parent / "layout.json"
            layout.write_text(json.dumps({
                "mesh_dimension": 3,
                "volume_mesh": "region_aware_closed_surface_automatic_tetrahedra",
                "region_manifest": str(region_manifest_path),
                "mesh_size_min": 0.2,
                "mesh_size_max": 0.2,
            }), encoding="utf-8")
            with self.assertRaisesRegex(Stl2DError, "exact triangle partition"):
                convert(stl, layout, stl.parent / "invalid.geo")

    def test_cpp_generic_cut_cli_writes_cfd_region_contract(self):
        from grid.stl_to_gmsh.run_pipe_geometry_case import discover_geometry_executable

        try:
            executable = discover_geometry_executable()
        except RuntimeError as error:
            self.skipTest(str(error))

        with tempfile.TemporaryDirectory() as temporary:
            temporary = Path(temporary)
            source_directory = temporary / "source"
            output_directory = temporary / "cut"
            source_directory.mkdir()
            source_stl = source_directory / "pipe_bend_source.stl"
            subprocess.run(
                [
                    sys.executable, str(GENERATOR),
                    "--output", str(source_stl),
                    "--inlet-length", "1.7",
                    "--outlet-length", "1.7",
                ],
                check=True, capture_output=True, text=True,
            )
            command = [
                str(executable), "cut",
                "--input", str(source_stl),
                "--output-directory", str(output_directory),
                "--inlet-point", "-1.5", "0", "0",
                "--inlet-normal", "1", "0", "0",
                "--outlet-point", "1.0", "2.5", "0",
                "--outlet-normal", "0", "1", "0",
                "--inlet-keep", "positive",
                "--outlet-keep", "negative",
            ]
            result = subprocess.run(
                command, check=True, capture_output=True, text=True
            )
            self.assertIn("PASS:", result.stdout)
            report = json.loads(
                (output_directory / "cut_report.json").read_text(encoding="utf-8")
            )
            manifest = json.loads(
                (output_directory / "region_manifest.json").read_text(encoding="utf-8")
            )
            self.assertFalse(report["analytic_geometry_metadata_read"])
            self.assertFalse(report["source_region_manifest_read"])
            self.assertTrue(report["closed_surface_is_closed"])
            self.assertTrue(report["caps"]["inlet_port"]["generated"])
            self.assertFalse(report["caps"]["inlet_port"]["reused_from_source"])
            self.assertTrue(report["caps"]["outlet_port"]["generated"])
            self.assertFalse(report["caps"]["outlet_port"]["reused_from_source"])
            self.assertEqual(set(manifest["regions"]), {"wall", "inflow", "outflow"})
            for region in manifest["regions"].values():
                artifact = output_directory / region["file"]
                self.assertTrue(artifact.is_file())
                self.assertEqual(
                    hashlib.sha256(artifact.read_bytes()).hexdigest(),
                    region["sha256"],
                )

            # The same native cutter must report source-cap reuse when both
            # requested planes coincide exactly with the source terminal caps.
            coplanar_source = source_directory / "pipe_bend_coplanar_source.stl"
            subprocess.run(
                [
                    sys.executable, str(GENERATOR),
                    "--output", str(coplanar_source),
                    "--inlet-length", "1.5",
                    "--outlet-length", "1.5",
                ],
                check=True, capture_output=True, text=True,
            )
            coplanar_output = temporary / "coplanar_cut"
            coplanar_command = command.copy()
            coplanar_command[coplanar_command.index("--input") + 1] = str(coplanar_source)
            coplanar_command[coplanar_command.index("--output-directory") + 1] = str(coplanar_output)
            subprocess.run(coplanar_command, check=True, capture_output=True, text=True)
            coplanar_report = json.loads(
                (coplanar_output / "cut_report.json").read_text(encoding="utf-8")
            )
            for cap_name in ("inlet_port", "outlet_port"):
                with self.subTest(cap=cap_name):
                    self.assertFalse(coplanar_report["caps"][cap_name]["generated"])
                    self.assertTrue(coplanar_report["caps"][cap_name]["reused_from_source"])
                    self.assertFalse(coplanar_report["caps"][cap_name]["omitted"])

    def test_90_degree_occ_routes_are_catalogued_and_build_distinct_geo_profiles(self):
        import importlib.util

        runner_path = (
            ROOT / "grid/stl_to_gmsh/3d/pipe_bend/90_degree/"
            "automatic_tetrahedra/run_pipe_bend_route.py"
        )
        spec = importlib.util.spec_from_file_location(
            "oneflow_pipe_bend_90_occ_route_test_runner", runner_path
        )
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        geo_native = module.build_occ_geo(mesh_size=0.25, msh_version=4.1)
        geo_stl = module.build_occ_geo(mesh_size=0.25, msh_version=2.2)
        self.assertIn('SetFactory("OpenCASCADE")', geo_native)
        self.assertIn('Physical Surface("wall"', geo_native)
        self.assertIn('Physical Surface("inflow"', geo_native)
        self.assertIn('Physical Surface("outflow"', geo_native)
        self.assertIn('Physical Volume("fluid_domain"', geo_native)
        self.assertIn("Mesh.MshFileVersion = 4.1", geo_native)
        self.assertIn("Mesh.MshFileVersion = 2.2", geo_stl)
        catalog = json.loads((ROOT / "grid/case_catalog.json").read_text(encoding="utf-8"))
        for route in ("occ_native", "occ_to_stl"):
            entry = next(
                item for item in catalog["cases"]
                if item["id"] == f"stl_to_gmsh_pipe_bend_90_degree_{route}"
            )
            self.assertEqual(entry["geometry_source"], route)
            self.assertEqual(entry["geometry_variant"], "90_degree")
            implementations = {
                item["id"]: item for item in entry["execution"]["implementations"]
            }
            self.assertEqual(set(implementations), {"python_reference", "hybrid", "native_cpp_geometry"})
            self.assertEqual(implementations["python_reference"]["kind"], "python")
            self.assertEqual(implementations["native_cpp_geometry"]["kind"], "cpp")
            self.assertEqual(implementations["hybrid"]["kind"], "hybrid")
            self.assertEqual(implementations["hybrid"]["workspace_component"], "hybrid")
            self.assertEqual(
                implementations["native_cpp_geometry"]["workspace_component"], "cpp"
            )
            self.assertEqual(
                implementations["python_reference"]["workspace_component"], "python"
            )
            for implementation in implementations.values():
                self.assertTrue((ROOT / implementation["script"]).is_file())

    @unittest.skipUnless(
        os.environ.get("ONEFLOW_RUN_GMSH_TESTS") == "1"
        and _find_gmsh(),
        "Set ONEFLOW_RUN_GMSH_TESTS=1 and configure GMSH_EXECUTABLE or install Gmsh",
    )
    def test_native_cpp_pipe_geometry_runner_writes_stage_events(self):
        from grid.stl_to_gmsh import run_pipe_geometry_native_cpp_case as runner

        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            executable = root / "OneFLOW_Geometry_CLI.exe"
            executable.write_text("test executable", encoding="utf-8")
            events_directory = root / "cpp" / "stl_to_gmsh" / "events"
            events_directory.mkdir(parents=True)
            (events_directory / "directory_reader_sentinel.txt").write_text(
                "keep the existing directory", encoding="utf-8"
            )
            original_run = runner.subprocess.run
            commands = []

            def fake_run(command, **kwargs):
                commands.append(command)
                if command[1] == "mesh-stl-volume":
                    output = Path(command[command.index("--msh") + 1])
                    event_path = Path(command[command.index("--events") + 1])
                    event_path.parent.mkdir(parents=True, exist_ok=True)
                    event_path.write_text(json.dumps({
                        "language": "cpp",
                        "module": "NativeVolumeMeshPipeline",
                        "stage_id": "volume_mesh_generation",
                    }) + "\n", encoding="utf-8")
                else:
                    output = Path(command[command.index("--output") + 1])
                    (output.parent / "region_manifest.json").write_text("{}", encoding="utf-8")
                output.parent.mkdir(parents=True, exist_ok=True)
                output.write_text("test artifact", encoding="utf-8")
                return subprocess.CompletedProcess(command, 0)

            runner.subprocess.run = fake_run
            try:
                runner.run_case(
                    root / "cpp" / "stl_to_gmsh",
                    gmsh="gmsh",
                    executable=executable,
                    geometry="pipe-bend",
                )
            finally:
                runner.subprocess.run = original_run

            events = root / "cpp" / "stl_to_gmsh" / "events"
            self.assertEqual(
                (events / "directory_reader_sentinel.txt").read_text(encoding="utf-8"),
                "keep the existing directory",
            )
            self.assertTrue((events / "source_stl_generation.events.jsonl").is_file())
            self.assertTrue((events / "volume_mesh_generation.events.jsonl").is_file())
            source_records = [
                json.loads(line) for line in
                (events / "source_stl_generation.events.jsonl").read_text(encoding="utf-8").splitlines()
            ]
            volume_records = [
                json.loads(line) for line in
                (events / "volume_mesh_generation.events.jsonl").read_text(encoding="utf-8").splitlines()
            ]
            self.assertEqual({item["language"] for item in source_records}, {"cpp"})
            self.assertEqual({item["module"] for item in source_records}, {"OneFLOW_Geometry_CLI"})
            self.assertEqual({item["language"] for item in volume_records}, {"cpp"})
            self.assertEqual({item["module"] for item in volume_records}, {"NativeVolumeMeshPipeline"})
            self.assertEqual(len(commands), 2)
            self.assertTrue(all(Path(command[0]).samefile(executable) for command in commands))
            self.assertEqual(commands[1][1], "mesh-stl-volume")
            self.assertIn("--region-manifest", commands[1])
            self.assertEqual(
                Path(commands[1][commands[1].index("--region-manifest") + 1]),
                root / "cpp" / "stl_to_gmsh" / "input" / "region_manifest.json",
            )
            self.assertEqual(commands[1][commands[1].index("--stage-id") + 1], "volume_mesh_generation")
            self.assertNotIn("generate_volume_mesh.py", " ".join(commands[1]))

    @unittest.skipUnless(
        os.environ.get("ONEFLOW_RUN_GMSH_TESTS") == "1"
        and _find_gmsh(),
        "Set ONEFLOW_RUN_GMSH_TESTS=1 and configure GMSH_EXECUTABLE or install Gmsh",
    )
    def test_native_cpp_manual_stl_generates_region_aware_volume_mesh(self):
        from grid.stl_to_gmsh import run_pipe_geometry_native_cpp_case as runner

        gmsh = _find_gmsh()
        executable = runner.discover_geometry_executable()
        with tempfile.TemporaryDirectory() as temporary:
            case_directory = Path(temporary)
            mesh = runner.run_case(
                case_directory, gmsh=gmsh, mesh_size=0.25,
                executable=executable, geometry="pipe-bend",
            )
            report = json.loads(
                mesh.with_suffix(".report.json").read_text(encoding="utf-8")
            )
            self.assertTrue(report["validated"])
            self.assertEqual(report["status"], "success")
            self.assertGreater(report["tetrahedral_topology"]["tetrahedron_count"], 0)
            self.assertEqual(
                {(item["name"], item["dimension"]) for item in report["physical_groups"]},
                {("wall", 2), ("inflow", 2), ("outflow", 2), ("fluid_domain", 3)},
            )
            manifest = json.loads(
                (case_directory / "input" / "region_manifest.json").read_text(encoding="utf-8")
            )
            self.assertEqual(set(manifest["regions"]), {"wall", "inflow", "outflow"})
            self.assertFalse(manifest.get("subregions"))
            event_path = case_directory / "events" / "volume_mesh_generation.events.jsonl"
            records = [json.loads(line) for line in event_path.read_text(encoding="utf-8").splitlines()]
            self.assertEqual({item["language"] for item in records}, {"cpp"})
            self.assertEqual({item["module"] for item in records}, {"NativeVolumeMeshPipeline"})
            self.assertEqual({item["stage_id"] for item in records}, {"volume_mesh_generation"})

    @unittest.skipUnless(
        os.environ.get("ONEFLOW_RUN_GMSH_TESTS") == "1"
        and _find_gmsh(),
        "Set ONEFLOW_RUN_GMSH_TESTS=1 and configure GMSH_EXECUTABLE or install Gmsh",
    )
    def test_gmsh_generates_90_degree_occ_native_volume(self):
        import importlib.util

        gmsh = _find_gmsh()
        runner_path = (
            ROOT / "grid/stl_to_gmsh/3d/pipe_bend/90_degree/"
            "automatic_tetrahedra/run_pipe_bend_route.py"
        )
        spec = importlib.util.spec_from_file_location(
            "oneflow_pipe_bend_90_occ_native_gmsh_test_runner", runner_path
        )
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        with tempfile.TemporaryDirectory() as temporary:
            mesh = module.run_case(
                Path(temporary), gmsh=gmsh, route="occ_native", mesh_size=0.25
            )
            summary = module._validate_volume_mesh(mesh)
            self.assertGreater(summary["tetrahedron_elements"], 0)
            self.assertTrue((Path(temporary) / "input" / "pipe_bend_90_degree_occ.geo").is_file())
            self.assertFalse((Path(temporary) / "input" / "pipe_bend_90_degree_occ.stl").exists())
            source_events = Path(temporary) / "events" / "source_geometry_generation.events.jsonl"
            self.assertTrue(source_events.is_file())
            self.assertEqual(
                {json.loads(line)["stage_id"] for line in source_events.read_text(encoding="utf-8").splitlines()},
                {"source_geometry_generation"},
            )

    @unittest.skipUnless(
        os.environ.get("ONEFLOW_RUN_GMSH_TESTS") == "1"
        and _find_gmsh(),
        "Set ONEFLOW_RUN_GMSH_TESTS=1 and configure GMSH_EXECUTABLE or install Gmsh",
    )
    def test_gmsh_generates_90_degree_occ_to_stl_volume(self):
        import importlib.util

        gmsh = _find_gmsh()
        runner_path = (
            ROOT / "grid/stl_to_gmsh/3d/pipe_bend/90_degree/"
            "automatic_tetrahedra/run_pipe_bend_route.py"
        )
        spec = importlib.util.spec_from_file_location(
            "oneflow_pipe_bend_90_occ_to_stl_gmsh_test_runner", runner_path
        )
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        with tempfile.TemporaryDirectory() as temporary:
            mesh = module.run_case(
                Path(temporary), gmsh=gmsh, route="occ_to_stl", mesh_size=0.25
            )
            summary = module._validate_volume_mesh(mesh)
            self.assertGreater(summary["tetrahedron_elements"], 0)
            input_dir = Path(temporary) / "input"
            self.assertTrue((input_dir / "pipe_bend_90_degree_occ.stl").is_file())
            manifest = json.loads((input_dir / "region_manifest.json").read_text(encoding="utf-8"))
            self.assertEqual(set(manifest["regions"]), {"wall", "inflow", "outflow"})
            self.assertTrue((input_dir / "pipe_bend_90_degree_occ.geometry.json").is_file())
            events = Path(temporary) / "events"
            self.assertEqual(
                {path.name for path in events.glob("*.events.jsonl")},
                {"source_geometry_generation.events.jsonl", "surface_export.events.jsonl",
                 "volume_mesh_generation.events.jsonl", "surface_validation.events.jsonl"},
            )

    @unittest.skipUnless(
        os.environ.get("ONEFLOW_RUN_GMSH_TESTS") == "1"
        and _find_gmsh(),
        "Set ONEFLOW_RUN_GMSH_TESTS=1 and configure GMSH_EXECUTABLE or install Gmsh",
    )
    def test_cpp_occ_routes_generate_inspectable_geo_and_tetrahedra(self):
        from grid.stl_to_gmsh.run_pipe_geometry_case import discover_geometry_executable

        gmsh = _find_gmsh()
        try:
            executable = discover_geometry_executable()
        except RuntimeError as error:
            self.skipTest(str(error))
        runner_path = (
            ROOT / "grid/stl_to_gmsh/3d/pipe_bend/90_degree/"
            "automatic_tetrahedra/run_pipe_bend_route.py"
        )
        spec = importlib.util.spec_from_file_location(
            "oneflow_pipe_bend_cpp_occ_integration_runner", runner_path
        )
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        for route in ("occ_native", "occ_to_stl"):
            with self.subTest(route=route), tempfile.TemporaryDirectory() as temporary:
                mesh = module.run_case(
                    Path(temporary), gmsh=gmsh, route=route, mesh_size=0.25,
                    geometry_executable=executable,
                )
                input_dir = Path(temporary) / "input"
                geo = input_dir / "pipe_bend_90_degree_occ.geo"
                self.assertTrue(geo.is_file())
                geo_text = geo.read_text(encoding="ascii")
                self.assertIn('SetFactory("OpenCASCADE")', geo_text)
                self.assertIn('Physical Surface("wall"', geo_text)
                self.assertIn('Physical Surface("inflow"', geo_text)
                self.assertIn('Physical Surface("outflow"', geo_text)
                self.assertIn('Physical Volume("fluid_domain"', geo_text)
                self.assertTrue(mesh.is_file())
                source_events = Path(temporary) / "events" / "source_geometry_generation.events.jsonl"
                self.assertTrue(source_events.is_file())
                source_records = [json.loads(line) for line in source_events.read_text(encoding="utf-8").splitlines()]
                self.assertEqual({item["language"] for item in source_records}, {"cpp"})
                self.assertEqual({item["module"] for item in source_records}, {"OneFLOW_Geometry_CLI"})
                summary = module._validate_volume_mesh(mesh)
                self.assertGreater(summary["tetrahedron_elements"], 0)
                if route == "occ_native":
                    self.assertFalse((input_dir / "pipe_bend_90_degree_occ.stl").exists())
                else:
                    stl = input_dir / "pipe_bend_90_degree_occ.stl"
                    manifest = json.loads(
                        (input_dir / "region_manifest.json").read_text(encoding="utf-8")
                    )
                    self.assertTrue(stl.is_file())
                    self.assertEqual(set(manifest["regions"]), {"wall", "inflow", "outflow"})
                    self.assertTrue(stl.with_suffix(".geometry.json").is_file())

    def test_90_degree_generic_planar_cut_reuses_coplanar_end_caps_without_metadata(self):
        import importlib.util

        runner_path = (
            ROOT / "grid/stl_to_gmsh/3d/pipe_bend/90_degree/"
            "generic_planar_cut/automatic_tetrahedra/python/run_case.py"
        )
        spec = importlib.util.spec_from_file_location(
            "oneflow_pipe_bend_90_generic_cut_test_runner", runner_path
        )
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        with tempfile.TemporaryDirectory() as temporary:
            prepared = module.prepare_cut_surface(Path(temporary) / "input")
            report = prepared["cut_report"]
            self.assertFalse(report["analytic_geometry_metadata_read"])
            self.assertFalse(report["source_region_manifest_read"])
            self.assertTrue(report["closed_surface_is_closed"])
            for cap_name in ("inlet_port", "outlet_port"):
                with self.subTest(cap=cap_name):
                    cap = report["caps"][cap_name]
                    self.assertTrue(cap["reused_from_source"])
                    self.assertFalse(cap["generated"])
                    self.assertFalse(cap["omitted"])
            self.assertEqual(
                set(prepared["region_manifest"]["regions"]),
                {"wall", "inflow", "outflow"},
            )

    @unittest.skipUnless(
        os.environ.get("ONEFLOW_RUN_GMSH_TESTS") == "1" and _find_gmsh(),
        "Set ONEFLOW_RUN_GMSH_TESTS=1 and configure GMSH_EXECUTABLE or install Gmsh",
    )
    def test_gmsh_generates_90_degree_generic_planar_cut_cpp_volume(self):
        import importlib.util
        from grid.stl_to_gmsh.run_pipe_geometry_case import discover_geometry_executable

        gmsh = _find_gmsh()
        if not gmsh:
            self.skipTest("Gmsh is not available through GMSH_EXECUTABLE or PATH")
        try:
            executable = discover_geometry_executable()
        except RuntimeError as error:
            self.skipTest(str(error))
        runner_path = (
            ROOT / "grid/stl_to_gmsh/3d/pipe_bend/90_degree/"
            "generic_planar_cut/automatic_tetrahedra/cpp/run_case.py"
        )
        spec = importlib.util.spec_from_file_location(
            "oneflow_pipe_bend_90_generic_cut_native_cpp_test_runner", runner_path
        )
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        with tempfile.TemporaryDirectory() as temporary:
            case_root = Path(temporary)
            mesh = module.run_case(
                case_root, gmsh=gmsh, mesh_size=0.25, executable=executable,
            )
            from grid.stl_to_gmsh.converter import inspect_msh4
            summary = inspect_msh4(mesh)
            groups = {
                (item["dimension"], item["name"])
                for item in summary["physical_groups"]
            }
            self.assertEqual(groups, {
                (2, "wall"), (2, "inflow"), (2, "outflow"), (3, "fluid_domain")
            })
            self.assertGreater(summary["tetrahedron_elements"], 0)

            expected_stages = (
                "source_stl_generation", "surface_cut",
                "surface_validation", "volume_mesh_generation",
            )
            execution_log = (case_root / "events" / "implementation_execution.log").read_text(
                encoding="utf-8"
            )
            from tools.verification.implementation_detection import scan_implementation_logs

            evidence = scan_implementation_logs(case_root, expected_stages=set(expected_stages))
            self.assertEqual(evidence["status"], "PASS", evidence)
            self.assertEqual(len(evidence["implementations"]), 1, evidence)
            implementation = evidence["implementations"][0]
            self.assertEqual(implementation["classification"], "C++", implementation)
            self.assertEqual(implementation["languages"], ["cpp"], implementation)
            self.assertTrue(
                set(expected_stages) <= set(implementation["observed_stages"]),
                implementation,
            )
            self.assertTrue(
                all(
                    event_file["status"] == "VALID" and not event_file["issues"]
                    for event_file in implementation["event_files"]
                ),
                implementation["event_files"],
            )

            # The human-readable execution summary uses tagged records,
            # not bare START/END prefixes.  Its lifecycle may also contain
            # nested implementation records for one stage, so do not impose
            # a fixed event count here.  The JSONL scanner above is the
            # authoritative contract: it validates each event file's schema,
            # stage lifecycle, and required stage coverage.
            starts = execution_log.count("[IMPLEMENTATION][START]")
            ends = execution_log.count("[IMPLEMENTATION][END]")
            self.assertGreater(starts, 0, execution_log)
            self.assertEqual(starts, ends, execution_log)

    def test_gmsh_generates_90_degree_generic_planar_cut_volume(self):
        import importlib.util

        runner_path = (
            ROOT / "grid/stl_to_gmsh/3d/pipe_bend/90_degree/"
            "generic_planar_cut/automatic_tetrahedra/python/run_case.py"
        )
        spec = importlib.util.spec_from_file_location(
            "oneflow_pipe_bend_90_generic_cut_gmsh_test_runner", runner_path
        )
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        gmsh = _find_gmsh()
        if not gmsh:
            self.skipTest("Gmsh is not available on PATH in this test process")
        with tempfile.TemporaryDirectory() as temporary:
            mesh = module.run_case(Path(temporary), gmsh=gmsh, mesh_size=0.25)
            from grid.stl_to_gmsh.converter import inspect_msh4
            summary = inspect_msh4(mesh)
            groups = {
                (item["dimension"], item["name"])
                for item in summary["physical_groups"]
            }
            self.assertEqual(groups, {
                (2, "wall"), (2, "inflow"), (2, "outflow"), (3, "fluid_domain")
            })
            self.assertGreater(summary["tetrahedron_elements"], 0)

    def test_gmsh_generates_pipe_bend_volume_with_named_physical_groups(self):
        from grid.stl_to_gmsh.generate_volume_mesh import generate

        gmsh = _find_gmsh()
        if not gmsh:
            self.skipTest("Gmsh is not available on PATH in this test process")
        with tempfile.TemporaryDirectory() as temporary:
            stl = Path(temporary) / "pipe_bend_90_degree.stl"
            MODULE.generate(stl)
            report = generate(
                stl, Path(temporary) / "pipe_bend_90_degree.msh",
                gmsh, 0.25, 0.25,
            )
            self.assertEqual(report["stages"]["geometry"]["status"], "PASS")
            self.assertEqual(report["stages"]["gmsh"]["status"], "PASS")
            self.assertEqual(report["stages"]["physical_groups"]["status"], "PASS")
            groups = {
                (item["dimension"], item["name"])
                for item in report["mesh_summary"]["physical_groups"]
            }
            self.assertEqual(groups, {
                (2, "wall"), (2, "inflow"), (2, "outflow"), (3, "fluid_domain")
            })
            self.assertGreater(report["mesh_summary"]["tetrahedron_elements"], 0)

    def _assert_cpp_generator_matches_python_geometry(self, cpp_stl):
        self.assertTrue(cpp_stl.is_file())
        cpp_region_manifest_path = cpp_stl.parent / "region_manifest.json"
        cpp_geometry_manifest_path = cpp_stl.with_suffix(".geometry.json")
        self.assertTrue(cpp_region_manifest_path.is_file())
        self.assertTrue(cpp_geometry_manifest_path.is_file())
        cpp_region_manifest = json.loads(
            cpp_region_manifest_path.read_text(encoding="utf-8")
        )
        cpp_geometry_manifest = json.loads(
            cpp_geometry_manifest_path.read_text(encoding="utf-8")
        )
        self.assertEqual(
            cpp_region_manifest["schema"], "oneflow.stl-surface-regions"
        )
        self.assertEqual(
            cpp_region_manifest["closed_surface_sha256"],
            hashlib.sha256(cpp_stl.read_bytes()).hexdigest(),
        )
        self.assertEqual(
            cpp_geometry_manifest["schema"], "oneflow.stl-geometry-manifest"
        )
        self.assertEqual(
            cpp_geometry_manifest["generator"]["name"],
            "oneflow_pipe_bend_geometry",
        )
        self.assertEqual(
            cpp_geometry_manifest["generator"]["source"],
            "OneFLOWGeometry.cpp",
        )
        self.assertEqual(
            len(cpp_geometry_manifest["generator"]["source_sha256"]), 64
        )
        self.assertEqual(
            cpp_geometry_manifest["stl_sha256"],
            hashlib.sha256(cpp_stl.read_bytes()).hexdigest(),
        )
        for name in ("wall", "inflow", "outflow"):
            record = cpp_region_manifest["regions"][name]
            region_file = cpp_stl.parent / record["file"]
            self.assertTrue(region_file.is_file())
            self.assertEqual(
                hashlib.sha256(region_file.read_bytes()).hexdigest(),
                record["sha256"],
            )
            self.assertEqual(
                len(read_stl(region_file)), record["triangle_count"]
            )
        with tempfile.TemporaryDirectory() as temporary:
            python_stl = MODULE.generate(
                Path(temporary) / "pipe_bend_python.stl"
            )["stl"]
            layout = Path(temporary) / "cpp-layout.json"
            layout.write_text(json.dumps({
                "mesh_dimension": 3,
                "volume_mesh": "region_aware_closed_surface_automatic_tetrahedra",
                "region_manifest": str(cpp_region_manifest_path),
                "mesh_size_min": 0.2,
                "mesh_size_max": 0.2,
            }), encoding="utf-8")
            conversion = convert(
                cpp_stl, layout, Path(temporary) / "cpp-pipe-bend.geo"
            )
            self.assertEqual(
                conversion["geometry"], "region_aware_generic_stl"
            )
            self.assertEqual(
                set(conversion["region_triangle_counts"]),
                {"wall", "inflow", "outflow"},
            )
            cpp_metrics = analyze_surface(read_stl(cpp_stl))
            python_metrics = analyze_surface(read_stl(python_stl))
            for metrics in (cpp_metrics, python_metrics):
                self.assertEqual(metrics["status"], "valid")
                self.assertTrue(metrics["closed"])
                self.assertTrue(metrics["edge_manifold"])
                self.assertTrue(metrics["consistently_oriented"])
                self.assertEqual(metrics["connected_component_count"], 1)
            self.assertEqual(cpp_metrics["triangle_count"], python_metrics["triangle_count"])
            self.assertEqual(
                cpp_metrics["welded_vertex_count"], python_metrics["welded_vertex_count"]
            )
            self.assertAlmostEqual(
                cpp_metrics["surface_area"], python_metrics["surface_area"], delta=1.0e-4
            )
            cpp_volume = cpp_metrics["components"][0]["signed_volume"]
            python_volume = python_metrics["components"][0]["signed_volume"]
            self.assertAlmostEqual(cpp_volume, python_volume, delta=1.0e-5)
            for axis in ("x", "y", "z"):
                for index in (0, 1):
                    self.assertAlmostEqual(
                        cpp_metrics["coordinate_bounds"][axis][index],
                        python_metrics["coordinate_bounds"][axis][index],
                        delta=1.0e-6,
                    )

    def test_cpp_generator_matches_python_geometry(self):
        configured_stl = os.environ.get("ONEFLOW_PIPE_BEND_CPP_STL")
        if configured_stl:
            self._assert_cpp_generator_matches_python_geometry(Path(configured_stl))
            return
        runner_path = (
            ROOT / "grid/stl_to_gmsh/3d/pipe_bend/90_degree"
            / "automatic_tetrahedra/run_pipe_bend_cpp_case.py"
        )
        runner_spec = importlib.util.spec_from_file_location(
            "oneflow_pipe_bend_cli_test_runner", runner_path
        )
        runner = importlib.util.module_from_spec(runner_spec)
        runner_spec.loader.exec_module(runner)
        try:
            executable = runner.discover_geometry_executable()
        except RuntimeError as error:
            self.skipTest(str(error))
        with tempfile.TemporaryDirectory() as temporary:
            cpp_stl = Path(temporary) / "pipe_bend_90_degree.stl"
            subprocess.run(
                [str(executable), "pipe-bend", "--output", str(cpp_stl)],
                check=True, capture_output=True, text=True,
            )
            self._assert_cpp_generator_matches_python_geometry(cpp_stl)

    def test_cpp_circular_pipe_reuses_sweep_kernel_and_writes_region_manifest(self):
        runner_path = (
            ROOT / "grid/stl_to_gmsh/3d/pipe_bend/90_degree"
            / "automatic_tetrahedra/run_pipe_bend_cpp_case.py"
        )
        runner_spec = importlib.util.spec_from_file_location(
            "oneflow_circular_pipe_cli_test_runner", runner_path
        )
        runner = importlib.util.module_from_spec(runner_spec)
        runner_spec.loader.exec_module(runner)
        try:
            executable = runner.discover_geometry_executable()
        except RuntimeError as error:
            self.skipTest(str(error))
        with tempfile.TemporaryDirectory() as temporary:
            stl = Path(temporary) / "circular_pipe.stl"
            subprocess.run(
                [str(executable), "circular-pipe", "--length", "3.0",
                 "--radius", "0.5", "--circumferential-divisions", "32",
                 "--axial-divisions", "12", "--output", str(stl)],
                check=True, capture_output=True, text=True,
            )
            self.assertTrue(stl.is_file())
            region_manifest = json.loads(
                (stl.parent / "region_manifest.json").read_text(encoding="utf-8")
            )
            geometry_manifest = json.loads(
                stl.with_suffix(".geometry.json").read_text(encoding="utf-8")
            )
            self.assertEqual(geometry_manifest["asset_id"], "geometry.pipe.circular_pipe")
            self.assertEqual(geometry_manifest["generator"]["name"], "oneflow_circular_pipe_geometry")
            self.assertEqual(region_manifest["schema"], "oneflow.stl-surface-regions")
            self.assertEqual(set(region_manifest["regions"]), {"wall", "inflow", "outflow"})
            metrics = analyze_surface(read_stl(stl))
            self.assertEqual(metrics["status"], "valid")
            self.assertTrue(metrics["closed"])
            self.assertTrue(metrics["edge_manifold"])
            self.assertTrue(metrics["consistently_oriented"])
            self.assertEqual(metrics["connected_component_count"], 1)
            self.assertGreater(metrics["components"][0]["signed_volume"], 0.0)


    def test_90_degree_generic_planar_cut_route_is_registered(self):
        catalog = json.loads((ROOT / "grid/case_catalog.json").read_text(encoding="utf-8"))
        entry = next(
            item for item in catalog["cases"]
            if item["id"] == "stl_to_gmsh_pipe_bend_90_degree_generic_planar_cut"
        )
        self.assertEqual(entry["geometry_source"], "generic_planar_cut")
        implementations = {
            item["id"]: item for item in entry["execution"]["implementations"]
        }
        self.assertEqual(set(implementations), {"python_reference", "hybrid", "native_cpp_geometry"})
        self.assertEqual(implementations["python_reference"]["implementation"], "python")
        self.assertEqual(implementations["native_cpp_geometry"]["kind"], "cpp")
        self.assertTrue((ROOT / entry["execution"]["script"]).is_file())

    def test_90_degree_manual_stl_route_registers_python_and_cpp(self):
        catalog = json.loads((ROOT / "grid/case_catalog.json").read_text(encoding="utf-8"))
        entry = next(
            item for item in catalog["cases"]
            if item["id"] == "stl_to_gmsh_pipe_bend_90_degree_manual_stl"
        )
        self.assertEqual(entry["geometry_source"], "manual_stl")
        implementations = {
            item["id"]: item for item in entry["execution"]["implementations"]
        }
        self.assertEqual(set(implementations), {"python_reference", "hybrid", "native_cpp_geometry"})
        self.assertEqual(implementations["python_reference"]["kind"], "python")
        self.assertEqual(implementations["native_cpp_geometry"]["kind"], "cpp")
        self.assertEqual(implementations["native_cpp_geometry"]["geometry"], "pipe-bend")
        for implementation in implementations.values():
            self.assertTrue((ROOT / implementation["script"]).is_file())

    def test_pipe_bend_catalog_exposes_both_geometry_implementations(self):
        catalog = json.loads((ROOT / "grid/case_catalog.json").read_text(encoding="utf-8"))
        entry = next(
            item for item in catalog["cases"]
            if item["id"] == "stl_to_gmsh_pipe_bend_90_degree"
        )
        implementations = {
            item["id"]: item for item in entry["execution"]["implementations"]
        }
        self.assertEqual(set(implementations), {"python_reference", "hybrid", "native_cpp_geometry"})
        self.assertNotIn("default", implementations["python_reference"])
        self.assertNotIn("default", implementations["native_cpp_geometry"])
        self.assertEqual(implementations["python_reference"]["kind"], "python")
        self.assertEqual(implementations["native_cpp_geometry"]["kind"], "cpp")
        self.assertEqual(
            implementations["native_cpp_geometry"]["compiler_standard"], "c++20"
        )
        self.assertTrue(
            (ROOT / implementations["native_cpp_geometry"]["script"]).is_file()
        )


    @unittest.skipUnless(
        os.environ.get("ONEFLOW_RUN_GMSH_TESTS") == "1"
        and _find_gmsh(),
        "Set ONEFLOW_RUN_GMSH_TESTS=1 and configure GMSH_EXECUTABLE or install Gmsh",
    )
    def test_cpp_case_runner_generates_msh4_with_shared_physical_groups(self):
        runner_path = (
            ROOT / "grid/stl_to_gmsh/3d/pipe_bend/90_degree"
            / "automatic_tetrahedra/run_pipe_bend_cpp_case.py"
        )
        runner_spec = importlib.util.spec_from_file_location(
            "oneflow_pipe_bend_cpp_case_integration_runner", runner_path
        )
        self.assertIsNotNone(runner_spec)
        self.assertIsNotNone(runner_spec.loader)
        runner = importlib.util.module_from_spec(runner_spec)
        runner_spec.loader.exec_module(runner)
        try:
            executable = runner.discover_geometry_executable()
        except RuntimeError as error:
            self.skipTest(str(error))
        gmsh = _find_gmsh()
        with tempfile.TemporaryDirectory() as temporary:
            mesh = runner.run_case(
                Path(temporary) / "case",
                gmsh=gmsh,
                mesh_size=0.25,
                executable=executable,
            )
            self.assertTrue(mesh.is_file())
            self.assertGreater(mesh.stat().st_size, 0)
            report = json.loads(
                mesh.with_suffix(".report.json").read_text(encoding="utf-8")
            )
            self.assertEqual(report["stages"]["geometry"]["status"], "PASS")
            self.assertEqual(report["stages"]["gmsh"]["status"], "PASS")
            self.assertEqual(report["stages"]["physical_groups"]["status"], "PASS")
            groups = {
                (item["dimension"], item["name"])
                for item in report["mesh_summary"]["physical_groups"]
            }
            self.assertEqual(
                groups,
                {(2, "wall"), (2, "inflow"), (2, "outflow"), (3, "fluid_domain")},
            )
            self.assertGreater(report["mesh_summary"]["tetrahedron_elements"], 0)

    def test_cpp_case_runner_uses_prebuilt_geometry_cli(self):
        runner_path = (
            ROOT / "grid/stl_to_gmsh/3d/pipe_bend/90_degree"
            / "automatic_tetrahedra/run_pipe_bend_cpp_case.py"
        )
        runner_spec = importlib.util.spec_from_file_location(
            "oneflow_pipe_bend_cpp_case_runner", runner_path
        )
        self.assertIsNotNone(runner_spec)
        self.assertIsNotNone(runner_spec.loader)
        runner = importlib.util.module_from_spec(runner_spec)
        runner_spec.loader.exec_module(runner)
        try:
            executable = runner.discover_geometry_executable()
        except RuntimeError as error:
            self.skipTest(str(error))
        with tempfile.TemporaryDirectory() as temporary:
            workspace = Path(temporary)
            stl = workspace / "input" / "pipe_bend_90_degree.stl"
            stl.parent.mkdir(parents=True)
            subprocess.run(
                [str(executable), "pipe-bend", "--output", str(stl)],
                cwd=ROOT, check=True, capture_output=True, text=True,
            )
            self.assertTrue(stl.is_file())
            self.assertTrue((stl.parent / "region_manifest.json").is_file())
            self.assertTrue(stl.with_suffix(".geometry.json").is_file())
            self._assert_cpp_generator_matches_python_geometry(stl)

    def test_invalid_geometry_and_source_tree_output_are_rejected(self):
        with tempfile.TemporaryDirectory() as temporary:
            with self.assertRaisesRegex(ValueError, "bend_radius"):
                MODULE.build_surface(radius=0.5, bend_radius=0.5)
            with self.assertRaisesRegex(ValueError, "outside the OneFLOW source tree"):
                MODULE.generate(ROOT / "build" / "forbidden_pipe_bend.stl")


    def test_native_pipe_geometry_runner_is_shared_by_legacy_entry_point(self):
        # Import the shared runner through its canonical package name. The legacy
        # shim imports this same module; loading the file under an ad-hoc spec name
        # would create a second module object and make function identity differ.
        shared = importlib.import_module("grid.stl_to_gmsh.run_pipe_geometry_case")

        legacy_path = (
            ROOT / "grid/stl_to_gmsh/3d/pipe_bend/90_degree"
            / "automatic_tetrahedra/run_pipe_bend_cpp_case.py"
        )
        legacy_spec = importlib.util.spec_from_file_location(
            "oneflow_legacy_pipe_bend_runner", legacy_path
        )
        self.assertIsNotNone(legacy_spec)
        self.assertIsNotNone(legacy_spec.loader)
        legacy = importlib.util.module_from_spec(legacy_spec)
        legacy_spec.loader.exec_module(legacy)

        self.assertIs(legacy.run_case, shared.run_case)
        self.assertIs(legacy.discover_geometry_executable, shared.discover_geometry_executable)
        self.assertEqual(
            shared.GEOMETRY_ASSETS,
            {
                "pipe-bend": "pipe_bend_90_degree",
                "s-bend": "s_bend",
                "circular-pipe": "circular_pipe",
            },
        )
        with self.assertRaisesRegex(ValueError, "Unsupported geometry"):
            shared.run_case(Path("unused"), gmsh="gmsh", geometry="unknown")
        with self.assertRaisesRegex(ValueError, "mesh_size"):
            shared.run_case(Path("unused"), gmsh="gmsh", mesh_size=0)


    def test_pipe_bend_native_event_artifacts_use_the_single_events_directory(self):
        helper = (
            ROOT / "grid/stl_to_gmsh/native_cpp_stl_volume_mesh.py"
        ).read_text(encoding="utf-8")
        self.assertIn('events_path = events_directory / "volume_mesh.events.jsonl"', helper)
        self.assertNotIn('mesh.with_suffix(".volume-mesh.events.jsonl")', helper)

        generic_cpp = (
            ROOT / "grid/stl_to_gmsh/3d/pipe_bend/90_degree/"
            "generic_planar_cut/automatic_tetrahedra/cpp/run_case.py"
        ).read_text(encoding="utf-8")
        self.assertIn('"--events", str(events_directory / "volume_mesh.events.jsonl")', generic_cpp)
        self.assertNotIn('str(results_directory / "volume_mesh.events.jsonl")', generic_cpp)

        native_cli = (
            ROOT / "tools/geometry_cli/OneFLOW_Geometry_CLI.cpp"
        ).read_text(encoding="utf-8")
        self.assertIn('(eventsDirectory / "volume_mesh.events.jsonl").string()', native_cli)
        self.assertNotIn('(resultsDirectory / "pipe_bend_90_degree.events.jsonl").string()', native_cli)

    def test_occ_to_stl_cpp_runner_is_a_thin_native_cli_launcher(self):
        runner_path = (
            ROOT / "grid/stl_to_gmsh/3d/pipe_bend/90_degree/occ_to_stl/"
            "automatic_tetrahedra/cpp/run_case.py"
        )
        self.assertTrue(runner_path.is_file())
        source = runner_path.read_text(encoding="utf-8")
        self.assertIn('"pipe-bend-occ-to-stl-case"', source)
        self.assertNotIn("run_pipe_bend_route", source)
        self.assertNotIn("generate_volume_mesh", source)
        catalog = json.loads((ROOT / "grid/case_catalog.json").read_text(encoding="utf-8"))
        entry = next(
            item for item in catalog["cases"]
            if item["id"] == "stl_to_gmsh_pipe_bend_90_degree_occ_to_stl"
        )
        cpp = next(
            item for item in entry["execution"]["implementations"]
            if item["id"] == "native_cpp_geometry"
        )
        self.assertEqual(cpp["kind"], "cpp")
        self.assertEqual(
            cpp["script"],
            str(runner_path.relative_to(ROOT)).replace("\\", "/"),
        )

    @unittest.skipUnless(
        os.environ.get("ONEFLOW_RUN_GMSH_TESTS") == "1" and _find_gmsh(),
        "Set ONEFLOW_RUN_GMSH_TESTS=1 and configure GMSH_EXECUTABLE or install Gmsh",
    )
    def test_cpp_occ_to_stl_route_executes_all_core_stages_in_cpp(self):
        runner_path = (
            ROOT / "grid/stl_to_gmsh/3d/pipe_bend/90_degree/occ_to_stl/"
            "automatic_tetrahedra/cpp/run_case.py"
        )
        spec = importlib.util.spec_from_file_location(
            "oneflow_pipe_bend_occ_to_stl_cpp_runner", runner_path
        )
        runner = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(runner)
        from grid.stl_to_gmsh.run_pipe_geometry_case import discover_geometry_executable
        try:
            executable = discover_geometry_executable()
        except RuntimeError as error:
            self.skipTest(str(error))
        gmsh = _find_gmsh()
        with tempfile.TemporaryDirectory() as temporary:
            case_directory = Path(temporary) / "case"
            mesh = runner.run_case(
                case_directory, gmsh=gmsh, mesh_size=0.25, executable=executable
            )
            self.assertTrue(mesh.is_file())
            self.assertTrue(json.loads(
                (case_directory / "results" / "occ_route.report.json").read_text()
            )["validated"])
            events_dir = case_directory / "events"
            expected = {
                "source_geometry_generation", "surface_export",
                "surface_validation", "volume_mesh_generation",
            }
            event_paths = sorted(events_dir.glob("*.events.jsonl"))
            self.assertTrue(event_paths, "No implementation event streams were written")
            records = [
                json.loads(line)
                for event_path in event_paths
                for line in event_path.read_text(encoding="utf-8").splitlines()
                if line.strip()
            ]
            self.assertTrue(all(item["language"] == "cpp" for item in records))
            self.assertTrue(all(item["role"] == "core" for item in records))
            stages = {
                stage: [item for item in records if item.get("stage_id", item["stage"]) == stage]
                for stage in expected
            }
            self.assertEqual(
                {stage for stage, items in stages.items() if items},
                expected,
                "Every required route stage must be present across the event streams",
            )
            for stage, items in stages.items():
                with self.subTest(stage=stage):
                    lifecycle = [
                        item for item in items
                        if item.get("event") in {"stage_start", "stage_end"}
                    ]
                    self.assertEqual(
                        [item["event"] for item in lifecycle],
                        ["stage_start", "stage_end"],
                        "Each CORE stage must have one paired lifecycle; internal "
                        "stage_event diagnostics may appear between lifecycle records.",
                    )
                    self.assertEqual(lifecycle[0]["status"], "RUNNING")
                    self.assertEqual(lifecycle[1]["status"], "PASS")
                    self.assertTrue(
                        all(item.get("event") == "stage_event" for item in items
                            if item not in lifecycle),
                        "Non-lifecycle records must use the stage_event kind.",
                    )
            from tools.verification.implementation_detection import inspect_event_file
            for event_path in event_paths:
                event_report = inspect_event_file(event_path)
                self.assertEqual(event_report["status"], "VALID", event_report["issues"])
                self.assertEqual(event_report["languages"], ["cpp"])
            import re
            execution_log = (events_dir / "implementation_execution.log").read_text(
                encoding="utf-8"
            )
            logged_starts = re.findall(
                r"\[IMPLEMENTATION\]\[START\].*?stage=([^\s]+)",
                execution_log,
            )
            logged_ends = re.findall(
                r"\[IMPLEMENTATION\]\[END\].*?stage=([^\s]+)",
                execution_log,
            )
            self.assertCountEqual(logged_starts, expected)
            self.assertCountEqual(logged_ends, expected)
            manifest = json.loads(
                (case_directory / "input" / "region_manifest.json").read_text()
            )
            self.assertEqual(set(manifest["regions"]), {"wall", "inflow", "outflow"})
            self.assertEqual(
                {name: item["parent_region"] for name, item in manifest["subregions"].items()},
                {"inlet_port": "inflow", "outlet_port": "outflow"},
            )

    def test_native_cpp_occ_to_stl_defaults_to_msh41_and_dispatches_legacy_by_version(self):
        source = (
            ROOT / "tools/geometry_cli/OneFLOW_Geometry_CLI.cpp"
        ).read_text(encoding="utf-8")
        start = source.index("int run_pipe_bend_occ_to_stl_case")
        end = source.index("\nint run_mesh_stl_volume", start)
        route_source = source[start:end]
        self.assertIn('std::string mshVersion = "4.1";', route_source)
        self.assertIn('"--msh-version", mshVersion', route_source)
        self.assertIn('mshVersion == "4.1" ? "msh4" : "msh2"', route_source)
        self.assertIn(
            'mshVersion == "4.1" ? ONEFLOW::ReadGmsh41AsciiMesh(content) : ONEFLOW::ReadGmsh22AsciiMesh(content)',
            route_source,
        )


if __name__ == "__main__":
    unittest.main()
