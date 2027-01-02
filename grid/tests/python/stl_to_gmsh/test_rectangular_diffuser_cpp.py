from __future__ import annotations

import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[4]
CONFIG = ROOT / "grid/stl_to_gmsh/3d/variable_section_duct/rectangular_straight_diffuser/geometry/configs/generic.json"


def geometry_executable() -> Path | None:
    configured = os.environ.get("ONEFLOW_GEOMETRY_EXECUTABLE", "").strip()
    candidates = [Path(configured)] if configured else []
    suffix = ".exe" if os.name == "nt" else ""
    for relative in ("build/bin/Debug", "build/bin/Release", "build/bin",
                     "build/Debug", "build/Release", "build", "bin"):
        candidates.append(ROOT / relative / f"OneFLOW_Geometry_CLI{suffix}")
    located = shutil.which("OneFLOW_Geometry_CLI") or shutil.which("OneFLOW_Geometry_CLI.exe")
    if located:
        candidates.append(Path(located))
    return next((p.resolve() for p in candidates if p.expanduser().is_file()), None)


class RectangularDiffuserCppTests(unittest.TestCase):
    def test_all_four_routes_declare_native_cpp_adapters(self):
        catalog = json.loads((ROOT / "grid/case_catalog.json").read_text(encoding="utf-8"))
        expected = {
            "occ_native", "occ_to_stl", "manual_stl", "generic_planar_cut"
        }
        cases = [
            item for item in catalog["cases"]
            if item.get("geometry_variant") == "straight_rectangular_diffuser"
        ]
        self.assertEqual({item.get("geometry_source") for item in cases}, expected)
        for item in cases:
            implementations = item["execution"]["implementations"]
            hybrid = next(entry for entry in implementations if entry["id"] == "hybrid")
            cpp = next(entry for entry in implementations if entry["id"] == "native_cpp_geometry")
            self.assertEqual(hybrid["label"], "Hybrid", item["id"])
            self.assertEqual(hybrid["kind"], "hybrid", item["id"])
            self.assertEqual(hybrid["work_languages"], ["cpp", "python"], item["id"])
            self.assertEqual(cpp["implementation_status"], "Implemented", item["id"])
            self.assertEqual(cpp["verification_status"], "Not Verified", item["id"])
            self.assertEqual(cpp["label"], "Native C++ (Not Verified)", item["id"])
            self.assertEqual(cpp["kind"], "cpp", item["id"])
            self.assertEqual(cpp["work_languages"], ["cpp"], item["id"])
            self.assertEqual(cpp["workspace_component"], "cpp", item["id"])
            self.assertTrue(cpp["verification_reason"].strip(), item["id"])
            self.assertTrue((ROOT / cpp["script"]).is_file(), item["id"])
            self.assertTrue(cpp.get("compiler_standard"), item["id"])
            self.assertIn("Straight Rectangular Diffuser:", item["title"])
            self.assertNotIn("Rectangular Straight Diffuser", item["title"])

    def test_cmake_geometry_targets_follow_layered_names(self):
        cmake = (ROOT / "codes/CMakeLists.txt").read_text(encoding="utf-8")
        self.assertIn("add_library ( OneFLOW_Geometry STATIC", cmake)
        self.assertIn("add_executable ( OneFLOW_Geometry_CLI", cmake)
        self.assertIn("target_link_libraries ( OneFLOW_Geometry_CLI PRIVATE OneFLOW_Geometry )", cmake)
        self.assertNotIn("add_executable ( OneFLOWGeometry", cmake)

    def test_cpp_route_runner_supports_all_registered_routes(self):
        runner = (ROOT / "grid/stl_to_gmsh/run_rectangular_diffuser_cpp_case.py").read_text(
            encoding="utf-8"
        )
        for route in ("manual_stl", "occ_native", "occ_to_stl", "generic_planar_cut"):
            with self.subTest(route=route):
                self.assertIn(f'"{route}"', runner)
        self.assertIn('"rectangular-diffuser-occ-geo"', runner)
        self.assertIn('"mesh-volume"', runner)
        self.assertIn('"--exact-physical-groups"', runner)
        self.assertIn('"--require-group", "fluid_domain:3"', runner)
        self.assertIn('"cut"', runner)
        self.assertIn("export_msh4_surface", runner)
        self.assertIn("native_cpp_geometry_cut_and_native_cpp_stl_volume_pipeline", runner)

    def test_cpp_generic_planar_cut_initializes_execution_log_for_cpp_adapter(self):
        runner = (ROOT / "grid/stl_to_gmsh/run_rectangular_diffuser_cpp_case.py").read_text(
            encoding="utf-8"
        )
        self.assertIn('events_directory = refresh_implementation_event_directory(workspace / "events")', runner)
        self.assertNotIn("if implementation_mode == \"HYBRID\"", runner)

    def test_cpp_runner_logs_preflight_failure_before_executable_discovery_completes(self):
        import importlib.util

        runner_path = ROOT / "grid/stl_to_gmsh/run_rectangular_diffuser_cpp_case.py"
        spec = importlib.util.spec_from_file_location("rectangular_diffuser_cpp_runner_test", runner_path)
        runner = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(runner)
        with tempfile.TemporaryDirectory() as temporary:
            workspace = Path(temporary) / "cpp" / "stl_to_gmsh"
            missing_executable = Path(temporary) / "missing" / "OneFLOW_Geometry_CLI.exe"
            with self.assertRaises(FileNotFoundError):
                runner.run_case(
                    workspace,
                    route="generic_planar_cut",
                    gmsh="gmsh",
                    config_path=CONFIG,
                    executable=missing_executable,
                    implementation_mode="CPP",
                )
            log = (workspace / "events" / "implementation_execution.log").read_text(
                encoding="utf-8"
            )
            self.assertIn("mode=CPP language=PYTHON role=ORCHESTRATION", log)
            self.assertIn("stage=implementation_preflight status=RUNNING", log)
            self.assertIn("stage=implementation_preflight status=FAIL", log)
            events = [
                json.loads(line)
                for line in (
                    workspace / "events" / "implementation_preflight.events.jsonl"
                ).read_text(encoding="utf-8").splitlines()
            ]
            self.assertEqual([event["event"] for event in events], ["stage_start", "stage_end"])
            self.assertEqual(events[-1]["status"], "FAIL")

    def test_occ_to_stl_cpp_adapter_keeps_cpp_identity_when_preflight_fails(self):
        adapter = (
            ROOT / "grid/stl_to_gmsh/3d/variable_section_duct/rectangular_straight_diffuser"
            / "occ_to_stl/automatic_tetrahedra/cpp/run_case.py"
        )
        with tempfile.TemporaryDirectory() as temporary:
            workspace = Path(temporary) / "cpp" / "stl_to_gmsh"
            missing_executable = Path(temporary) / "missing" / "OneFLOW_Geometry_CLI.exe"
            result = subprocess.run(
                [
                    sys.executable, str(adapter),
                    "--case-directory", str(workspace),
                    "--gmsh", "gmsh",
                    "--config", str(CONFIG),
                    "--executable", str(missing_executable),
                ],
                cwd=ROOT,
                capture_output=True,
                text=True,
                timeout=60,
            )
            self.assertEqual(result.returncode, 2, result.stderr)
            log = (workspace / "events" / "implementation_execution.log").read_text(
                encoding="utf-8"
            )
            self.assertIn("mode=CPP language=PYTHON role=ORCHESTRATION", log)
            self.assertIn(
                "implementation_id=stl_to_gmsh.variable_section_duct."
                "rectangular_straight_diffuser.occ_to_stl.cpp",
                log,
            )
            self.assertNotIn(".occ_to_stl.hybrid", log)

    def test_cpp_generic_planar_cut_adapter_declares_cpp_mode_and_preflight_logging(self):
        adapter = (
            ROOT / "grid/stl_to_gmsh/3d/variable_section_duct/rectangular_straight_diffuser"
            / "generic_planar_cut/automatic_tetrahedra/cpp/run_case.py"
        ).read_text(encoding="utf-8")
        self.assertIn('main("generic_planar_cut", native_cpp_volume_mesh=True, implementation_mode="CPP")', adapter)
        runner = (ROOT / "grid/stl_to_gmsh/run_rectangular_diffuser_cpp_case.py").read_text(
            encoding="utf-8"
        )
        self.assertIn('refresh_implementation_event_directory(workspace / "events")', runner)
        self.assertIn('record_stage("implementation_preflight", "python"', runner)
        self.assertIn('role="orchestration"', runner)
        self.assertLess(
            runner.index('refresh_implementation_event_directory(workspace / "events")'),
            runner.index('with record_stage("implementation_preflight"'),
        )


    def test_generic_planar_cut_cpp_adapter_owns_native_volume_pipeline(self):
        cpp_adapter = (
            ROOT / "grid/stl_to_gmsh/3d/variable_section_duct/rectangular_straight_diffuser"
            / "generic_planar_cut/automatic_tetrahedra/cpp/run_case.py"
        ).read_text(encoding="utf-8")
        hybrid_adapter = (
            ROOT / "grid/stl_to_gmsh/3d/variable_section_duct/rectangular_straight_diffuser"
            / "generic_planar_cut/automatic_tetrahedra/hybrid/run_case.py"
        ).read_text(encoding="utf-8")
        self.assertIn("native_cpp_volume_mesh=True", cpp_adapter)
        self.assertIn('implementation_mode="CPP"', cpp_adapter)
        self.assertIn('implementation_mode="HYBRID"', hybrid_adapter)
        runner = (ROOT / "grid/stl_to_gmsh/run_rectangular_diffuser_cpp_case.py").read_text(
            encoding="utf-8"
        )
        generic_branch = runner.split("else:  # generic_planar_cut", 1)[1].split(
            "if native_cpp_volume_mesh and route", 1
        )[0]
        self.assertIn("run_native_cpp_stl_volume_mesh", generic_branch)
        self.assertIn('region_manifest = cut_dir / "region_manifest.json"', generic_branch)
        self.assertIn('"stage-id", "surface_cut"', generic_branch)
        self.assertIn('"stage-id", "surface_validation"', generic_branch)
        self.assertIn('"inspect-stl"', generic_branch)
        self.assertIn('"--require-closed", "true"', generic_branch)
        self.assertIn('"cut_plane_configuration", "python"', generic_branch)
        cut_cpp_branch = generic_branch.split("if native_cpp_volume_mesh:", 1)[1].split(
            "        else:", 1
        )[0]
        self.assertIn('"--config", str(config_path)', cut_cpp_branch)
        self.assertNotIn("cut_planes import build_cut_planes", cut_cpp_branch)
        volume_cpp_branch = generic_branch.rsplit("if native_cpp_volume_mesh:", 1)[1].split(
            "        else:", 1
        )[0]
        self.assertIn("run_native_cpp_stl_volume_mesh", volume_cpp_branch)
        self.assertNotIn('record_stage("volume_mesh_generation", "python"', volume_cpp_branch)

    def test_generic_planar_cut_cpp_route_runs_native_volume_pipeline_when_available(self):
        executable = geometry_executable()
        gmsh = shutil.which("gmsh") or shutil.which("gmsh.exe")
        if executable is None:
            self.skipTest("OneFLOW_Geometry_CLI has not been built in this test environment")
        if gmsh is None:
            self.skipTest("Gmsh is not installed in this test environment")
        adapter = (
            ROOT / "grid/stl_to_gmsh/3d/variable_section_duct/rectangular_straight_diffuser"
            / "generic_planar_cut/automatic_tetrahedra/cpp/run_case.py"
        )
        with tempfile.TemporaryDirectory() as temporary:
            workspace = Path(temporary) / "cpp" / "stl_to_gmsh"
            result = subprocess.run(
                [
                    sys.executable, str(adapter),
                    "--case-directory", str(workspace),
                    "--gmsh", gmsh,
                    "--config", str(CONFIG),
                    "--mesh-size", "0.02",
                    "--executable", str(executable),
                ],
                cwd=ROOT,
                capture_output=True,
                text=True,
                timeout=180,
            )
            self.assertEqual(result.returncode, 0, result.stderr + result.stdout)
            mesh = workspace / "results" / "rectangular_straight_diffuser.msh"
            report = json.loads(
                (workspace / "results" / "rectangular_straight_diffuser.volume-mesh.report.json")
                .read_text(encoding="utf-8")
            )
            route_report = json.loads(
                (workspace / "results" / "rectangular_straight_diffuser.cpp-route-report.json")
                .read_text(encoding="utf-8")
            )
            manifest = json.loads(
                (workspace / "input" / "generic_planar_cut" / "region_manifest.json")
                .read_text(encoding="utf-8")
            )
            self.assertTrue(mesh.is_file())
            self.assertEqual(
                route_report["implementation"],
                "native_cpp_geometry_cut_and_native_cpp_stl_volume_pipeline",
            )
            self.assertTrue(route_report["validated"])
            self.assertTrue(report["validated"])
            self.assertEqual(report["status"], "success")
            self.assertEqual(report["format"], "MSH 4.1 ASCII")
            self.assertGreater(report["tetrahedral_topology"]["tetrahedron_count"], 0)
            self.assertEqual(set(manifest["regions"]), {"wall", "inflow", "outflow"})
            geometry_dir = CONFIG.parent.parent / "python"
            sys.path.insert(0, str(geometry_dir))
            from cut_planes import build_cut_planes
            expected_planes = build_cut_planes(
                json.loads(CONFIG.read_text(encoding="utf-8"))
            )
            for name, expected_plane in expected_planes.items():
                actual_plane = manifest["cutting_planes"][name]
                self.assertEqual(actual_plane["point"], expected_plane["point"])
                self.assertEqual(actual_plane["normal"], expected_plane["normal"])
                self.assertEqual(actual_plane["keep_positive"], expected_plane["keep_positive"])
            log = (workspace / "events" / "implementation_execution.log").read_text(
                encoding="utf-8"
            )
            self.assertIn("mode=CPP language=PYTHON role=ORCHESTRATION", log)
            self.assertIn("mode=CPP language=CPP role=CORE", log)
            self.assertNotIn("mode=CPP language=PYTHON role=CORE", log)
            self.assertFalse(
                (workspace / "events" / "cut_plane_configuration.events.jsonl").exists()
            )
            self.assertIn("stage=surface_cut status=PASS", log)
            self.assertIn("stage=surface_validation status=PASS", log)
            self.assertIn("stage=volume_mesh_generation status=PASS", log)
            validation = json.loads(
                (workspace / "input" / "generic_planar_cut" / "surface_validation.report.json")
                .read_text(encoding="utf-8")
            )
            self.assertTrue(validation["topology"]["is_closed_two_manifold"])

    def test_python_generic_planar_cut_records_real_stage_lifecycles(self):
        runner = (
            ROOT / "grid/stl_to_gmsh/3d/variable_section_duct/rectangular_straight_diffuser"
            / "generic_planar_cut/automatic_tetrahedra/run_case.py"
        ).read_text(encoding="utf-8")
        for stage in (
            "source_stl_generation",
            "surface_cut",
            "surface_validation",
            "volume_mesh_generation",
            "mesh_validation",
        ):
            with self.subTest(stage=stage):
                self.assertIn(f'record_stage("{stage}"', runner)
        self.assertIn("refresh_implementation_event_directory(case_root / \"events\")", runner)
        self.assertIn("ImplementationStageEvent", runner)

    def test_generic_planar_cut_uses_compact_windows_safe_source_paths(self):
        runner = (ROOT / "grid/stl_to_gmsh/run_rectangular_diffuser_cpp_case.py").read_text(
            encoding="utf-8"
        )
        self.assertIn('source_dir = input_dir / "source"', runner)
        self.assertIn('source_stl = source_dir / "source.stl"', runner)
        self.assertNotIn("generic_planar_cut_source", runner)
        self.assertNotIn("rectangular_straight_diffuser_untrimmed_source.stl", runner)

    def test_manual_stl_python_adapter_records_preflight_failure_before_config_load(self):
        adapter = (
            ROOT / "grid/stl_to_gmsh/3d/variable_section_duct/rectangular_straight_diffuser"
            / "manual_stl/automatic_tetrahedra/python/run_case.py"
        )
        with tempfile.TemporaryDirectory() as temporary:
            workspace = Path(temporary) / "python" / "stl_to_gmsh"
            missing_config = Path(temporary) / "missing-config.json"
            result = subprocess.run(
                [
                    sys.executable, str(adapter),
                    "--case-directory", str(workspace),
                    "--gmsh", "gmsh",
                    "--config", str(missing_config),
                ],
                cwd=ROOT,
                capture_output=True,
                text=True,
                timeout=60,
            )
            self.assertEqual(result.returncode, 2, result.stderr)
            events = workspace / "events"
            log = (events / "implementation_execution.log").read_text(encoding="utf-8")
            self.assertIn("mode=PYTHON language=PYTHON", log)
            self.assertIn("stage=implementation_preflight status=RUNNING", log)
            self.assertIn("stage=implementation_preflight status=FAIL", log)
            lifecycle = [
                json.loads(line)
                for line in (events / "implementation_preflight.events.jsonl")
                .read_text(encoding="utf-8").splitlines()
            ]
            self.assertEqual(
                [event["event"] for event in lifecycle],
                ["stage_start", "stage_end"],
            )
            self.assertEqual(lifecycle[-1]["status"], "FAIL")

        runner = (
            ROOT / "grid/stl_to_gmsh/3d/variable_section_duct/rectangular_straight_diffuser"
            / "manual_stl/automatic_tetrahedra/run_case.py"
        ).read_text(encoding="utf-8")
        for stage in (
            "implementation_preflight",
            "source_stl_generation",
            "volume_mesh_generation",
            "mesh_validation",
        ):
            self.assertIn(f'record_stage("{stage}"', runner)

    def test_occ_to_stl_python_adapter_records_preflight_failure_and_all_stages(self):
        adapter = (
            ROOT / "grid/stl_to_gmsh/3d/variable_section_duct/rectangular_straight_diffuser"
            / "occ_to_stl/automatic_tetrahedra/python/run_case.py"
        )
        with tempfile.TemporaryDirectory() as temporary:
            workspace = Path(temporary) / "python" / "stl_to_gmsh"
            missing_config = Path(temporary) / "missing-config.json"
            result = subprocess.run(
                [
                    sys.executable, str(adapter),
                    "--case-directory", str(workspace),
                    "--gmsh", "gmsh",
                    "--config", str(missing_config),
                ],
                cwd=ROOT,
                capture_output=True,
                text=True,
                timeout=60,
            )
            self.assertEqual(result.returncode, 2, result.stderr)
            events = workspace / "events"
            log = (events / "implementation_execution.log").read_text(encoding="utf-8")
            self.assertIn("mode=PYTHON language=PYTHON", log)
            self.assertIn("stage=implementation_preflight status=RUNNING", log)
            self.assertIn("stage=implementation_preflight status=FAIL", log)
            lifecycle = [
                json.loads(line)
                for line in (events / "implementation_preflight.events.jsonl")
                .read_text(encoding="utf-8").splitlines()
            ]
            self.assertEqual(
                [event["event"] for event in lifecycle],
                ["stage_start", "stage_end"],
            )
            self.assertEqual(lifecycle[-1]["status"], "FAIL")

        runner = (
            ROOT / "grid/stl_to_gmsh/3d/variable_section_duct/rectangular_straight_diffuser"
            / "occ_to_stl/automatic_tetrahedra/run_case.py"
        ).read_text(encoding="utf-8")
        for stage in (
            "implementation_preflight",
            "occ_geometry_generation",
            "surface_mesh_generation",
            "surface_stl_export",
            "volume_mesh_generation",
            "mesh_validation",
        ):
            self.assertIn(f'record_stage("{stage}"', runner)
        self.assertIn('refresh_implementation_event_directory(case_root / "events")', runner)

    def test_occ_native_python_adapter_records_preflight_failure(self):
        adapter = (
            ROOT / "grid/stl_to_gmsh/3d/variable_section_duct/rectangular_straight_diffuser"
            / "occ_native/automatic_tetrahedra/python/run_case.py"
        )
        with tempfile.TemporaryDirectory() as temporary:
            workspace = Path(temporary) / "python" / "stl_to_gmsh"
            missing_config = Path(temporary) / "missing-config.json"
            result = subprocess.run(
                [
                    sys.executable, str(adapter),
                    "--case-directory", str(workspace),
                    "--gmsh", "gmsh",
                    "--config", str(missing_config),
                ],
                cwd=ROOT,
                capture_output=True,
                text=True,
                timeout=60,
            )
            self.assertEqual(result.returncode, 2, result.stderr)
            events = workspace / "events"
            log = (events / "implementation_execution.log").read_text(encoding="utf-8")
            self.assertIn("mode=PYTHON language=PYTHON", log)
            self.assertIn("stage=implementation_preflight status=RUNNING", log)
            self.assertIn("stage=implementation_preflight status=FAIL", log)
            lifecycle = [
                json.loads(line)
                for line in (events / "implementation_preflight.events.jsonl")
                .read_text(encoding="utf-8").splitlines()
            ]
            self.assertEqual([event["event"] for event in lifecycle], ["stage_start", "stage_end"])
            self.assertEqual(lifecycle[-1]["status"], "FAIL")

        runner = (
            ROOT / "grid/stl_to_gmsh/3d/variable_section_duct/rectangular_straight_diffuser"
            / "occ_native/automatic_tetrahedra/run_case.py"
        ).read_text(encoding="utf-8")
        for stage in (
            "implementation_preflight",
            "occ_geometry_generation",
            "volume_mesh_generation",
            "mesh_validation",
        ):
            self.assertIn(f'record_stage("{stage}"', runner)

    def test_straight_diffuser_hybrid_adapters_record_both_core_languages(self):
        families = (
            (
                "rectangular_straight_diffuser",
                "run_rectangular_diffuser_cpp_case.py",
            ),
            (
                "straight_circular_diffuser",
                "run_variable_section_pipe_cpp_case.py",
            ),
        )
        routes = ("occ_native", "occ_to_stl", "manual_stl", "generic_planar_cut")
        for family, runner_name in families:
            runner = (ROOT / "grid/stl_to_gmsh" / runner_name).read_text(
                encoding="utf-8"
            )
            self.assertTrue(
                "mode=implementation_mode" in runner or "mode=effective_mode" in runner
            )
            self.assertIn('"source_stl_generation", "cpp"', runner)
            self.assertIn('"volume_mesh_generation", "python"', runner)
            if family == "rectangular_straight_diffuser":
                generic_branch = runner.split("else:  # generic_planar_cut", 1)[1]
                self.assertIn("cut_planes import build_cut_planes", generic_branch)
                self.assertIn('implementation_mode="HYBRID"', runner)
            for route in routes:
                adapter = (
                    ROOT / "grid/stl_to_gmsh/3d/variable_section_duct"
                    / family / route / "automatic_tetrahedra/hybrid/run_case.py"
                ).read_text(encoding="utf-8")
                self.assertIn('implementation_mode="HYBRID"', adapter, (family, route))

    def test_occ_native_cpp_adapter_owns_native_volume_mesh_pipeline(self):
        cpp_adapter = (
            ROOT / "grid/stl_to_gmsh/3d/variable_section_duct/rectangular_straight_diffuser"
            / "occ_native/automatic_tetrahedra/cpp/run_case.py"
        ).read_text(encoding="utf-8")
        hybrid_adapter = (
            ROOT / "grid/stl_to_gmsh/3d/variable_section_duct/rectangular_straight_diffuser"
            / "occ_native/automatic_tetrahedra/hybrid/run_case.py"
        ).read_text(encoding="utf-8")
        self.assertIn('native_cpp_volume_mesh=True', cpp_adapter)
        self.assertIn('implementation_mode="CPP"', cpp_adapter)
        self.assertIn('implementation_mode="HYBRID"', hybrid_adapter)
        runner = (ROOT / "grid/stl_to_gmsh/run_rectangular_diffuser_cpp_case.py").read_text(
            encoding="utf-8"
        )
        self.assertIn('"rectangular-diffuser-occ-native-case"', runner)
        self.assertIn('def _run_cpp_occ_native_case(', runner)
        self.assertIn('return _run_cpp_occ_native_case(', runner)
        self.assertNotIn("ImplementationStageEvent", runner.split(
            "def _run_cpp_occ_native_case(", 1
        )[1].split("def run_case(", 1)[0])
        cli = (ROOT / "tools/geometry_cli/OneFLOW_Geometry_CLI.cpp").read_text(
            encoding="utf-8"
        )
        for contract in (
            '"implementation_preflight"',
            '"occ_geometry_generation"',
            '"volume_mesh_generation"',
            '"--msh-version", "4.1"',
            '"--exact-physical-groups"',
            '"--require-group", "fluid_domain:3"',
            "RunRectangularDiffuserOccGeoCommand",
            "ValidateRectangularDiffuserConfiguration",
            "run_mesh_volume",
            "g_implementationInterrupted ? \"INTERRUPTED\" : \"FAIL\"",
        ):
            self.assertIn(contract, cli)
        diffuser_cli = (
            ROOT / "tools/geometry_cli/RectangularDiffuserGeometryCLI.cpp"
        ).read_text(encoding="utf-8")
        self.assertIn("ValidateRectangularDiffuserParameters(result)", diffuser_cli)
        self.assertIn("void ValidateRectangularDiffuserConfiguration(", diffuser_cli)
        native_volume = (
            ROOT / "codes/geometry/gmsh/src/NativeVolumeMeshPipeline.cpp"
        ).read_text(encoding="utf-8")
        self.assertIn("interruptionRequested_ && interruptionRequested_()", native_volume)
        self.assertIn('{"status", effectiveStatus}', native_volume)

    def test_occ_native_cpp_route_runs_native_volume_pipeline_when_available(self):
        executable = geometry_executable()
        gmsh = shutil.which("gmsh") or shutil.which("gmsh.exe")
        if executable is None:
            self.skipTest("OneFLOW_Geometry_CLI has not been built in this test environment")
        if gmsh is None:
            self.skipTest("Gmsh is not installed in this test environment")
        adapter = (
            ROOT / "grid/stl_to_gmsh/3d/variable_section_duct/rectangular_straight_diffuser"
            / "occ_native/automatic_tetrahedra/cpp/run_case.py"
        )
        with tempfile.TemporaryDirectory() as temporary:
            workspace = Path(temporary) / "cpp" / "stl_to_gmsh"
            result = subprocess.run(
                [
                    sys.executable, str(adapter),
                    "--case-directory", str(workspace),
                    "--gmsh", gmsh,
                    "--config", str(CONFIG),
                    "--mesh-size", "0.02",
                    "--executable", str(executable),
                ],
                cwd=ROOT,
                capture_output=True,
                text=True,
                timeout=120,
            )
            self.assertEqual(result.returncode, 0, result.stderr + result.stdout)
            mesh = workspace / "results" / "rectangular_straight_diffuser.msh"
            report_path = workspace / "results" / "rectangular_straight_diffuser.volume-mesh.report.json"
            report = json.loads(report_path.read_text(encoding="utf-8"))
            route_report = json.loads(
                (workspace / "results" / "rectangular_straight_diffuser.cpp-route-report.json")
                .read_text(encoding="utf-8")
            )
            self.assertTrue(mesh.is_file())
            self.assertEqual(
                route_report["implementation"],
                "native_cpp_occ_geometry_and_native_cpp_volume_pipeline",
            )
            self.assertTrue(report["validated"])
            self.assertEqual(report["status"], "success")
            self.assertEqual(report["format"], "MSH 4.1 ASCII")
            self.assertGreater(report["tetrahedral_topology"]["tetrahedron_count"], 0)
            self.assertEqual(
                {(group["dimension"], group["name"]) for group in report["physical_groups"]},
                {(2, "wall"), (2, "inflow"), (2, "outflow"), (3, "fluid_domain")},
            )
            log = (workspace / "events" / "implementation_execution.log").read_text(
                encoding="utf-8"
            )
            self.assertIn("mode=CPP language=CPP", log)
            self.assertIn("stage=implementation_preflight status=PASS", log)
            self.assertIn("stage=occ_geometry_generation status=PASS", log)
            self.assertIn("stage=volume_mesh_generation status=PASS", log)
            self.assertNotIn("language=PYTHON", log)
            for stage_id in ("implementation_preflight", "occ_geometry_generation"):
                stage_events = [
                    json.loads(line)
                    for line in (workspace / "events" / f"{stage_id}.events.jsonl")
                    .read_text(encoding="utf-8").splitlines()
                ]
                self.assertEqual(
                    [event["event"] for event in stage_events],
                    ["stage_start", "stage_end"],
                )
                self.assertTrue(all(event["language"] == "cpp" for event in stage_events))
                self.assertEqual(stage_events[-1]["status"], "PASS")
            volume_events = [
                json.loads(line)
                for line in (workspace / "events" / "volume_mesh.events.jsonl")
                .read_text(encoding="utf-8").splitlines()
            ]
            self.assertTrue(any(event.get("event_name") == "msh_validated" for event in volume_events))
            self.assertTrue(any(event.get("event_name") == "physical_groups_validated" for event in volume_events))

    def test_manual_stl_cpp_adapter_owns_native_volume_mesh_pipeline(self):
        cpp_adapter = (
            ROOT / "grid/stl_to_gmsh/3d/variable_section_duct/rectangular_straight_diffuser"
            / "manual_stl/automatic_tetrahedra/cpp/run_case.py"
        ).read_text(encoding="utf-8")
        hybrid_adapter = (
            ROOT / "grid/stl_to_gmsh/3d/variable_section_duct/rectangular_straight_diffuser"
            / "manual_stl/automatic_tetrahedra/hybrid/run_case.py"
        ).read_text(encoding="utf-8")
        self.assertIn("native_cpp_volume_mesh=True", cpp_adapter)
        self.assertNotIn("native_cpp_volume_mesh", hybrid_adapter)
        runner = (ROOT / "grid/stl_to_gmsh/run_rectangular_diffuser_cpp_case.py").read_text(
            encoding="utf-8"
        )
        self.assertIn("run_native_cpp_stl_volume_mesh", runner)
        self.assertIn("ImplementationStageEvent", runner)

    def test_occ_to_stl_cpp_adapter_owns_native_export_and_volume_pipeline(self):
        cpp_adapter = (
            ROOT / "grid/stl_to_gmsh/3d/variable_section_duct/rectangular_straight_diffuser"
            / "occ_to_stl/automatic_tetrahedra/cpp/run_case.py"
        ).read_text(encoding="utf-8")
        hybrid_adapter = (
            ROOT / "grid/stl_to_gmsh/3d/variable_section_duct/rectangular_straight_diffuser"
            / "occ_to_stl/automatic_tetrahedra/hybrid/run_case.py"
        ).read_text(encoding="utf-8")
        self.assertIn("native_cpp_volume_mesh=True", cpp_adapter)
        self.assertIn('implementation_mode="CPP"', cpp_adapter)
        self.assertIn('implementation_mode="HYBRID"', hybrid_adapter)
        runner = (ROOT / "grid/stl_to_gmsh/run_rectangular_diffuser_cpp_case.py").read_text(
            encoding="utf-8"
        )
        occ_to_stl_branch = runner.split('elif route == "occ_to_stl":', 1)[1].split(
            'else:  # generic_planar_cut', 1
        )[0]
        self.assertIn('"export-named-surface-msh"', occ_to_stl_branch)
        self.assertIn('"--map-group", "wall=wall"', occ_to_stl_branch)
        self.assertIn('"--map-group", "inflow=inflow"', occ_to_stl_branch)
        self.assertIn('"--map-group", "outflow=outflow"', occ_to_stl_branch)
        self.assertIn("run_native_cpp_stl_volume_mesh", occ_to_stl_branch)
        native_branch = occ_to_stl_branch.split(
            "        else:\n            geometry_dir = CASE / \"geometry/python\"", 1
        )[0]
        self.assertNotIn('record_stage("surface_stl_export", "python"', native_branch)
        self.assertNotIn('record_stage("volume_mesh_generation", "python"', native_branch)

    def test_occ_to_stl_cpp_route_uses_native_export_and_volume_pipeline_when_available(self):
        executable = geometry_executable()
        gmsh = shutil.which("gmsh") or shutil.which("gmsh.exe")
        if executable is None:
            self.skipTest("OneFLOW_Geometry_CLI has not been built in this test environment")
        if gmsh is None:
            self.skipTest("Gmsh is not installed in this test environment")
        adapter = (
            ROOT / "grid/stl_to_gmsh/3d/variable_section_duct/rectangular_straight_diffuser"
            / "occ_to_stl/automatic_tetrahedra/cpp/run_case.py"
        )
        with tempfile.TemporaryDirectory() as temporary:
            workspace = Path(temporary) / "cpp" / "stl_to_gmsh"
            result = subprocess.run(
                [
                    sys.executable, str(adapter),
                    "--case-directory", str(workspace),
                    "--gmsh", gmsh,
                    "--config", str(CONFIG),
                    "--mesh-size", "0.02",
                    "--executable", str(executable),
                ],
                cwd=ROOT,
                capture_output=True,
                text=True,
                timeout=180,
            )
            self.assertEqual(result.returncode, 0, result.stderr + result.stdout)
            mesh = workspace / "results" / "rectangular_straight_diffuser.msh"
            report_path = workspace / "results" / "rectangular_straight_diffuser.volume-mesh.report.json"
            report = json.loads(report_path.read_text(encoding="utf-8"))
            route_report = json.loads(
                (workspace / "results" / "rectangular_straight_diffuser.cpp-route-report.json")
                .read_text(encoding="utf-8")
            )
            manifest_path = workspace / "input" / "region_manifest.json"
            manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
            self.assertTrue(mesh.is_file())
            self.assertEqual(
                route_report["implementation"],
                "native_cpp_occ_surface_export_and_native_cpp_stl_volume_pipeline",
            )
            self.assertTrue(route_report["validated"])
            self.assertTrue(report["validated"])
            self.assertEqual(report["status"], "success")
            self.assertEqual(report["format"], "MSH 4.1 ASCII")
            self.assertGreater(report["tetrahedral_topology"]["tetrahedron_count"], 0)
            self.assertEqual(set(manifest["regions"]), {"wall", "inflow", "outflow"})
            self.assertEqual(
                {(group["dimension"], group["name"]) for group in report["physical_groups"]},
                {(2, "wall"), (2, "inflow"), (2, "outflow"), (3, "fluid_domain")},
            )
            log = (workspace / "events" / "implementation_execution.log").read_text(
                encoding="utf-8"
            )
            self.assertIn("mode=CPP language=CPP", log)
            self.assertIn("stage=occ_geometry_generation status=PASS", log)
            self.assertIn("stage=surface_mesh_generation status=PASS", log)
            self.assertIn("stage=surface_stl_export status=PASS", log)
            self.assertIn("stage=volume_mesh_generation status=PASS", log)
            self.assertNotIn("language=PYTHON", log)

    def test_native_cpp_sweep_writes_closed_shell_and_named_patches(self):
        executable = geometry_executable()
        if executable is None:
            self.skipTest("OneFLOW_Geometry_CLI has not been built in this test environment")
        with tempfile.TemporaryDirectory() as temporary:
            output = Path(temporary) / "diffuser.stl"
            subprocess.run([
                str(executable), "rectangular-diffuser",
                "--config", str(CONFIG), "--output", str(output),
            ], cwd=ROOT, check=True, capture_output=True, text=True)
            self.assertTrue(output.is_file())
            manifest = json.loads(output.with_suffix(".geometry.json").read_text(encoding="utf-8"))
            self.assertEqual(manifest["geometry"], "straight_rectangular_diffuser")
            self.assertTrue(manifest["surface"]["watertight"])
            self.assertAlmostEqual(manifest["surface"]["signed_volume"], 0.0003866666666666667, places=9)
            self.assertEqual(manifest["surface"]["triangle_count"], 328)
            regions = json.loads((output.parent / "region_manifest.json").read_text(encoding="utf-8"))
            self.assertEqual(set(regions["regions"]), {"wall", "inflow", "outflow"})
            region_files = set()
            for region in regions["regions"].values():
                region_path = output.parent / region["file"]
                self.assertTrue(region_path.is_file())
                self.assertEqual(hashlib.sha256(region_path.read_bytes()).hexdigest(), region["sha256"])
                region_files.add(region_path.name)
            patches = json.loads((output.parent / "surface_patch_manifest.json").read_text(encoding="utf-8"))
            self.assertEqual(set(patches["patches"]),
                             {"wall_bottom", "wall_right", "wall_top", "wall_left", "inflow", "outflow"})
            patch_files = set()
            for patch in patches["patches"].values():
                patch_path = output.parent / patch["file"]
                self.assertGreater(patch["triangle_count"], 0)
                self.assertTrue(patch_path.is_file())
                self.assertEqual(hashlib.sha256(patch_path.read_bytes()).hexdigest(), patch["sha256"])
                patch_files.add(patch_path.name)
            self.assertTrue(region_files.isdisjoint(patch_files))

    def test_all_native_cpp_routes_complete_gmsh_volume_mesh_when_available(self):
        executable = geometry_executable()
        gmsh = shutil.which("gmsh") or shutil.which("gmsh.exe")
        if executable is None:
            self.skipTest("OneFLOW_Geometry_CLI has not been built in this test environment")
        if gmsh is None:
            self.skipTest("Gmsh is not installed in this test environment")
        runner = ROOT / "grid/stl_to_gmsh/run_rectangular_diffuser_cpp_case.py"
        routes = ("occ_native", "occ_to_stl", "manual_stl", "generic_planar_cut")
        with tempfile.TemporaryDirectory() as temporary:
            workspace = Path(temporary)
            environment = os.environ.copy()
            environment["ONEFLOW_HOME"] = str(workspace / "oneflow")
            for route in routes:
                with self.subTest(route=route):
                    command = [
                        sys.executable, str(runner),
                        "--case-directory", str(workspace / route),
                        "--route", route, "--gmsh", gmsh,
                        "--config", str(CONFIG), "--mesh-size", "0.02",
                        "--executable", str(executable),
                    ]
                    command.extend(["--implementation-mode", "HYBRID"])
                    subprocess.run(
                        command, cwd=ROOT, env=environment,
                        check=True, capture_output=True, text=True,
                    )
                    report_path = (
                        workspace / route / "results" /
                        "rectangular_straight_diffuser.cpp-route-report.json"
                    )
                    report = json.loads(report_path.read_text(encoding="utf-8"))
                    self.assertTrue((workspace / route / "results" / "rectangular_straight_diffuser.msh").is_file())
                    self.assertTrue(report["validated"])
                    self.assertEqual(report["route"], route)
                    self.assertAlmostEqual(report["mesh_size"], 0.02)
                    runtime_config = Path(report["runtime_configuration_file"])
                    self.assertTrue(runtime_config.is_file())
                    runtime_data = json.loads(runtime_config.read_text(encoding="utf-8"))
                    self.assertAlmostEqual(runtime_data["discretization"]["mesh_size"], 0.02)
                    if route in {"occ_native", "occ_to_stl"}:
                        self.assertNotIn("--mesh-size", report["commands"]["geometry"])
                    self.assertGreater(report["mesh_summary"]["tetrahedron_elements"], 0)
                    events = workspace / route / "events"
                    execution_log = (events / "implementation_execution.log").read_text(
                        encoding="utf-8"
                    )
                    self.assertIn("mode=HYBRID language=CPP", execution_log)
                    self.assertIn("mode=HYBRID language=PYTHON", execution_log)
                    if route == "manual_stl":
                        events = workspace / route / "events"
                        source_events = [
                            json.loads(line)
                            for line in (
                                events / "source_stl_generation.events.jsonl"
                            ).read_text(encoding="utf-8").splitlines()
                        ]
                        volume_events = [
                            json.loads(line)
                            for line in (
                                events / "volume_mesh_generation.events.jsonl"
                            ).read_text(encoding="utf-8").splitlines()
                        ]
                        self.assertTrue(source_events)
                        self.assertTrue(volume_events)
                        self.assertTrue(all(event["language"] == "cpp" for event in source_events))
                        self.assertIn("PASS", {event["status"] for event in source_events})
                        self.assertTrue(all(event["language"] == "cpp" for event in volume_events))
                        self.assertIn("PASS", {event["status"] for event in volume_events})
                        self.assertFalse((events / "mesh_validation.events.jsonl").exists())
                        self.assertEqual(
                            report["artifacts"]["native_volume_mesh_status"], "success"
                        )
            self.assertFalse((workspace / "oneflow" / "mesh-validation").exists())

    def test_native_cpp_generic_planar_cut_uses_shared_cut_kernel(self):
        executable = geometry_executable()
        if executable is None:
            self.skipTest("OneFLOW_Geometry_CLI has not been built in this test environment")
        import sys
        geometry_dir = CONFIG.parent.parent / "python"
        sys.path.insert(0, str(geometry_dir))
        from cut_planes import build_cut_planes

        config = json.loads(CONFIG.read_text(encoding="utf-8"))
        planes = build_cut_planes(config)
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            source = root / "untrimmed_source.stl"
            cut_dir = root / "cut"
            subprocess.run([
                str(executable), "rectangular-diffuser",
                "--config", str(CONFIG), "--output", str(source),
            ], cwd=ROOT, check=True, capture_output=True, text=True)
            command = [
                str(executable), "cut", "--input", str(source),
                "--output-directory", str(cut_dir),
                "--inlet-point", *(str(value) for value in planes["inlet"]["point"]),
                "--inlet-normal", *(str(value) for value in planes["inlet"]["normal"]),
                "--outlet-point", *(str(value) for value in planes["outlet"]["point"]),
                "--outlet-normal", *(str(value) for value in planes["outlet"]["normal"]),
                "--inlet-keep", "positive", "--outlet-keep", "negative",
                "--units", config.get("units", "m"),
            ]
            subprocess.run(command, cwd=ROOT, check=True, capture_output=True, text=True)
            report = json.loads((cut_dir / "cut_report.json").read_text(encoding="utf-8"))
            self.assertFalse(report["analytic_geometry_metadata_read"])
            self.assertTrue(report["closed_surface_is_closed"])
            self.assertTrue((cut_dir / "closed_surface.stl").is_file())
            regions = json.loads((cut_dir / "region_manifest.json").read_text(encoding="utf-8"))
            self.assertEqual(set(regions["regions"]), {"wall", "inflow", "outflow"})

    def test_occ_native_cli_uses_the_same_interpolated_sections(self):
        executable = geometry_executable()
        if executable is None:
            self.skipTest("OneFLOW_Geometry_CLI has not been built in this test environment")
        with tempfile.TemporaryDirectory() as temporary:
            geo = Path(temporary) / "rectangular_diffuser.geo"
            subprocess.run([
                str(executable), "rectangular-diffuser-occ-geo",
                "--config", str(CONFIG), "--output", str(geo), "--mesh-size", "0.0125",
            ], cwd=ROOT, check=True, capture_output=True, text=True)
            source = geo.read_text(encoding="utf-8")
            self.assertEqual(source.count("Point("), 164)
            self.assertIn("ThruSections(1)", source)
            mesh_size_min = re.search(
                r"^\s*Mesh\.MeshSizeMin\s*=\s*([+0-9.eE-]+)\s*;",
                source,
                re.MULTILINE,
            )
            mesh_size_max = re.search(
                r"^\s*Mesh\.MeshSizeMax\s*=\s*([+0-9.eE-]+)\s*;",
                source,
                re.MULTILINE,
            )
            self.assertIsNotNone(mesh_size_min, "GEO must declare Mesh.MeshSizeMin")
            self.assertIsNotNone(mesh_size_max, "GEO must declare Mesh.MeshSizeMax")
            self.assertAlmostEqual(float(mesh_size_min.group(1)), 0.0125)
            self.assertAlmostEqual(float(mesh_size_max.group(1)), 0.0125)
            self.assertIn("};\noutlet[]", source)
            self.assertNotIn("\\n", source)
            self.assertIn('Physical Surface("wall", 1)', source)
            self.assertIn('Physical Surface("inflow", 2)', source)
            self.assertIn('Physical Surface("outflow", 3)', source)
            self.assertIn('Physical Volume("fluid_domain", 1)', source)


if __name__ == "__main__":
    unittest.main()
