"""Geometry and contract tests for the OECD/NEA-Vattenfall T-junction Case."""
from __future__ import annotations

import importlib.util
import json
import math
import os
import shutil
import sys
import subprocess
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[4]
GENERATOR = ROOT / "grid/stl_to_gmsh/3d/pipe_tee/oecd_nea_vattenfall/geometry/python/generate_pipe_tee.py"
SPEC = importlib.util.spec_from_file_location("oneflow_pipe_tee_generator", GENERATOR)
assert SPEC and SPEC.loader
MODULE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(MODULE)


class PipeTeeGeometryTest(unittest.TestCase):
    def test_port_patch_accepts_bounded_source_tessellation_deviation(self):
        from grid.stl_to_gmsh.converter import Stl2DError, _planar_patch_selector

        deviation = 4.8828125e-5
        triangles = [
            ((0.0, 0.0, 0.0), (0.1, 0.0, 0.0), (0.1, 0.1, deviation)),
            ((0.0, 0.0, 0.0), (0.1, 0.1, deviation), (0.0, 0.1, 0.0)),
        ]
        # A small non-planarity inherited from the source STL is accepted;
        # the vertices are inspected as-is and are never projected.
        _planar_patch_selector(triangles, 1.0e-6, "source_port")

        excessive = [
            ((0.0, 0.0, 0.0), (0.1, 0.0, 0.0), (0.1, 0.1, 2.0e-4)),
            ((0.0, 0.0, 0.0), (0.1, 0.1, 2.0e-4), (0.0, 0.1, 0.0)),
        ]
        with self.assertRaisesRegex(Stl2DError, "maximum deviation"):
            _planar_patch_selector(excessive, 1.0e-6, "source_port")

    def test_containment_tolerance_accounts_for_binary_stl_float32_rounding(self):
        from grid.stl_to_gmsh.converter import (
            _geometry_coordinate_tolerance,
            _t_junction_sample_membership,
        )

        # Binary STL stores 1.22 m as 1.2200000286102295 m. The resulting
        # 28.6 nm endpoint offset is a representation error, not an exterior
        # tetrahedron, and must fit within half a float32 ULP.
        endpoint = 1.2200000286102295
        coordinates = [(-endpoint, 0.0, 0.0), (endpoint, 0.0, 0.0)]
        tolerance = _geometry_coordinate_tolerance(coordinates, 2.0 * endpoint)
        self.assertGreater(tolerance, endpoint - 1.220)
        self.assertLess(tolerance, 1.0e-6)

        membership = _t_junction_sample_membership(
            (endpoint, -0.0332148782909, 0.0113969901577),
            main_radius=0.070,
            branch_radius=0.050,
            main_inlet=1.220,
            main_outlet=1.220,
            branch_length=0.693,
            tolerance=tolerance,
        )
        self.assertTrue(membership["inside_main_bore"])
        self.assertTrue(membership["inside_union"])


    def test_benchmark_dimensions_and_derived_bulk_velocities_are_preserved(self):
        p = MODULE.DEFAULTS
        self.assertAlmostEqual(p["main_diameter"], 0.140)
        self.assertAlmostEqual(p["branch_diameter"], 0.100)
        self.assertAlmostEqual(p["main_inlet_length"], 1.220)
        self.assertAlmostEqual(p["main_outlet_length"], 1.220)
        self.assertAlmostEqual(p["branch_inlet_length"], 0.693)
        benchmark = json.loads((ROOT / "grid/stl_to_gmsh/3d/pipe_tee/oecd_nea_vattenfall/automatic_tetrahedra/benchmark.json").read_text(encoding="utf-8"))
        self.assertEqual(p["main_diameter"], benchmark["geometry"]["main_pipe"]["inner_diameter"])
        self.assertEqual(p["branch_diameter"], benchmark["geometry"]["branch_pipe"]["inner_diameter"])
        self.assertEqual(p["main_inlet_length"], benchmark["geometry"]["main_pipe"]["inlet_length"])
        self.assertEqual(p["main_outlet_length"], benchmark["geometry"]["main_pipe"]["outlet_length"])
        self.assertEqual(p["branch_inlet_length"], benchmark["geometry"]["branch_pipe"]["inlet_length"])
        self.assertEqual(MODULE._BENCHMARK["id"], "oecd_nea_vattenfall_t_junction")
        self.assertAlmostEqual(p["source_surface_mesh_size"], 0.030)
        main_area = math.pi * p["main_diameter"] ** 2 / 4.0
        branch_area = math.pi * p["branch_diameter"] ** 2 / 4.0
        self.assertAlmostEqual(0.009 / main_area, 0.5847, places=4)
        self.assertAlmostEqual(0.006 / branch_area, 0.7639, places=4)
        self.assertAlmostEqual(0.015 / main_area, 0.9744, places=4)

    def test_catalog_registers_separate_oecd_native_and_stl_routes(self):
        catalog = json.loads((ROOT / "grid/case_catalog.json").read_text(encoding="utf-8"))
        cases = {item["id"]: item for item in catalog["cases"]}
        native = cases["stl_to_gmsh_pipe_tee_oecd_nea_vattenfall"]
        stl = cases["stl_to_gmsh_pipe_tee_oecd_nea_vattenfall_occ_to_stl"]
        native_implementations = {
            item["id"]: item for item in native["execution"]["implementations"]
        }
        stl_implementations = {
            item["id"]: item for item in stl["execution"]["implementations"]
        }
        self.assertEqual(
            set(native_implementations),
            {"python_reference", "hybrid", "cpp"},
        )
        self.assertNotIn("python_stl_regions", native_implementations)
        self.assertIn("python_stl_regions", stl_implementations)
        self.assertIn("hybrid", stl_implementations)
        self.assertIn("cpp", stl_implementations)
        for implementation in (
            *native_implementations.values(), *stl_implementations.values()
        ):
            if implementation.get("runner") == "native_cli":
                self.assertNotIn("script", implementation)
                self.assertTrue(implementation.get("command"))
            else:
                self.assertTrue(
                    (ROOT / implementation["script"]).is_file(),
                    implementation["script"],
                )
        self.assertEqual(native_implementations["hybrid"]["kind"], "hybrid")
        self.assertEqual(stl_implementations["hybrid"]["kind"], "hybrid")
        self.assertEqual(
            native_implementations["cpp"]["compiler_standard"],
            "c++17",
        )
        self.assertEqual(
            stl_implementations["cpp"]["compiler_standard"],
            "c++17",
        )
        self.assertFalse(
            any(
                item["id"] == "stl_to_gmsh_pipe_tee_stl_regions"
                for item in catalog["mesh_validation_inputs"]
            ),
            "The removed duplicate GUI entry must not be reintroduced.",
        )

    def test_implementation_workspaces_use_language_directory_names(self):
        catalog = json.loads((ROOT / "grid/case_catalog.json").read_text(encoding="utf-8"))
        case_ids = (
            "stl_to_gmsh_pipe_tee_oecd_nea_vattenfall",
            "stl_to_gmsh_pipe_tee_oecd_nea_vattenfall_occ_to_stl",
            "stl_to_gmsh_pipe_tee_oecd_nea_vattenfall_manual_stl",
            "stl_to_gmsh_pipe_tee_oecd_nea_vattenfall_generic_planar_cut",
        )
        for case_id in case_ids:
            entry = next(item for item in catalog["cases"] if item["id"] == case_id)
            components = {
                item["kind"]: item.get("workspace_component")
                for item in entry["execution"]["implementations"]
            }
            self.assertEqual(components, {"python": "python", "hybrid": "hybrid", "cpp": "cpp"})

    def test_all_four_cpp_routes_are_registered_and_use_matching_reference_paths(self):
        catalog = json.loads((ROOT / "grid/case_catalog.json").read_text(encoding="utf-8"))
        cases = {item["id"]: item for item in catalog["cases"]}
        route_ids = (
            "stl_to_gmsh_pipe_tee_oecd_nea_vattenfall",
            "stl_to_gmsh_pipe_tee_oecd_nea_vattenfall_occ_to_stl",
            "stl_to_gmsh_pipe_tee_oecd_nea_vattenfall_manual_stl",
            "stl_to_gmsh_pipe_tee_oecd_nea_vattenfall_generic_planar_cut",
        )
        for case_id in route_ids:
            implementations = {
                item["kind"]: item
                for item in cases[case_id]["execution"]["implementations"]
            }
            self.assertIn("python", implementations, case_id)
            self.assertIn("cpp", implementations, case_id)
            cpp = implementations["cpp"]
            self.assertEqual(cpp.get("runner"), "native_cli", case_id)
            self.assertTrue(cpp.get("command"), case_id)
            self.assertNotIn("script", cpp, case_id)
        generic = cases[route_ids[-1]]["execution"]
        inset = next(
            item for item in generic["runtime_arguments"]
            if item["value_key"] == "cut_inset_diameter_factor"
        )
        self.assertEqual(inset["flag"], "--cut-inset-diameter-factor")
        self.assertEqual(inset["choices"], [0, 0.25, 0.5])

    def test_all_four_cpp_route_adapters_parse_help(self):
        scripts = (
            ROOT / "grid/stl_to_gmsh/3d/pipe_tee/oecd_nea_vattenfall/automatic_tetrahedra/occ_native/run_cpp_case.py",
            ROOT / "grid/stl_to_gmsh/3d/pipe_tee/oecd_nea_vattenfall/automatic_tetrahedra/occ_to_stl/run_cpp_case.py",
            ROOT / "grid/stl_to_gmsh/3d/pipe_tee/oecd_nea_vattenfall/automatic_tetrahedra/manual_stl/run_cpp_case.py",
            ROOT / "grid/stl_to_gmsh/3d/pipe_tee/oecd_nea_vattenfall/automatic_tetrahedra/generic_planar_cut/run_cpp_case.py",
        )
        for script in scripts:
            result = subprocess.run(
                [sys.executable, str(script), "--help"],
                check=True, capture_output=True, text=True,
            )
            self.assertIn("--case-directory", result.stdout, str(script))
            self.assertIn("--volume-mesh-size", result.stdout, str(script))
        generic_help = subprocess.run(
            [sys.executable, str(scripts[-1]), "--help"],
            check=True, capture_output=True, text=True,
        ).stdout
        self.assertIn("--cut-inset-diameter-factor", generic_help)

    def test_generic_cut_planes_match_python_inset_contract(self):
        import runpy

        route = (
            ROOT / "grid/stl_to_gmsh/3d/pipe_tee/oecd_nea_vattenfall"
            / "automatic_tetrahedra/generic_planar_cut/run_case.py"
        )
        build_cut_planes = runpy.run_path(str(route))["build_cut_planes"]
        default_planes = {
            plane["name"]: plane["point"]
            for plane in build_cut_planes("main_left_branch_inlets")
        }
        self.assertEqual(default_planes["main_left"], [-1.15, 0.0, 0.0])
        self.assertEqual(default_planes["main_right"], [1.15, 0.0, 0.0])
        self.assertEqual(default_planes["branch"][:2], [0.0, 0.0])
        self.assertAlmostEqual(default_planes["branch"][2], 0.643)
        exact_planes = {
            plane["name"]: plane["point"]
            for plane in build_cut_planes(
                "main_left_branch_inlets", inset_diameter_factor=0.0
            )
        }
        self.assertEqual(exact_planes["main_left"], [-1.22, 0.0, 0.0])
        self.assertEqual(exact_planes["main_right"], [1.22, 0.0, 0.0])
        self.assertEqual(exact_planes["branch"], [0.0, 0.0, 0.693])

    def test_cpp_stl_routes_match_python_reconstruction_and_cut_controls(self):
        base = (
            ROOT / "grid/stl_to_gmsh/3d/pipe_tee/oecd_nea_vattenfall"
            / "automatic_tetrahedra"
        )
        stl_runner = (base / "run_pipe_tee_cpp_case.py").read_text(encoding="utf-8")
        generic_cpp = (base / "generic_planar_cut/run_cpp_case.py").read_text(encoding="utf-8")
        generic_hybrid = (base / "generic_planar_cut/hybrid/run_cpp_case.py").read_text(encoding="utf-8")
        generic_python = (base / "generic_planar_cut/run_case.py").read_text(encoding="utf-8")
        # STL and OCC compatibility routes are parameter selectors for the
        # native C++ composite orchestrator; low-level meshing options belong
        # to the C++ implementation, not this Python launcher.
        for command in (
            '"oecd-nea-vattenfall-occ-native-case"',
            '"oecd-nea-vattenfall-occ-to-stl-case"',
            '"oecd-nea-vattenfall-manual-stl-alias-case"',
        ):
            self.assertIn(command, stl_runner)
        for argument in (
            '"--case-directory"',
            '"--gmsh"',
            '"--mesh-size"',
            '"--volume-mesh-size"',
            '"--operating-mode"',
            '"--msh-version"',
        ):
            self.assertIn(argument, stl_runner)
        self.assertIn("subprocess.run(command, cwd=ROOT, check=True, timeout=1800)", stl_runner)
        self.assertIn('f"{route}.route-report.json"', stl_runner)
        self.assertIn('evidence.get("native_volume_mesh_report", {}).get("validated")', stl_runner)
        self.assertNotIn("generate_volume_mesh", stl_runner)
        native_cli = (ROOT / "tools/geometry_cli/OneFLOW_Geometry_CLI.cpp").read_text(encoding="utf-8")
        self.assertIn('argv[1])=="mesh-stl-volume"', native_cli)
        self.assertIn("GenerateAndValidateNativeStlVolumeMesh", native_cli)
        native_pipeline = (
            ROOT / "codes/geometry/gmsh/src/NativeStlVolumeMeshPipeline.cpp"
        ).read_text(encoding="utf-8")
        self.assertIn("ClassifySurfaces{", native_pipeline)
        self.assertIn("CreateTopology;", native_pipeline)
        self.assertIn("CreateGeometry;", native_pipeline)
        self.assertIn("Mesh.Algorithm3D = 10;", native_pipeline)
        self.assertIn("ReadAndValidateStlSurfaceRegionManifest", native_pipeline)
        self.assertIn("GenerateAndValidateNativeVolumeMesh", native_pipeline)
        self.assertIn("cut_inset_diameter_factor", generic_cpp)
        self.assertIn('"--cut-inset-diameter-factor"', generic_cpp)
        # The cpp entry point is an all-native composite route. Its runner
        # invokes the composite command; it must not be tested as the separate
        # HYBRID orchestration path.
        self.assertIn(
            '"oecd-nea-vattenfall-generic-planar-cut-case"', generic_cpp
        )
        self.assertIn("Native C++ composite route", generic_cpp)
        self.assertIn('"--cut-inset-diameter-factor"', generic_cpp)
        self.assertNotIn('str(geometry_cli), "oecd-nea-vattenfall-tee"', generic_cpp)
        self.assertNotIn('str(geometry_cli), "cut-three"', generic_cpp)
        self.assertNotIn("validate_surface_cut_artifacts(", generic_cpp)
        self.assertNotIn("cut_surface_cli", generic_cpp)

        # HYBRID has a different contract: Python orchestrates native C++
        # source generation and cutting, then independently validates the
        # produced surface. These checks belong to the hybrid runner only.
        self.assertIn('str(geometry_cli), "oecd-nea-vattenfall-tee"', generic_hybrid)
        self.assertIn('str(geometry_cli), "cut-three"', generic_hybrid)
        self.assertIn('"--stage-id", "surface_cut"', generic_hybrid)
        self.assertIn('events_directory / "surface_cut.events.jsonl"', generic_hybrid)
        self.assertIn("validate_surface_cut_artifacts(", generic_hybrid)
        self.assertNotIn("cut_surface_cli", generic_hybrid)
        native_cli = (ROOT / "tools/geometry_cli/OneFLOW_Geometry_CLI.cpp").read_text(encoding="utf-8")
        self.assertIn("int run_cut_three(", native_cli)
        self.assertIn('argv[1])=="cut-three"', native_cli)
        self.assertIn('argv[1])=="oecd-nea-vattenfall-generic-planar-cut-case"', native_cli)
        self.assertIn('sys.executable, "-B", "-m", "grid.stl_import.cut_surface_cli"', generic_python)
        self.assertIn('"--stage-id", "surface_cut"', generic_python)
        self.assertNotIn("run_generic_planar_cut", generic_cpp)
        self.assertIn("CUT_INSET_DIAMETER_FACTOR = 0.5", generic_python)
        self.assertIn("main_inset = inset_diameter_factor * DEFAULTS[\"main_diameter\"]", generic_python)
        self.assertIn("branch_inset = inset_diameter_factor * DEFAULTS[\"branch_diameter\"]", generic_python)

    def test_msh_version_selector_defaults_to_41_and_keeps_22_compatibility(self):
        base = ROOT / "grid/stl_to_gmsh/3d/pipe_tee/oecd_nea_vattenfall"
        cpp_source = (base / "geometry/cpp/generate_pipe_tee.cpp").read_text(encoding="utf-8")
        python_source = (base / "geometry/python/generate_pipe_tee.py").read_text(encoding="utf-8")
        cpp_runner = (base / "automatic_tetrahedra/run_pipe_tee_cpp_case.py").read_text(encoding="utf-8")
        python_runner = (base / "automatic_tetrahedra/run_pipe_tee_case.py").read_text(encoding="utf-8")
        python_stl_runner = (base / "automatic_tetrahedra/run_pipe_tee_stl_case.py").read_text(encoding="utf-8")

        self.assertIn('args["--msh-version"] : "4.1"', cpp_source)
        self.assertIn('mshVersion == "4.1" ? "msh4" : "msh2"', cpp_source)
        self.assertIn("ReadGmsh41AsciiMesh", cpp_source)
        self.assertIn('msh_version: str = "4.1"', python_source)
        self.assertIn('"msh4" if msh_version == "4.1" else "msh2"', python_source)
        self.assertIn('default="4.1"', python_source)
        self.assertIn('"--msh-version", msh_version', cpp_runner)
        self.assertIn('msh_version: str = "4.1"', python_runner)
        self.assertIn('default="4.1"', python_runner)
        self.assertIn('msh_version=args.msh_version', python_stl_runner)

    def test_native_circular_tee_volume_event_paths_use_events_directory(self):
        root = Path(__file__).resolve().parents[4]
        cli = (root / "tools/geometry_cli/OneFLOW_Geometry_CLI.cpp").read_text(encoding="utf-8")
        self.assertIn('const fs::path eventsDirectory = caseDirectory / "events";', cli)
        self.assertGreaterEqual(
            cli.count('(eventsDirectory / "volume_mesh.events.jsonl").string()'), 2
        )
        self.assertNotIn('(resultsDirectory / "circular_tee.events.jsonl").string()', cli)

    def test_cpp_route_uses_the_prebuilt_shared_geometry_cli(self):
        root = Path(__file__).resolve().parents[4]
        implementation_directory = (
            root / "grid/stl_to_gmsh/3d/pipe_tee/oecd_nea_vattenfall/"
            "automatic_tetrahedra/occ_native"
        )
        runner = (implementation_directory / "cpp" / "run_pipe_tee_cpp_case.py").read_text(
            encoding="utf-8"
        )
        shared_runner = (
            root / "grid/stl_to_gmsh/3d/pipe_tee/oecd_nea_vattenfall/"
            "automatic_tetrahedra/run_pipe_tee_cpp_case.py"
        ).read_text(encoding="utf-8")
        hybrid_runner = (
            implementation_directory / "hybrid" / "run_pipe_tee_cpp_case.py"
        ).read_text(encoding="utf-8")
        cli = (root / "tools/geometry_cli/OneFLOW_Geometry_CLI.cpp").read_text(encoding="utf-8")
        cmake = (root / "codes/CMakeLists.txt").read_text(encoding="utf-8")
        self.assertIn("spec_from_file_location", runner)
        self.assertIn("parents[2]", runner)
        self.assertNotIn("from run_pipe_tee_cpp_case import", runner)
        from tools.verification.geometry_implementation_audit import _imported_python_sources
        call_chain = _imported_python_sources(root, implementation_directory / "cpp" / "run_pipe_tee_cpp_case.py")
        self.assertTrue(
            any("discover_geometry_executable" in source for source in call_chain),
            "The static audit must follow the explicit importlib path to the shared native runner.",
        )
        self.assertIn("discover_geometry_executable", shared_runner)
        for command in (
            '"oecd-nea-vattenfall-occ-native-case"',
            '"oecd-nea-vattenfall-occ-to-stl-case"',
            '"oecd-nea-vattenfall-manual-stl-alias-case"',
        ):
            self.assertIn(command, shared_runner)
        self.assertIn('"--case-directory"', shared_runner)
        self.assertIn('"--volume-mesh-size"', shared_runner)
        self.assertNotIn('"oecd-nea-vattenfall-tee"', shared_runner)
        self.assertNotIn('"mesh-volume"', shared_runner)
        self.assertNotIn('"mesh-stl-volume"', shared_runner)
        # The native composite CLI owns route event preparation and writes
        # stage records under case/events/, never beside result meshes.
        self.assertIn('caseDirectory / "events"', cli)
        self.assertIn("refresh_route_event_directory(eventsDirectory);", cli)
        self.assertIn('std::string containmentTolerance = genericPlanarCut ? "1.0e-6" : "auto";', cli)
        self.assertIn('eventsDirectory / (sourceStageId + ".events.jsonl")', cli)
        self.assertNotIn("discover_compiler", runner)
        self.assertNotIn("def build(", runner)
        self.assertIn("RunOECDNEAVattenfallTeeCommand", cli)
        self.assertIn("GenerateAndValidateNativeVolumeMesh", cli)
        self.assertIn("generate_pipe_tee.cpp", cmake)
        self.assertIn("NativeVolumeMeshPipeline.cpp", cmake)
        native_source = (
            ROOT / "grid/stl_to_gmsh/3d/pipe_tee/oecd_nea_vattenfall"
            / "geometry/cpp/generate_pipe_tee.cpp"
        ).read_text(encoding="utf-8")
        self.assertIn("std::isfinite(meshSize)", native_source)
        self.assertIn("std::isfinite(parameter)", native_source)
        self.assertIn("ReadGmsh22AsciiMesh", native_source)
        self.assertIn("ExportTjunctionSurfaceRequest", native_source)
        self.assertIn("validate_geometry", native_source)
        self.assertIn("physical_port_names", native_source)
        self.assertIn('{"main_left", "main_left_inflow"}', native_source)
        self.assertIn('{"main_right", "main_right_outflow"}', native_source)
        self.assertIn('{"branch", "branch_inflow"}', native_source)
        self.assertIn("read_surface(msh, operatingMode)", native_source)
        # Port-group construction is now owned by the native C++ route;
        # the shared Python runner forwards the selected operating mode.
        self.assertIn('"--operating-mode"', shared_runner)
        self.assertIn('"main_left_branch_inlets", "main_inlets", "branch_inlet"', shared_runner)
        self.assertIn("command_names[route]", shared_runner)
        self.assertIn("evidence.get(\"route\") != route", shared_runner)
        self.assertNotIn("build_geometry_contract", shared_runner)
        self.assertNotIn("--tjunction-containment-tolerance", shared_runner)
        self.assertNotIn("--python", shared_runner)
        self.assertNotIn("--extractor", shared_runner)
        # Hybrid intentionally retains the original Python-backed execution.
        self.assertIn("--python", hybrid_runner)
        self.assertIn("--extractor", hybrid_runner)
        self.assertIn("EXTRACTOR", hybrid_runner)
        self.assertIn("OECDNEAVattenfallTeeGeometryCLI.h", cmake)

    @unittest.skipUnless(
        shutil.which("gmsh"),
        "Gmsh is required for the native Manual STL integration test",
    )
    def test_oecd_manual_stl_alias_runs_through_native_cpp_pipeline(self):
        import runpy

        from grid.stl_to_gmsh.converter import inspect_msh4
        from tools.oneflow_gui.executable_discovery import discover_geometry_executable

        try:
            executable = discover_geometry_executable(ROOT)
        except FileNotFoundError:
            self.skipTest("OneFLOW_Geometry_CLI has not been built")
        runner = (
            ROOT / "grid/stl_to_gmsh/3d/pipe_tee/oecd_nea_vattenfall/"
            "automatic_tetrahedra/manual_stl/run_cpp_case.py"
        )
        namespace = runpy.run_path(str(runner))
        with tempfile.TemporaryDirectory() as temporary:
            case_directory = Path(temporary)
            mesh = namespace["run_case"](
                case_directory, gmsh=shutil.which("gmsh"),
                volume_mesh_size=0.05, source_surface_mesh_size=0.03,
                operating_mode="main_left_branch_inlets", meshing_route="stl",
                executable=executable,
                implementation_id="oecd_nea_vattenfall.manual_stl",
            )
            summary = inspect_msh4(mesh)
            self.assertGreater(summary["tetrahedron_elements"], 0)
            route_report = json.loads(
                (case_directory / "results" / "manual_stl.route-report.json")
                .read_text(encoding="utf-8")
            )
            self.assertEqual(route_report["route"], "manual_stl")
            self.assertTrue(route_report["validated"])
            self.assertTrue(route_report["temporary_alias"])
            self.assertEqual(route_report["aliased_route"], "occ_to_stl")
            self.assertTrue(route_report["native_volume_mesh_report"]["validated"])

    def test_geo_definition_has_boolean_union_and_separate_inlet_surface_regions(self):
        text = MODULE._geo_text(MODULE.DEFAULTS)
        self.assertIn("Cylinder(1) = {-1.22, 0, 0, 2.44, 0, 0, 0.07};", text)
        self.assertIn("Cylinder(2) = {0, 0, 0, 0, 0, 0.693, 0.05};", text)
        self.assertIn("BooleanUnion", text)
        self.assertIn('Physical Surface("wall"', text)
        self.assertIn('Physical Surface("main_inflow"', text)
        self.assertIn('Physical Surface("branch_inflow"', text)
        self.assertIn('Physical Surface("outflow"', text)
        self.assertIn("Surface In BoundingBox", text)

    def test_generate_passes_independent_axial_lengths_to_geo_and_exporter(self):
        from unittest.mock import patch

        parameters = dict(MODULE.DEFAULTS)
        parameters.update({
            "main_inlet_length": 0.420,
            "main_outlet_length": 0.840,
            "branch_inlet_length": 0.500,
        })
        with tempfile.TemporaryDirectory() as temporary:
            output = Path(temporary) / "length_variant.stl"
            with (
                patch.object(MODULE.shutil, "which", return_value="/usr/bin/gmsh"),
                patch.object(MODULE.subprocess, "run") as run_gmsh,
                patch.object(MODULE, "export_surface", return_value={"stl": output}) as exporter,
            ):
                MODULE.generate(
                    output, "gmsh", source_surface_mesh_size=0.020,
                    geometry_parameters=parameters,
                )
            geo = output.with_suffix(".geo").read_text(encoding="ascii")
            self.assertIn("Cylinder(1) = {-0.42, 0, 0, 1.26, 0, 0, 0.07};", geo)
            self.assertIn("Cylinder(2) = {0, 0, 0, 0, 0, 0.5, 0.05};", geo)
            selectors = {}
            for line in geo.splitlines():
                for name in ("inlet", "outlet", "branch_inlet"):
                    prefix = f"{name}[] = Surface In BoundingBox{{"
                    if line.startswith(prefix):
                        values = line.split("BoundingBox{", 1)[1].split("}", 1)[0]
                        selectors[name] = tuple(
                            float(value.strip()) for value in values.split(",")
                        )
            epsilon = max(1.0e-5, 0.020 * 1.0e-3)
            expected_selectors = {
                "inlet": (
                    -0.420 - epsilon, -0.070 - epsilon, -0.070 - epsilon,
                    -0.420 + epsilon, 0.070 + epsilon, 0.070 + epsilon,
                ),
                "outlet": (
                    0.840 - epsilon, -0.070 - epsilon, -0.070 - epsilon,
                    0.840 + epsilon, 0.070 + epsilon, 0.070 + epsilon,
                ),
                "branch_inlet": (
                    -0.050 - epsilon, -0.050 - epsilon, 0.500 - epsilon,
                    0.050 + epsilon, 0.050 + epsilon, 0.500 + epsilon,
                ),
            }
            self.assertEqual(set(selectors), set(expected_selectors))
            for name, expected in expected_selectors.items():
                for actual_value, expected_value in zip(selectors[name], expected):
                    self.assertTrue(
                        math.isclose(actual_value, expected_value, rel_tol=0.0, abs_tol=1.0e-12),
                        f"{name} selector bounds differ: {selectors[name]}",
                    )
            self.assertTrue(run_gmsh.called)
            self.assertIn("-format", run_gmsh.call_args.args[0])
            self.assertIn("msh4", run_gmsh.call_args.args[0])
            self.assertEqual(
                exporter.call_args.kwargs["geometry_parameters"]["main_inlet_length"],
                0.420,
            )
            self.assertEqual(
                exporter.call_args.kwargs["geometry_parameters"]["main_outlet_length"],
                0.840,
            )
            self.assertEqual(
                exporter.call_args.kwargs["geometry_parameters"]["branch_inlet_length"],
                0.500,
            )

    def test_generate_defaults_to_msh41_and_preserves_explicit_msh22_compatibility(self):
        from unittest.mock import patch

        with tempfile.TemporaryDirectory() as temporary:
            output = Path(temporary) / "msh41_default.stl"
            with (
                patch.object(MODULE.shutil, "which", return_value="/usr/bin/gmsh"),
                patch.object(MODULE.subprocess, "run") as run_gmsh,
                patch.object(MODULE, "export_surface", return_value={"stl": output}) as exporter,
            ):
                MODULE.generate(output, "gmsh", source_surface_mesh_size=0.020)
            geo = output.with_suffix(".geo").read_text(encoding="ascii")
            self.assertIn("Mesh.MshFileVersion = 4.1;", geo)
            self.assertIn("msh4", run_gmsh.call_args.args[0])
            self.assertEqual(exporter.call_args.kwargs["geometry_parameters"]["source_surface_mesh_size"], 0.020)

            legacy_output = Path(temporary) / "msh22_compatibility.stl"
            with (
                patch.object(MODULE.shutil, "which", return_value="/usr/bin/gmsh"),
                patch.object(MODULE.subprocess, "run") as legacy_gmsh,
                patch.object(MODULE, "export_surface", return_value={"stl": legacy_output}),
            ):
                MODULE.generate(legacy_output, "gmsh", msh_version="2.2")
            legacy_geo = legacy_output.with_suffix(".geo").read_text(encoding="ascii")
            self.assertIn("Mesh.MshFileVersion = 2.2;", legacy_geo)
            self.assertIn("msh2", legacy_gmsh.call_args.args[0])

    def test_surface_geometry_validator_checks_three_orthogonal_ports(self):
        nodes = {}
        groups = {"wall": [], "main_inflow": [], "branch_inflow": [], "outflow": []}
        params = dict(MODULE.DEFAULTS)
        next_id = 1

        def add_cap(name, axis, coordinate, radius):
            nonlocal next_id
            center = [0.0, 0.0, 0.0]
            center[axis] = coordinate
            center_id = next_id
            nodes[center_id] = tuple(center)
            next_id += 1
            radial_axes = [index for index in range(3) if index != axis]
            ring = []
            for index in range(64):
                angle = 2.0 * math.pi * index / 64
                point = [0.0, 0.0, 0.0]
                point[axis] = coordinate
                point[radial_axes[0]] = radius * math.cos(angle)
                point[radial_axes[1]] = radius * math.sin(angle)
                ring.append(next_id)
                nodes[next_id] = tuple(point)
                next_id += 1
            for index in range(64):
                groups[name].append((center_id, ring[index], ring[(index + 1) % 64]))
            return ring

        add_cap("main_inflow", 0, -params["main_inlet_length"], params["main_diameter"] / 2)
        add_cap("outflow", 0, params["main_outlet_length"], params["main_diameter"] / 2)
        branch_ring = add_cap("branch_inflow", 2, params["branch_inlet_length"], params["branch_diameter"] / 2)
        def add_wall_face(points):
            nonlocal next_id
            face = []
            for point in points:
                face.append(next_id)
                nodes[next_id] = point
                next_id += 1
            groups["wall"].append(tuple(face))

        add_wall_face(((-0.50, 0.070, 0.0), (-0.49, 0.070 * math.cos(0.1), 0.070 * math.sin(0.1)), (-0.48, 0.070 * math.cos(0.2), 0.070 * math.sin(0.2))))
        add_wall_face(((0.050, 0.0, 0.15), (0.050 * math.cos(0.2), 0.050 * math.sin(0.2), 0.15), (0.050 * math.cos(0.4), 0.050 * math.sin(0.4), 0.15)))

        report = MODULE._validate_pipe_tee_surface_geometry(nodes, groups, params)
        self.assertEqual(report["status"], "PASS")
        self.assertEqual(report["axis_angle_degrees"], 90.0)
        self.assertEqual(report["port_count"], 3)
        self.assertEqual(report["ports"]["branch_inflow"]["axis"], "+Z")

        # A branch cap moved onto a non-Z plane must be rejected.
        for node_id in branch_ring:
            x, y, z = nodes[node_id]
            nodes[node_id] = (params["branch_inlet_length"], y, 0.0)
        with self.assertRaisesRegex(ValueError, "branch_inflow.*end plane"):
            MODULE._validate_pipe_tee_surface_geometry(nodes, groups, params)

    def test_surface_geometry_validator_rejects_internal_overlap_wall(self):
        nodes = {}
        groups = {"wall": [], "main_inflow": [], "branch_inflow": [], "outflow": []}
        params = dict(MODULE.DEFAULTS)
        next_id = 1

        def add_cap(name, axis, coordinate, radius):
            nonlocal next_id
            center = [0.0, 0.0, 0.0]
            center[axis] = coordinate
            center_id = next_id
            nodes[next_id] = tuple(center)
            next_id += 1
            radial_axes = [index for index in range(3) if index != axis]
            ring = []
            for index in range(64):
                angle = 2.0 * math.pi * index / 64
                point = [0.0, 0.0, 0.0]
                point[axis] = coordinate
                point[radial_axes[0]] = radius * math.cos(angle)
                point[radial_axes[1]] = radius * math.sin(angle)
                ring.append(next_id)
                nodes[next_id] = tuple(point)
                next_id += 1
            for index in range(64):
                groups[name].append((center_id, ring[index], ring[(index + 1) % 64]))

        add_cap("main_inflow", 0, -params["main_inlet_length"], params["main_diameter"] / 2)
        add_cap("outflow", 0, params["main_outlet_length"], params["main_diameter"] / 2)
        add_cap("branch_inflow", 2, params["branch_inlet_length"], params["branch_diameter"] / 2)
        face = []
        # These points lie on the main-pipe cylinder but inside the branch bore.
        for point in ((0.0, 0.0, 0.070), (0.001, 0.070 * math.sin(0.01), 0.070 * math.cos(0.01)), (-0.001, 0.070 * math.sin(0.02), 0.070 * math.cos(0.02))):
            face.append(next_id)
            nodes[next_id] = point
            next_id += 1
        groups["wall"] = [tuple(face)]
        with self.assertRaisesRegex(ValueError, "inside the branch bore"):
            MODULE._validate_pipe_tee_surface_geometry(nodes, groups, params)

    def test_stl_runner_uses_the_shared_operating_mode_contract(self):
        runner = (
            ROOT / "grid/stl_to_gmsh/3d/pipe_tee/oecd_nea_vattenfall"
            / "automatic_tetrahedra" / "run_pipe_tee_stl_case.py"
        )
        result = subprocess.run(
            [sys.executable, str(runner), "--help"],
            check=True, capture_output=True, text=True,
        )
        for mode in ("main_left_branch_inlets", "main_inlets", "branch_inlet"):
            self.assertIn(mode, result.stdout)
        self.assertNotIn("{benchmark,", result.stdout)

    def test_exporter_creates_closed_surface_and_checksum_bound_regions(self):
        from grid.stl_import.reader import read_stl
        from grid.stl_import.validation import analyze_surface

        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            nodes = {
                1:(-1.0,-1.0,-1.0), 2:(1.0,-1.0,-1.0), 3:(1.0,1.0,-1.0), 4:(-1.0,1.0,-1.0),
                5:(-1.0,-1.0,1.0), 6:(1.0,-1.0,1.0), 7:(1.0,1.0,1.0), 8:(-1.0,1.0,1.0),
            }
            # A closed cube fixture, with one physical region per face group.
            groups = {
                "wall":[(1,2,6),(1,6,5),(2,3,7),(2,7,6),(3,4,8),(3,8,7),(4,1,5),(4,5,8)],
                "main_inflow":[(1,4,3)],
                "branch_inflow":[(1,3,2)],
                "outflow":[(5,6,7),(5,7,8)],
            }
            msh = root / "fixture.msh"
            names = [(2,1,"wall"),(2,2,"main_inflow"),(2,3,"branch_inflow"),(2,4,"outflow")]
            with msh.open("w",encoding="utf-8") as f:
                f.write("$MeshFormat\n2.2 0 8\n$EndMeshFormat\n$PhysicalNames\n4\n")
                for dim,tag,name in names: f.write(f'{dim} {tag} "{name}"\n')
                f.write("$EndPhysicalNames\n$Nodes\n8\n")
                for i,p in nodes.items(): f.write(f"{i} {p[0]} {p[1]} {p[2]}\n")
                f.write("$EndNodes\n$Elements\n12\n")
                index=1
                for tag,name in enumerate(("wall","main_inflow","branch_inflow","outflow"),1):
                    for face in groups[name]:
                        f.write(f"{index} 2 2 {tag} {tag} {face[0]} {face[1]} {face[2]}\n")
                        index+=1
                f.write("$EndElements\n")
            output = root / "cube.stl"
            from unittest.mock import patch

            with patch.object(
                MODULE,
                "export_request",
                wraps=MODULE.export_request,
            ) as contract_adapter:
                result = MODULE.export_surface(msh, output)
            request = contract_adapter.call_args.args[0]
            self.assertEqual(request["schema"], "oneflow.tjunction-surface-export-request")
            self.assertEqual(request["version"], 1)
            self.assertEqual(
                set(request["port_faces"]),
                {"main_left", "main_right", "branch"},
            )
            self.assertEqual(
                {name: len(faces) for name, faces in request["port_faces"].items()},
                {"main_left": 1, "main_right": 2, "branch": 1},
            )
            self.assertTrue(output.is_file())
            self.assertEqual(set(result["surface"]["region_triangle_counts"]), {"wall", "inflow", "outflow"})
            manifest = json.loads((root / "region_manifest.json").read_text(encoding="utf-8"))
            for name, record in manifest["regions"].items():
                self.assertTrue((root / record["file"]).is_file())
                self.assertEqual(record["triangle_count"], len(read_stl(root / record["file"])))
            self.assertEqual(set(manifest["regions"]), {"wall", "inflow", "outflow"})
            self.assertEqual(set(manifest["subregions"]), {"main_left_inflow", "branch_inflow", "main_right_outflow"})
            self.assertEqual({record["parent_region"] for record in manifest["subregions"].values()}, {"inflow", "outflow"})
            self.assertEqual(manifest["regions"]["inflow"]["triangle_count"], 2)
            self.assertEqual(manifest["subregions"]["main_left_inflow"]["triangle_count"], 1)
            self.assertEqual(manifest["subregions"]["branch_inflow"]["triangle_count"], 1)
            self.assertEqual(manifest["subregions"]["main_right_outflow"]["triangle_count"], 2)

            # The true STL route maps all three ports to the requested flow
            # assignment while retaining each port as a distinct subregion.
            for mode, expected_regions, expected_subregions in (
                (
                    "main_left_branch_inlets",
                    {"wall": 8, "inflow": 2, "outflow": 2},
                    {
                        "main_left_inflow": "inflow",
                        "branch_inflow": "inflow",
                        "main_right_outflow": "outflow",
                    },
                ),
                (
                    "main_inlets",
                    {"wall": 8, "inflow": 3, "outflow": 1},
                    {
                        "main_left_inflow": "inflow",
                        "main_right_inflow": "inflow",
                        "branch_outflow": "outflow",
                    },
                ),
                (
                    "branch_inlet",
                    {"wall": 8, "inflow": 1, "outflow": 3},
                    {
                        "branch_inflow": "inflow",
                        "main_left_outflow": "outflow",
                        "main_right_outflow": "outflow",
                    },
                ),
            ):
                mode_directory = root / mode
                mode_directory.mkdir()
                mode_output = mode_directory / "pipe_tee.stl"
                mode_result = MODULE.export_surface(
                    msh, mode_output, operating_mode=mode
                )
                mode_regions = json.loads(
                    mode_result["region_manifest"].read_text(encoding="utf-8")
                )
                self.assertEqual(
                    {
                        name: record["triangle_count"]
                        for name, record in mode_regions["regions"].items()
                    },
                    expected_regions,
                )
                self.assertEqual(
                    {
                        name: record["parent_region"]
                        for name, record in mode_regions["subregions"].items()
                    },
                    expected_subregions,
                )
                mode_geometry = json.loads(
                    mode_output.with_suffix(".geometry.json").read_text(encoding="utf-8")
                )
                self.assertEqual(mode_geometry["operating_mode"], mode)
                self.assertEqual(
                    set(mode_geometry["intended_gmsh_physical_groups"]["stl_surface"]),
                    {"wall", "inflow", "outflow"},
                )
            for name, record in manifest["subregions"].items():
                self.assertTrue((root / record["file"]).is_file())
                self.assertEqual(record["triangle_count"], len(read_stl(root / record["file"])))
            metrics = analyze_surface(read_stl(output))
            geometry_manifest = json.loads(output.with_suffix(".geometry.json").read_text(encoding="utf-8"))
            self.assertEqual(geometry_manifest["mesh_generation"]["source_surface_mesh_size_m"], MODULE.DEFAULTS["source_surface_mesh_size"])
            self.assertEqual(geometry_manifest["generator"]["kind"], "python")
            self.assertEqual(metrics["status"], "valid")
            self.assertTrue(metrics["closed"])
            self.assertTrue(metrics["edge_manifold"])
            self.assertTrue(metrics["consistently_oriented"])
            self.assertEqual(metrics["connected_component_count"], 1)

    def test_occ_native_cpp_compatibility_runner_loads_shared_module_without_self_import(self):
        import runpy

        runner = (
            ROOT / "grid/stl_to_gmsh/3d/pipe_tee/oecd_nea_vattenfall"
            / "automatic_tetrahedra/occ_native/cpp/run_pipe_tee_cpp_case.py"
        )
        namespace = runpy.run_path(str(runner))
        self.assertTrue(callable(namespace["main"]))
        self.assertTrue(callable(namespace["run_case"]))
        self.assertIn(
            "_oneflow_oecd_nea_shared_cpp_runner",
            runner.read_text(encoding="utf-8"),
        )

    def test_cpp_geometry_driver_is_embedded_in_shared_cli(self):
        source = (
            ROOT / "grid/stl_to_gmsh/3d/pipe_tee/oecd_nea_vattenfall"
            / "geometry/cpp/generate_pipe_tee.cpp"
        ).read_text(encoding="utf-8")
        cli = (ROOT / "tools/geometry_cli/OneFLOW_Geometry_CLI.cpp").read_text(
            encoding="utf-8"
        )
        cmake = (ROOT / "codes/CMakeLists.txt").read_text(encoding="utf-8")
        self.assertIn("RunOECDNEAVattenfallTeeCommand", source)
        self.assertNotIn("int main(", source)
        self.assertIn('"oecd-nea-vattenfall-tee"', cli)
        self.assertIn("generate_pipe_tee.cpp", cmake)

    @unittest.skipUnless(shutil.which("gmsh"), "Gmsh is required for the geometry integration test")
    def test_gmsh_surface_mesh_contains_the_benchmark_physical_groups(self):
        with tempfile.TemporaryDirectory() as temporary:
            stl = Path(temporary) / "pipe_tee.stl"
            result = MODULE.generate(stl, shutil.which("gmsh"), source_surface_mesh_size=0.03)
            self.assertTrue(stl.is_file())
            manifest = json.loads(result["manifest"].read_text(encoding="utf-8"))
            self.assertEqual(manifest["asset_id"], "geometry.pipe_tee.oecd_nea_vattenfall")
            self.assertEqual(manifest["geometry_validation"]["status"], "PASS")
            self.assertEqual(manifest["geometry_validation"]["axis_angle_degrees"], 90.0)
            self.assertEqual(manifest["geometry_validation"]["internal_overlap_wall_triangles"], 0)
            self.assertGreater(manifest["geometry_validation"]["wall_surface_triangle_counts"]["main_pipe"], 0)
            self.assertGreater(manifest["geometry_validation"]["wall_surface_triangle_counts"]["branch_pipe"], 0)
            self.assertEqual(set(manifest["geometry_validation"]["ports"]), {"main_inflow", "branch_inflow", "outflow"})
            self.assertEqual(set(manifest["intended_gmsh_physical_groups"]["surface"]), {"wall", "main_inflow", "branch_inflow", "outflow"})
            self.assertEqual(set(manifest["intended_gmsh_physical_groups"]["direct_occ_volume_mesh_surface_groups"]), {"wall", "main_inflow", "branch_inflow", "outflow"})
            self.assertTrue(all(count > 0 for count in manifest["surface"]["inlet_subregion_triangle_counts"].values()))
            from grid.stl_to_gmsh.converter import inspect_msh4
            geo = stl.with_suffix(".geo")
            volume_path = Path(temporary) / "pipe_tee.msh"
            volume_geo = Path(temporary) / "pipe_tee.volume.geo"
            volume_geo.write_text(geo.read_text(encoding="utf-8") + "\nMesh.MshFileVersion = 4.1;\n",
                                  encoding="utf-8")
            subprocess.run([shutil.which("gmsh"), str(volume_geo), "-3", "-format", "msh4", "-o", str(volume_path)],
                           check=True, capture_output=True, text=True)
            benchmark_geometry = MODULE._BENCHMARK["geometry"]
            volume = inspect_msh4(volume_path, geometry_contract={
                "main_diameter": benchmark_geometry["main_pipe"]["inner_diameter"],
                "branch_diameter": benchmark_geometry["branch_pipe"]["inner_diameter"],
                "main_inlet_length": benchmark_geometry["main_pipe"]["inlet_length"],
                "main_outlet_length": benchmark_geometry["main_pipe"]["outlet_length"],
                "branch_inlet_length": benchmark_geometry["branch_pipe"]["inlet_length"],
            })
            groups = {(item["dimension"], item["name"]) for item in volume["physical_groups"]}
            self.assertEqual(groups, {(2,"wall"),(2,"main_inflow"),(2,"branch_inflow"),(2,"outflow"),(3,"fluid_domain")})
            self.assertGreater(volume["tetrahedron_elements"], 0)
            self.assertEqual(volume["geometry_validation"]["status"], "PASS")
            self.assertGreater(volume["geometry_validation"]["checked_tetrahedra"], 0)
            self.assertIn('Physical Volume("fluid_domain"', geo.read_text(encoding="utf-8"))

            # Exercise all operating modes with the real Gmsh parser and
            # verify that the two main ports receive one shared Physical Group.
            import runpy
            runner_path = (
                Path(__file__).resolve().parents[4] / "grid" / "stl_to_gmsh" / "3d"
                / "pipe_tee" / "oecd_nea_vattenfall" / "automatic_tetrahedra"
                / "run_pipe_tee_case.py"
            )
            configure_mode = runpy.run_path(str(runner_path))["configure_operating_mode"]
            expected_mode_groups = {
                "main_left_branch_inlets": {
                    (2, "wall"), (2, "main_left_inflow"), (2, "branch_inflow"),
                    (2, "main_right_outflow"), (3, "fluid_domain")
                },
                "main_inlets": {
                    (2, "wall"), (2, "main_left_inflow"), (2, "main_right_inflow"),
                    (2, "branch_outflow"), (3, "fluid_domain")
                },
                "branch_inlet": {
                    (2, "wall"), (2, "main_left_outflow"), (2, "main_right_outflow"),
                    (2, "branch_inflow"), (3, "fluid_domain")
                },
            }
            for mode, expected in expected_mode_groups.items():
                mode_geo = Path(temporary) / f"pipe_tee_{mode}.geo"
                mode_msh = Path(temporary) / f"pipe_tee_{mode}.msh"
                mode_geo.write_text(
                    geo.read_text(encoding="utf-8"), encoding="utf-8"
                )
                configure_mode(mode_geo, mode)
                mode_volume_geo = mode_geo.with_name(f"pipe_tee_{mode}.volume.geo")
                mode_volume_geo.write_text(
                    mode_geo.read_text(encoding="utf-8") + "\nMesh.MshFileVersion = 4.1;\n",
                    encoding="utf-8",
                )
                subprocess.run(
                    [shutil.which("gmsh"), str(mode_volume_geo), "-3", "-format", "msh4", "-o", str(mode_msh)],
                    check=True, capture_output=True, text=True,
                )
                mode_volume = inspect_msh4(mode_msh, geometry_contract={
                    "main_diameter": benchmark_geometry["main_pipe"]["inner_diameter"],
                    "branch_diameter": benchmark_geometry["branch_pipe"]["inner_diameter"],
                    "main_inlet_length": benchmark_geometry["main_pipe"]["inlet_length"],
                    "main_outlet_length": benchmark_geometry["main_pipe"]["outlet_length"],
                    "branch_inlet_length": benchmark_geometry["branch_pipe"]["inlet_length"],
                })
                mode_groups = {
                    (item["dimension"], item["name"])
                    for item in mode_volume["physical_groups"]
                }
                self.assertEqual(mode_groups, expected)
                self.assertGreater(mode_volume["tetrahedron_elements"], 0)
                self.assertEqual(mode_volume["geometry_validation"]["status"], "PASS")

            # The Python reference route must reconstruct the fluid volume
            # from the exported STL and preserve the selected port assignment.
            python_runner = (
                Path(__file__).resolve().parents[4] / "grid" / "stl_to_gmsh" / "3d"
                / "pipe_tee" / "oecd_nea_vattenfall" / "automatic_tetrahedra"
                / "run_pipe_tee_case.py"
            )
            python_run_case = runpy.run_path(str(python_runner))["run_case"]
            python_mesh = python_run_case(
                Path(temporary) / "python_stl_route",
                gmsh=shutil.which("gmsh"),
                source_surface_mesh_size=0.03,
                operating_mode="main_left_branch_inlets",
                meshing_route="stl",
            )
            python_geometry_contract = {
                "main_diameter": benchmark_geometry["main_pipe"]["inner_diameter"],
                "branch_diameter": benchmark_geometry["branch_pipe"]["inner_diameter"],
                "main_inlet_length": benchmark_geometry["main_pipe"]["inlet_length"],
                "main_outlet_length": benchmark_geometry["main_pipe"]["outlet_length"],
                "branch_inlet_length": benchmark_geometry["branch_pipe"]["inlet_length"],
            }
            python_summary = inspect_msh4(
                python_mesh, geometry_contract=python_geometry_contract
            )
            self.assertEqual(python_summary["geometry_validation"]["status"], "PASS")
            self.assertEqual(python_summary["geometry_validation"]["outside_samples"], 0)
            python_report = json.loads(
                python_mesh.with_suffix(".report.json").read_text(encoding="utf-8")
            )
            self.assertEqual(python_report["region_surface_topology"], "classify_reparametrize")
            self.assertEqual(
                {
                    (item["dimension"], item["name"])
                    for item in python_summary["physical_groups"]
                },
                {
                    (2, "wall"), (2, "inflow"), (2, "outflow"),
                    (3, "fluid_domain"),
                },
            )
            self.assertGreater(python_summary["tetrahedron_elements"], 0)
            python_geometry_manifest = json.loads(
                (Path(temporary) / "python_stl_route" / "input"
                 / "pipe_tee_oecd_nea_vattenfall.geometry.json").read_text(encoding="utf-8")
            )
            self.assertEqual(python_geometry_manifest["operating_mode"], "main_left_branch_inlets")
            python_region_manifest = json.loads(
                (Path(temporary) / "python_stl_route" / "input"
                 / "region_manifest.json").read_text(encoding="utf-8")
            )
            self.assertEqual(
                {
                    name: record["parent_region"]
                    for name, record in python_region_manifest["subregions"].items()
                },
                {
                    "main_left_inflow": "inflow",
                    "branch_inflow": "inflow",
                    "main_right_outflow": "outflow",
                },
            )

            # The native C++ geometry producer must hand its STL artifacts
            # to the same generic region-aware volume mesher.
            cpp_runner = (
                Path(__file__).resolve().parents[4] / "grid" / "stl_to_gmsh" / "3d"
                / "pipe_tee" / "oecd_nea_vattenfall" / "automatic_tetrahedra"
                / "occ_native" / "cpp" / "run_pipe_tee_cpp_case.py"
            )
            cpp_run_case = runpy.run_path(str(cpp_runner))["run_case"]
            cpp_mesh = cpp_run_case(
                Path(temporary) / "cpp_stl_route",
                gmsh=shutil.which("gmsh"),
                source_surface_mesh_size=0.03,
                operating_mode="main_left_branch_inlets",
                meshing_route="stl",
            )
            cpp_summary = inspect_msh4(
                cpp_mesh, geometry_contract=python_geometry_contract
            )
            self.assertEqual(cpp_summary["geometry_validation"]["status"], "PASS")
            self.assertEqual(cpp_summary["geometry_validation"]["outside_samples"], 0)
            cpp_report = json.loads(
                cpp_mesh.with_suffix(".report.json").read_text(encoding="utf-8")
            )
            expected_float32_tolerance = max(
                benchmark_geometry["main_pipe"]["inner_diameter"],
                benchmark_geometry["branch_pipe"]["inner_diameter"],
                benchmark_geometry["main_pipe"]["inlet_length"],
                benchmark_geometry["main_pipe"]["outlet_length"],
                benchmark_geometry["branch_pipe"]["inlet_length"],
            ) * (2.0 ** -24)
            stl_geometry_validation = cpp_report["geometry_validation"]
            self.assertEqual(
                stl_geometry_validation["containment_tolerance_source"],
                "stl_input_precision_estimate",
            )
            self.assertGreater(
                stl_geometry_validation["input_precision_tolerance_m"], 0.0
            )
            self.assertEqual(
                stl_geometry_validation["containment_tolerance_m"],
                stl_geometry_validation["input_precision_tolerance_m"],
            )
            self.assertEqual(cpp_report["region_surface_topology"], "classify_reparametrize")
            self.assertEqual(
                {
                    (item["dimension"], item["name"])
                    for item in cpp_summary["physical_groups"]
                },
                {
                    (2, "wall"), (2, "inflow"), (2, "outflow"),
                    (3, "fluid_domain"),
                },
            )
            self.assertGreater(cpp_summary["tetrahedron_elements"], 0)

            # Direct OCC volume meshing now runs through the shared native
            # C++ pipeline, including analytic containment and execution events.
            cpp_direct_mesh = cpp_run_case(
                Path(temporary) / "cpp_direct_occ_route",
                gmsh=shutil.which("gmsh"),
                source_surface_mesh_size=0.03,
                operating_mode="main_left_branch_inlets",
                meshing_route="direct_occ",
            )
            direct_report_path = cpp_direct_mesh.with_suffix(".report.json")
            direct_report = json.loads(direct_report_path.read_text(encoding="utf-8"))
            self.assertEqual(direct_report["status"], "success")
            self.assertEqual(direct_report["geometry_validation"]["status"], "PASS")
            self.assertEqual(
                direct_report["geometry_validation"]["containment_tolerance_m"],
                expected_float32_tolerance,
            )
            self.assertEqual(
                direct_report["geometry_validation"]["containment_tolerance_source"],
                "legacy_geometry_scale_fallback",
            )
            self.assertGreater(direct_report["geometry_validation"]["checked_tetrahedra"], 0)
            self.assertEqual(
                direct_report["geometry_validation"]["checked_samples"],
                direct_report["geometry_validation"]["checked_tetrahedra"] * 11,
            )
            self.assertEqual(
                {(item["dimension"], item["name"]) for item in direct_report["physical_groups"]},
                {
                    (2, "wall"), (2, "main_left_inflow"),
                    (2, "branch_inflow"), (2, "main_right_outflow"),
                    (3, "fluid_domain"),
                },
            )
            direct_events = [
                json.loads(line)
                for line in (
                    cpp_direct_mesh.parent.parent
                    / "events"
                    / "native_volume_mesh.events.jsonl"
                ).read_text(encoding="utf-8").splitlines()
                if line.strip()
            ]
            direct_stages = {event["event_name"]: event["status"] for event in direct_events}
            self.assertEqual(direct_stages["gmsh_completed"], "PASS")
            self.assertEqual(direct_stages["physical_groups_validated"], "PASS")
            self.assertEqual(direct_stages["geometry_containment_validated"], "PASS")
            self.assertEqual(direct_stages["msh_validated"], "PASS")
            self.assertEqual(direct_stages["report_written"], "PASS")


    def test_generic_planar_cut_uses_one_surface_cut_stage_identity(self):
        base = (
            ROOT / "grid/stl_to_gmsh/3d/pipe_tee/oecd_nea_vattenfall"
            / "automatic_tetrahedra/generic_planar_cut"
        )
        python_runner = (base / "run_case.py").read_text(encoding="utf-8")
        hybrid_runner = (base / "hybrid/run_cpp_case.py").read_text(encoding="utf-8")
        native_cli = (ROOT / "tools/geometry_cli/OneFLOW_Geometry_CLI.cpp").read_text(
            encoding="utf-8"
        )

        self.assertIn('events_directory / "surface_cut.events.jsonl"', python_runner)
        self.assertIn('"--stage-id", "surface_cut"', python_runner)
        self.assertNotIn('"--stage-id", "three_plane_cut"', python_runner)

        self.assertIn('events_directory / "surface_cut.events.jsonl"', hybrid_runner)
        self.assertIn('"--stage-id", "surface_cut"', hybrid_runner)
        self.assertNotIn('"--stage-id", "three_plane_cut"', hybrid_runner)

        self.assertIn('"--stage-id", "surface_cut"', native_cli)
        self.assertIn('eventsDirectory / "surface_cut.events.jsonl"', native_cli)


if __name__ == "__main__":
    unittest.main()
