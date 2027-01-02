from __future__ import annotations

import importlib.util
import json
import math
import os
import shutil
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[4]
sys.path.insert(0, str(ROOT))
GENERATOR = ROOT / "grid/stl_to_gmsh/3d/variable_section_duct/straight_circular_diffuser/geometry/python"


def load_diffuser_geometry_module(module_name: str, module_path: Path):
    """Load a geometry helper with its directory scoped to the import operation."""
    original_path = sys.path[:]
    try:
        sys.path.insert(0, str(module_path.parent))
        spec = importlib.util.spec_from_file_location(module_name, module_path)
        if spec is None or spec.loader is None:
            raise RuntimeError(f"Cannot load diffuser geometry module: {module_path}")
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        return module
    finally:
        sys.path[:] = original_path


def load_diffuser_route_runner(route_name: str, route_dir: Path):
    """Load a diffuser runner without leaking its import paths into the test process."""
    runner_path = route_dir / "run_case.py"
    original_path = sys.path[:]
    try:
        # Route runners share generic module names (for example,
        # generate_diffuser). Make their geometry directory available only
        # while the runner's top-level imports are executed.
        sys.path.insert(0, str(GENERATOR))
        if str(route_dir) not in sys.path:
            sys.path.insert(0, str(route_dir))
        spec = importlib.util.spec_from_file_location(f"diffuser_{route_name}_run_case", runner_path)
        if spec is None or spec.loader is None:
            raise RuntimeError(f"Cannot load diffuser route runner: {runner_path}")
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        return module.run_case
    finally:
        sys.path[:] = original_path


# Import the diffuser generator with a temporary search path. Leaving its
# directory at sys.path[0] shadows the S-bend's own cut_planes.py in combined
# unittest processes.
sys.path.insert(0, str(GENERATOR))
try:
    from generate_diffuser import DEFAULT_PARAMETERS, analytic_volume, build_stations, cosine_radius, generate
finally:
    sys.path.remove(str(GENERATOR))
_cut_plane_spec = importlib.util.spec_from_file_location(
    "oneflow_diffuser_cut_planes_test", GENERATOR / "cut_planes.py"
)
if _cut_plane_spec is None or _cut_plane_spec.loader is None:
    raise RuntimeError("Cannot load diffuser cut-plane adapter for tests")
_cut_plane_module = importlib.util.module_from_spec(_cut_plane_spec)
_cut_plane_spec.loader.exec_module(_cut_plane_module)
build_diffuser_cut_planes = _cut_plane_module.build_diffuser_cut_planes
from grid.stl_to_gmsh.swept_surface import inspect_swept_surface


class StraightCircularDiffuserGeometryTest(unittest.TestCase):
    def test_loading_route_runner_does_not_leak_geometry_import_path(self):
        route_dir = (
            ROOT / "grid/stl_to_gmsh/3d/variable_section_duct/"
            "straight_circular_diffuser/generic_planar_cut/automatic_tetrahedra"
        )
        original_path = sys.path[:]
        load_diffuser_route_runner("generic_planar_cut_isolation", route_dir)
        self.assertEqual(sys.path, original_path)
        self.assertNotIn(str(GENERATOR), sys.path)

    def test_cosine_profile_has_smooth_endpoint_slopes(self):
        r0, r1, length = 0.5, 1.0, 4.0
        self.assertAlmostEqual(cosine_radius(0.0,r0,r1,length),r0)
        self.assertAlmostEqual(cosine_radius(length,r0,r1,length),r1)
        epsilon = 1.0e-5
        start_slope = (cosine_radius(epsilon,r0,r1,length)-r0)/epsilon
        end_slope = (r1-cosine_radius(length-epsilon,r0,r1,length))/epsilon
        self.assertLess(abs(start_slope),1.0e-4)
        self.assertLess(abs(end_slope),1.0e-4)

    def test_default_station_layout_and_section_radii(self):
        stations = build_stations()
        p = DEFAULT_PARAMETERS
        self.assertEqual(len(stations),p["inlet_divisions"]+p["diffuser_divisions"]+p["outlet_divisions"]+1)
        self.assertAlmostEqual(stations[0][0][0],-2.0)
        self.assertAlmostEqual(stations[-1][0][0],6.0)
        self.assertAlmostEqual(stations[0][3],0.5)
        self.assertAlmostEqual(stations[p["inlet_divisions"]][3],0.5)
        self.assertAlmostEqual(stations[p["inlet_divisions"]+p["diffuser_divisions"]][3],1.0)
        self.assertAlmostEqual(stations[-1][3],1.0)

    def test_generated_shell_is_watertight_and_matches_analytic_volume(self):
        stations = build_stations()
        from grid.stl_to_gmsh.swept_surface import build_swept_surface
        vertices,faces,_ = build_swept_surface(stations)
        surface = inspect_swept_surface(vertices,faces)
        self.assertTrue(surface["watertight"],surface)
        expected = analytic_volume(DEFAULT_PARAMETERS)
        self.assertLess(abs(surface["signed_volume"]-expected)/expected,0.01)

    def test_generate_writes_provenance_and_disjoint_named_boundary_patches(self):
        with tempfile.TemporaryDirectory() as temp:
            output = Path(temp)/"diffuser.stl"
            result = generate(output)
            self.assertTrue(output.is_file())
            self.assertTrue(result["manifest"].is_file())
            manifest = json.loads(result["manifest"].read_text(encoding="utf-8"))
            self.assertEqual(manifest["asset_id"],"geometry.variable_section_duct.straight_circular_diffuser")
            self.assertEqual(set(manifest["region_triangle_counts"]),{"wall","inflow","outflow"})
            region = json.loads(result["region_manifest_path"].read_text(encoding="utf-8"))
            self.assertEqual(set(region["regions"]),{"wall","inflow","outflow"})
            self.assertEqual(
                sum(item["triangle_count"] for item in region["regions"].values()),
                manifest["surface"]["triangle_count"],
            )
            self.assertLess(manifest["surface"]["relative_volume_error"],0.01)

    def test_invalid_dimensions_and_divisions_are_rejected(self):
        with self.assertRaisesRegex(ValueError,"positive"):
            build_stations(inlet_diameter=0.0)
        with self.assertRaisesRegex(ValueError,"diffuser_divisions"):
            build_stations(diffuser_divisions=1)

    def test_cpp_occ_to_stl_route_requests_msh4_for_geo_and_surface_mesh(self):
        runner = (ROOT / "grid/stl_to_gmsh/run_variable_section_pipe_cpp_case.py").read_text(
            encoding="utf-8"
        )
        self.assertIn('msh_version = "4.1"', runner)
        self.assertIn('mesh_format = "msh4"', runner)
        self.assertNotIn('else "2.2"', runner)
        self.assertNotIn('else "msh2"', runner)

    def test_occ_to_stl_uses_shared_msh4_reader_instead_of_local_parser(self):
        source = (GENERATOR / "occ_to_stl.py").read_text(encoding="utf-8")
        self.assertIn("from grid.stl_to_gmsh.gmsh_msh import read_surface_triangles", source)
        self.assertIn("def export_msh4_surface", source)
        self.assertNotIn("def export_msh2_surface", source)
        self.assertNotIn('"$Nodes"', source)
        self.assertNotIn('"$Elements"', source)

    def test_occ_native_geo_is_direct_opencascade_loft_with_named_groups(self):
        build_occ_geo = load_diffuser_geometry_module(
            "oneflow_diffuser_occ_native_test", GENERATOR / "occ_native.py"
        ).build_occ_geo
        geo = build_occ_geo(mesh_size=0.2)
        self.assertIn('SetFactory("OpenCASCADE")', geo)
        self.assertIn("ThruSections(1)", geo)
        self.assertIn("Mesh.MshFileVersion = 4.1;", geo)
        self.assertIn('Physical Surface("wall", 1)', geo)
        self.assertIn('Physical Surface("inflow", 2)', geo)
        self.assertIn('Physical Surface("outflow", 3)', geo)
        self.assertIn('Physical Volume("fluid_domain", 1)', geo)
        self.assertNotIn(".stl", geo.lower())
        self.assertGreater(geo.count("Curve Loop("), 10)

    def test_occ_native_geo_rejects_invalid_mesh_size(self):
        build_occ_geo = load_diffuser_geometry_module(
            "oneflow_diffuser_occ_native_test", GENERATOR / "occ_native.py"
        ).build_occ_geo
        with self.assertRaisesRegex(ValueError, "mesh_size"):
            build_occ_geo(mesh_size=0.0)

    @unittest.skipUnless(
        os.environ.get("ONEFLOW_RUN_GMSH_TESTS") == "1" and shutil.which("gmsh"),
        "Gmsh integration is enabled in the dedicated geometry CI job",
    )
    def test_occ_native_route_generates_valid_gmsh_volume_mesh(self):
        route_dir = (
            ROOT / "grid/stl_to_gmsh/3d/variable_section_duct/"
            "straight_circular_diffuser/occ_native/automatic_tetrahedra"
        )
        sys.path.insert(0, str(route_dir))
        run_case = load_diffuser_route_runner("occ_native", route_dir)

        with tempfile.TemporaryDirectory() as temp:
            mesh = run_case(Path(temp), shutil.which("gmsh"), mesh_size=0.25)
            self.assertTrue(mesh.is_file())
            report = json.loads(mesh.with_suffix(".report.json").read_text(encoding="utf-8"))
            self.assertTrue(report["validated"])
            self.assertEqual(report["route"], "occ_native")
            groups = {(item["dimension"], item["name"]) for item in report["mesh_summary"]["physical_groups"]}
            self.assertEqual(groups, {(2, "wall"), (2, "inflow"), (2, "outflow"), (3, "fluid_domain")})
            self.assertGreater(report["mesh_summary"]["tetrahedron_elements"], 0)

    @unittest.skipUnless(
        os.environ.get("ONEFLOW_RUN_GMSH_TESTS") == "1" and shutil.which("gmsh"),
        "Gmsh integration is enabled in the dedicated geometry CI job",
    )
    def test_occ_to_stl_route_generates_valid_gmsh_volume_mesh(self):
        route_dir = (
            ROOT / "grid/stl_to_gmsh/3d/variable_section_duct/"
            "straight_circular_diffuser/occ_to_stl/automatic_tetrahedra"
        )
        sys.path.insert(0, str(route_dir))
        run_case = load_diffuser_route_runner("occ_to_stl", route_dir)

        with tempfile.TemporaryDirectory() as temp:
            mesh = run_case(Path(temp), shutil.which("gmsh"), mesh_size=0.25)
            self.assertTrue(mesh.is_file())
            report = json.loads(mesh.with_suffix(".route-report.json").read_text(encoding="utf-8"))
            self.assertTrue(report["validated"])
            self.assertEqual(report["route"], "occ_to_stl")
            self.assertEqual(report["surface_export"]["surface_mesh_format"], "4.1")
            self.assertEqual(
                set(report["surface_export"]["region_triangle_counts"]),
                {"wall", "inflow", "outflow"},
            )
            groups = {(item["dimension"], item["name"]) for item in report["mesh_summary"]["physical_groups"]}
            self.assertEqual(groups, {(2, "wall"), (2, "inflow"), (2, "outflow"), (3, "fluid_domain")})
            self.assertGreater(report["mesh_summary"]["tetrahedron_elements"], 0)

    @unittest.skipUnless(
        os.environ.get("ONEFLOW_RUN_GMSH_TESTS") == "1" and shutil.which("gmsh"),
        "Gmsh integration is enabled in the dedicated geometry CI job",
    )
    def test_manual_stl_route_generates_valid_gmsh_volume_mesh(self):
        route_dir = (
            ROOT / "grid/stl_to_gmsh/3d/variable_section_duct/"
            "straight_circular_diffuser/manual_stl/automatic_tetrahedra"
        )
        sys.path.insert(0, str(route_dir))
        run_case = load_diffuser_route_runner("manual_stl", route_dir)

        with tempfile.TemporaryDirectory() as temp:
            mesh = run_case(Path(temp), shutil.which("gmsh"), mesh_size=0.25)
            self.assertTrue(mesh.is_file())
            report = json.loads(mesh.with_suffix(".route-report.json").read_text(encoding="utf-8"))
            self.assertTrue(report["validated"])
            self.assertEqual(report["route"], "manual_stl")
            self.assertGreater(report["geometry_metrics"]["triangle_count"], 0)
            groups = {(item["dimension"], item["name"]) for item in report["mesh_summary"]["physical_groups"]}
            self.assertEqual(groups, {(2, "wall"), (2, "inflow"), (2, "outflow"), (3, "fluid_domain")})
            self.assertGreater(report["mesh_summary"]["tetrahedron_elements"], 0)

    @unittest.skipUnless(
        os.environ.get("ONEFLOW_RUN_GMSH_TESTS") == "1"
        and shutil.which("gmsh")
        and os.environ.get("ONEFLOW_GEOMETRY_EXECUTABLE"),
        "C++ Gmsh integration is enabled in the dedicated geometry CI job",
    )
    def test_cpp_manual_stl_route_matches_python_and_generates_valid_gmsh_volume_mesh(self):
        from grid.stl_to_gmsh.run_variable_section_pipe_cpp_case import (
            _compare_manual_cpp_with_python, generate_python_reference, run_case,
        )

        with tempfile.TemporaryDirectory() as temp:
            mesh = run_case(
                Path(temp),
                gmsh=shutil.which("gmsh"),
                mesh_size=0.25,
                executable=Path(os.environ["ONEFLOW_GEOMETRY_EXECUTABLE"]),
                native_cpp_volume_mesh=True,
            )
            self.assertTrue(mesh.is_file())
            self.assertEqual(mesh.name, "diffuser.msh")
            report = json.loads(
                mesh.with_suffix(".route-report.json").read_text(encoding="utf-8")
            )
            self.assertTrue(report["validated"])
            cpp_manifest = json.loads(
                (Path(temp) / "input" / "diffuser_manual_cpp.geometry.json")
                .read_text(encoding="utf-8")
            )
            with tempfile.TemporaryDirectory(dir=Path(temp) / "input") as reference_dir:
                python_reference = generate_python_reference(Path(reference_dir) / "reference.stl")
            parity = _compare_manual_cpp_with_python(
                cpp_manifest, python_reference, cpp_manifest["parameters"]
            )
            self.assertTrue(parity["matched"])
            self.assertIsNone(report["python_reference_parity"])
            self.assertTrue(report["volume_mesh_report"].endswith(".volume-mesh.report.json"))
            self.assertEqual(report["route"], "manual_stl")
            groups = {
                (item["dimension"], item["name"])
                for item in report["mesh_summary"]["physical_groups"]
            }
            self.assertEqual(
                groups,
                {(2, "wall"), (2, "inflow"), (2, "outflow"), (3, "fluid_domain")},
            )
            self.assertGreater(report["mesh_summary"]["tetrahedron_elements"], 0)
            events = [
                json.loads(line)
                for line in (Path(temp) / "events" / "volume_mesh_generation.events.jsonl")
                .read_text(encoding="utf-8").splitlines()
            ]
            self.assertTrue(events)
            self.assertTrue(all(event["language"] == "cpp" for event in events))
            self.assertFalse((Path(temp) / "events" / "mesh_validation.events.jsonl").exists())

    @unittest.skipUnless(
        os.environ.get("ONEFLOW_RUN_GMSH_TESTS") == "1"
        and shutil.which("gmsh")
        and os.environ.get("ONEFLOW_GEOMETRY_EXECUTABLE"),
        "Native C++ route integration is enabled in the dedicated geometry CI job",
    )
    def test_all_four_hybrid_routes_generate_valid_gmsh_volume_meshes(self):
        from grid.stl_to_gmsh.run_variable_section_pipe_cpp_case import run_case

        executable = Path(os.environ["ONEFLOW_GEOMETRY_EXECUTABLE"])
        for route in ("occ_native", "occ_to_stl", "manual_stl", "generic_planar_cut"):
            with self.subTest(route=route), tempfile.TemporaryDirectory() as temporary:
                mesh = run_case(
                    Path(temporary), route=route, gmsh=shutil.which("gmsh"),
                    mesh_size=0.25, executable=executable,
                    native_cpp_volume_mesh=False,
                    implementation_mode="HYBRID",
                )
                self.assertTrue(mesh.is_file())
                report = json.loads(
                    mesh.with_suffix(".route-report.json").read_text(encoding="utf-8")
                )
                self.assertTrue(report["validated"])
                self.assertEqual(report["route"], route)
                groups = {
                    (item["dimension"], item["name"])
                    for item in report["mesh_summary"]["physical_groups"]
                }
                self.assertEqual(
                    groups,
                    {(2, "wall"), (2, "inflow"), (2, "outflow"), (3, "fluid_domain")},
                )
                self.assertGreater(report["mesh_summary"]["tetrahedron_elements"], 0)
                events = (Path(temporary) / "events" / "implementation_execution.log").read_text(
                    encoding="utf-8"
                )
                self.assertIn("mode=HYBRID language=CPP", events)
                self.assertIn("mode=HYBRID language=PYTHON", events)
                self.assertEqual(report["implementation_mode"], "HYBRID")
                if route == "manual_stl":
                    self.assertIsNotNone(report["python_reference_parity"])
                    self.assertTrue(report["volume_mesh_report"].endswith(".report.json"))
                elif route == "occ_to_stl":
                    self.assertEqual(
                        set(report["artifacts"]["surface_export_report"]["region_triangle_counts"]),
                        {"wall", "inflow", "outflow"},
                    )
                elif route == "generic_planar_cut":
                    self.assertTrue(report["python_reference_parity"]["blind_input_contract"])


    def test_cpp_adapters_declare_cpp_mode_and_native_core_ownership(self):
        routes = ("occ_native", "occ_to_stl", "manual_stl", "generic_planar_cut")
        catalog = json.loads((ROOT / "grid/case_catalog.json").read_text(encoding="utf-8"))
        circular_cases = [
            item for item in catalog["cases"]
            if item.get("geometry_variant") == "straight_circular_diffuser"
        ]
        self.assertEqual({item["geometry_source"] for item in circular_cases}, set(routes))
        for item in circular_cases:
            cpp = next(
                entry for entry in item["execution"]["implementations"]
                if entry["id"] == "native_cpp_geometry"
            )
            self.assertEqual(cpp["implementation_status"], "Not Implemented", item["id"])
            self.assertEqual(cpp["work_languages"], ["cpp"], item["id"])
        for route in routes:
            adapter = (
                ROOT / "grid/stl_to_gmsh/3d/variable_section_duct/straight_circular_diffuser"
                / route / "automatic_tetrahedra" / "cpp" / "run_case.py"
            ).read_text(encoding="utf-8")
            self.assertIn('implementation_mode="CPP"', adapter, route)
            if route in {"occ_to_stl", "manual_stl", "generic_planar_cut"}:
                self.assertIn("use_native_cpp_mesher=True", adapter, route)
        runner = (ROOT / "grid/stl_to_gmsh/run_variable_section_pipe_cpp_case.py").read_text(
            encoding="utf-8"
        )
        self.assertIn('"implementation_preflight", "python"', runner)
        self.assertIn('role=role', runner)
        self.assertIn('"cpp", "gmsh"', runner)
        self.assertIn('"export-named-surface-msh"', runner)
        self.assertIn('"inspect-stl"', runner)
        self.assertIn('"--inlet-length"', runner)
        self.assertIn("run_native_cpp_stl_volume_mesh", runner)
        self.assertIn('role="verification"', runner)

    @unittest.skipUnless(
        os.environ.get("ONEFLOW_RUN_GMSH_TESTS") == "1" and shutil.which("gmsh"),
        "Gmsh integration is enabled in the dedicated geometry CI job",
    )
    def test_cpp_generic_planar_cut_uses_native_plane_cut_and_volume_pipeline(self):
        from grid.stl_to_gmsh.run_variable_section_pipe_cpp_case import run_case

        executable = Path(os.environ["ONEFLOW_GEOMETRY_EXECUTABLE"])
        with tempfile.TemporaryDirectory() as temporary:
            workspace = Path(temporary)
            mesh = run_case(
                workspace,
                route="generic_planar_cut",
                gmsh=shutil.which("gmsh"),
                mesh_size=0.25,
                executable=executable,
                native_cpp_volume_mesh=True,
                implementation_mode="CPP",
            )
            self.assertTrue(mesh.is_file())
            report = json.loads(
                mesh.with_suffix(".route-report.json").read_text(encoding="utf-8")
            )
            self.assertTrue(report["validated"])
            self.assertEqual(report["implementation_mode"], "CPP")
            self.assertIsNone(report["python_reference_parity"])
            self.assertTrue(report["cut_contract_evidence"]["blind_input_contract"])
            self.assertEqual(
                report["implementation"],
                "native_cpp_geometry_cut_and_native_cpp_stl_volume_pipeline",
            )
            self.assertTrue(report["volume_mesh_report"].endswith(".volume-mesh.report.json"))
            self.assertEqual(
                {(item["dimension"], item["name"])
                 for item in report["mesh_summary"]["physical_groups"]},
                {(2, "wall"), (2, "inflow"), (2, "outflow"), (3, "fluid_domain")},
            )
            self.assertGreater(report["mesh_summary"]["tetrahedron_elements"], 0)
            log = (workspace / "events" / "implementation_execution.log").read_text(
                encoding="utf-8"
            )
            self.assertIn("mode=CPP language=PYTHON role=ORCHESTRATION", log)
            self.assertIn("mode=CPP language=CPP role=CORE", log)
            self.assertNotIn("mode=CPP language=PYTHON role=CORE", log)
            self.assertIn("stage=surface_cut status=PASS", log)
            self.assertIn("stage=surface_validation status=PASS", log)
            self.assertIn("stage=volume_mesh_generation status=PASS", log)
            manifest = json.loads(
                (workspace / "input" / "generic_planar_cut" / "region_manifest.json")
                .read_text(encoding="utf-8")
            )
            expected = build_diffuser_cut_planes(DEFAULT_PARAMETERS)
            for name, plane in expected.items():
                self.assertEqual(manifest["cutting_planes"][name]["point"], plane["point"])
                self.assertEqual(manifest["cutting_planes"][name]["normal"], plane["normal"])
                self.assertEqual(
                    manifest["cutting_planes"][name]["keep_positive"],
                    plane["keep_positive"],
                )

    @unittest.skipUnless(
        os.environ.get("ONEFLOW_RUN_GMSH_TESTS") == "1" and shutil.which("gmsh"),
        "Gmsh integration is enabled in the dedicated geometry CI job",
    )
    def test_cpp_manual_stl_uses_shared_native_volume_pipeline(self):
        from grid.stl_to_gmsh.run_variable_section_pipe_cpp_case import run_case

        executable = Path(os.environ["ONEFLOW_GEOMETRY_EXECUTABLE"])
        with tempfile.TemporaryDirectory() as temporary:
            workspace = Path(temporary)
            mesh = run_case(
                workspace,
                route="manual_stl",
                gmsh=shutil.which("gmsh"),
                mesh_size=0.25,
                executable=executable,
                native_cpp_volume_mesh=True,
                implementation_mode="CPP",
            )
            self.assertTrue(mesh.is_file())
            report = json.loads(
                mesh.with_suffix(".route-report.json").read_text(encoding="utf-8")
            )
            self.assertTrue(report["validated"])
            self.assertEqual(report["implementation_mode"], "CPP")
            self.assertEqual(
                report["implementation"],
                "native_cpp_geometry_and_native_cpp_stl_volume_pipeline",
            )
            self.assertTrue(report["volume_mesh_report"].endswith(".volume-mesh.report.json"))
            self.assertGreater(report["mesh_summary"]["tetrahedron_elements"], 0)
            log = (workspace / "events" / "implementation_execution.log").read_text(
                encoding="utf-8"
            )
            self.assertIn("mode=CPP language=PYTHON role=ORCHESTRATION", log)
            self.assertIn("mode=CPP language=CPP role=CORE", log)
            self.assertNotIn("mode=CPP language=PYTHON role=CORE", log)
            self.assertIn(
                "implementation_id=stl_to_gmsh.variable_section_diffuser.manual_stl.cpp",
                log,
            )
            self.assertIn("stage=source_stl_generation status=PASS", log)
            self.assertIn("stage=volume_mesh_generation status=PASS", log)

    @unittest.skipUnless(
        os.environ.get("ONEFLOW_RUN_GMSH_TESTS") == "1" and shutil.which("gmsh"),
        "Gmsh integration is enabled in the dedicated geometry CI job",
    )
    def test_cpp_occ_native_uses_native_geometry_and_gmsh_volume_generation(self):
        from grid.stl_to_gmsh.run_variable_section_pipe_cpp_case import run_case

        executable = Path(os.environ["ONEFLOW_GEOMETRY_EXECUTABLE"])
        with tempfile.TemporaryDirectory() as temporary:
            workspace = Path(temporary)
            mesh = run_case(
                workspace,
                route="occ_native",
                gmsh=shutil.which("gmsh"),
                mesh_size=0.25,
                executable=executable,
                implementation_mode="CPP",
            )
            self.assertTrue(mesh.is_file())
            report = json.loads(
                mesh.with_suffix(".route-report.json").read_text(encoding="utf-8")
            )
            self.assertTrue(report["validated"])
            self.assertEqual(report["implementation_mode"], "CPP")
            self.assertEqual(
                report["implementation"],
                "native_cpp_occ_geometry_and_gmsh_volume_pipeline",
            )
            self.assertGreater(report["mesh_summary"]["tetrahedron_elements"], 0)
            log = (workspace / "events" / "implementation_execution.log").read_text(
                encoding="utf-8"
            )
            self.assertIn("mode=CPP language=PYTHON role=ORCHESTRATION", log)
            self.assertIn("mode=CPP language=CPP role=CORE", log)
            self.assertIn("mode=CPP language=PYTHON role=VERIFICATION", log)
            self.assertNotIn("mode=CPP language=PYTHON role=CORE", log)
            self.assertIn("stage=occ_geometry_generation status=PASS", log)
            self.assertIn("stage=volume_mesh_generation status=PASS", log)

    @unittest.skipUnless(
        os.environ.get("ONEFLOW_RUN_GMSH_TESTS") == "1" and shutil.which("gmsh"),
        "Gmsh integration is enabled in the dedicated geometry CI job",
    )
    def test_cpp_occ_to_stl_uses_native_export_and_volume_pipeline(self):
        from grid.stl_to_gmsh.run_variable_section_pipe_cpp_case import run_case

        executable = Path(os.environ["ONEFLOW_GEOMETRY_EXECUTABLE"])
        with tempfile.TemporaryDirectory() as temporary:
            workspace = Path(temporary)
            mesh = run_case(
                workspace,
                route="occ_to_stl",
                gmsh=shutil.which("gmsh"),
                mesh_size=0.25,
                executable=executable,
                native_cpp_volume_mesh=True,
                implementation_mode="CPP",
            )
            self.assertTrue(mesh.is_file())
            report = json.loads(
                mesh.with_suffix(".route-report.json").read_text(encoding="utf-8")
            )
            self.assertTrue(report["validated"])
            self.assertEqual(report["implementation_mode"], "CPP")
            self.assertEqual(
                report["implementation"],
                "native_cpp_occ_surface_export_and_native_cpp_stl_volume_pipeline",
            )
            self.assertTrue(report["volume_mesh_report"].endswith(".volume-mesh.report.json"))
            self.assertEqual(
                {(item["dimension"], item["name"])
                 for item in report["mesh_summary"]["physical_groups"]},
                {(2, "wall"), (2, "inflow"), (2, "outflow"), (3, "fluid_domain")},
            )
            self.assertGreater(report["mesh_summary"]["tetrahedron_elements"], 0)
            log = (workspace / "events" / "implementation_execution.log").read_text(
                encoding="utf-8"
            )
            self.assertIn("mode=CPP language=PYTHON role=ORCHESTRATION", log)
            self.assertIn("mode=CPP language=CPP role=CORE", log)
            self.assertNotIn("mode=CPP language=PYTHON role=CORE", log)
            self.assertIn("stage=surface_mesh_generation status=PASS", log)
            self.assertIn("stage=surface_stl_export status=PASS", log)
            self.assertIn("stage=volume_mesh_generation status=PASS", log)

    def test_generic_planar_cut_adapter_defines_ordered_transverse_planes(self):
        planes = build_diffuser_cut_planes(DEFAULT_PARAMETERS)
        self.assertEqual(planes["inlet"]["normal"], [1.0, 0.0, 0.0])
        self.assertEqual(planes["outlet"]["normal"], [1.0, 0.0, 0.0])
        self.assertTrue(planes["inlet"]["keep_positive"])
        self.assertFalse(planes["outlet"]["keep_positive"])
        self.assertLess(planes["inlet"]["point"][0], planes["outlet"]["point"][0])

    def test_generic_planar_cut_adapter_rejects_invalid_divisions(self):
        with self.assertRaisesRegex(ValueError, "inlet_divisions"):
            build_diffuser_cut_planes({**DEFAULT_PARAMETERS, "inlet_divisions": 0})

    @unittest.skipUnless(
        os.environ.get("ONEFLOW_RUN_GMSH_TESTS") == "1" and shutil.which("gmsh"),
        "Gmsh integration is enabled in the dedicated geometry CI job",
    )
    def test_generic_planar_cut_route_generates_valid_gmsh_volume_mesh(self):
        route_dir = (
            ROOT / "grid/stl_to_gmsh/3d/variable_section_duct/"
            "straight_circular_diffuser/generic_planar_cut/automatic_tetrahedra"
        )
        sys.path.insert(0, str(route_dir))
        run_case = load_diffuser_route_runner("generic_planar_cut", route_dir)

        with tempfile.TemporaryDirectory() as temp:
            mesh = run_case(Path(temp), shutil.which("gmsh"), mesh_size=0.25)
            self.assertTrue(mesh.is_file())
            report = json.loads(mesh.with_suffix(".route-report.json").read_text(encoding="utf-8"))
            self.assertTrue(report["validated"])
            self.assertEqual(report["route"], "generic_planar_cut")
            self.assertGreater(report["cut_counts"]["side_triangle_count"], 0)
            groups = {(item["dimension"], item["name"]) for item in report["mesh_summary"]["physical_groups"]}
            self.assertEqual(groups, {(2, "wall"), (2, "inflow"), (2, "outflow"), (3, "fluid_domain")})
            self.assertGreater(report["mesh_summary"]["tetrahedron_elements"], 0)


if __name__ == "__main__":
    unittest.main()
