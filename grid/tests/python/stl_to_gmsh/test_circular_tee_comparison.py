"""Tests for the canonical unequal-radius circular T-junction comparison geometry."""
from __future__ import annotations

import importlib.util
import json
import os
import shutil
import tempfile
import unittest
import sys
from contextlib import contextmanager
sys.dont_write_bytecode = True
from pathlib import Path

ROOT = Path(__file__).resolve().parents[4]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
GEOMETRY = ROOT / "grid/stl_to_gmsh/3d/pipe_tee/circular_duct/geometry/python"
OCC_PATH = GEOMETRY / "circular_tee_occ.py"


def load_module(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    assert spec and spec.loader
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@contextmanager
def _test_output_directory(name: str):
    """Keep expensive Gmsh experiment evidence when CI provides an artifact root."""
    artifact_root = os.environ.get("ONEFLOW_GMSH_DIAGNOSTICS_DIR")
    if artifact_root:
        output = Path(artifact_root) / name
        if output.exists():
            shutil.rmtree(output)
        output.mkdir(parents=True, exist_ok=True)
        yield output
        return
    with tempfile.TemporaryDirectory() as temporary:
        yield Path(temporary)


class CircularTeeComparisonGeometryTest(unittest.TestCase):
    def test_occ_surface_export_delegates_regions_to_shared_t_junction_exporter(self):
        from unittest.mock import patch

        module = load_module("oneflow_circular_tee_occ_shared_export", OCC_PATH)
        nodes = {
            1: (0.0, 0.0, 0.0), 2: (1.0, 0.0, 0.0), 3: (0.0, 1.0, 0.0),
            4: (0.0, 0.0, 1.0), 5: (1.0, 0.0, 1.0), 6: (0.0, 1.0, 1.0),
            7: (0.0, 0.0, 2.0), 8: (1.0, 0.0, 2.0), 9: (0.0, 1.0, 2.0),
            10: (0.0, 0.0, 3.0), 11: (1.0, 0.0, 3.0), 12: (0.0, 1.0, 3.0),
        }
        groups = {
            "wall": [(1, 2, 3)],
            "main_left": [(4, 5, 6)],
            "main_right": [(7, 8, 9)],
            "branch": [(10, 11, 12)],
        }
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            msh = root / "surface.msh"
            msh.write_text("synthetic MSH2 fixture", encoding="ascii")
            output = root / "circular_tee.stl"
            with (
                patch.object(module, "_parse_msh2", return_value=(nodes, groups)),
                patch.object(module, "_orient_surface_groups", side_effect=lambda _nodes, faces: faces),
                patch.object(
                    module, "export_request",
                    wraps=module.export_request,
                ) as contract_adapter,
            ):
                exported = module.export_surface(
                    msh, output, "main_left_branch_inlets", refinement_levels=0,
                )

            self.assertTrue(output.is_file())
            self.assertTrue(exported["region_manifest"].is_file())
            self.assertTrue(exported["geometry_manifest"].is_file())
            self.assertEqual(
                set(contract_adapter.call_args.args[0]["port_faces"]),
                {"main_left", "main_right", "branch"},
            )
            self.assertEqual(
                contract_adapter.call_args.args[0]["operating_mode"], "main_left_branch_inlets"
            )
            self.assertEqual(
                contract_adapter.call_args.args[0]["schema"],
                "oneflow.tjunction-surface-export-request",
            )
            geometry = json.loads(
                exported["geometry_manifest"].read_text(encoding="utf-8")
            )
            self.assertEqual(geometry["surface"]["triangle_count"], 4)
            self.assertEqual(
                geometry["surface"]["region_triangle_counts"],
                {"wall": 1, "inflow": 2, "outflow": 1},
            )
            manifest = json.loads(
                exported["region_manifest"].read_text(encoding="utf-8")
            )
            self.assertEqual(
                set(manifest["subregions"]),
                {"main_left_inflow", "main_right_outflow", "branch_inflow"},
            )
        self.assertFalse(hasattr(module, "_write_stl"))
        self.assertFalse(hasattr(module, "_sha"))

    def test_canonical_geometry_uses_reference_dimensions_and_meshing_settings(self):
        module = load_module("oneflow_circular_tee_occ", OCC_PATH)
        geo = module.geo_text(3.0, "main_left_branch_inlets", preserve_ports=False)
        self.assertIn("Cylinder(1) = {-30, 0, 0, 60, 0, 0, 10};", geo)
        self.assertIn("Cylinder(2) = {0, 0, 0, 0, 0, 40, 8};", geo)
        self.assertIn('Physical Surface("main_left_inflow"', geo)
        self.assertIn('Physical Surface("branch_inflow"', geo)
        self.assertIn('Physical Surface("main_right_outflow"', geo)
        self.assertNotIn("Box(", geo)
        generic_geo = module.geo_text(
            0.25, "main_left_branch_inlets", preserve_ports=True,
            terminal_extension=0.0, mesh_size_from_curvature=False,
        )
        self.assertIn("Cylinder(1) = {-30, 0, 0, 60, 0, 0, 10};", generic_geo)
        self.assertIn("Cylinder(2) = {0, 0, 0, 0, 0, 40, 8};", generic_geo)
        self.assertIn("Mesh.MshFileVersion = 4.1;", geo)
        self.assertIn("Mesh.MshFileVersion = 4.1;", generic_geo)
        self.assertIn("Mesh.MeshSizeFromCurvature = 0;", generic_geo)
        self.assertIn("Mesh.MeshSizeMin = 1.5;", geo)
        self.assertIn("Mesh.MeshSizeMax = 3;", geo)
        self.assertIn("Mesh.MeshSizeMin = 0.125;", generic_geo)
        self.assertIn("Mesh.MeshSizeMax = 0.25;", generic_geo)
        self.assertIn("Mesh.Algorithm = 6;", geo)
        self.assertIn("Mesh.Algorithm3D = 10;", geo)

    def test_native_cpp_route_is_a_thin_launcher_for_native_cli(self):
        automatic = ROOT / "grid/stl_to_gmsh/3d/pipe_tee/circular_duct/automatic_tetrahedra"
        runner_path = automatic / "run_native_cpp_route.py"
        runner = load_module("oneflow_circular_tee_native_cpp_launcher", runner_path)
        source = runner_path.read_text(encoding="utf-8")
        self.assertIn('"circular-tee-occ-stl-volume-case"', source)
        self.assertIn('"circular-tee-generic-planar-cut-volume"', source)
        self.assertNotIn("from circular_tee_occ import", source)
        self.assertNotIn("generate_volume_mesh", source)
        self.assertNotIn("route_validation", source)
        for route in runner.ROUTES:
            cpp_wrapper = (automatic / route / "cpp" / "run_case.py").read_text(encoding="utf-8")
            hybrid_wrapper = (automatic / route / "hybrid" / "run_case.py").read_text(encoding="utf-8")
            self.assertIn("from run_native_cpp_route import", cpp_wrapper)
            self.assertIn("from run_cpp_route import", hybrid_wrapper)
        occ_command = runner.build_command(
            "occ_to_stl", Path("OneFLOW_Geometry_CLI"), Path("case"), "gmsh", 3.0,
            "main_left_branch_inlets",
        )
        self.assertEqual(occ_command[1], "circular-tee-occ-stl-volume-case")
        generic_command = runner.build_command(
            "generic_planar_cut", Path("OneFLOW_Geometry_CLI"), Path("case"), "gmsh", 3.0,
            "main_left_branch_inlets",
        )
        self.assertEqual(generic_command[1], "circular-tee-generic-planar-cut-volume")
        self.assertIn("--cut-inset-diameter-factor", generic_command)

    def test_hybrid_cut_executes_python_reference_and_checks_cpp_parity(self):
        automatic = (
            ROOT / "grid/stl_to_gmsh/3d/pipe_tee/circular_duct/"
            "automatic_tetrahedra"
        )
        runner_path = automatic / "run_cpp_route.py"
        runner = load_module("oneflow_circular_tee_hybrid_parity_runner", runner_path)
        source = runner_path.read_text(encoding="utf-8")
        self.assertIn("_run_python_cut_reference(", source)
        self.assertIn("_compare_python_cpp_cut_results(", source)
        self.assertIn("python_surface_cut_reference.events.jsonl", source)
        self.assertIn('"python_cpp_cut_parity": cut_parity', source)

        with tempfile.TemporaryDirectory() as temporary:
            output = Path(temporary)
            (output / "port.stl").write_text(
                "solid port\\n"
                "facet normal 0 0 1\\nouter loop\\n"
                "vertex 0 0 0\\nvertex 1 0 0\\nvertex 0 1 0\\n"
                "endloop\\nendfacet\\nendsolid port\\n",
                encoding="ascii",
            )
            reference = {
                "signed_volume": 1.0,
                "planes": {
                    "port": {
                        "loop_vertex_count": 3,
                        "cap_triangle_count": 1,
                        "cap_reused": False,
                        "cap_area": 0.5,
                    }
                },
            }
            report = {
                "closed_surface_is_closed": True,
                "closed_surface_signed_volume": 1.0,
                "topology": {"euler_characteristic": 2},
            }
            manifest = {
                "cutting_planes": {
                    "port": {
                        "boundary_loop_vertex_count": 3,
                        "cap_reused_from_source": False,
                        "cap_file": "port.stl",
                        "cap_triangle_count": 1,
                    }
                }
            }
            parity = runner._compare_python_cpp_cut_results(
                reference, report, manifest, output,
            )
            self.assertTrue(parity["passed"])
            self.assertAlmostEqual(parity["planes"]["port"]["cpp_cap_area"], 0.5)

            manifest["cutting_planes"]["port"]["cap_reused_from_source"] = True
            with self.assertRaisesRegex(RuntimeError, "source-cap reuse"):
                runner._compare_python_cpp_cut_results(
                    reference, report, manifest, output,
                )

    def test_oecd_native_cpp_routes_declare_complete_stage_evidence(self):
        dispatcher = (
            ROOT / "tools/geometry_cli/OneFLOW_Geometry_CLI.cpp"
        ).read_text(encoding="utf-8")
        # All four route choices share one native C++ orchestrator. The route
        # differences are stage composition, not separate case implementations.
        self.assertIn("int run_oecd_nea_vattenfall_case(", dispatcher)
        for stage in (
            "source_geometry_producer",
            "native_volume_mesh",
            "surface_cut",
            "cut_surface_export",
            "surface_validation",
            "stl_shell_inspection",
            "volume_mesh_generation",
        ):
            self.assertIn(stage, dispatcher)
        # The orchestrator names the route predicates explicitly and uses
        # one final allow-list guard for the OCC-to-STL route. Keep this test
        # tied to that semantic dispatch contract rather than requiring every
        # route to have a separate equality expression.
        self.assertIn('const bool occNative = route == "occ_native";', dispatcher)
        self.assertIn('const bool genericPlanarCut = route == "generic_planar_cut";', dispatcher)
        self.assertIn('const bool manualStlAlias = route == "manual_stl";', dispatcher)
        self.assertIn('route != "occ_to_stl"', dispatcher)
        self.assertIn('eventsDirectory / (sourceStageId + ".events.jsonl")', dispatcher)
        self.assertIn('eventsDirectory / (volumeStageId + ".events.jsonl")', dispatcher)
        self.assertIn('eventsDirectory / "surface_validation.events.jsonl"', dispatcher)
        self.assertIn('eventsDirectory / "surface_cut.events.jsonl"', dispatcher)
        self.assertIn('eventsDirectory / "cut_surface_export.events.jsonl"', dispatcher)
        self.assertIn('eventsDirectory / "stl_shell_inspection.events.jsonl"', dispatcher)
        # One shared lifecycle helper refreshes only direct event files for
        # both route families while preserving nested stage/component evidence.
        self.assertIn("void refresh_route_event_directory(", dispatcher)
        self.assertEqual(dispatcher.count("refresh_route_event_directory(eventsDirectory);"), 2)
        self.assertNotIn("fs::remove_all(eventsDirectory)", dispatcher)
        self.assertIn("if (!entry.is_regular_file()) continue;", dispatcher)
        self.assertIn('filename == "implementation_execution.log"', dispatcher)

    def test_native_cpp_stl_routes_use_shared_exporter_and_blind_native_cutter(self):
        automatic = ROOT / "grid/stl_to_gmsh/3d/pipe_tee/circular_duct/automatic_tetrahedra"
        runner = load_module("oneflow_circular_tee_cpp_route_runner", automatic / "run_cpp_route.py")
        cpp_source = (
            ROOT / "tools/geometry_cli/CircularTeeGeometryCLI.cpp"
        ).read_text(encoding="utf-8")
        dispatcher = (
            ROOT / "tools/geometry_cli/OneFLOW_Geometry_CLI.cpp"
        ).read_text(encoding="utf-8")
        self.assertIn("RunCircularTeeOccSurfaceCommand", cpp_source)
        self.assertIn('"-2", "-format", "msh4"', cpp_source)
        self.assertIn("Mesh.MshFileVersion = 4.1;", cpp_source)
        self.assertIn('"circular-tee-occ-surface"', dispatcher)
        # Plane geometry and physical-region mapping are now independent.
        # Verify the native adapter supplies explicit assignments instead of
        # encoding case-specific region semantics in the wall STL header.
        self.assertIn("SetStlCutRegionAssignments(cutRequest, {", dispatcher)
        self.assertIn('{"main_left", "main_left_inflow", "inflow"}', dispatcher)
        self.assertIn('{"branch", "branch_inflow", "inflow"}', dispatcher)
        self.assertIn('{"main_right", "main_right_outflow", "outflow"}', dispatcher)
        self.assertIn("oneflow.tjunction-surface-export-request", dispatcher)
        self.assertIn('native_cpp_generic_multi_plane_stl_surface_cut', dispatcher)
        cpp_runner_source = (automatic / "run_cpp_route.py").read_text(encoding="utf-8")
        self.assertIn("from circular_tee_occ import OPERATING_MODES, export_surface", cpp_runner_source)
        # The Python provider builds the language-neutral request; the native
        # C++ CLI performs the serialization for this route.
        occ_source = OCC_PATH.read_text(encoding="utf-8")
        self.assertIn(
            "from grid.stl_to_gmsh.pipe_tee_surface_export_contract import",
            occ_source,
        )
        self.assertIn("exporter=lambda request: _export_request_cpp(", cpp_runner_source)
        self.assertIn('"export-tjunction"', cpp_runner_source)
        self.assertNotIn("export_request(request)", cpp_runner_source)
        self.assertIn('str(executable), "cut-three"', (automatic / "run_cpp_route.py").read_text(encoding="utf-8"))
        self.assertEqual(runner.GENERIC_SOURCE_TERMINAL_EXTENSION, 0.0)
        self.assertEqual(runner.DEFAULT_MESH_SIZE, 3.0)

        for route in runner.ROUTES:
            wrapper = automatic / route / "cpp" / "run_case.py"
            self.assertTrue(wrapper.is_file(), route)
        with tempfile.TemporaryDirectory() as temporary:
            output = Path(temporary) / "cut-output"
            events_file = Path(temporary) / "surface_cut.events.jsonl"
            command = runner._native_cut_command(
                Path("OneFLOW_Geometry_CLI"), Path("source.stl"), output,
                "main_left_branch_inlets", events_file,
            )
            self.assertIn("--units", command)
            self.assertIn("--request", command)
            self.assertIn("--events", command)
            self.assertEqual(command[command.index("--events") + 1], str(events_file))
            self.assertNotIn("--export-request", command)
            self.assertEqual(command[command.index("--units") + 1], "mm")
            self.assertNotIn("--main-left-point", command)
            self.assertIn("native_cpp_plane_set_cut_and_export", cpp_runner_source)
            self.assertIn('cut_directory / "closed_surface.stl"', cpp_runner_source)
            self.assertNotIn('str(geometry_cli), "export-tjunction"', cpp_runner_source)
            request_path = Path(command[command.index("--request") + 1])
            request = json.loads(request_path.read_text(encoding="utf-8"))
            self.assertEqual(request["schema"], "oneflow.generic-multi-plane-cut-request")
            self.assertNotIn("region_assignments", request)
            self.assertEqual(
                {plane["name"]: (
                    plane["boundary"]["subregion_name"],
                    plane["boundary"]["parent_region"],
                ) for plane in request["planes"]},
                {
                    "main_left": ("main_left_inflow", "inflow"),
                    "main_right": ("main_right_outflow", "outflow"),
                    "branch": ("branch_inflow", "inflow"),
                },
            )
            self.assertEqual(
                {plane["name"]: plane["point"] for plane in request["planes"]},
                {
                    "main_left": [-30.0, 0.0, 0.0],
                    "main_right": [30.0, 0.0, 0.0],
                    "branch": [0.0, 0.0, 40.0],
                },
            )

    def test_manual_stl_coarse_wall_is_open_and_ready_for_gmsh_reparametrization(self):
        generator = load_module(
            "oneflow_circular_tee_manual_generator",
            GEOMETRY / "generate_circular_tee_manual.py",
        )
        from grid.stl_to_gmsh.remesh_sparse_surface import audit_stl_surface_topology

        with tempfile.TemporaryDirectory() as temporary:
            generated = generator.generate_surface(
                Path(temporary), 1.5, "main_left_branch_inlets",
                validate_closed_shell=False,
            )
            wall_stl = generated["stl"].with_name("circular_tee_manual.wall.stl")
            topology = audit_stl_surface_topology(wall_stl)
            self.assertEqual(topology["face_component_count"], 1, topology)
            self.assertEqual(topology["boundary_component_count"], 3, topology)
            self.assertTrue(topology["boundary_is_closed_loops"], topology)
            self.assertEqual(topology["nonmanifold_edge_count"], 0, topology)
            self.assertEqual(topology["duplicate_triangle_count"], 0, topology)
            self.assertLessEqual(
                generated["discretization"]["actual_max_edge_length"],
                1.5 * 1.05,
                generated["discretization"]["longest_edges"],
            )
            self.assertEqual(generated["discretization"]["cap_radial_segments"], 0)
            self.assertIsNone(generated["discretization"]["cap_maximum_radial_step"])
            self.assertEqual(
                {
                    name for name, count in generated["surface"]["region_triangle_counts"].items()
                    if count > 0
                },
                {"wall"},
            )
            geometry = json.loads(
                generated["geometry_manifest"].read_text(encoding="utf-8")
            )
            self.assertEqual(
                geometry["generator"]["closed_shell_validation"],
                "deferred_until_wall_remesh_and_cap_assembly",
            )

    def test_oecd_vattenfall_wall_study_reuses_analytic_generator_without_end_caps(self):
        generator = load_module(
            "oneflow_oecd_vattenfall_analytic_wall_generator",
            GEOMETRY / "generate_circular_tee_manual.py",
        )
        generator.MAIN_RADIUS = 70.0
        generator.BRANCH_RADIUS = 50.0
        generator.MAIN_HALF_LENGTH = 1220.0
        generator.BRANCH_LENGTH = 693.0

        from grid.stl_to_gmsh.remesh_sparse_surface import audit_stl_surface_topology
        from grid.stl_import.reader import read_stl

        with tempfile.TemporaryDirectory() as temporary:
            generated = generator.generate_surface(
                Path(temporary), 10.0, "main_left_branch_inlets",
                validate_closed_shell=False,
            )
            wall_stl = generated["stl"].with_name("circular_tee_manual.wall.stl")
            topology = audit_stl_surface_topology(wall_stl)
            self.assertEqual(topology["face_component_count"], 1, topology)
            self.assertEqual(topology["boundary_component_count"], 3, topology)
            self.assertTrue(topology["boundary_is_closed_loops"], topology)
            self.assertEqual(topology["nonmanifold_edge_count"], 0, topology)
            self.assertEqual(topology["duplicate_triangle_count"], 0, topology)
            self.assertLessEqual(
                generated["discretization"]["actual_max_edge_length"], 10.0 * 1.05
            )
            self.assertEqual(generated["discretization"]["cap_radial_segments"], 0)
            self.assertIsNone(generated["discretization"]["cap_maximum_radial_step"])
            self.assertEqual(
                {
                    name for name, count in generated["surface"]["region_triangle_counts"].items()
                    if count > 0
                },
                {"wall"},
            )
            self.assertEqual(
                generated["surface"]["triangle_count"],
                generated["surface"]["region_triangle_counts"]["wall"],
            )
            exported_topology = audit_stl_surface_topology(generated["stl"])
            self.assertEqual(exported_topology["boundary_component_count"], 3)
            region_manifest = json.loads(
                generated["region_manifest"].read_text(encoding="utf-8")
            )
            self.assertEqual(region_manifest["surface_kind"], "open_wall_only")
            self.assertNotIn("closed_surface_sha256", region_manifest)

            triangles = read_stl(generated["stl"])
            self.assertTrue(triangles)
            tolerance = 1.0e-5
            for triangle in triangles:
                self.assertFalse(
                    all(abs(point[0] + 1220.0) <= tolerance for point in triangle),
                    "main inlet end cap leaked into wall-only STL",
                )
                self.assertFalse(
                    all(abs(point[0] - 1220.0) <= tolerance for point in triangle),
                    "main outlet end cap leaked into wall-only STL",
                )
                self.assertFalse(
                    all(abs(point[2] - 693.0) <= tolerance for point in triangle),
                    "branch end cap leaked into wall-only STL",
                )

    def test_oecd_length_overrides_change_only_the_selected_axial_dimension(self):
        comparison = load_module(
            "oneflow_circular_tee_comparison_length_override",
            ROOT / "grid/stl_to_gmsh/3d/pipe_tee/circular_duct/parametrization/compare_cylinder_intersection.py",
        )
        generator = load_module(
            "oneflow_oecd_vattenfall_length_override_generator",
            GEOMETRY / "generate_circular_tee_manual.py",
        )
        generator.MAIN_RADIUS = 70.0
        generator.BRANCH_RADIUS = 50.0
        generator.MAIN_HALF_LENGTH = 210.0
        generator.BRANCH_LENGTH = 250.0
        parameters = {
            "main_radius": 70.0,
            "branch_radius": 50.0,
            "main_half_length": 210.0,
            "branch_length": 250.0,
            "radius_ratio": 50.0 / 70.0,
        }
        comparison._apply_length_overrides(
            generator, parameters, main_half_length=420.0
        )
        self.assertEqual(generator.MAIN_HALF_LENGTH, 420.0)
        self.assertEqual(generator.BRANCH_LENGTH, 250.0)
        self.assertEqual(generator.MAIN_RADIUS, 70.0)
        self.assertEqual(generator.BRANCH_RADIUS, 50.0)
        self.assertEqual(parameters["main_half_length"], 420.0)
        self.assertEqual(parameters["branch_length"], 250.0)
        with self.assertRaisesRegex(ValueError, "branch_length"):
            comparison._apply_length_overrides(
                generator, parameters, branch_length=0.0
            )

    def test_oecd_vattenfall_geometry_variant_uses_engineering_dimensions(self):
        comparison = load_module(
            "oneflow_circular_tee_comparison_for_oecd_variant",
            ROOT / "grid/stl_to_gmsh/3d/pipe_tee/circular_duct/parametrization/compare_cylinder_intersection.py",
        )
        self.assertIn(
            "oecd_nea_vattenfall_70_50",
            comparison.GEOMETRY_VARIANT_CHOICES,
        )
        self.assertEqual(
            comparison.ENGINEERING_GEOMETRY_VARIANTS["oecd_nea_vattenfall_70_50"],
            {
                "main_radius": 70.0,
                "branch_radius": 50.0,
                "main_half_length": 1220.0,
                "branch_length": 693.0,
            },
        )

    @unittest.skipUnless(
        os.environ.get("ONEFLOW_RUN_GMSH_TESTS") == "1" and shutil.which("gmsh"),
        "The complete circular Manual STL remeshing/volume route runs in the Gmsh CI job",
    )
    def test_manual_stl_route_reparametrizes_wall_before_closed_shell_audit(self):
        original_path = sys.path[:]
        try:
            automatic = ROOT / "grid/stl_to_gmsh/3d/pipe_tee/circular_duct/automatic_tetrahedra"
            sys.path[:0] = [str(GEOMETRY), str(automatic)]
            from run_routes import run_route
            gmsh = shutil.which("gmsh")
            with _test_output_directory("circular-tee-manual-stl-route") as root:
                mesh = run_route(
                    "manual_stl", root / "manual_stl", gmsh, 3.0,
                    "main_left_branch_inlets",
                )
                self.assertTrue(mesh.is_file())
                report = json.loads(
                    mesh.with_name("circular_tee.route-report.json").read_text(
                        encoding="utf-8"
                    )
                )
                self.assertTrue(report["validated"], report)
                self.assertEqual(report["route"], "manual_stl")
                self.assertEqual(report["geometry_source"], "occ_to_stl")
                self.assertEqual(
                    report["geometry_input_policy"], "temporary_occ_to_stl_alias"
                )
                self.assertEqual(
                    report["surface_remeshing"]["method"],
                    "Temporary Manual STL alias: OCC surface discretization/export + "
                    "shared region-aware STL remesher",
                )
                self.assertEqual(
                    report["surface_remeshing"]["region_surface_topology"],
                    "reparametrize",
                )
                self.assertIsNone(
                    report["surface_remeshing"]["wall_remeshing_strategy"]
                )
                self.assertGreater(
                    report["mesh_summary"]["tetrahedron_elements"], 0
                )
                self.assertTrue(Path(report["surface_export"]["stl"]).is_file())
                self.assertEqual(Path(report["surface_export"]["stl"]).name, "circular_tee_manual.stl")
        finally:
            sys.path[:] = original_path

    def test_manual_stl_route_uses_canonical_geometry_and_remeshing_contract(self):
        benchmark = json.loads(
            (ROOT / "grid/stl_to_gmsh/3d/pipe_tee/circular_duct/automatic_tetrahedra/benchmark.json")
            .read_text(encoding="utf-8")
        )
        self.assertEqual(
            benchmark["status"]["manual_stl"], "temporary_occ_to_stl_alias"
        )
        self.assertEqual(benchmark["meshing"]["manual_stl_surface_mesh_size"], 3)
        self.assertIn(
            "independent analytic Manual STL generator is deferred",
            benchmark["meshing"]["scope"],
        )
        self.assertIn(
            "does not apply to other T-junction geometries",
            benchmark["meshing"]["scope"],
        )

    def test_generic_planar_cut_route_is_implemented_with_exact_terminal_planes(self):
        benchmark = json.loads(
            (ROOT / "grid/stl_to_gmsh/3d/pipe_tee/circular_duct/automatic_tetrahedra/benchmark.json")
            .read_text(encoding="utf-8")
        )
        self.assertEqual(benchmark["status"]["generic_planar_cut"], "implemented")
        self.assertEqual(benchmark["meshing"]["generic_planar_cut_source_terminal_extension"], 0)

    def test_occ_native_and_occ_to_stl_routes_generate_valid_volume_meshes(self):
        original_path = sys.path[:]
        try:
            automatic = ROOT / "grid/stl_to_gmsh/3d/pipe_tee/circular_duct/automatic_tetrahedra"
            sys.path[:0] = [str(GEOMETRY), str(automatic)]
            from run_routes import run_route
            gmsh = shutil.which("gmsh")
            if os.environ.get("ONEFLOW_RUN_GMSH_TESTS") != "1" or not gmsh:
                self.skipTest("Circular T-junction OCC routes run in the dedicated geometry CI job")
            routes = ("occ_native", "occ_to_stl")
            with _test_output_directory("circular-tee-occ-routes") as root:
                for route in routes:
                    with self.subTest(route=route):
                        mesh = run_route(
                            route, root / route, gmsh, 3.0,
                            "main_left_branch_inlets",
                        )
                        self.assertTrue(mesh.is_file(), route)
                        report_path = mesh.with_name("circular_tee.route-report.json")
                        report = json.loads(report_path.read_text(encoding="utf-8"))
                        self.assertTrue(report["validated"], route)
                        self.assertEqual(report["route"], route)
                        self.assertEqual(report["geometry_variant"], "circular_duct")
                        geo_text = Path(report["geometry_file"]).read_text(encoding="ascii")
                        self.assertIn("Cylinder(1) = {-30, 0, 0, 60, 0, 0, 10};", geo_text)
                        self.assertIn("Cylinder(2) = {0, 0, 0, 0, 0, 40, 8};", geo_text)
                        self.assertIn("Mesh.MeshSizeMin = 1.5;", geo_text)
                        self.assertIn("Mesh.MeshSizeMax = 3;", geo_text)
                        self.assertEqual(report["operating_mode"], "main_left_branch_inlets")
                        summary = report["mesh_summary"]
                        self.assertGreater(summary["tetrahedron_elements"], 0, route)
                        self.assertGreater(summary["triangle_elements"], 0, route)
                        actual = {
                            (item["dimension"], item["name"])
                            for item in summary["physical_groups"]
                        }
                        if route == "occ_native":
                            self.assertEqual(
                                actual,
                                {
                                    (2, "wall"), (2, "main_left_inflow"),
                                    (2, "branch_inflow"), (2, "main_right_outflow"),
                                    (3, "fluid_domain"),
                                },
                            )
                            self.assertEqual(
                                report["surface_remeshing"]["region_surface_topology"], "native"
                            )
                            self.assertIsNone(report["surface_file"])
                        else:
                            self.assertEqual(
                                actual,
                                {
                                    (2, "wall"), (2, "inflow"),
                                    (2, "outflow"), (3, "fluid_domain"),
                                },
                            )
                            self.assertEqual(
                                report["surface_remeshing"]["region_surface_topology"],
                                "reparametrize",
                            )
                            exported = report["surface_export"]
                            self.assertTrue(Path(exported["stl"]).is_file())
                            self.assertTrue(Path(exported["geometry_manifest"]).is_file())
                            self.assertTrue(Path(exported["region_manifest"]).is_file())
                            volume_report = json.loads(
                                Path(report["volume_mesh_report"]).read_text(encoding="utf-8")
                            )
                            self.assertTrue(volume_report["validated"])
                            geometry_manifest = json.loads(
                                Path(exported["geometry_manifest"]).read_text(encoding="utf-8")
                            )
                            self.assertEqual(geometry_manifest["parameters"]["main_radius"], 10.0)
                            self.assertEqual(geometry_manifest["parameters"]["branch_radius"], 8.0)
                            self.assertEqual(geometry_manifest["parameters"]["main_axis"], "+X")
                            self.assertEqual(geometry_manifest["parameters"]["branch_axis"], "+Z")
        finally:
            sys.path[:] = original_path


    def test_occ_native_python_and_cpp_defaults_match_reference_mesh_size(self):
        original_path = sys.path[:]
        try:
            automatic = ROOT / "grid/stl_to_gmsh/3d/pipe_tee/circular_duct/automatic_tetrahedra"
            native = automatic / "occ_native"
            sys.path[:0] = [str(GEOMETRY), str(automatic), str(native)]
            from run_routes import DEFAULT_MESH_SIZE
            from run_case import run_case as python_run_case
            from run_cpp_case import DEFAULT_MESH_SIZE as cpp_default

            self.assertEqual(DEFAULT_MESH_SIZE, 3.0)
            self.assertEqual(python_run_case.__defaults__[0], DEFAULT_MESH_SIZE)
            self.assertEqual(cpp_default, DEFAULT_MESH_SIZE)
            cpp_source = (
                ROOT / "tools/geometry_cli/CircularTeeGeometryCLI.cpp"
            ).read_text(encoding="utf-8")
            self.assertIn(
                '? std::stod(args.at("--mesh-size")) : 3.0;',
                cpp_source,
            )
        finally:
            sys.path[:] = original_path

    def test_route_contract_uses_reference_mesh_size_and_declares_all_four_routes(self):
        benchmark = json.loads(
            (ROOT / "grid/stl_to_gmsh/3d/pipe_tee/circular_duct/automatic_tetrahedra/benchmark.json")
            .read_text(encoding="utf-8")
        )
        self.assertEqual(benchmark["meshing"]["initial_volume_mesh_size"], 3.0)
        self.assertEqual(benchmark["meshing"]["minimum_mesh_size"], 1.5)
        self.assertEqual(benchmark["meshing"]["maximum_mesh_size"], 3.0)
        self.assertEqual(benchmark["status"]["occ_native"], "implemented")
        self.assertEqual(benchmark["status"]["occ_to_stl"], "implemented")
        self.assertEqual(
            benchmark["status"]["manual_stl"], "temporary_occ_to_stl_alias"
        )
        self.assertEqual(benchmark["status"]["generic_planar_cut"], "implemented")
        self.assertEqual(benchmark["meshing"]["generic_planar_cut_source_terminal_extension"], 0)
        self.assertEqual(
            benchmark["meshing"]["generic_planar_cut_plane_locations"],
            {"main_left_x": -30, "main_right_x": 30, "branch_z": 40},
        )
        self.assertEqual(benchmark["geometry"]["main_duct"]["length"], 60)
        self.assertEqual(benchmark["geometry"]["main_duct"]["radius"], 10)
        self.assertEqual(
            benchmark["geometry"]["branch_duct"]["length_from_main_axis"], 40
        )
        self.assertEqual(benchmark["geometry"]["branch_duct"]["radius"], 8)


    def test_circular_tee_route_runners_emit_language_accurate_core_events(self):
        automatic = ROOT / "grid/stl_to_gmsh/3d/pipe_tee/circular_duct/automatic_tetrahedra"
        hybrid = (automatic / "run_cpp_route.py").read_text(encoding="utf-8")
        native_cpp = (automatic / "run_native_cpp_route.py").read_text(encoding="utf-8")
        self.assertIn('"source_surface_export"', hybrid)
        self.assertIn('events_directory / f"{stage_id}.events.jsonl"', hybrid)
        for stage in (
            "source_geometry_generation", "surface_cut", "cut_surface_export",
            "volume_mesh_generation", "mesh_validation",
        ):
            self.assertIn(f'events_directory / "{stage}.events.jsonl"', hybrid)
        self.assertIn('language="cpp"', hybrid)
        self.assertIn('language="python"', hybrid)
        self.assertIn('events_directory / "native_cpp_route_execution.events.jsonl"', native_cpp)
        self.assertIn('language="cpp"', native_cpp)

if __name__ == "__main__":
    unittest.main()
