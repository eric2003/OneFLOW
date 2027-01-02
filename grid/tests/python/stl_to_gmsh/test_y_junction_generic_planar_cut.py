"""Contract tests for Crawford Y-junction generic three-plane STL cutting."""

from __future__ import annotations

import importlib.util
import json
import math
import os
from pathlib import Path
import sys
import tempfile
import unittest

sys.dont_write_bytecode = True

ROOT = Path(__file__).resolve().parents[4]
RUNNER = (
    ROOT
    / "grid/stl_to_gmsh/3d/pipe_y_junction/crawford_2005/automatic_tetrahedra"
    / "generic_planar_cut/python/run_case.py"
)
SPEC = importlib.util.spec_from_file_location("y_junction_generic_planar_cut", RUNNER)
if SPEC is None or SPEC.loader is None:
    raise RuntimeError(f"Cannot load Y-junction Generic Planar Cut runner: {RUNNER}")
MODULE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(MODULE)

HYBRID_RUNNER = RUNNER.parents[1] / "hybrid" / "run_case.py"
HYBRID_SPEC = importlib.util.spec_from_file_location(
    "y_junction_generic_planar_cut_hybrid", HYBRID_RUNNER
)
if HYBRID_SPEC is None or HYBRID_SPEC.loader is None:
    raise RuntimeError(f"Cannot load Y-junction Hybrid runner: {HYBRID_RUNNER}")
HYBRID_MODULE = importlib.util.module_from_spec(HYBRID_SPEC)
HYBRID_SPEC.loader.exec_module(HYBRID_MODULE)


class YJunctionGenericPlanarCutTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.benchmark = MODULE.load_benchmark()
        cls.geometry = MODULE.build_junction_geometry_model(cls.benchmark)

    def _build(self, configuration: str, inset_diameter_factor: float = MODULE.DEFAULT_CUT_INSET_DIAMETER_FACTOR):
        domain = MODULE.build_flow_domain_model(
            self.benchmark, configuration, self.geometry
        )
        mapping = MODULE.build_flow_boundary_mapping(
            self.benchmark, configuration, domain
        )
        planes = MODULE.build_cut_planes(
            domain, mapping, self.geometry["diameter_mm"], inset_diameter_factor
        )
        return domain, mapping, planes

    def test_hybrid_workspace_has_only_events_input_and_results_at_root(self) -> None:
        with tempfile.TemporaryDirectory(prefix="oneflow-y-junction-hybrid-layout-") as directory:
            workspace = Path(directory) / "stl_to_gmsh"
            for stale in ("python", "cpp", "hybrid"):
                (workspace / stale / "events").mkdir(parents=True)
            events_workspace, input_workspace, results_workspace = (
                HYBRID_MODULE._prepare_workspace_directories(workspace)
            )
            self.assertEqual(
                {path.name for path in workspace.iterdir()},
                {"events", "input", "results"},
            )
            self.assertEqual(events_workspace, workspace / "events")
            self.assertEqual(input_workspace, workspace / "input")
            self.assertEqual(results_workspace, workspace / "results")
            self.assertEqual(list(input_workspace.iterdir()), [])
            self.assertEqual(list(results_workspace.iterdir()), [])

    def test_hybrid_writes_execution_log_when_preflight_fails(self) -> None:
        with tempfile.TemporaryDirectory(prefix="oneflow-y-junction-hybrid-events-") as directory:
            workspace = Path(directory) / "dividing" / "hybrid"
            missing_executable = workspace / "missing-OneFLOW_Geometry_CLI.exe"
            with self.assertRaisesRegex(FileNotFoundError, "OneFLOW_Geometry_CLI"):
                HYBRID_MODULE.run_case(
                    workspace,
                    gmsh="gmsh",
                    flow_configuration="dividing",
                    volume_mesh_size_mm=5.08,
                    source_surface_mesh_size_mm=5.08,
                    timeout_seconds=120.0,
                    geometry_executable=missing_executable,
                )

            execution_log = workspace / "events" / "implementation_execution.log"
            self.assertTrue(execution_log.is_file())
            content = execution_log.read_text(encoding="utf-8")
            self.assertIn("mode=HYBRID role=IMPLEMENTATION", content)
            self.assertNotIn("language=HYBRID", content)
            self.assertIn("stage=hybrid_route_execution status=RUNNING", content)
            self.assertIn("stage=hybrid_route_execution status=FAIL", content)
            self.assertIn("OneFLOW_Geometry_CLI does not exist", content)

    def test_python_reference_cut_records_one_core_stage_from_the_cli(self) -> None:
        source = RUNNER.read_text(encoding="utf-8")
        self.assertIn(
            '"--events-file", str(events / "surface_cut_cli.events.jsonl")',
            source,
        )
        self.assertNotIn(
            'with ImplementationStageEvent(\n            events / "surface_cut.events.jsonl"',
            source,
        )

    def test_native_cpp_cut_request_records_artifact_export_as_a_separate_stage(self) -> None:
        cpp_source = (
            ROOT / "tools/geometry_cli/OneFLOW_Geometry_CLI.cpp"
        ).read_text(encoding="utf-8")
        native_runner = RUNNER.read_text(encoding="utf-8")
        cut_request = cpp_source[
            cpp_source.index("int run_cut_request("):
            cpp_source.index("int run_validate_square_tee(")
        ]
        self.assertIn('option == "--export-events"', cut_request)
        self.assertIn('"cut_surface_export"', cut_request)
        self.assertIn("Shared native C++ cut-surface artifact export completed.", cut_request)
        self.assertIn('"--export-events", str(events / "cut_surface_export.events.jsonl")', native_runner)

    def test_hybrid_publishes_language_specific_core_stage_evidence(self) -> None:
        with tempfile.TemporaryDirectory(prefix="oneflow-y-junction-hybrid-core-events-") as directory:
            root = Path(directory)
            source = root / "cpp_native"
            source_events = source / "events"
            source_events.mkdir(parents=True)
            sample_events = [
                {
                    "schema": "oneflow.execution-stage-event",
                    "version": 1,
                    "language": "cpp",
                    "module": "OneFLOW_Geometry_CLI",
                    "role": "core",
                    "implementation_id": "pipe_y_junction.crawford_2005.generic_planar_cut.cpp",
                    "stage_id": "surface_cut",
                    "stage": "surface_cut",
                    "event": "stage_start",
                    "status": "RUNNING",
                    "timestamp_unix_ms": 100,
                    "message": "Native C++ three-plane STL cutting started.",
                },
                {
                    "schema": "oneflow.execution-stage-event",
                    "version": 1,
                    "language": "python",
                    "module": "grid.stl_import.surface_validation",
                    "role": "core",
                    "implementation_id": "pipe_y_junction.crawford_2005.generic_planar_cut.cpp",
                    "stage_id": "surface_validation",
                    "stage": "surface_validation",
                    "event": "stage_end",
                    "status": "PASS",
                    "timestamp_unix_ms": 200,
                    "message": "surface_validation completed.",
                },
            ]
            (source_events / "surface_cut.events.jsonl").write_text(
                "\n".join(json.dumps(event) for event in sample_events) + "\n",
                encoding="utf-8",
            )
            public_events = root / "public_events"
            published = HYBRID_MODULE._publish_core_events(
                source, public_events, "cpp_native",
            )
            self.assertEqual(len(published), 2)
            self.assertEqual(
                {event["implementation_mode"] for event in published}, {"hybrid"},
            )
            self.assertEqual(
                {event["implementation_id"] for event in published},
                {HYBRID_MODULE.IMPLEMENTATION_ID},
            )
            self.assertEqual(
                {event["language"] for event in published}, {"cpp", "python"},
            )
            execution_log = (public_events / "implementation_execution.log").read_text(
                encoding="utf-8"
            )
            self.assertIn("mode=HYBRID language=CPP role=CORE stage=surface_cut", execution_log)
            self.assertIn(
                "mode=HYBRID language=PYTHON role=CORE stage=surface_validation",
                execution_log,
            )
            self.assertNotIn("language=HYBRID", execution_log)

    def test_dividing_preserves_one_inlet_and_two_outlets_by_port_identity(self) -> None:
        _domain, mapping, planes = self._build("dividing")
        self.assertEqual(
            mapping["port_boundary_roles"],
            {"leg_1": "outflow", "leg_2": "outflow", "leg_3": "inflow"},
        )
        self.assertEqual([plane["name"] for plane in planes], list(MODULE.LEG_IDS))
        self.assertEqual(
            [plane["boundary"]["parent_region"] for plane in planes],
            ["outflow", "outflow", "inflow"],
        )

    def test_combining_preserves_two_inlets_and_one_outlet_by_port_identity(self) -> None:
        _domain, mapping, planes = self._build("combining")
        self.assertEqual(
            mapping["port_boundary_roles"],
            {"leg_1": "inflow", "leg_2": "inflow", "leg_3": "outflow"},
        )
        self.assertEqual(
            [plane["boundary"]["parent_region"] for plane in planes],
            ["inflow", "inflow", "outflow"],
        )

    def test_zero_inset_degenerate_cut_planes_coincide_with_benchmark_end_planes(self) -> None:
        self.assertEqual(MODULE.DEFAULT_CUT_INSET_DIAMETER_FACTOR, 0.0)
        # The default route must place each cut plane exactly on its benchmark
        # terminal plane; zero inset also exercises regenerated coincident caps.
        for configuration in ("dividing", "combining"):
            domain, _mapping, default_planes = self._build(configuration)
            for plane in default_planes:
                self.assertEqual(
                    plane["point"],
                    list(domain["legs"][plane["name"]]["endpoint_mm"]),
                )
        for configuration in ("dividing", "combining"):
            domain, _mapping, planes = self._build(configuration, inset_diameter_factor=0.0)
            for plane in planes:
                leg = domain["legs"][plane["name"]]
                expected_endpoint = leg["endpoint_mm"]
                self.assertEqual(plane["point"], list(expected_endpoint))
                actual_distance = sum(
                    coordinate * direction
                    for coordinate, direction in zip(plane["point"], leg["direction"])
                )
                self.assertAlmostEqual(actual_distance, leg["length_mm"])
                self.assertEqual(plane["normal"], list(leg["direction"]))
                self.assertFalse(plane["keep_positive"])

    def test_rejects_partial_port_role_mapping(self) -> None:
        domain, mapping, _planes = self._build("dividing")
        incomplete = dict(mapping)
        incomplete["port_boundary_roles"] = {"leg_1": "outflow"}
        with self.assertRaisesRegex(ValueError, "every geometric port exactly once"):
            MODULE.build_cut_planes(
                domain, incomplete, self.geometry["diameter_mm"]
            )

    def test_generic_route_uses_oblique_safe_uniform_patch_remeshing_and_manual_stl_reuses_occ_route(self) -> None:
        self.assertEqual(MODULE.VOLUME_SURFACE_TOPOLOGY, "classify_reparametrize")

        manual_runner = RUNNER.parents[2] / "manual_stl/python/run_case.py"
        manual_source = manual_runner.read_text(encoding="utf-8")
        self.assertIn('route="manual_stl"', manual_source)
        self.assertIn("run_occ_to_stl = OCC_MODULE.run_case", manual_source)
        self.assertNotIn('region_surface_topology="reparametrize_uniform"', manual_source)

        occ_runner = RUNNER.parents[2] / "occ_to_stl/python/run_case.py"
        occ_source = occ_runner.read_text(encoding="utf-8")
        self.assertIn('region_surface_topology="preserve"', occ_source)

    def test_oblique_port_patch_plane_detection_is_orientation_independent(self) -> None:
        from grid.stl_to_gmsh.converter import _planar_patch_selector, Stl2DError

        # The four points lie on z = x + y: the port plane is deliberately
        # oblique to all three coordinate axes.
        points = (
            (0.0, 0.0, 0.0),
            (1.0, 0.0, 1.0),
            (0.0, 1.0, 1.0),
            (1.0, 1.0, 2.0),
        )
        triangles = [
            (points[0], points[1], points[2]),
            (points[1], points[3], points[2]),
        ]
        tolerance = 1.0e-8
        bbox, normal, maximum_deviation = _planar_patch_selector(
            triangles, tolerance, "oblique_port"
        )

        inverse_sqrt_three = 1.0 / math.sqrt(3.0)
        expected_normal = (-inverse_sqrt_three, -inverse_sqrt_three, inverse_sqrt_three)
        alignment = abs(sum(a * b for a, b in zip(normal, expected_normal)))
        self.assertAlmostEqual(alignment, 1.0, places=12)
        self.assertLessEqual(maximum_deviation, tolerance)
        self.assertEqual(
            bbox,
            (
                -tolerance, -tolerance, -tolerance,
                1.0 + tolerance, 1.0 + tolerance, 2.0 + tolerance,
            ),
        )

        non_planar = [
            triangles[0],
            (points[1], points[3], (0.0, 1.0, 1.2)),
        ]
        with self.assertRaisesRegex(Stl2DError, "not planar"):
            _planar_patch_selector(non_planar, tolerance, "non_planar_port")

    def test_runner_uses_blind_shared_cutter_and_independent_surface_validation(self) -> None:
        source = RUNNER.read_text(encoding="utf-8")
        self.assertIn('"grid.stl_import.cut_surface_cli"', source)
        self.assertIn("validate_surface_cut_artifacts(", source)
        self.assertIn("generate_volume_mesh(", source)
        self.assertIn('"surface_validation"', source)
        self.assertIn('"volume_mesh_generation"', source)

    def test_native_cpp_runner_selects_cpp_cut_core_and_keeps_shared_validation(self) -> None:
        route_root = RUNNER.parent.parent
        cpp_runner = route_root / "cpp/run_case.py"
        self.assertTrue(cpp_runner.is_file())
        cpp_source = cpp_runner.read_text(encoding="utf-8")
        self.assertIn("main(use_cpp_core=True)", cpp_source)
        python_source = RUNNER.read_text(encoding="utf-8")
        self.assertIn('str(geometry_executable), "cut-request"', python_source)
        self.assertIn('events / "surface_cut.events.jsonl"', python_source)
        self.assertIn('language=implementation_language', python_source)
        self.assertIn('"implementation": implementation_language', python_source)
        self.assertIn("validate_surface_cut_artifacts(", python_source)
        self.assertIn("generate_volume_mesh(", python_source)

    def test_native_cpp_cut_request_reports_blind_input_contract(self) -> None:
        cpp_source = (ROOT / "tools/geometry_cli/OneFLOW_Geometry_CLI.cpp").read_text(
            encoding="utf-8"
        )
        start = cpp_source.index("int run_cut_request(")
        end = cpp_source.index("\nint run_validate_square_tee(", start)
        command = cpp_source[start:end]
        self.assertIn("ReadStlCutRequestJson(requestPath.string())", command)
        self.assertIn("StlMeshReader::Read(inputPath.string())", command)
        self.assertIn("ExecuteStlCutRequest(source, request)", command)
        self.assertIn("exportOptions.reportMetadata", command)
        self.assertIn('{"analytic_geometry_metadata_read", false}', command)
        self.assertIn('{"source_region_manifest_read", false}', command)


    @unittest.skipUnless(
        os.environ.get("ONEFLOW_RUN_GMSH_TESTS") == "1",
        "set ONEFLOW_RUN_GMSH_TESTS=1 to run the Gmsh integration route",
    )
    def test_gmsh_generates_dividing_and_combining_generic_planar_cut_meshes(self) -> None:
        diagnostics = os.environ.get("ONEFLOW_GMSH_DIAGNOSTICS_DIR")
        if diagnostics:
            workspace_root = Path(diagnostics) / "crawford_y_junction_generic_planar_cut"
            workspace_root.mkdir(parents=True, exist_ok=True)
            self._run_generic_gmsh_modes(workspace_root)
        else:
            with tempfile.TemporaryDirectory(prefix="oneflow-y-junction-generic-") as directory:
                self._run_generic_gmsh_modes(Path(directory))

    @unittest.skipUnless(
        os.environ.get("ONEFLOW_RUN_GMSH_TESTS") == "1",
        "set ONEFLOW_RUN_GMSH_TESTS=1 to generate the real Y-junction source surface",
    )
    def test_each_single_port_cut_matches_its_three_plane_cap(self) -> None:
        """Compare all three independent caps against one shared three-plane cut."""
        import shutil
        import subprocess

        from grid.stl_import.reader import read_stl
        from grid.stl_import.surface_cut_diagnostics import (
            build_cut_surface_diagnostics,
            build_surface_quality_report,
            write_cut_surface_diagnostics,
        )
        from grid.stl_import.surface_cut import (
            cut_closed_surface_by_plane,
            cut_closed_surface_by_planes,
        )
        from grid.stl_to_gmsh.gmsh_msh import read_surface_triangles
        from grid.stl_to_gmsh.surface_mesh_export import write_binary_stl

        gmsh = shutil.which("gmsh")
        if not gmsh:
            self.skipTest("Gmsh executable is unavailable")
        diagnostics = os.environ.get("ONEFLOW_GMSH_DIAGNOSTICS_DIR")

        for configuration in ("dividing", "combining"):
            with tempfile.TemporaryDirectory(prefix=f"oneflow-y-junction-single-plane-{configuration}-") as directory:
                work = Path(directory)
                _domain, mapping, planes = self._build(configuration, inset_diameter_factor=0.0)
                region_names = (
                    "wall",
                    *(f"{port}_{mapping['port_boundary_roles'][port]}" for port in MODULE.LEG_IDS),
                )
                geo = work / "y_junction_source.geo"
                msh = work / "y_junction_source.msh"
                stl = work / "y_junction_source.stl"
                geo.write_text(
                    MODULE.build_geo_text(self.benchmark, configuration, MODULE.DEFAULT_SOURCE_SURFACE_MESH_SIZE_MM),
                    encoding="ascii",
                )
                completed = subprocess.run(
                    [gmsh, str(geo), "-2", "-format", "msh4", "-o", str(msh)],
                    cwd=work, check=False, capture_output=True, text=True, timeout=120.0,
                )
                self.assertEqual(
                    completed.returncode, 0,
                    f"Y-junction source surface meshing failed: {completed.stderr[-4000:]}",
                )
                nodes, grouped_faces, version = read_surface_triangles(
                    msh, required_groups=region_names,
                )
                self.assertEqual(version, "4.1")
                self.assertTrue(all(grouped_faces.get(name) for name in region_names))
                all_faces = [face for name in region_names for face in grouped_faces[name]]
                write_binary_stl(stl, nodes, all_faces, "y-junction-single-plane-test")
                source_shell = read_stl(stl)
                source_surface_quality = build_surface_quality_report(
                    source_shell, relative_near_tolerance=1.0e-6
                )
                diagnostics_base = (
                    Path(diagnostics) / "y_junction_single_plane_diagnostics"
                    if diagnostics else work / "diagnostics"
                )
                write_cut_surface_diagnostics(
                    diagnostics_base / configuration / "source_surface_quality_report.json",
                    source_surface_quality,
                )
    
                multi = cut_closed_surface_by_planes(
                    source_shell, planes, tolerance=MODULE.CUT_TOLERANCE_MM,
                    generate_caps=True, force_regenerate_coincident_caps=True,
                )
                self.assertTrue(multi["closed_surface_is_closed"])

                # Preserve-mode counterpart: at zero inset, the cut planes
                # coincide with the source port patches. Reuse those patches
                # and retain their original STL coordinates and triangulation.
                preserved = cut_closed_surface_by_planes(
                    source_shell, planes, tolerance=MODULE.CUT_TOLERANCE_MM,
                    generate_caps=True, force_regenerate_coincident_caps=False,
                    source_vertex_policy="preserve",
                )
                self.assertTrue(preserved["closed_surface_is_closed"])
                for plane in planes:
                    name = plane["name"]
                    self.assertTrue(preserved["planes"][name]["cap_reused"], name)
                    self.assertFalse(preserved["planes"][name]["cap_generated"], name)
                    source_cap = [
                        triangle for triangle in source_shell
                        if all(
                            abs(sum(
                                (point[axis] - plane["point"][axis]) * plane["normal"][axis]
                                for axis in range(3)
                            )) <= MODULE.CUT_TOLERANCE_MM
                            for point in triangle
                        )
                    ]
                    self.assertEqual(
                        len(preserved["cap_triangles"][name]), len(source_cap), name
                    )
                    source_cap_vertices = {
                        point for triangle in source_cap for point in triangle
                    }
                    output_cap_vertices = {
                        point for triangle in preserved["cap_triangles"][name]
                        for point in triangle
                    }
                    self.assertEqual(output_cap_vertices, source_cap_vertices, name)
    
                def triangle_area(triangles):
                    total = 0.0
                    for a, b, c in triangles:
                        ab = tuple(b[i] - a[i] for i in range(3))
                        ac = tuple(c[i] - a[i] for i in range(3))
                        cross = (
                            ab[1] * ac[2] - ab[2] * ac[1],
                            ab[2] * ac[0] - ab[0] * ac[2],
                            ab[0] * ac[1] - ab[1] * ac[0],
                        )
                        total += 0.5 * math.sqrt(sum(value * value for value in cross))
                    return total
    
                def boundary_vertices(triangles):
                    edge_uses = {}
                    for triangle in triangles:
                        for index in range(3):
                            edge = tuple(sorted((triangle[index], triangle[(index + 1) % 3])))
                            edge_uses[edge] = edge_uses.get(edge, 0) + 1
                    return {
                        point for edge, count in edge_uses.items() if count == 1
                        for point in edge
                    }
    
                for plane in planes:
                    name = plane["name"]
                    single = cut_closed_surface_by_plane(
                        source_shell, plane, tolerance=MODULE.CUT_TOLERANCE_MM,
                        generate_caps=True, force_regenerate_coincident_caps=True,
                    )
                    self.assertTrue(single["closed_surface_is_closed"], name)
                    self.assertTrue(single["planes"][name]["cap_generated"], name)
                    self.assertFalse(single["planes"][name]["cap_reused"], name)
                    self.assertTrue(multi["planes"][name]["cap_generated"], name)
                    single_cap = single["cap_triangles"][name]
                    multi_cap = multi["cap_triangles"][name]
                    cut_diagnostics = build_cut_surface_diagnostics(
                        source_shell,
                        single["closed_triangles"],
                        [plane],
                        relative_near_tolerance=1.0e-6,
                        intersection_tolerance=MODULE.CUT_TOLERANCE_MM * 2.0,
                    )
                    cut_diagnostics["configuration"] = configuration
                    cut_diagnostics["port"] = name
                    cut_diagnostics["source_full_surface_quality"] = source_surface_quality
                    cut_diagnostics["source_port_patch_quality"] = (
                        build_surface_quality_report(
                            [
                                tuple(nodes[node_id] for node_id in face)
                                for face in grouped_faces[
                                    f"{name}_{mapping['port_boundary_roles'][name]}"
                                ]
                            ],
                            relative_near_tolerance=1.0e-6,
                        )
                    )
                    cut_diagnostics["single_cut_cap_quality"] = (
                        build_surface_quality_report(
                            single_cap, relative_near_tolerance=1.0e-6
                        )
                    )
                    cut_diagnostics["three_plane_cut_surface_quality"] = (
                        build_surface_quality_report(
                            multi["closed_triangles"],
                            relative_near_tolerance=1.0e-6,
                        )
                    )
                    scale = max(triangle_area(multi_cap), 1.0)
                    self.assertLessEqual(
                        abs(triangle_area(single_cap) - triangle_area(multi_cap)),
                        scale * 2.0e-5, f"{name}: single/multi cap areas differ",
                    )
                    single_boundary = boundary_vertices(single_cap)
                    multi_boundary = boundary_vertices(multi_cap)
                    boundary_tolerance = max(
                        MODULE.CUT_TOLERANCE_MM * 2.0, 1.0e-5
                    )
                    for point in single_boundary:
                        self.assertLessEqual(
                            min(math.dist(point, other) for other in multi_boundary),
                            boundary_tolerance, f"{name}: single boundary differs from multi",
                        )
                    for point in multi_boundary:
                        self.assertLessEqual(
                            min(math.dist(point, other) for other in single_boundary),
                            boundary_tolerance, f"{name}: multi boundary differs from single",
                        )
    
                    source_patch = [
                        tuple(nodes[node_id] for node_id in face)
                        for face in grouped_faces[f"{name}_{mapping['port_boundary_roles'][name]}"]
                    ]
                    source_patch_area = triangle_area(source_patch)
                    single_cap_area = triangle_area(single_cap)
                    self.assertLessEqual(
                        abs(source_patch_area - single_cap_area),
                        max(source_patch_area, 1.0) * 2.0e-5,
                        f"{name}: regenerated cap area differs from its original Physical Surface",
                    )
                    source_boundary = boundary_vertices(source_patch)
                    for point in source_boundary:
                        self.assertLessEqual(
                            abs(sum(
                                (point[axis] - plane["point"][axis]) * plane["normal"][axis]
                                for axis in range(3)
                            )),
                            MODULE.CUT_TOLERANCE_MM * 2.0,
                            f"{name}: source Physical Surface is not on its declared cut plane",
                        )
                    for point in source_boundary:
                        self.assertLessEqual(
                            min(math.dist(point, other) for other in single_boundary),
                            boundary_tolerance,
                            f"{name}: regenerated cap boundary differs from source Physical Surface",
                        )
                    for point in single_boundary:
                        self.assertLessEqual(
                            min(math.dist(point, other) for other in source_boundary),
                            boundary_tolerance,
                            f"{name}: regenerated cap boundary extends beyond source Physical Surface",
                        )

                    def symmetric_vertex_distance(first, second):
                        return max(
                            max(min(math.dist(point, other) for other in second) for point in first),
                            max(min(math.dist(point, other) for other in first) for point in second),
                        )

                    source_boundary_points = sorted(source_boundary)
                    regenerated_boundary_points = sorted(single_boundary)
                    multi_plane_boundary_points = sorted(multi_boundary)
                    cut_diagnostics["port_geometry_comparison"] = {
                        "source_patch_triangle_area": source_patch_area,
                        "regenerated_cap_triangle_area": single_cap_area,
                        "source_to_cap_relative_area_error": (
                            abs(source_patch_area - single_cap_area)
                            / max(source_patch_area, 1.0e-30)
                        ),
                        "source_boundary_point_count": len(source_boundary_points),
                        "source_boundary_points_xyz": source_boundary_points,
                        "regenerated_cap_boundary_point_count": len(regenerated_boundary_points),
                        "regenerated_cap_boundary_points_xyz": regenerated_boundary_points,
                        "three_plane_cap_boundary_point_count": len(multi_plane_boundary_points),
                        "three_plane_cap_boundary_points_xyz": multi_plane_boundary_points,
                        "source_to_cap_boundary_hausdorff": symmetric_vertex_distance(
                            source_boundary, single_boundary
                        ),
                        "single_to_three_plane_cap_boundary_hausdorff": symmetric_vertex_distance(
                            single_boundary, multi_boundary
                        ),
                        "boundary_tolerance": boundary_tolerance,
                    }
                    write_cut_surface_diagnostics(
                        diagnostics_base / configuration / "cut_surface_quality_report" / f"{name}.json",
                        {
                            "schema": "oneflow.stl-cut-surface-quality-report",
                            "version": 1,
                            "configuration": configuration,
                            "port": name,
                            "surface_quality": cut_diagnostics["cut_surface_quality"],
                            "near_coincident_pair_classification": (
                                cut_diagnostics["near_coincident_pair_classification"]
                            ),
                            "suspicious_cut_nodes_with_provenance": (
                                cut_diagnostics["suspicious_cut_nodes_with_provenance"]
                            ),
                        },
                    )
                    write_cut_surface_diagnostics(
                        diagnostics_base / configuration / f"{name}.json",
                        cut_diagnostics,
                    )
    

    @unittest.skipUnless(os.environ.get("ONEFLOW_RUN_GMSH_TESTS") == "1",
                         "set ONEFLOW_RUN_GMSH_TESTS=1 to run the Gmsh integration route")
    def test_default_zero_inset_cut_audits_source_port_boundary_topology(self) -> None:
        diagnostics = os.environ.get("ONEFLOW_GMSH_DIAGNOSTICS_DIR")
        context = (
            tempfile.TemporaryDirectory(prefix="oneflow-y-junction-zero-inset-")
            if not diagnostics else None
        )
        try:
            workspace = (
                Path(diagnostics) / "crawford_y_junction_zero_inset"
                if diagnostics else Path(context.name)
            )
            workspace.mkdir(parents=True, exist_ok=True)
            mesh = MODULE.run_case(
                workspace,
                gmsh="gmsh",
                flow_configuration="dividing",
                cut_inset_diameter_factor=MODULE.DEFAULT_CUT_INSET_DIAMETER_FACTOR,
                timeout_seconds=120.0,
            )
            report_path = (
                workspace / "results"
                / "crawford_2005_y_junction_dividing.generic_planar_cut.route-report.json"
            )
            self.assertTrue(mesh.is_file())
            self.assertTrue(report_path.is_file())
            report = json.loads(report_path.read_text(encoding="utf-8"))
            self.assertEqual(report["cut_inset_diameter_factor"], 0.0)
            self.assertEqual(set(report["port_boundary_topology"]), set(MODULE.LEG_IDS))
            for port, topology in report["port_boundary_topology"].items():
                with self.subTest(port=port):
                    self.assertTrue(topology["passed"], f"{port}: {topology}")
                    self.assertEqual(
                        topology["schema"],
                        "oneflow.port-boundary-topology-comparison",
                    )
                    self.assertEqual(topology["expected_feature_vertex_count"], 16)
                    self.assertEqual(topology["source_feature_vertex_count"], 16)
                    self.assertEqual(topology["cut_preserved_feature_vertex_count"], 16)
                    self.assertEqual(topology["source_boundary_vertex_count"], 16)
                    self.assertEqual(topology["cut_boundary_vertex_count"], 16)
                    self.assertEqual(
                        topology["source_boundary_edge_count"],
                        topology["cut_boundary_edge_count"],
                    )
                    self.assertEqual(topology["additional_boundary_vertex_count"], 0)
                    self.assertEqual(topology["edge_subdivision_vertex_count"], 0)
                    self.assertEqual(topology["off_perimeter_vertex_count"], 0)
                    self.assertEqual(topology["missing_feature_vertices"], [])
                    self.assertEqual(topology["unmatched_cut_boundary_vertices"], [])
                    self.assertEqual(topology["unexplained_cut_boundary_edges"], [])
        finally:
            if context is not None:
                context.cleanup()

    @unittest.skipUnless(
        os.environ.get("ONEFLOW_RUN_GMSH_TESTS") == "1",
        "set ONEFLOW_RUN_GMSH_TESTS=1 to run the nonzero-inset provenance integration",
    )
    def test_nonzero_inset_cut_audits_source_edge_intersection_provenance(self) -> None:
        diagnostics = os.environ.get("ONEFLOW_GMSH_DIAGNOSTICS_DIR")
        context = (
            tempfile.TemporaryDirectory(prefix="oneflow-y-junction-inset-provenance-")
            if not diagnostics else None
        )
        try:
            workspace = (
                Path(diagnostics) / "crawford_y_junction_nonzero_inset_provenance"
                if diagnostics else Path(context.name)
            )
            workspace.mkdir(parents=True, exist_ok=True)
            inset_factor = 0.1
            mesh = MODULE.run_case(
                workspace,
                gmsh="gmsh",
                flow_configuration="dividing",
                cut_inset_diameter_factor=inset_factor,
                timeout_seconds=120.0,
            )
            report_path = (
                workspace / "results"
                / "crawford_2005_y_junction_dividing.generic_planar_cut.route-report.json"
            )
            self.assertTrue(mesh.is_file())
            self.assertTrue(report_path.is_file())
            report = json.loads(report_path.read_text(encoding="utf-8"))
            self.assertEqual(report["cut_inset_diameter_factor"], inset_factor)
            self.assertGreater(report["cut_inset_diameter_factor"], 0.0)
            self.assertEqual(set(report["port_boundary_topology"]), set(MODULE.LEG_IDS))
            for port, topology in report["port_boundary_topology"].items():
                with self.subTest(port=port):
                    self.assertTrue(topology["passed"], f"{port}: {topology}")
                    self.assertEqual(
                        topology["schema"],
                        "oneflow.cut-boundary-provenance-validation",
                    )
                    self.assertEqual(
                        topology["validation_mode"],
                        "source_edge_intersection_provenance",
                    )
                    self.assertGreater(topology["boundary_vertex_count"], 0)
                    self.assertEqual(
                        topology["unique_boundary_vertex_count"],
                        topology["boundary_vertex_count"],
                    )
                    recursive = topology["recursive_provenance_kind_counts"]
                    self.assertGreater(
                        recursive.get("edge_plane_intersection", 0), 0,
                        f"{port} has no source-edge/plane intersection lineage: {topology}",
                    )
                    self.assertEqual(topology["errors"], [])
        finally:
            if context is not None:
                context.cleanup()

    def _run_generic_gmsh_modes(self, workspace_root: Path) -> None:
        for configuration in ("dividing", "combining"):
            case_workspace = workspace_root / configuration
            mesh = MODULE.run_case(
                case_workspace,
                gmsh="gmsh",
                flow_configuration=configuration,
                cut_inset_diameter_factor=0.0,  # Explicit degenerate geometry test only.
                timeout_seconds=120.0,
            )
            self.assertTrue(mesh.is_file(), f"{configuration} MSH output is missing")
            stem = f"crawford_2005_y_junction_{configuration}.generic_planar_cut"
            report_path = case_workspace / "results" / f"{stem}.route-report.json"
            self.assertTrue(report_path.is_file(), f"{configuration} route report is missing")
            report = json.loads(report_path.read_text(encoding="utf-8"))
            self.assertIs(report.get("validated"), True)
            self.assertEqual(
                set(report["cut_caps"]),
                {
                    f"{port}_{role}"
                    for port, role in report["port_boundary_roles"].items()
                },
                f"{configuration} must report all three independently cut port caps",
            )
            for port, cap in report["cut_caps"].items():
                self.assertIs(
                    cap.get("reused_from_source"), False,
                    f"{configuration} {port} must not reuse its coincident source end cap",
                )
                self.assertIs(
                    cap.get("generated"), True,
                    f"{configuration} {port} must be regenerated by the real cut",
                )
            self.assertGreater(
                int(report["mesh_summary"].get("tetrahedron_elements", 0)), 0
            )
            expected_groups = {
                "wall",
                "fluid_domain",
                *(
                    f"{port}_{role}"
                    for port, role in report["port_boundary_roles"].items()
                ),
            }
            actual_groups = {
                item["name"] for item in report["mesh_summary"]["physical_groups"]
            }
            self.assertEqual(actual_groups, expected_groups)



if __name__ == "__main__":
    unittest.main()
