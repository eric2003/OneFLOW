"""Generic plane cutting tests using the canonical cylinder STL as blind input."""
import contextlib
import importlib.util
import io
import json
import math
import os
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

from grid.stl_import.reader import read_stl
from grid.stl_import.surface_cut import (
    cut_closed_surface_between_planes,
    cut_closed_surface_by_plane,
    cut_closed_surface_by_planes,
)
from grid.stl_import.surface_regions import write_ascii_stl
from grid.stl_import.cut_surface_cli import main as cut_surface_main
from grid.stl_to_gmsh.converter import (
    _region_aware_closed_surface_volume_geo,
    validate_closed_genus_zero_surface,
)


class GenericStlSurfaceCutTest(unittest.TestCase):
    def setUp(self):
        root = Path(__file__).resolve().parents[4]
        self.stl = (
            root / "grid" / "stl_to_gmsh" / "3d" / "fixtures" / "cylinder_internal_flow"
            / "automatic_tetrahedra" / "python" / "input" / "model.stl"
        )
        self.source = read_stl(self.stl)
        self.case_directory = (
            root / "grid" / "stl_to_gmsh" / "3d" / "fixtures" / "cylinder_internal_flow"
            / "oblique_cut" / "python"
        )
        self.case_config = json.loads(
            (self.case_directory.parent / "script" / "cutting.json").read_text(encoding="utf-8")
        )

    def test_cylinder_stl_is_cut_without_reading_analytic_manifest(self):
        result = cut_closed_surface_between_planes(
            self.source, (-1.5,0.0,0.0), (1.0,0.0,0.0),
            (1.5,0.0,0.0), (1.0,0.0,0.0), tolerance=1.0e-8,
        )
        self.assertEqual(result["source_triangle_count"], len(self.source))
        self.assertEqual(result["inlet_loop_vertex_count"], 48)
        self.assertEqual(result["outlet_loop_vertex_count"], 48)
        self.assertEqual(result["inlet_cap_triangle_count"], 46)
        self.assertEqual(result["outlet_cap_triangle_count"], 46)
        topology = validate_closed_genus_zero_surface(result["closed_triangles"], 1.0e-8)
        self.assertEqual(topology["euler_characteristic"], 2)
        self.assertGreater(topology["signed_volume"], 0.0)

    def test_snap_policy_projects_near_plane_source_vertices_before_cap_triangulation(self):
        tolerance = 1.0e-3
        unique_points = sorted({point for triangle in self.source for point in triangle})
        x_min = min(point[0] for point in unique_points)
        x_max = max(point[0] for point in unique_points)
        midpoint = 0.5 * (x_min + x_max)
        candidates = [
            point for point in unique_points
            if x_min + 0.1 * (x_max - x_min) < point[0]
            < x_max - 0.1 * (x_max - x_min)
        ]
        selected = None
        for point in sorted(candidates, key=lambda item: abs(item[0] - midpoint)):
            plane_x = point[0] + 0.5 * tolerance
            if any(
                point in triangle
                and min(vertex[0] for vertex in triangle) < plane_x
                and max(vertex[0] for vertex in triangle) > plane_x
                for triangle in self.source
            ):
                selected = point
                break
        self.assertIsNotNone(selected, "fixture has no suitable near-plane source vertex")
        point = selected
        plane = {
            "name": "diagnostic_port",
            "point": [point[0] + 0.5 * tolerance, 0.0, 0.0],
            "normal": [1.0, 0.0, 0.0],
            "keep_positive": True,
        }
        preserved = cut_closed_surface_by_plane(
            self.source, plane, tolerance=tolerance, source_vertex_policy="preserve",
        )
        snapped = cut_closed_surface_by_plane(
            self.source, plane, tolerance=tolerance, source_vertex_policy="snap",
        )

        def maximum_plane_deviation(triangles):
            return max(
                abs(vertex[0] - plane["point"][0])
                for triangle in triangles for vertex in triangle
            )

        self.assertGreater(maximum_plane_deviation(preserved["cap_triangles"]["diagnostic_port"]),
                           0.25 * tolerance)
        self.assertLess(maximum_plane_deviation(snapped["cap_triangles"]["diagnostic_port"]),
                        1.0e-12)
        self.assertEqual(
            snapped["planes"]["diagnostic_port"]["loop_vertex_count"],
            preserved["planes"]["diagnostic_port"]["loop_vertex_count"],
        )

    def test_single_plane_cap_matches_corresponding_multi_plane_cap(self):
        """A one-port diagnostic must reproduce that port's multi-plane cap."""
        xs = [point[0] for triangle in self.source for point in triangle]
        x_min, x_max = min(xs), max(xs)
        left_plane = {
            "name": "left_end",
            "point": [x_min, 0.0, 0.0],
            "normal": [1.0, 0.0, 0.0],
            "keep_positive": True,
        }
        right_plane = {
            "name": "right_end",
            "point": [x_max, 0.0, 0.0],
            "normal": [1.0, 0.0, 0.0],
            "keep_positive": False,
        }
        single = cut_closed_surface_by_plane(
            self.source, left_plane, tolerance=1.0e-8,
            force_regenerate_coincident_caps=True,
        )
        multiple = cut_closed_surface_by_planes(
            self.source, [left_plane, right_plane], tolerance=1.0e-8,
            force_regenerate_coincident_caps=True,
        )
        single_cap = single["cap_triangles"]["left_end"]
        multiple_cap = multiple["cap_triangles"]["left_end"]
        self.assertTrue(single["closed_surface_is_closed"])
        self.assertTrue(multiple["closed_surface_is_closed"])
        self.assertTrue(single["planes"]["left_end"]["cap_generated"])
        self.assertTrue(multiple["planes"]["left_end"]["cap_generated"])

        def area(triangles):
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

        self.assertAlmostEqual(
            area(single_cap), area(multiple_cap),
            delta=max(area(multiple_cap), 1.0) * 2.0e-5,
        )
        self.assertEqual(
            len(single["boundary_loops"]["left_end"]),
            len(multiple["boundary_loops"]["left_end"]),
        )
        for point in single["boundary_loops"]["left_end"]:
            self.assertLessEqual(
                min(math.dist(point, other) for other in multiple["boundary_loops"]["left_end"]),
                2.0e-5,
            )
        for point in multiple["boundary_loops"]["left_end"]:
            self.assertLessEqual(
                min(math.dist(point, other) for other in single["boundary_loops"]["left_end"]),
                2.0e-5,
            )

    def test_multi_plane_api_keeps_two_plane_minimum(self):
        plane = {
            "name": "single",
            "point": [-1.5, 0.0, 0.0],
            "normal": [1.0, 0.0, 0.0],
            "keep_positive": True,
        }
        with self.assertRaisesRegex(Exception, "at least 2 plane"):
            cut_closed_surface_by_planes(self.source, [plane])

    def test_coincident_source_caps_are_cut_and_regenerated_when_requested(self):
        """A zero-inset cut must rebuild coincident caps, not silently reuse them."""
        xs = [point[0] for triangle in self.source for point in triangle]
        x_min, x_max = min(xs), max(xs)
        tolerance = 1.0e-8
        planes = [
            {
                "name": "left_end",
                "point": [x_min, 0.0, 0.0],
                "normal": [1.0, 0.0, 0.0],
                "keep_positive": True,
            },
            {
                "name": "right_end",
                "point": [x_max, 0.0, 0.0],
                "normal": [1.0, 0.0, 0.0],
                "keep_positive": False,
            },
        ]
        result = cut_closed_surface_by_planes(
            self.source,
            planes,
            tolerance=tolerance,
            generate_caps=True,
            force_regenerate_coincident_caps=True,
        )

        def area(triangles):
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

        for plane in planes:
            name = plane["name"]
            source_cap = [
                triangle for triangle in self.source
                if all(abs(point[0] - plane["point"][0]) <= tolerance for point in triangle)
            ]
            rebuilt_cap = result["cap_triangles"][name]
            self.assertTrue(source_cap, f"source fixture has no {name} cap")
            self.assertTrue(rebuilt_cap, f"cut did not reconstruct {name}")
            self.assertFalse(result["planes"][name]["cap_reused"])
            self.assertTrue(result["planes"][name]["cap_generated"])
            self.assertAlmostEqual(
                area(source_cap), area(rebuilt_cap),
                delta=max(area(source_cap), 1.0) * 2.0e-5,
            )
            self.assertEqual(
                result["planes"][name]["loop_vertex_count"],
                len(result["boundary_loops"][name]),
            )

        self.assertTrue(result["closed_surface_is_closed"])
        validate_closed_genus_zero_surface(result["closed_triangles"], tolerance)

    def test_nested_plane_boundary_json_drives_multi_region_export(self):
        planes = [
            {
                "name": "left",
                "point": [-1.5, 0.0, 0.0],
                "normal": [1.0, 0.0, 0.0],
                "keep_positive": True,
                "boundary": {
                    "subregion_name": "left_port",
                    "parent_region": "inflow",
                },
            },
            {
                "name": "right",
                "point": [1.5, 0.0, 0.0],
                "normal": [1.0, 0.0, 0.0],
                "keep_positive": False,
                "boundary": {
                    "subregion_name": "right_port",
                    "parent_region": "outflow",
                },
            },
        ]
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            request_path = root / "request.json"
            request_path.write_text(json.dumps({
                "schema": "oneflow.generic-multi-plane-cut-request",
                "version": 1,
                "planes": planes,
                "tolerance": 1.0e-8,
                "generate_caps": True,
            }), encoding="utf-8")
            output = root / "output"
            with contextlib.redirect_stdout(io.StringIO()):
                self.assertEqual(cut_surface_main([
                    "--input", str(self.stl),
                    "--output-directory", str(output),
                    "--planes-json", str(request_path),
                ]), 0)
            report = json.loads((output / "cut_report.json").read_text(encoding="utf-8"))
            self.assertEqual(
                report["port_parent_regions"],
                {"left_port": "inflow", "right_port": "outflow"},
            )
            self.assertTrue((output / "region_manifest.json").is_file())

    def test_geometry_only_multi_plane_json_exports_patches_without_region_manifest(self):
        planes = [
            {"name": "left_port", "point": [-1.5, 0.0, 0.0], "normal": [1.0, 0.0, 0.0],
             "keep_positive": True},
            {"name": "right_port", "point": [1.5, 0.0, 0.0], "normal": [1.0, 0.0, 0.0],
             "keep_positive": False},
        ]
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            request_path = root / "geometry-only.json"
            request_path.write_text(json.dumps({
                "schema": "oneflow.generic-multi-plane-cut-request",
                "version": 1, "planes": planes, "tolerance": 1.0e-8,
                "generate_caps": True,
            }), encoding="utf-8")
            output = root / "output"
            with contextlib.redirect_stdout(io.StringIO()):
                self.assertEqual(cut_surface_main([
                    "--input", str(self.stl), "--output-directory", str(output),
                    "--planes-json", str(request_path),
                ]), 0)
            report = json.loads((output / "cut_report.json").read_text(encoding="utf-8"))
            self.assertFalse(report["boundary_mapping_present"])
            self.assertIsNone(report["port_parent_regions"])
            for name in ("wall.stl", "plane_left_port.stl", "plane_right_port.stl", "closed_surface.stl"):
                self.assertTrue((output / name).is_file(), name)
            self.assertFalse((output / "region_manifest.json").exists())

    def test_partial_multi_plane_boundary_mapping_is_rejected(self):
        planes = [
            {"name": "left", "point": [-1.5, 0.0, 0.0], "normal": [1.0, 0.0, 0.0],
             "keep_positive": True,
             "boundary": {"subregion_name": "left_port", "parent_region": "inflow"}},
            {"name": "right", "point": [1.5, 0.0, 0.0], "normal": [1.0, 0.0, 0.0],
             "keep_positive": False},
        ]
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            request_path = root / "partial.json"
            request_path.write_text(json.dumps({
                "schema": "oneflow.generic-multi-plane-cut-request", "version": 1, "planes": planes,
            }), encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "cover every cut plane or none"):
                with contextlib.redirect_stdout(io.StringIO()):
                    cut_surface_main([
                        "--input", str(self.stl), "--output-directory", str(root / "output"),
                        "--planes-json", str(request_path),
                    ])

    def test_cpp_and_python_cut_identical_source_with_matching_geometry(self):
        """Compare both cutters on the exact same STL and plane definitions.

        The S-bend route runners generate their source STL independently. This
        test removes that confounder: only the cutter implementation differs.
        """
        from grid.stl_to_gmsh.run_pipe_geometry_case import discover_geometry_executable

        try:
            executable = discover_geometry_executable()
        except (RuntimeError, FileNotFoundError) as error:
            self.skipTest(f"Prebuilt OneFLOW_Geometry_CLI is unavailable: {error}")

        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            python_output = root / "python"
            cpp_output = root / "cpp"
            arguments = [
                "--input", str(self.stl),
                "--output-directory",
                # The output directory is supplied separately for each cutter.
                "",
                "--inlet-point", "-1.5", "0", "0",
                "--inlet-normal", "1", "0", "0",
                "--outlet-point", "1.5", "0", "0",
                "--outlet-normal", "1", "0", "0",
                "--inlet-keep", "positive",
                "--outlet-keep", "negative",
                "--tolerance", "1e-8",
            ]
            python_arguments = list(arguments)
            python_arguments[3] = str(python_output)
            with contextlib.redirect_stdout(io.StringIO()):
                self.assertEqual(cut_surface_main(python_arguments), 0)

            cpp_arguments = list(arguments)
            cpp_arguments[3] = str(cpp_output)
            command = [str(executable), "cut", *cpp_arguments]
            native = subprocess.run(
                command, check=False, capture_output=True, text=True,
            )
            self.assertEqual(
                native.returncode, 0,
                "Native cutter failed on the same source and planes as Python. "
                f"stdout={native.stdout[-4000:]}; stderr={native.stderr[-4000:]}",
            )

            python_report = json.loads(
                (python_output / "cut_report.json").read_text(encoding="utf-8")
            )
            cpp_report = json.loads(
                (cpp_output / "cut_report.json").read_text(encoding="utf-8")
            )
            self.assertEqual(
                python_report["counts"]["source_triangle_count"],
                cpp_report["counts"]["source_triangle_count"],
            )

            python_closed = read_stl(python_output / "closed_surface.stl")
            cpp_closed = read_stl(cpp_output / "closed_surface.stl")
            python_topology = validate_closed_genus_zero_surface(python_closed, 1e-8)
            cpp_topology = validate_closed_genus_zero_surface(cpp_closed, 1e-8)
            for topology in (python_topology, cpp_topology):
                self.assertEqual(topology["euler_characteristic"], 2)
                self.assertGreater(topology["signed_volume"], 0.0)

            volume_scale = max(abs(python_topology["signed_volume"]), 1.0)
            self.assertLessEqual(
                abs(python_topology["signed_volume"] - cpp_topology["signed_volume"]),
                volume_scale * 2e-5,
                "Python and C++ cutters disagree on the retained volume",
            )

            def area(triangles):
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

            for region in ("wall", "inlet", "outlet"):
                python_triangles = read_stl(python_output / f"{region}.stl")
                cpp_triangles = read_stl(cpp_output / f"{region}.stl")
                area_scale = max(area(python_triangles), 1.0)
                self.assertLessEqual(
                    abs(area(python_triangles) - area(cpp_triangles)),
                    area_scale * 2e-5,
                    f"Python and C++ {region} surface areas disagree",
                )

    def test_cpp_and_python_three_plane_cut_match_on_identical_source(self):
        """Cross-check the native multi-plane path against the Python reference."""
        from grid.stl_to_gmsh.run_pipe_geometry_case import discover_geometry_executable

        try:
            executable = discover_geometry_executable()
        except (RuntimeError, FileNotFoundError) as error:
            self.skipTest(f"Prebuilt OneFLOW_Geometry_CLI is unavailable: {error}")

        root = Path(__file__).resolve().parents[4]
        source_stl = (
            root / "grid" / "stl_to_gmsh" / "3d" / "fixtures" / "sphere"
            / "automatic_tetrahedra" / "python" / "input" / "model.stl"
        )
        self.assertTrue(source_stl.is_file())
        planes = [
            {"name": "main_left", "point": [-0.8, 0.0, 0.0], "normal": [1.0, 0.0, 0.0],
             "keep_positive": True,
             "boundary": {"subregion_name": "left_port", "parent_region": "inflow"}},
            {"name": "main_right", "point": [0.8, 0.0, 0.0], "normal": [1.0, 0.0, 0.0],
             "keep_positive": False,
             "boundary": {"subregion_name": "right_port", "parent_region": "outflow"}},
            {"name": "branch", "point": [0.0, 0.8, 0.0], "normal": [0.0, 1.0, 0.0],
             "keep_positive": False,
             "boundary": {"subregion_name": "upper_port", "parent_region": "inflow"}},
        ]
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            request = root / "three-plane-request.json"
            request.write_text(json.dumps({
                "schema": "oneflow.generic-multi-plane-cut-request",
                "version": 1,
                "planes": planes,
                "tolerance": 1.0e-8,
                "generate_caps": True,
                "source_vertex_policy": "preserve",
            }), encoding="utf-8")
            outputs = {"python": root / "python", "cpp": root / "cpp"}

            with contextlib.redirect_stdout(io.StringIO()):
                self.assertEqual(cut_surface_main([
                    "--input", str(source_stl),
                    "--output-directory", str(outputs["python"]),
                    "--planes-json", str(request),
                ]), 0)

            native = subprocess.run(
                [str(executable), "cut-request",
                 "--input", str(source_stl),
                 "--output-directory", str(outputs["cpp"]),
                 "--request", str(request)],
                check=False, capture_output=True, text=True,
            )
            self.assertEqual(
                native.returncode, 0,
                "Native three-plane cutter failed on the Python reference input. "
                f"stdout={native.stdout[-4000:]}; stderr={native.stderr[-4000:]}",
            )

            python_report = json.loads(
                (outputs["python"] / "cut_report.json").read_text(encoding="utf-8")
            )
            cpp_report = json.loads(
                (outputs["cpp"] / "cut_report.json").read_text(encoding="utf-8")
            )
            cpp_manifest = json.loads(
                (outputs["cpp"] / "region_manifest.json").read_text(encoding="utf-8")
            )
            self.assertEqual(
                python_report["counts"]["source_triangle_count"],
                cpp_report["source_triangle_count"],
            )
            for plane in planes:
                name = plane["name"]
                py_plane = python_report["cutting_planes"][name]
                cpp_plane = cpp_manifest["cutting_planes"][name]
                self.assertEqual(
                    python_report["boundary_vertex_ids"][name],
                    cpp_plane["boundary_vertex_ids"],
                    f"{name}: indexed boundary vertex identities differ",
                )
                self.assertEqual(
                    cpp_report["boundary_vertex_ids"][name],
                    cpp_plane["boundary_vertex_ids"],
                    f"{name}: C++ report and manifest vertex identities differ",
                )
                self.assertEqual(
                    python_report["boundary_edge_ids"][name],
                    cpp_plane["boundary_edge_ids"],
                    f"{name}: indexed boundary edge identities differ",
                )
                self.assertEqual(
                    cpp_report["boundary_edge_ids"][name],
                    cpp_plane["boundary_edge_ids"],
                    f"{name}: C++ report and manifest edge identities differ",
                )
                self.assertEqual(
                    python_report["boundary_vertex_provenance"][name],
                    cpp_report["boundary_vertex_provenance"][name],
                    f"{name}: recursive boundary vertex provenance differs",
                )
                self.assertEqual(
                    py_plane["loop_vertex_count"],
                    cpp_plane["boundary_loop_vertex_count"],
                    f"{name}: boundary-loop vertex counts differ",
                )
                self.assertEqual(
                    py_plane["cap_reused"],
                    cpp_plane["cap_reused_from_source"],
                    f"{name}: source-cap reuse decisions differ",
                )
                self.assertEqual(
                    py_plane["cap_triangle_count"],
                    cpp_plane["cap_triangle_count"],
                    f"{name}: cap triangle counts differ",
                )

            def area(triangles):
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

            for region in ("wall", "left_port", "right_port", "upper_port"):
                py_triangles = read_stl(outputs["python"] / f"{region}.stl")
                cpp_triangles = read_stl(outputs["cpp"] / f"{region}.stl")
                scale = max(area(py_triangles), 1.0)
                self.assertLessEqual(
                    abs(area(py_triangles) - area(cpp_triangles)),
                    scale * 2.0e-5,
                    f"{region}: Python and C++ surface areas differ",
                )

            py_closed = read_stl(outputs["python"] / "closed_surface.stl")
            cpp_closed = read_stl(outputs["cpp"] / "closed_surface.stl")
            py_topology = validate_closed_genus_zero_surface(py_closed, 1.0e-8)
            cpp_topology = validate_closed_genus_zero_surface(cpp_closed, 1.0e-8)
            for topology in (py_topology, cpp_topology):
                self.assertEqual(topology["euler_characteristic"], 2)
                self.assertGreater(topology["signed_volume"], 0.0)
            volume_scale = max(abs(py_topology["signed_volume"]), 1.0)
            self.assertLessEqual(
                abs(py_topology["signed_volume"] - cpp_topology["signed_volume"]),
                volume_scale * 2.0e-5,
                "Python and C++ three-plane retained volumes differ",
            )

    def test_cpp_and_python_zero_inset_reuse_the_same_source_caps(self):
        """Zero-inset parity must reuse the original terminal caps in both cutters."""
        from grid.stl_to_gmsh.run_pipe_geometry_case import discover_geometry_executable

        try:
            executable = discover_geometry_executable()
        except (RuntimeError, FileNotFoundError) as error:
            self.skipTest(f"Prebuilt OneFLOW_Geometry_CLI is unavailable: {error}")

        xs = [point[0] for triangle in self.source for point in triangle]
        left_x, right_x = min(xs), max(xs)
        planes = [
            {"name": "left", "point": [left_x, 0.0, 0.0], "normal": [1.0, 0.0, 0.0],
             "keep_positive": True,
             "boundary": {"subregion_name": "left_port", "parent_region": "inflow"}},
            {"name": "right", "point": [right_x, 0.0, 0.0], "normal": [1.0, 0.0, 0.0],
             "keep_positive": False,
             "boundary": {"subregion_name": "right_port", "parent_region": "outflow"}},
        ]
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            request = root / "zero-inset-request.json"
            request.write_text(json.dumps({
                "schema": "oneflow.generic-multi-plane-cut-request",
                "version": 1,
                "planes": planes,
                "tolerance": 1.0e-8,
                "generate_caps": True,
                "source_vertex_policy": "preserve",
            }), encoding="utf-8")
            outputs = {"python": root / "python", "cpp": root / "cpp"}

            with contextlib.redirect_stdout(io.StringIO()):
                self.assertEqual(cut_surface_main([
                    "--input", str(self.stl),
                    "--output-directory", str(outputs["python"]),
                    "--planes-json", str(request),
                ]), 0)

            native = subprocess.run(
                [str(executable), "cut-request",
                 "--input", str(self.stl),
                 "--output-directory", str(outputs["cpp"]),
                 "--request", str(request)],
                check=False, capture_output=True, text=True,
            )
            self.assertEqual(
                native.returncode, 0,
                "Native zero-inset cutter failed on the Python reference input. "
                f"stdout={native.stdout[-4000:]}; stderr={native.stderr[-4000:]}",
            )

            python_report = json.loads(
                (outputs["python"] / "cut_report.json").read_text(encoding="utf-8")
            )
            cpp_report = json.loads(
                (outputs["cpp"] / "cut_report.json").read_text(encoding="utf-8")
            )
            cpp_manifest = json.loads(
                (outputs["cpp"] / "region_manifest.json").read_text(encoding="utf-8")
            )
            self.assertEqual(
                python_report["counts"]["source_triangle_count"],
                cpp_report["source_triangle_count"],
            )
            for plane in planes:
                name = plane["name"]
                py_plane = python_report["cutting_planes"][name]
                cpp_plane = cpp_manifest["cutting_planes"][name]
                self.assertEqual(
                    python_report["boundary_vertex_ids"][name],
                    cpp_plane["boundary_vertex_ids"],
                    f"{name}: zero-inset boundary vertex identities differ",
                )
                self.assertEqual(
                    cpp_report["boundary_vertex_ids"][name],
                    cpp_plane["boundary_vertex_ids"],
                    f"{name}: zero-inset C++ report and manifest vertex identities differ",
                )
                self.assertEqual(
                    python_report["boundary_edge_ids"][name],
                    cpp_plane["boundary_edge_ids"],
                    f"{name}: zero-inset boundary edge identities differ",
                )
                self.assertEqual(
                    cpp_report["boundary_edge_ids"][name],
                    cpp_plane["boundary_edge_ids"],
                    f"{name}: zero-inset C++ report and manifest edge identities differ",
                )
                self.assertEqual(
                    python_report["boundary_vertex_provenance"][name],
                    cpp_report["boundary_vertex_provenance"][name],
                    f"{name}: zero-inset recursive vertex provenance differs",
                )
                self.assertTrue(
                    py_plane["cap_reused"],
                    f"Python did not reuse the zero-inset {name} source cap",
                )
                self.assertTrue(
                    cpp_plane["cap_reused_from_source"],
                    f"C++ did not reuse the zero-inset {name} source cap",
                )
                self.assertEqual(
                    py_plane["loop_vertex_count"],
                    cpp_plane["boundary_loop_vertex_count"],
                    f"{name}: zero-inset boundary-loop vertex counts differ",
                )
                self.assertEqual(
                    py_plane["cap_triangle_count"],
                    cpp_plane["cap_triangle_count"],
                    f"{name}: zero-inset source-cap triangle counts differ",
                )

            python_closed = read_stl(outputs["python"] / "closed_surface.stl")
            cpp_closed = read_stl(outputs["cpp"] / "closed_surface.stl")
            python_topology = validate_closed_genus_zero_surface(python_closed, 1.0e-8)
            cpp_topology = validate_closed_genus_zero_surface(cpp_closed, 1.0e-8)
            for topology in (python_topology, cpp_topology):
                self.assertEqual(topology["euler_characteristic"], 2)
                self.assertGreater(topology["signed_volume"], 0.0)
            volume_scale = max(abs(python_topology["signed_volume"]), 1.0)
            self.assertLessEqual(
                abs(python_topology["signed_volume"] - cpp_topology["signed_volume"]),
                volume_scale * 2.0e-5,
                "Python and C++ zero-inset retained volumes differ",
            )

    def test_s_bend_cutters_are_cross_checked_on_both_generator_outputs(self):
        """Separate source-mesher differences from Python/C++ cutter differences."""
        from grid.stl_to_gmsh.run_pipe_geometry_case import discover_geometry_executable

        try:
            executable = discover_geometry_executable()
        except (RuntimeError, FileNotFoundError) as error:
            self.skipTest(f"Prebuilt OneFLOW_Geometry_CLI is unavailable: {error}")

        root = Path(__file__).resolve().parents[4]
        geometry_directory = (
            root / "grid" / "stl_to_gmsh" / "3d" / "pipe_bend" / "s_bend"
            / "geometry" / "python"
        )

        def load_module(module_name, path):
            spec = importlib.util.spec_from_file_location(module_name, path)
            self.assertIsNotNone(spec)
            self.assertIsNotNone(spec.loader)
            module = importlib.util.module_from_spec(spec)
            spec.loader.exec_module(module)
            return module

        generator = load_module(
            "oneflow_test_s_bend_generator",
            geometry_directory / "generate_s_bend.py",
        )
        plane_builder = load_module(
            "oneflow_test_s_bend_cut_planes",
            geometry_directory / "cut_planes.py",
        )
        planes = plane_builder.build_s_bend_cut_planes(generator.DEFAULT_PARAMETERS)

        with tempfile.TemporaryDirectory() as directory:
            work = Path(directory)
            python_source = work / "python_source.stl"
            cpp_source = work / "cpp_source.stl"
            generator.generate(python_source)
            native_geometry = subprocess.run(
                [str(executable), "s-bend", "--output", str(cpp_source)],
                check=False, capture_output=True, text=True,
            )
            self.assertEqual(
                native_geometry.returncode, 0,
                "Native S-bend source generation failed: "
                f"stdout={native_geometry.stdout[-3000:]}; "
                f"stderr={native_geometry.stderr[-3000:]}",
            )
            self.assertTrue(cpp_source.is_file())

            source_files = {
                "python_generator": python_source,
                "cpp_generator": cpp_source,
            }
            for source_name, source_path in source_files.items():
                outputs = {}
                for cutter_name in ("python", "cpp"):
                    output = work / f"{source_name}_{cutter_name}"
                    arguments = [
                        "--input", str(source_path),
                        "--output-directory", str(output),
                        "--inlet-point", *(str(value) for value in planes["inlet"]["point"]),
                        "--inlet-normal", *(str(value) for value in planes["inlet"]["normal"]),
                        "--outlet-point", *(str(value) for value in planes["outlet"]["point"]),
                        "--outlet-normal", *(str(value) for value in planes["outlet"]["normal"]),
                        "--inlet-keep", "positive",
                        "--outlet-keep", "negative",
                        "--tolerance", "1e-8",
                    ]
                    if cutter_name == "python":
                        with contextlib.redirect_stdout(io.StringIO()):
                            self.assertEqual(cut_surface_main(arguments), 0)
                    else:
                        native_cut = subprocess.run(
                            [str(executable), "cut", *arguments],
                            check=False, capture_output=True, text=True,
                        )
                        self.assertEqual(
                            native_cut.returncode, 0,
                            f"C++ cutter failed for {source_name}: "
                            f"stdout={native_cut.stdout[-3000:]}; "
                            f"stderr={native_cut.stderr[-3000:]}",
                        )
                    outputs[cutter_name] = output

                python_report = json.loads(
                    (outputs["python"] / "cut_report.json").read_text(encoding="utf-8")
                )
                cpp_report = json.loads(
                    (outputs["cpp"] / "cut_report.json").read_text(encoding="utf-8")
                )
                self.assertEqual(
                    python_report["counts"]["source_triangle_count"],
                    cpp_report["counts"]["source_triangle_count"],
                    f"{source_name}: cutters did not receive the same triangle count",
                )

                python_closed = read_stl(outputs["python"] / "closed_surface.stl")
                cpp_closed = read_stl(outputs["cpp"] / "closed_surface.stl")
                python_topology = validate_closed_genus_zero_surface(python_closed, 1e-8)
                cpp_topology = validate_closed_genus_zero_surface(cpp_closed, 1e-8)
                for topology in (python_topology, cpp_topology):
                    self.assertEqual(topology["euler_characteristic"], 2)
                    self.assertGreater(topology["signed_volume"], 0.0)

                volume_scale = max(abs(python_topology["signed_volume"]), 1.0)
                self.assertLessEqual(
                    abs(python_topology["signed_volume"] - cpp_topology["signed_volume"]),
                    volume_scale * 2e-5,
                    f"{source_name}: Python and C++ retained volumes disagree",
                )

                def surface_area(triangles):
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

                for region in ("wall", "inlet", "outlet"):
                    python_region = read_stl(outputs["python"] / f"{region}.stl")
                    cpp_region = read_stl(outputs["cpp"] / f"{region}.stl")
                    scale = max(surface_area(python_region), 1.0)
                    self.assertLessEqual(
                        abs(surface_area(python_region) - surface_area(cpp_region)),
                        scale * 2e-5,
                        f"{source_name}: Python and C++ {region} areas disagree",
                    )

    def test_cli_can_export_open_surface_when_cap_generation_is_disabled(self):
        with tempfile.TemporaryDirectory() as directory:
            output = Path(directory) / "open_cut"
            with contextlib.redirect_stdout(io.StringIO()):
                self.assertEqual(cut_surface_main([
                    "--input", str(self.stl),
                    "--output-directory", str(output),
                    "--inlet-point", "-1.5", "0", "0",
                    "--inlet-normal", "1", "0", "0",
                    "--outlet-point", "1.5", "0", "0",
                    "--outlet-normal", "1", "0", "0",
                    "--no-generate-caps",
                ]), 0)
            self.assertTrue((output / "cut_surface.stl").is_file())
            self.assertTrue((output / "wall.stl").is_file())
            self.assertFalse((output / "closed_surface.stl").exists())
            self.assertFalse((output / "region_manifest.json").exists())
            report = json.loads((output / "cut_report.json").read_text(encoding="utf-8"))
            self.assertFalse(report["generate_caps"])
            self.assertFalse(report["closed_surface_is_closed"])
            self.assertGreater(report["open_boundary_edge_count"], 0)
            self.assertTrue(report["caps"]["inlet"]["omitted"])
            self.assertTrue(report["caps"]["outlet"]["omitted"])

    def test_nonparallel_cut_planes_are_supported(self):
        result = cut_closed_surface_between_planes(
            self.source, (-1.5,0.0,0.0), (1.0,0.05,0.0),
            (1.5,0.0,0.0), (1.0,-0.05,0.0), tolerance=1.0e-8,
        )
        self.assertGreater(result["inlet_loop_vertex_count"], 3)
        self.assertGreater(result["outlet_loop_vertex_count"], 3)
        validate_closed_genus_zero_surface(result["closed_triangles"], 1.0e-8)


    def test_oblique_cylinder_cut_creates_elliptical_inlet_and_circular_outlet(self):
        config = self.case_config
        planes = config["cutting_planes"]
        inlet, outlet = planes["inlet"], planes["outlet"]
        result = cut_closed_surface_between_planes(
            self.source, tuple(inlet["point"]), tuple(inlet["normal"]),
            tuple(outlet["point"]), tuple(outlet["normal"]),
            tolerance=config["tolerance"],
            inlet_keep_positive=inlet.get("keep_positive", True),
            outlet_keep_positive=outlet.get("keep_positive", False),
        )
        angle = math.radians(inlet["inclination_degrees"])
        major_axis = (-math.sin(angle), math.cos(angle), 0.0)
        minor_axis = (0.0, 0.0, 1.0)
        center = tuple(inlet["point"])

        def semi_extent(loop, axis):
            values = [
                sum((point[i] - center[i]) * axis[i] for i in range(3))
                for point in loop
            ]
            return 0.5 * (max(values) - min(values))

        measured_ratio = (
            semi_extent(result["inlet_loop"], major_axis)
            / semi_extent(result["inlet_loop"], minor_axis)
        )
        expected_ratio = config["analytic_expectation_for_verification_only"][
            "inlet_major_to_minor_ratio"
        ]
        self.assertGreater(measured_ratio, 1.10)
        self.assertAlmostEqual(measured_ratio, expected_ratio, delta=0.04)

        outlet_y = [point[1] for point in result["outlet_loop"]]
        outlet_z = [point[2] for point in result["outlet_loop"]]
        outlet_ratio = (
            (max(outlet_y) - min(outlet_y))
            / (max(outlet_z) - min(outlet_z))
        )
        self.assertAlmostEqual(outlet_ratio, 1.0, delta=0.04)
        topology = validate_closed_genus_zero_surface(
            result["closed_triangles"], config["tolerance"]
        )
        self.assertEqual(topology["euler_characteristic"], 2)
        self.assertGreater(topology["signed_volume"], 0.0)
        self.assertGreater(result["inlet_cap_triangle_count"], 0)
        self.assertGreater(result["outlet_cap_triangle_count"], 0)

    def test_cli_writes_named_surface_regions_and_report(self):
        with tempfile.TemporaryDirectory() as directory:
            output = Path(directory) / "cut"
            source_bytes_before = self.stl.read_bytes()
            arguments = [
                "--input", str(self.stl),
                "--output-directory", str(output),
                "--inlet-point", "-1.5", "0", "0",
                "--inlet-normal", "1", "0", "0",
                "--outlet-point", "1.5", "0", "0",
                "--outlet-normal", "1", "0", "0",
            ]
            with contextlib.redirect_stdout(io.StringIO()):
                self.assertEqual(cut_surface_main(arguments), 0)
            for name in ("wall.stl", "inlet.stl", "outlet.stl", "closed_surface.stl", "cut_report.json"):
                self.assertTrue((output / name).is_file(), name)

            # The source asset is immutable. The new cut planes at +/-1.5
            # create new inflow/outflow faces even though the source shell
            # extends farther to its original end caps.
            self.assertEqual(self.stl.read_bytes(), source_bytes_before)
            inlet_triangles = read_stl(output / "inlet.stl")
            outlet_triangles = read_stl(output / "outlet.stl")
            self.assertTrue(
                all(abs(point[0] + 1.5) <= 1.0e-8
                    for triangle in inlet_triangles for point in triangle)
            )
            self.assertTrue(
                all(abs(point[0] - 1.5) <= 1.0e-8
                    for triangle in outlet_triangles for point in triangle)
            )
            json = __import__("json")
            report = json.loads((output / "cut_report.json").read_text(encoding="utf-8"))
            self.assertFalse(report["analytic_geometry_metadata_read"])
            self.assertEqual(report["operation"], "generic_stl_surface_cut")
            self.assertEqual(report["caps"]["inlet"]["region"], "inflow")
            self.assertEqual(report["caps"]["outlet"]["region"], "outflow")
            self.assertFalse(report["caps"]["inlet"]["reused_from_source"])
            self.assertFalse(report["caps"]["outlet"]["reused_from_source"])
            region_manifest = json.loads(
                (output / "region_manifest.json").read_text(encoding="utf-8")
            )
            self.assertEqual(
                set(region_manifest["regions"]), {"wall", "inflow", "outflow"}
            )
            self.assertEqual(
                sum(item["triangle_count"] for item in region_manifest["regions"].values()),
                report["counts"]["side_triangle_count"]
                + report["counts"]["inlet_cap_triangle_count"]
                + report["counts"]["outlet_cap_triangle_count"],
            )
            closed_triangles = read_stl(output / "closed_surface.stl")
            geo, geometry_report = _region_aware_closed_surface_volume_geo(
                output / "closed_surface.stl",
                closed_triangles,
                {
                    "region_manifest": str(output / "region_manifest.json"),
                    "mesh_size_min": 0.1,
                    "mesh_size_max": 0.2,
                },
                1.0e-8,
                artifact_directory=output / "gmsh_regions",
            )
            self.assertIn("Coherence Mesh;", geo)
            self.assertIn("CreateTopology;", geo)
            self.assertLess(geo.index("CreateTopology;"), geo.index("CreateGeometry;"))
            self.assertIn('Physical Surface("wall")', geo)
            self.assertIn('Physical Surface("inflow")', geo)
            self.assertIn('Physical Surface("outflow")', geo)
            self.assertIn('Physical Volume("fluid_domain")', geo)
            self.assertEqual(
                set(geometry_report["region_triangle_counts"]),
                {"wall", "inflow", "outflow"},
            )

    def test_region_patch_imports_share_one_canonical_coordinate_precision(self):
        # Transform the binary source into non-float32-representable coordinates,
        # then write it as ASCII. Wall subregions are decomposed and rewritten as
        # binary STL while the cut caps originate as ASCII; the converter must
        # canonicalize all patches before asking Gmsh to cohere their nodes.
        transformed = [
            tuple((
                point[0] * 0.0375 + 0.00625,
                point[1] * 0.013,
                point[2] * 0.007,
            ) for point in triangle)
            for triangle in self.source
        ]
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            source_path = root / "scaled_source.stl"
            write_ascii_stl(source_path, transformed, "scaled_source")
            cut_directory = root / "cut"
            with contextlib.redirect_stdout(io.StringIO()):
                self.assertEqual(cut_surface_main([
                    "--input", str(source_path),
                    "--output-directory", str(cut_directory),
                    "--inlet-point", str(0.00625 - 0.5 * 0.0375), "0", "0",
                    "--inlet-normal", "1", "0", "0",
                    "--outlet-point", str(0.00625 + 0.5 * 0.0375), "0", "0",
                    "--outlet-normal", "1", "0", "0",
                    "--tolerance", "1e-8",
                ]), 0)

            closed_path = cut_directory / "closed_surface.stl"
            closed_triangles = read_stl(closed_path)
            source_metrics = validate_closed_genus_zero_surface(
                closed_triangles, 1.0e-8
            )
            artifact_directory = root / "gmsh_import_patches"
            geo, report = _region_aware_closed_surface_volume_geo(
                closed_path,
                closed_triangles,
                {
                    "region_manifest": str(cut_directory / "region_manifest.json"),
                    "mesh_size_min": 0.01,
                    "mesh_size_max": 0.01,
                },
                1.0e-8,
                artifact_directory=artifact_directory,
            )

            merge_paths = [
                Path(line.split('"')[1])
                for line in geo.splitlines()
                if line.startswith("Merge ")
            ]
            self.assertGreaterEqual(len(merge_paths), 3)
            self.assertTrue(all(path.parent == artifact_directory for path in merge_paths))
            normalized_triangles = []
            for path in merge_paths:
                patch = read_stl(path)
                self.assertEqual(path.stat().st_size, 84 + 50 * len(patch))
                normalized_triangles.extend(patch)

            normalized_metrics = validate_closed_genus_zero_surface(
                normalized_triangles, 1.0e-10
            )
            self.assertEqual(normalized_metrics["euler_characteristic"], 2)
            self.assertAlmostEqual(
                normalized_metrics["signed_volume"],
                source_metrics["signed_volume"],
                delta=source_metrics["signed_volume"] * 1.0e-5,
            )
            self.assertEqual(
                report["gmsh_import_stl_encoding"],
                "binary_float32_shared_node_canonicalized",
            )
            self.assertEqual(report["gmsh_import_patch_count"], len(merge_paths))


    @unittest.skipUnless(
        os.environ.get("ONEFLOW_RUN_GMSH_TESTS") == "1"
        and (shutil.which("gmsh") or shutil.which("gmsh.exe")),
        "Set ONEFLOW_RUN_GMSH_TESTS=1 and install Gmsh to run the volume-mesh integration test",
    )
    def test_gmsh_generates_volume_mesh_with_disjoint_named_boundaries(self):
        from grid.stl_to_gmsh.generate_volume_mesh import generate

        gmsh = shutil.which("gmsh") or shutil.which("gmsh.exe")
        with tempfile.TemporaryDirectory() as directory:
            output = Path(directory) / "cut"
            arguments = [
                "--input", str(self.stl),
                "--output-directory", str(output),
                "--inlet-point", "-1.5", "0", "0",
                "--inlet-normal", "1", "0", "0",
                "--outlet-point", "1.5", "0", "0",
                "--outlet-normal", "1", "0", "0",
            ]
            with contextlib.redirect_stdout(io.StringIO()):
                self.assertEqual(cut_surface_main(arguments), 0)

            mesh_path = output / "results" / "pipe.msh"
            report = generate(
                output / "closed_surface.stl",
                mesh_path,
                gmsh,
                mesh_size_min=0.20,
                mesh_size_max=0.30,
            )
            self.assertTrue(report["validated"], report)
            mesh = report["mesh_summary"]
            self.assertGreater(mesh["tetrahedron_elements"], 0)
            self.assertGreater(mesh["triangle_elements"], 0)
            self.assertEqual(
                mesh["tetrahedral_topology"]["surface_triangles"],
                mesh["triangle_elements"],
            )

            groups = {
                (item["dimension"], item["name"]): item["element_count"]
                for item in mesh["physical_groups"]
            }
            expected = {
                (2, "wall"), (2, "inflow"), (2, "outflow"),
                (3, "fluid_domain"),
            }
            self.assertEqual(set(groups), expected)
            for group in expected:
                self.assertGreater(groups[group], 0, group)
            self.assertEqual(
                sum(groups[(2, name)] for name in ("wall", "inflow", "outflow")),
                mesh["triangle_elements"],
                "Every exterior triangle must belong to exactly one named boundary group",
            )


    @unittest.skipUnless(
        os.environ.get("ONEFLOW_RUN_GMSH_TESTS") == "1"
        and (shutil.which("gmsh") or shutil.which("gmsh.exe")),
        "Set ONEFLOW_RUN_GMSH_TESTS=1 and install Gmsh to run the curved-surface integration test",
    )
    def test_gmsh_meshes_blind_non_cylindrical_surface_with_two_cut_loops(self):
        from grid.stl_to_gmsh.generate_volume_mesh import generate

        root = Path(__file__).resolve().parents[4]
        source = (
            root / "grid" / "stl_to_gmsh" / "3d" / "fixtures" / "prolate_spheroid"
            / "automatic_tetrahedra" / "python" / "input" / "model.stl"
        )
        gmsh = shutil.which("gmsh") or shutil.which("gmsh.exe")
        with tempfile.TemporaryDirectory() as directory:
            output = Path(directory) / "cut"
            arguments = [
                "--input", str(source),
                "--output-directory", str(output),
                "--inlet-point", "-2.5", "0", "0",
                "--inlet-normal", "1", "0", "0",
                "--outlet-point", "2.5", "0", "0",
                "--outlet-normal", "1", "0", "0",
            ]
            with contextlib.redirect_stdout(io.StringIO()):
                self.assertEqual(cut_surface_main(arguments), 0)

            manifest = __import__("json").loads(
                (output / "region_manifest.json").read_text(encoding="utf-8")
            )
            self.assertEqual(set(manifest["regions"]), {"wall", "inflow", "outflow"})
            self.assertGreater(manifest["regions"]["wall"]["triangle_count"], 0)

            mesh_path = output / "results" / "curved_shell.msh"
            report = generate(
                output / "closed_surface.stl",
                mesh_path,
                gmsh,
                mesh_size_min=0.10,
                mesh_size_max=0.15,
            )
            self.assertTrue(report["validated"], report)
            mesh = report["mesh_summary"]
            self.assertGreater(mesh["tetrahedron_elements"], 0)
            self.assertGreater(mesh["triangle_elements"], 0)
            groups = {
                (item["dimension"], item["name"]): item["element_count"]
                for item in mesh["physical_groups"]
            }
            expected = {
                (2, "wall"), (2, "inflow"), (2, "outflow"),
                (3, "fluid_domain"),
            }
            self.assertEqual(set(groups), expected)
            for group in expected:
                self.assertGreater(groups[group], 0, group)
            self.assertEqual(
                sum(groups[(2, name)] for name in ("wall", "inflow", "outflow")),
                mesh["triangle_elements"],
                "Every curved-shell exterior triangle must belong to one named boundary group",
            )


    @unittest.skipUnless(
        os.environ.get("ONEFLOW_RUN_GMSH_TESTS") == "1"
        and (shutil.which("gmsh") or shutil.which("gmsh.exe")),
        "Set ONEFLOW_RUN_GMSH_TESTS=1 and install Gmsh for the oblique-cut volume-mesh test",
    )
    def test_gmsh_meshes_oblique_cylinder_with_elliptical_inlet_group(self):
        from grid.stl_to_gmsh.generate_volume_mesh import generate

        config = self.case_config
        planes = config["cutting_planes"]
        with tempfile.TemporaryDirectory() as directory:
            output = Path(directory) / "oblique-cylinder"
            arguments = [
                "--input", str(self.case_directory / "input" / "model.stl"),
                "--output-directory", str(output),
                "--inlet-point", *(str(value) for value in planes["inlet"]["point"]),
                "--inlet-normal", *(str(value) for value in planes["inlet"]["normal"]),
                "--outlet-point", *(str(value) for value in planes["outlet"]["point"]),
                "--outlet-normal", *(str(value) for value in planes["outlet"]["normal"]),
                "--tolerance", str(config["tolerance"]),
            ]
            with contextlib.redirect_stdout(io.StringIO()):
                self.assertEqual(cut_surface_main(arguments), 0)
            report = generate(
                output / "closed_surface.stl",
                output / "results" / "cylinder_oblique_cut.msh",
                shutil.which("gmsh") or shutil.which("gmsh.exe"),
                mesh_size_min=config["volume_mesh"]["mesh_size_min"],
                mesh_size_max=config["volume_mesh"]["mesh_size_max"],
            )
            self.assertTrue(report["validated"], report)
            mesh = report["mesh_summary"]
            self.assertGreater(mesh["tetrahedron_elements"], 0)
            self.assertGreater(mesh["triangle_elements"], 0)
            groups = {
                (item["dimension"], item["name"]): item["element_count"]
                for item in mesh["physical_groups"]
            }
            self.assertEqual(
                set(groups),
                {(2, "wall"), (2, "inflow"), (2, "outflow"), (3, "fluid_domain")},
            )
            self.assertTrue(all(count > 0 for count in groups.values()))
            self.assertEqual(
                sum(groups[(2, name)] for name in ("wall", "inflow", "outflow")),
                mesh["triangle_elements"],
            )

    def test_empty_input_is_rejected(self):
        with self.assertRaises(ValueError):
            cut_closed_surface_between_planes(
                [], (0.,0.,0.), (1.,0.,0.), (1.,0.,0.), (1.,0.,0.)
            )


if __name__ == "__main__":
    unittest.main()
