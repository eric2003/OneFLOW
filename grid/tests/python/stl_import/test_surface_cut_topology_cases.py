"""Regression tests for plane cuts at triangle interiors and existing topology.

The fixture is a closed, outward-oriented rectangular prism with explicit
axial station rings.  It deliberately exercises cuts that pass through
triangle interiors, an existing vertex, an existing edge, and complete
station rings.
"""
from __future__ import annotations

import contextlib
import io
import json
import math
import struct
import tempfile
import unittest
from pathlib import Path

from grid.stl_to_gmsh.converter import validate_closed_genus_zero_surface
from grid.stl_import.cut_surface_cli import main as cut_surface_main
from grid.stl_import.reader import read_stl
from grid.stl_import.stl_cut_contracts import StlCutPlane, StlCutRequest
from grid.stl_import.stl_cutters import PlaneSetStlCutter
from grid.stl_import.surface_cut import (
    _clip_polygon,
    cut_closed_surface_between_planes,
    cut_closed_surface_by_planes,
)
from grid.stl_import.surface_regions import write_ascii_stl, write_multi_cut_artifacts


TOLERANCE = 1.0e-9


def _rectangular_prism() -> tuple[list[tuple], list[list[tuple]]]:
    """Return a 3-by-2-by-1 prism shell and its four axial station rings."""
    xs = (0.0, 1.0, 2.0, 3.0)
    rings = [
        [(x, 0.0, 0.0), (x, 2.0, 0.0), (x, 2.0, 1.0), (x, 0.0, 1.0)]
        for x in xs
    ]
    triangles = []
    for station in range(len(rings) - 1):
        left, right = rings[station], rings[station + 1]
        for edge in range(4):
            a0 = left[edge]
            b0 = left[(edge + 1) % 4]
            b1 = right[(edge + 1) % 4]
            a1 = right[edge]
            triangles.extend(((a0, b0, b1), (a0, b1, a1)))

    # The ring order is counter-clockwise in the (y,z) plane.  Reverse the
    # inlet cap and retain the ring order for the outlet cap.
    inlet = rings[0]
    outlet = rings[-1]
    triangles.extend(((inlet[0], inlet[2], inlet[1]),
                      (inlet[0], inlet[3], inlet[2])))
    triangles.extend(((outlet[0], outlet[1], outlet[2]),
                      (outlet[0], outlet[2], outlet[3])))
    return triangles, rings


def _triangle_area(triangle: tuple) -> float:
    a, b, c = triangle
    ab = tuple(b[i] - a[i] for i in range(3))
    ac = tuple(c[i] - a[i] for i in range(3))
    cross = (
        ab[1] * ac[2] - ab[2] * ac[1],
        ab[2] * ac[0] - ab[0] * ac[2],
        ab[0] * ac[1] - ab[1] * ac[0],
    )
    return 0.5 * math.sqrt(sum(value * value for value in cross))


def _distance_to_plane(point, origin, normal) -> float:
    return sum((point[i] - origin[i]) * normal[i] for i in range(3))


class SurfaceCutTopologyCoincidenceTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.source, cls.rings = _rectangular_prism()
        source_metrics = validate_closed_genus_zero_surface(cls.source, TOLERANCE)
        if not math.isclose(source_metrics["signed_volume"], 6.0, abs_tol=1.0e-12):
            raise AssertionError(source_metrics)

    def cut(self, inlet_point, inlet_normal, outlet_x=2.5):
        result = cut_closed_surface_between_planes(
            self.source,
            inlet_point,
            inlet_normal,
            (outlet_x, 0.0, 0.0),
            (1.0, 0.0, 0.0),
            tolerance=TOLERANCE,
            inlet_keep_positive=True,
            outlet_keep_positive=False,
        )
        topology = validate_closed_genus_zero_surface(
            result["closed_triangles"], TOLERANCE
        )
        self.assertEqual(topology["euler_characteristic"], 2)
        self.assertGreater(topology["signed_volume"], 0.0)
        self.assertEqual(
            len(result["closed_triangles"]),
            len(set(tuple(sorted(triangle)) for triangle in result["closed_triangles"])),
            "Cutting must not create duplicate facets",
        )
        return result, topology

    def test_boundary_caps_and_side_surface_share_vertex_ids_and_provenance(self):
        result, _ = self.cut((0.5, 0.0, 0.0), (1.0, 0.0, 0.0), 2.5)
        side_edge_counts = {}
        for triangle in result["side_triangle_vertex_ids"]:
            for index in range(3):
                edge = tuple(sorted((triangle[index], triangle[(index + 1) % 3])))
                side_edge_counts[edge] = side_edge_counts.get(edge, 0) + 1

        for name, cap_triangles in result["cap_triangle_vertex_ids"].items():
            cap_edge_counts = {}
            for triangle in cap_triangles:
                for index in range(3):
                    edge = tuple(sorted((triangle[index], triangle[(index + 1) % 3])))
                    cap_edge_counts[edge] = cap_edge_counts.get(edge, 0) + 1
            cap_boundary = {
                edge for edge, count in cap_edge_counts.items() if count == 1
            }
            loop_ids = set(result["boundary_vertex_ids"][name])
            side_boundary = {
                edge for edge, count in side_edge_counts.items()
                if count == 1 and set(edge).issubset(loop_ids)
            }
            self.assertEqual(cap_boundary, side_boundary, name)
            self.assertEqual(
                len(result["boundary_edge_ids"][name]),
                len(result["boundary_vertex_ids"][name]),
            )
            provenance = result["boundary_vertex_provenance"][name]
            self.assertEqual(
                {record["vertex_id"] for record in provenance},
                loop_ids,
            )
            self.assertTrue(all(record["origins"] for record in provenance), name)
            self.assertTrue(
                all(
                    any(
                        origin["kind"] == "source_vertex"
                        or bool(origin.get("parents"))
                        for origin in record["origins"]
                    )
                    for record in provenance
                ),
                name,
            )

    def assert_loop_on_plane(self, loop, point, normal):
        for vertex in loop:
            self.assertLessEqual(
                abs(_distance_to_plane(vertex, point, normal)),
                2.0 * TOLERANCE,
                vertex,
            )

    def test_adjacent_facets_reuse_identical_shared_edge_intersection(self):
        # The same shared edge is traversed in opposite directions by the two
        # facets. Its intersection must be bit-for-bit identical, not merely
        # close enough for a later tolerance-based weld.
        first = ((-1.0, 0.0, 0.0), (1.0, 0.0, 0.0), (0.0, 1.0, 0.0))
        second = ((1.0, 0.0, 0.0), (-1.0, 0.0, 0.0), (0.0, -1.0, 0.0))
        clipped = [
            _clip_polygon(list(triangle), (0.0, 0.0, 0.0),
                          (1.0, 0.0, 0.0), True, TOLERANCE)
            for triangle in (first, second)
        ]
        shared = set(clipped[0]).intersection(clipped[1])
        self.assertIn((0.0, 0.0, 0.0), shared)
        self.assertEqual(
            sum(point == (0.0, 0.0, 0.0) for polygon in clipped for point in polygon),
            2,
            "Both facets must reference the same canonical intersection coordinate",
        )

    def test_plane_through_triangle_interiors(self):
        result, topology = self.cut((0.5, 0.0, 0.0), (1.0, 0.0, 0.0))
        self.assertAlmostEqual(topology["signed_volume"], 4.0, delta=1.0e-10)
        self.assert_loop_on_plane(
            result["inlet_loop"], (0.5, 0.0, 0.0), (1.0, 0.0, 0.0)
        )
        self.assertAlmostEqual(
            sum(_triangle_area(t) for t in result["inlet_cap_triangles"]),
            2.0,
            delta=1.0e-10,
        )

    def test_plane_through_an_existing_vertex(self):
        # Only (1, 0, 0) among the source vertices lies on this plane.
        point, normal = (1.0, 0.0, 0.0), (1.0, 0.7, 0.3)
        result, topology = self.cut(point, normal)
        coincident = {
            vertex
            for triangle in self.source
            for vertex in triangle
            if abs(_distance_to_plane(vertex, point, normal)) <= TOLERANCE
        }
        self.assertEqual(coincident, {(1.0, 0.0, 0.0)})
        self.assert_loop_on_plane(result["inlet_loop"], point, normal)
        self.assertGreater(topology["signed_volume"], 0.0)
        self.assertGreater(result["inlet_cap_triangle_count"], 0)

    def test_plane_coincident_with_an_existing_mesh_edge(self):
        # The plane contains the complete source edge from (1,0,0) to (1,0,1).
        point, normal = (1.0, 0.0, 0.0), (1.0, 0.7, 0.0)
        result, topology = self.cut(point, normal)
        coincident_edges = set()
        for triangle in self.source:
            for index in range(3):
                a, b = triangle[index], triangle[(index + 1) % 3]
                if (
                    abs(_distance_to_plane(a, point, normal)) <= TOLERANCE
                    and abs(_distance_to_plane(b, point, normal)) <= TOLERANCE
                ):
                    coincident_edges.add(tuple(sorted((a, b))))
        self.assertIn(
            tuple(sorted(((1.0, 0.0, 0.0), (1.0, 0.0, 1.0)))),
            coincident_edges,
        )
        self.assert_loop_on_plane(result["inlet_loop"], point, normal)
        self.assertGreater(topology["signed_volume"], 0.0)
        self.assertGreater(result["inlet_cap_triangle_count"], 0)

    def test_outlet_plane_through_an_existing_vertex(self):
        # Keep the inlet and outlet planes disjoint inside the source shell;
        # the outlet still passes exactly through an existing source vertex.
        point, normal = (2.0, 0.0, 0.0), (1.0, 0.7, 0.3)
        result = cut_closed_surface_between_planes(
            self.source,
            (0.2, 0.0, 0.0),
            (1.0, 0.0, 0.0),
            point,
            normal,
            tolerance=TOLERANCE,
            inlet_keep_positive=True,
            outlet_keep_positive=False,
        )
        topology = validate_closed_genus_zero_surface(
            result["closed_triangles"], TOLERANCE
        )
        self.assertEqual(topology["euler_characteristic"], 2)
        self.assertGreater(topology["signed_volume"], 0.0)
        self.assert_loop_on_plane(result["outlet_loop"], point, normal)
        self.assertGreater(result["outlet_cap_triangle_count"], 0)

    def test_outlet_plane_coincident_with_an_existing_mesh_edge(self):
        point, normal = (2.0, 0.0, 0.0), (1.0, 0.7, 0.0)
        result = cut_closed_surface_between_planes(
            self.source,
            (0.5, 0.0, 0.0),
            (1.0, 0.0, 0.0),
            point,
            normal,
            tolerance=TOLERANCE,
            inlet_keep_positive=True,
            outlet_keep_positive=False,
        )
        topology = validate_closed_genus_zero_surface(
            result["closed_triangles"], TOLERANCE
        )
        self.assertEqual(topology["euler_characteristic"], 2)
        self.assertGreater(topology["signed_volume"], 0.0)
        self.assert_loop_on_plane(result["outlet_loop"], point, normal)
        self.assertGreater(result["outlet_cap_triangle_count"], 0)

    def test_existing_terminal_caps_are_reused_without_duplicate_caps(self):
        result = cut_closed_surface_between_planes(
            self.source,
            (0.0, 0.0, 0.0),
            (1.0, 0.0, 0.0),
            (3.0, 0.0, 0.0),
            (1.0, 0.0, 0.0),
            tolerance=TOLERANCE,
            inlet_keep_positive=True,
            outlet_keep_positive=False,
        )
        topology = validate_closed_genus_zero_surface(
            result["closed_triangles"], TOLERANCE
        )
        self.assertTrue(result["inlet_cap_reused"])
        self.assertTrue(result["outlet_cap_reused"])
        self.assertEqual(result["inlet_cap_triangle_count"], 2)
        self.assertEqual(result["outlet_cap_triangle_count"], 2)
        self.assertEqual(result["side_triangle_count"], 24)
        self.assertEqual(len(result["closed_triangles"]), len(self.source))
        self.assertEqual(topology["euler_characteristic"], 2)
        self.assertAlmostEqual(topology["signed_volume"], 6.0, delta=1.0e-10)
        self.assertEqual(
            len(result["closed_triangles"]),
            len(set(tuple(sorted(triangle)) for triangle in result["closed_triangles"])),
            "Reusing an existing cap must not append a duplicate cap",
        )

    def test_existing_inlet_cap_can_be_reused_while_outlet_is_generated(self):
        result = cut_closed_surface_between_planes(
            self.source,
            (0.0, 0.0, 0.0),
            (1.0, 0.0, 0.0),
            (2.5, 0.0, 0.0),
            (1.0, 0.0, 0.0),
            tolerance=TOLERANCE,
            inlet_keep_positive=True,
            outlet_keep_positive=False,
        )
        topology = validate_closed_genus_zero_surface(
            result["closed_triangles"], TOLERANCE
        )
        self.assertTrue(result["inlet_cap_reused"])
        self.assertFalse(result["outlet_cap_reused"])
        self.assertAlmostEqual(topology["signed_volume"], 5.0, delta=1.0e-10)
        self.assertTrue(all(
            abs(point[0] - 2.5) <= TOLERANCE
            for triangle in result["outlet_cap_triangles"] for point in triangle
        ))

    def test_float32_quantized_terminal_cap_can_be_snapped_explicitly(self):
        # Binary STL stores coordinates as float32. The exact benchmark plane
        # x=-1.22 is therefore represented by the nearest float32 coordinate,
        # -1.2200000286..., which must be treated as the same terminal plane.
        source = [
            tuple(
                (
                    struct.unpack("<f", struct.pack("<f", point[0] - 1.22))[0],
                    point[1],
                    point[2],
                )
                for point in triangle
            )
            for triangle in self.source
        ]
        result = cut_closed_surface_between_planes(
            source,
            (-1.22, 0.0, 0.0),
            (1.0, 0.0, 0.0),
            (1.5, 0.0, 0.0),
            (1.0, 0.0, 0.0),
            tolerance=1.0e-7,
            inlet_keep_positive=True,
            outlet_keep_positive=False,
            source_vertex_policy="snap",
        )
        topology = validate_closed_genus_zero_surface(
            result["closed_triangles"], 1.0e-7
        )
        self.assertTrue(result["inlet_cap_reused"])
        self.assertFalse(result["outlet_cap_reused"])
        self.assertTrue(
            all(
                abs(point[0] + 1.22) <= 1.0e-12
                for triangle in result["inlet_cap_triangles"]
                for point in triangle
            )
        )
        self.assertGreater(
            min(_triangle_area(triangle) for triangle in result["closed_triangles"]),
            1.0e-12,
        )
        self.assertAlmostEqual(topology["signed_volume"], 5.44, delta=1.0e-6)

    def test_float32_quantized_terminal_cap_preserves_original_source_vertices(self):
        source = [
            tuple(
                (
                    struct.unpack("<f", struct.pack("<f", point[0] - 1.22))[0],
                    point[1],
                    point[2],
                )
                for point in triangle
            )
            for triangle in self.source
        ]
        result = cut_closed_surface_between_planes(
            source,
            (-1.22, 0.0, 0.0),
            (1.0, 0.0, 0.0),
            (1.5, 0.0, 0.0),
            (1.0, 0.0, 0.0),
            tolerance=1.0e-7,
            inlet_keep_positive=True,
            outlet_keep_positive=False,
            source_vertex_policy="preserve",
        )
        source_cap_vertices = {
            point for triangle in source for point in triangle
            if abs(point[0] + 1.22) <= 1.0e-7
        }
        output_cap_vertices = {
            point for triangle in result["inlet_cap_triangles"] for point in triangle
        }
        self.assertTrue(result["inlet_cap_reused"])
        self.assertEqual(output_cap_vertices, source_cap_vertices)
        self.assertTrue(any(abs(point[0] + 1.22) > 1.0e-12
                            for point in output_cap_vertices))
        topology = validate_closed_genus_zero_surface(
            result["closed_triangles"], 1.0e-7
        )
        self.assertEqual(topology["euler_characteristic"], 2)
        self.assertGreater(topology["signed_volume"], 0.0)

    def test_cut_plane_inside_source_is_not_moved_to_port_end(self):
        # The original inlet is at x=0, but this case deliberately cuts at x=1.
        # The generated cap must remain at x=1 rather than moving to the port.
        result, _ = self.cut((1.0, 0.0, 0.0), (1.0, 0.0, 0.0), outlet_x=2.5)
        self.assertFalse(result["inlet_cap_reused"])
        self.assertTrue(all(
            abs(point[0] - 1.0) <= TOLERANCE
            for triangle in result["inlet_cap_triangles"] for point in triangle
        ))

    def test_plane_coincident_with_an_existing_station_ring(self):
        result, topology = self.cut((1.0, 0.0, 0.0), (1.0, 0.0, 0.0), outlet_x=2.0)
        self.assertEqual(set(result["inlet_loop"]), set(self.rings[1]))
        self.assertEqual(set(result["outlet_loop"]), set(self.rings[2]))
        self.assertEqual(result["inlet_cap_triangle_count"], 2)
        self.assertEqual(result["outlet_cap_triangle_count"], 2)
        self.assertAlmostEqual(
            sum(_triangle_area(t) for t in result["inlet_cap_triangles"]),
            2.0,
            delta=1.0e-10,
        )
        self.assertAlmostEqual(
            sum(_triangle_area(t) for t in result["outlet_cap_triangles"]),
            2.0,
            delta=1.0e-10,
        )
        self.assertAlmostEqual(topology["signed_volume"], 2.0, delta=1.0e-10)


    def test_three_planes_coincident_with_existing_source_faces_reuse_all_caps(self):
        # The two terminal caps and the y=0 side face are all complete source
        # faces. Treating the third face as a cut plane must reuse it just like
        # the two axial caps; no duplicate cap triangles may be appended.
        planes = [
            {
                "name": "inlet",
                "point": (0.0, 0.0, 0.0),
                "normal": (1.0, 0.0, 0.0),
                "keep_positive": True,
            },
            {
                "name": "outlet",
                "point": (3.0, 0.0, 0.0),
                "normal": (1.0, 0.0, 0.0),
                "keep_positive": False,
            },
            {
                "name": "branch",
                "point": (0.0, 0.0, 0.0),
                "normal": (0.0, 1.0, 0.0),
                "keep_positive": True,
            },
        ]
        result = cut_closed_surface_by_planes(
            self.source, planes, tolerance=TOLERANCE, generate_caps=True
        )
        topology = validate_closed_genus_zero_surface(
            result["closed_triangles"], TOLERANCE
        )

        self.assertTrue(result["closed_surface_is_closed"])
        self.assertEqual(topology["euler_characteristic"], 2)
        self.assertAlmostEqual(topology["signed_volume"], 6.0, delta=1.0e-10)
        self.assertEqual(
            set(result["planes"]),
            {"inlet", "outlet", "branch"},
        )
        for name in ("inlet", "outlet", "branch"):
            with self.subTest(plane=name):
                report = result["planes"][name]
                self.assertTrue(report["cap_reused"])
                self.assertFalse(report["cap_generated"])
                self.assertFalse(report["cap_omitted"])
                self.assertGreaterEqual(report["loop_vertex_count"], 4)
                self.assertGreater(report["cap_triangle_count"], 0)

        self.assertEqual(len(result["closed_triangles"]), len(self.source))
        self.assertEqual(
            len(result["closed_triangles"]),
            len(set(tuple(sorted(triangle)) for triangle in result["closed_triangles"])),
            "Three-plane source-face reuse must not duplicate any facets",
        )




    def test_three_independent_ports_on_blind_t_junction_fixture(self):
        fixture = (
            Path(__file__).resolve().parents[4]
            / "tests" / "fixtures" / "geometry"
            / "three_port_rectangular_tee.stl"
        )
        source = read_stl(fixture)
        source_topology = validate_closed_genus_zero_surface(source, TOLERANCE)
        self.assertEqual(source_topology["euler_characteristic"], 2)
        self.assertAlmostEqual(
            source_topology["signed_volume"], 12.0, delta=1.0e-9
        )
        records = [
            {
                "name": "main_left_inflow",
                "point": (-2.0, 0.0, 0.0),
                "normal": (1.0, 0.0, 0.0),
                "keep_positive": True,
            },
            {
                "name": "branch_inflow",
                "point": (0.0, 2.0, 0.0),
                "normal": (0.0, 1.0, 0.0),
                "keep_positive": False,
            },
            {
                "name": "main_right_outflow",
                "point": (2.0, 0.0, 0.0),
                "normal": (1.0, 0.0, 0.0),
                "keep_positive": False,
            },
        ]
        request = StlCutRequest(
            planes=tuple(
                StlCutPlane(
                    name=item["name"],
                    point=item["point"],
                    normal=item["normal"],
                    keep_positive=item["keep_positive"],
                )
                for item in records
            ),
            tolerance=TOLERANCE,
        )
        reference = cut_closed_surface_by_planes(
            source, records, tolerance=TOLERANCE, generate_caps=True
        )
        typed = PlaneSetStlCutter().execute(source, request)
        topology = validate_closed_genus_zero_surface(
            typed.closed_triangles, TOLERANCE
        )

        self.assertTrue(typed.closed_surface_is_closed)
        self.assertEqual(topology["euler_characteristic"], 2)
        self.assertAlmostEqual(topology["signed_volume"], 12.0, delta=1.0e-9)
        self.assertEqual(typed.side_triangles, tuple(reference["side_triangles"]))
        self.assertEqual(typed.closed_triangles, tuple(reference["closed_triangles"]))
        self.assertEqual(
            {name: len(cap) for name, cap in typed.cap_triangles.items()},
            {name: len(cap) for name, cap in reference["cap_triangles"].items()},
        )
        self.assertEqual(
            {name: report.loop_vertex_count
             for name, report in typed.plane_reports.items()},
            {name: report["loop_vertex_count"]
             for name, report in reference["planes"].items()},
        )
        self.assertEqual(
            {name: report.cap_reused
             for name, report in typed.plane_reports.items()},
            {name: report["cap_reused"]
             for name, report in reference["planes"].items()},
        )

    def test_zero_and_inset_three_port_cuts_are_both_retained_and_distinguishable(self):
        # Keep the exact-terminal-face case as a permanent baseline. The
        # comparison case moves each plane 0.5 model units into the same blind
        # three-port source shell; it must generate new caps rather than reuse
        # the source terminal faces.
        fixture = (
            Path(__file__).resolve().parents[4]
            / "tests" / "fixtures" / "geometry"
            / "three_port_rectangular_tee.stl"
        )
        source = read_stl(fixture)
        zero_inset_planes = [
            {
                "name": "main_left_inflow",
                "point": (-2.0, 0.0, 0.0),
                "normal": (1.0, 0.0, 0.0),
                "keep_positive": True,
            },
            {
                "name": "branch_inflow",
                "point": (0.0, 2.0, 0.0),
                "normal": (0.0, 1.0, 0.0),
                "keep_positive": False,
            },
            {
                "name": "main_right_outflow",
                "point": (2.0, 0.0, 0.0),
                "normal": (1.0, 0.0, 0.0),
                "keep_positive": False,
            },
        ]
        inset_planes = [
            {**plane, "point": (
                plane["point"][0] + (0.5 if plane["name"] == "main_left_inflow"
                                     else -0.5 if plane["name"] == "main_right_outflow"
                                     else 0.0),
                plane["point"][1] - (0.5 if plane["name"] == "branch_inflow" else 0.0),
                plane["point"][2],
            )}
            for plane in zero_inset_planes
        ]

        zero_result = cut_closed_surface_by_planes(
            source, zero_inset_planes, tolerance=TOLERANCE, generate_caps=True
        )
        inset_result = cut_closed_surface_by_planes(
            source, inset_planes, tolerance=TOLERANCE, generate_caps=True
        )

        for label, result in (("zero_inset", zero_result), ("inset", inset_result)):
            with self.subTest(case=label):
                self.assertTrue(result["closed_surface_is_closed"])
                topology = validate_closed_genus_zero_surface(
                    result["closed_triangles"], TOLERANCE
                )
                self.assertEqual(topology["euler_characteristic"], 2)
                self.assertGreater(topology["signed_volume"], 0.0)
                self.assertEqual(
                    len(result["closed_triangles"]),
                    len(set(tuple(sorted(triangle))
                            for triangle in result["closed_triangles"])),
                    "Cut must not introduce duplicate facets",
                )
                self.assertEqual(set(result["planes"]), {
                    "main_left_inflow", "branch_inflow", "main_right_outflow",
                })

        for name in ("main_left_inflow", "branch_inflow", "main_right_outflow"):
            with self.subTest(plane=name):
                self.assertTrue(zero_result["planes"][name]["cap_reused"])
                self.assertFalse(zero_result["planes"][name]["cap_generated"])
                self.assertFalse(inset_result["planes"][name]["cap_reused"])
                self.assertTrue(inset_result["planes"][name]["cap_generated"])
                self.assertGreater(zero_result["planes"][name]["loop_vertex_count"], 0)
                self.assertGreater(inset_result["planes"][name]["loop_vertex_count"], 0)

        zero_volume = validate_closed_genus_zero_surface(
            zero_result["closed_triangles"], TOLERANCE
        )["signed_volume"]
        inset_volume = validate_closed_genus_zero_surface(
            inset_result["closed_triangles"], TOLERANCE
        )["signed_volume"]
        self.assertLess(
            inset_volume, zero_volume,
            "Moving all three port planes inward must reduce the retained fluid volume",
        )

    def test_legacy_two_plane_api_delegates_to_multi_plane_kernel(self):
        inlet_point = (0.5, 0.0, 0.0)
        inlet_normal = (1.0, 0.0, 0.0)
        outlet_point = (2.5, 0.0, 0.0)
        outlet_normal = (1.0, 0.0, 0.0)
        records = [
            {
                "name": "inlet",
                "point": inlet_point,
                "normal": inlet_normal,
                "keep_positive": True,
            },
            {
                "name": "outlet",
                "point": outlet_point,
                "normal": outlet_normal,
                "keep_positive": False,
            },
        ]
        shared = cut_closed_surface_by_planes(
            self.source, records, tolerance=TOLERANCE, generate_caps=True
        )
        compatibility = cut_closed_surface_between_planes(
            self.source,
            inlet_point,
            inlet_normal,
            outlet_point,
            outlet_normal,
            tolerance=TOLERANCE,
        )

        self.assertEqual(compatibility["side_triangles"], shared["side_triangles"])
        self.assertEqual(compatibility["closed_triangles"], shared["closed_triangles"])
        self.assertEqual(compatibility["inlet_loop"], shared["boundary_loops"]["inlet"])
        self.assertEqual(compatibility["outlet_loop"], shared["boundary_loops"]["outlet"])
        self.assertEqual(
            compatibility["inlet_cap_triangles"], shared["cap_triangles"]["inlet"]
        )
        self.assertEqual(
            compatibility["outlet_cap_triangles"], shared["cap_triangles"]["outlet"]
        )
        self.assertEqual(
            compatibility["closed_surface_is_closed"],
            shared["closed_surface_is_closed"],
        )

    def test_typed_plane_set_cutter_matches_multi_plane_kernel(self):
        records = [
            {
                "name": "main_left",
                "point": (0.0, 0.0, 0.0),
                "normal": (1.0, 0.0, 0.0),
                "keep_positive": True,
            },
            {
                "name": "main_right",
                "point": (3.0, 0.0, 0.0),
                "normal": (1.0, 0.0, 0.0),
                "keep_positive": False,
            },
            {
                "name": "branch",
                "point": (0.0, 0.0, 0.0),
                "normal": (0.0, 1.0, 0.0),
                "keep_positive": True,
            },
        ]
        request = StlCutRequest(
            planes=tuple(
                StlCutPlane(
                    name=record["name"],
                    point=record["point"],
                    normal=record["normal"],
                    keep_positive=record["keep_positive"],
                )
                for record in records
            ),
            tolerance=TOLERANCE,
        )
        legacy = cut_closed_surface_by_planes(
            self.source, records, tolerance=TOLERANCE, generate_caps=True
        )
        typed = PlaneSetStlCutter().execute(self.source, request)

        self.assertTrue(typed.closed_surface_is_closed)
        self.assertEqual(typed.side_triangles, tuple(legacy["side_triangles"]))
        self.assertEqual(
            typed.closed_triangles, tuple(legacy["closed_triangles"])
        )
        self.assertEqual(
            set(typed.cap_triangles), set(legacy["cap_triangles"])
        )
        self.assertEqual(
            {name: len(cap) for name, cap in typed.cap_triangles.items()},
            {name: len(cap) for name, cap in legacy["cap_triangles"].items()},
        )
        self.assertEqual(
            {name: report.loop_vertex_count
             for name, report in typed.plane_reports.items()},
            {name: report["loop_vertex_count"]
             for name, report in legacy["planes"].items()},
        )

    def test_typed_cut_request_rejects_duplicate_plane_names(self):
        plane = StlCutPlane(
            name="duplicate",
            point=(0.0, 0.0, 0.0),
            normal=(1.0, 0.0, 0.0),
        )
        with self.assertRaisesRegex(ValueError, "unique"):
            StlCutRequest(planes=(plane, plane), tolerance=TOLERANCE)


    def test_region_export_accepts_configured_non_cfd_parent_regions(self):
        wall = [((0.0, 0.0, 0.0), (1.0, 0.0, 0.0), (0.0, 1.0, 0.0))]
        caps = {
            "symmetry_patch": [((0.0, 0.0, 1.0), (1.0, 0.0, 1.0), (0.0, 1.0, 1.0))],
            "farfield_patch": [((0.0, 0.0, 2.0), (1.0, 0.0, 2.0), (0.0, 1.0, 2.0))],
        }
        assignments = {
            "symmetry_patch": "symmetry",
            "farfield_patch": "farfield",
        }
        with tempfile.TemporaryDirectory() as directory:
            output = Path(directory)
            write_multi_cut_artifacts(output, wall, caps, assignments)
            manifest = json.loads(
                (output / "region_manifest.json").read_text(encoding="utf-8")
            )
            self.assertEqual(
                set(manifest["regions"]),
                {"wall", "symmetry", "farfield"},
            )
            self.assertEqual(
                manifest["subregions"]["symmetry_patch"]["parent_region"],
                "symmetry",
            )
            self.assertTrue((output / "symmetry.stl").is_file())
            self.assertTrue((output / "farfield.stl").is_file())

    def test_multi_port_cli_preserves_named_inlet_and_outlet_subregions(self):
        # A closed STL is supplied without geometry or region sidecars. Three
        # independently named cut planes are classified into two aggregate
        # CFD boundary roles: two inflow ports and one outflow port.
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            source_path = root / "source.stl"
            output = root / "cut"
            planes_path = root / "planes.json"
            write_ascii_stl(source_path, self.source, "blind_source")
            source_bytes = source_path.read_bytes()
            planes = [
                {
                    "name": "main_left_inflow",
                    "subregion": "main_left_inflow",
                    "parent_region": "inflow",
                    "point": [0.0, 0.0, 0.0],
                    "normal": [1.0, 0.0, 0.0],
                    "keep_positive": True,
                },
                {
                    "name": "main_right_outflow",
                    "subregion": "main_right_outflow",
                    "parent_region": "outflow",
                    "point": [3.0, 0.0, 0.0],
                    "normal": [1.0, 0.0, 0.0],
                    "keep_positive": False,
                },
                {
                    "name": "branch_inflow",
                    "subregion": "branch_inflow",
                    "parent_region": "inflow",
                    "point": [0.0, 0.0, 0.0],
                    "normal": [0.0, 1.0, 0.0],
                    "keep_positive": True,
                },
            ]
            planes_path.write_text(json.dumps({
                "schema": "oneflow.generic-multi-plane-cut-request",
                "version": 1,
                "tolerance": TOLERANCE,
                "generate_caps": True,
                "planes": planes,
            }), encoding="utf-8")

            with contextlib.redirect_stdout(io.StringIO()):
                self.assertEqual(cut_surface_main([
                    "--input", str(source_path),
                    "--output-directory", str(output),
                    "--planes-json", str(planes_path),
                ]), 0)

            self.assertEqual(source_path.read_bytes(), source_bytes)
            report = json.loads((output / "cut_report.json").read_text(encoding="utf-8"))
            diagnostics_path = output / "surface_cut_diagnostics.json"
            self.assertTrue(diagnostics_path.is_file())
            diagnostics = json.loads(diagnostics_path.read_text(encoding="utf-8"))
            self.assertEqual(diagnostics["schema"], "oneflow.stl-cut-surface-diagnostics")
            self.assertIsInstance(
                report["cut_edge_summary"]["new_cut_plane_edge_count"], int
            )
            self.assertGreater(
                diagnostics["cut_edge_topology"]["unique_edge_count"], 0
            )
            self.assertTrue(all(
                edge["adjacent_triangle_count"] >= 1
                and edge["adjacent_triangle_ids"]
                and edge["adjacent_triangles"]
                for edge in diagnostics["cut_edge_topology"]["edges"]
            ))
            self.assertTrue(report["closed_surface_is_closed"])
            self.assertEqual(report["tolerance"], TOLERANCE)
            self.assertTrue(report["generate_caps"])
            self.assertFalse(report["analytic_geometry_metadata_read"])
            self.assertFalse(report["source_region_manifest_read"])
            self.assertEqual(
                set(report["port_parent_regions"].values()),
                {"inflow", "outflow"},
            )
            manifest = json.loads(
                (output / "region_manifest.json").read_text(encoding="utf-8")
            )
            self.assertEqual(set(manifest["regions"]), {"wall", "inflow", "outflow"})
            self.assertEqual(
                set(manifest["subregions"]),
                {"main_left_inflow", "main_right_outflow", "branch_inflow"},
            )
            self.assertEqual(
                manifest["subregions"]["main_left_inflow"]["parent_region"],
                "inflow",
            )
            self.assertEqual(
                manifest["subregions"]["branch_inflow"]["parent_region"],
                "inflow",
            )
            self.assertEqual(
                manifest["subregions"]["main_right_outflow"]["parent_region"],
                "outflow",
            )
            closed = read_stl(output / "closed_surface.stl")
            topology = validate_closed_genus_zero_surface(closed, TOLERANCE)
            self.assertEqual(topology["euler_characteristic"], 2)
            self.assertAlmostEqual(topology["signed_volume"], 6.0, delta=1.0e-10)


if __name__ == "__main__":
    unittest.main()
