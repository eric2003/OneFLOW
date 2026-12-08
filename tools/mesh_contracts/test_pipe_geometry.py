"""Tests for the reusable pipe geometry family contract."""
import copy
import json
import math
import unittest
from pathlib import Path

try:
    from tools.mesh_contracts.pipe_geometry import (
        PipeGeometryContractError, validate_pipe_geometry_definition,
    )
except ModuleNotFoundError as exc:
    if exc.name != "tools":
        raise
    from pipe_geometry import PipeGeometryContractError, validate_pipe_geometry_definition


EXAMPLES = Path(__file__).parent / "examples"


class PipeGeometryContractTest(unittest.TestCase):
    def load(self, name):
        return json.loads((EXAMPLES / name).read_text(encoding="utf-8"))

    def validate(self, definition):
        return validate_pipe_geometry_definition(definition)

    def test_s_bend_and_variable_diameter_share_one_contract(self):
        a = self.validate(self.load("pipe_s_bend.json"))
        b = self.validate(self.load("pipe_variable_diameter.json"))
        self.assertEqual(a["geometry"]["cross_section"]["parameters"]["profile"], "constant")
        self.assertEqual(b["geometry"]["cross_section"]["parameters"]["profile"], "piecewise_linear")
        self.assertEqual(a["routes"], b["routes"])
        self.assertEqual(a["surface_operations"], b["surface_operations"])
        self.assertEqual(a["stages"], b["stages"])

    def test_generic_planar_cut_is_a_supported_route_and_surface_operation(self):
        s_bend = self.load("pipe_s_bend.json")
        c_bend = self.load("pipe_c_bend_rectangular_diffuser.json")
        self.assertIn("generic_planar_cut", s_bend["surface_operations"])
        self.assertIn("generic_planar_cut", c_bend["routes"])
        self.validate(s_bend)
        self.validate(c_bend)

    def test_rectangular_c_bend_uses_published_experimental_geometry(self):
        d = self.load("pipe_c_bend_rectangular_diffuser.json")
        self.validate(d)
        centerline = d["geometry"]["centerline"]["parameters"]
        section = d["geometry"]["cross_section"]["parameters"]
        self.assertAlmostEqual(centerline["centerline_radius"], 0.382)
        self.assertEqual(centerline["arc_angles_degrees"], [22.5, 22.5, 22.5, 22.5])
        self.assertEqual(centerline["inlet_length"], 0.0)
        self.assertEqual(centerline["outlet_length"], 0.0)
        arc_length = 0.382 * math.pi / 2.0
        pairs = section["station_width_height_pairs"]
        self.assertEqual(len(pairs), 5)
        for index, pair in enumerate(pairs):
            fraction = index / 4.0
            self.assertAlmostEqual(pair[0], arc_length * fraction)
            self.assertAlmostEqual(pair[1], 0.05 + 0.05 * fraction)
            self.assertAlmostEqual(pair[2], 0.1)

    def test_rectangular_c_bend_reference_records_experimental_validation_targets(self):
        d = self.load("pipe_c_bend_rectangular_diffuser.json")
        self.validate(d)
        reference = d["experimental_reference"]
        self.assertEqual(reference["paper"]["title"], "Development of Flow within a Diffusing C-Duct")
        self.assertAlmostEqual(reference["operating_condition"]["reynolds_number"], 2.35e5)
        self.assertAlmostEqual(reference["operating_condition"]["inlet_mean_velocity_m_per_s"], 60.0)
        self.assertAlmostEqual(reference["published_performance"]["static_pressure_recovery_percent"], 52.48)
        self.assertAlmostEqual(reference["published_performance"]["total_pressure_loss_percent"], 15.5)
        self.assertEqual(
            [section["turn_angle_degrees"] for section in reference["measurement_sections"]],
            [0.0, 11.25, 33.75, 56.25, 78.75, 90.0],
        )
        self.assertEqual(reference["measurement_summary"]["wall_pressure_tap_count"], 180)
        self.assertIn("digitized", reference["data_status"].lower())

    def test_planar_arc_length_is_used_for_profile_coverage(self):
        d = self.load("pipe_c_bend_rectangular_diffuser.json")
        pairs = d["geometry"]["cross_section"]["parameters"]["station_width_height_pairs"]
        pairs[-1][0] += 0.1
        with self.assertRaisesRegex(PipeGeometryContractError, "full centerline arc length"):
            self.validate(d)

    def test_polyline_arc_length_is_used_for_profile_coverage(self):
        d = self.load("pipe_variable_diameter.json")
        d["geometry"]["centerline"] = {
            "kind": "polyline", "parameters": {"points": [[0, 0, 0], [3, 0, 0], [3, 4, 0]]}
        }
        d["geometry"]["cross_section"]["parameters"]["station_radius_pairs"] = [
            [0, 0.5], [7, 0.25]
        ]
        self.validate(d)

    def test_origin_is_a_valid_port_coordinate(self):
        d = self.load("pipe_variable_diameter.json")
        self.assertEqual(d["ports"][0]["point"], [0, 0, 0])
        self.validate(d)

    def test_rejects_zero_port_normal(self):
        d = self.load("pipe_s_bend.json")
        d["ports"][0]["normal"] = [0, 0, 0]
        with self.assertRaisesRegex(PipeGeometryContractError, "normal must be non-zero"):
            self.validate(d)

    def test_requires_explicit_units(self):
        d = self.load("pipe_s_bend.json")
        d["units"] = ""
        with self.assertRaisesRegex(PipeGeometryContractError, "units must be explicit"):
            self.validate(d)

    def test_rejects_duplicate_port_roles(self):
        d = self.load("pipe_s_bend.json")
        d["ports"][1]["role"] = "inlet"
        with self.assertRaisesRegex(PipeGeometryContractError, "duplicate port role"):
            self.validate(d)

    def test_requires_both_inlet_and_outlet_roles(self):
        d = self.load("pipe_s_bend.json")
        d["ports"].pop()
        with self.assertRaisesRegex(PipeGeometryContractError, "both inlet and outlet"):
            self.validate(d)

    def test_rejects_non_monotonic_profile(self):
        d = self.load("pipe_variable_diameter.json")
        d["geometry"]["cross_section"]["parameters"]["station_radius_pairs"] = [
            [0, 0.5], [2, 0.4], [1, 0.3], [10, 0.25]
        ]
        with self.assertRaisesRegex(PipeGeometryContractError, "strictly increasing"):
            self.validate(d)

    def test_rejects_profile_not_covering_centerline(self):
        d = self.load("pipe_variable_diameter.json")
        d["geometry"]["cross_section"]["parameters"]["station_radius_pairs"][-1][0] = 9
        with self.assertRaisesRegex(PipeGeometryContractError, "full centerline arc length"):
            self.validate(d)

    def test_rejects_non_positive_radius(self):
        d = self.load("pipe_variable_diameter.json")
        d["geometry"]["cross_section"]["parameters"]["station_radius_pairs"][1][1] = 0
        with self.assertRaisesRegex(PipeGeometryContractError, "must be positive"):
            self.validate(d)

    def test_rejects_non_positive_rectangular_dimension(self):
        d = self.load("pipe_c_bend_rectangular_diffuser.json")
        d["geometry"]["cross_section"]["parameters"]["station_width_height_pairs"][1][1] = 0
        with self.assertRaisesRegex(PipeGeometryContractError, "must be positive"):
            self.validate(d)

    def test_rejects_missing_straight_centerline_parameters(self):
        d = self.load("pipe_variable_diameter.json")
        d["geometry"]["centerline"]["parameters"].pop("length")
        with self.assertRaisesRegex(PipeGeometryContractError, "centerline.length"):
            self.validate(d)

    def test_rejects_unknown_geometry_route(self):
        d = self.load("pipe_s_bend.json")
        d["routes"].append("case_specific_magic")
        with self.assertRaisesRegex(PipeGeometryContractError, "unknown geometry route"):
            self.validate(d)

    def test_rejects_unknown_surface_operation(self):
        d = self.load("pipe_s_bend.json")
        d["surface_operations"].append("case_specific_magic")
        with self.assertRaisesRegex(PipeGeometryContractError, "unknown surface operation"):
            self.validate(d)

    def test_rejects_unknown_cross_section_kind(self):
        d = self.load("pipe_s_bend.json")
        d["geometry"]["cross_section"]["kind"] = "elliptical"
        with self.assertRaisesRegex(PipeGeometryContractError, "unsupported cross-section kind"):
            self.validate(d)

    def test_rejects_stage_reordering(self):
        d = self.load("pipe_s_bend.json")
        d["stages"].reverse()
        with self.assertRaisesRegex(PipeGeometryContractError, "shared order"):
            self.validate(d)

    def test_does_not_mutate_input(self):
        d = self.load("pipe_s_bend.json")
        original = copy.deepcopy(d)
        self.validate(d)
        self.assertEqual(d, original)


if __name__ == "__main__":
    unittest.main()
