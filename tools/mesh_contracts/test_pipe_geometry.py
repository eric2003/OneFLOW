"""Tests for the reusable pipe geometry family contract."""
import copy
import json
import unittest
from pathlib import Path

# unittest discovery with -s tools/mesh_contracts imports this as a top-level
# module; direct module execution imports it through the tools namespace.
try:
    from tools.mesh_contracts.pipe_geometry import (
        PipeGeometryContractError,
        validate_pipe_geometry_definition,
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
        with self.assertRaisesRegex(PipeGeometryContractError, "must span the straight centerline"):
            self.validate(d)

    def test_rejects_non_positive_radius(self):
        d = self.load("pipe_variable_diameter.json")
        d["geometry"]["cross_section"]["parameters"]["station_radius_pairs"][1][1] = 0
        with self.assertRaisesRegex(PipeGeometryContractError, "must be positive"):
            self.validate(d)

    def test_rejects_missing_straight_centerline_parameters(self):
        d = self.load("pipe_variable_diameter.json")
        d["geometry"]["centerline"]["parameters"].pop("length")
        with self.assertRaisesRegex(PipeGeometryContractError, "centerline.length"):
            self.validate(d)

    def test_rejects_unknown_geometry_route(self):
        d = self.load("pipe_s_bend.json")
        d["routes"].append("generic_circular_cut")
        with self.assertRaisesRegex(PipeGeometryContractError, "unknown geometry route"):
            self.validate(d)

    def test_rejects_unknown_surface_operation(self):
        d = self.load("pipe_s_bend.json")
        d["surface_operations"].append("case_specific_magic")
        with self.assertRaisesRegex(PipeGeometryContractError, "unknown surface operation"):
            self.validate(d)

    def test_rejects_non_circular_cross_section_until_adapter_exists(self):
        d = self.load("pipe_s_bend.json")
        d["geometry"]["cross_section"]["kind"] = "rectangular"
        with self.assertRaisesRegex(PipeGeometryContractError, "requires a circular"):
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
