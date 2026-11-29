"""Tests for the reusable pipe geometry family contract."""
import copy
import json
import unittest
from pathlib import Path
from tools.mesh_contracts.pipe_geometry import PipeGeometryContractError, validate_pipe_geometry_definition

EXAMPLES = Path(__file__).parent / "examples"


class PipeGeometryContractTest(unittest.TestCase):
    def load(self, name):
        return json.loads((EXAMPLES / name).read_text(encoding="utf-8"))

    def test_s_bend_and_variable_diameter_share_one_contract(self):
        a = validate_pipe_geometry_definition(self.load("pipe_s_bend.json"))
        b = validate_pipe_geometry_definition(self.load("pipe_variable_diameter.json"))
        self.assertEqual(a["geometry"]["cross_section"]["parameters"]["profile"], "constant")
        self.assertEqual(b["geometry"]["cross_section"]["parameters"]["profile"], "piecewise_linear")
        self.assertEqual(a["routes"], b["routes"])
        self.assertEqual(a["stages"], b["stages"])

    def test_requires_explicit_units(self):
        d = self.load("pipe_s_bend.json"); d["units"] = ""
        with self.assertRaisesRegex(PipeGeometryContractError, "units must be explicit"):
            validate_pipe_geometry_definition(d)

    def test_rejects_duplicate_port_roles(self):
        d = self.load("pipe_s_bend.json"); d["ports"][1]["role"] = "inlet"
        with self.assertRaisesRegex(PipeGeometryContractError, "duplicate port role"):
            validate_pipe_geometry_definition(d)

    def test_rejects_zero_port_normal(self):
        d = self.load("pipe_s_bend.json"); d["ports"][0]["normal"] = [0, 0, 0]
        with self.assertRaisesRegex(PipeGeometryContractError, "must be non-zero"):
            validate_pipe_geometry_definition(d)

    def test_rejects_non_monotonic_profile(self):
        d = self.load("pipe_variable_diameter.json")
        d["geometry"]["cross_section"]["parameters"]["station_radius_pairs"] = [[0,.5],[2,.4],[1,.3]]
        with self.assertRaisesRegex(PipeGeometryContractError, "strictly increasing"):
            validate_pipe_geometry_definition(d)

    def test_rejects_non_positive_radius(self):
        d = self.load("pipe_variable_diameter.json")
        d["geometry"]["cross_section"]["parameters"]["station_radius_pairs"][1][1] = 0
        with self.assertRaisesRegex(PipeGeometryContractError, "must be positive"):
            validate_pipe_geometry_definition(d)

    def test_rejects_unknown_route(self):
        d = self.load("pipe_s_bend.json"); d["routes"].append("case_specific_magic")
        with self.assertRaisesRegex(PipeGeometryContractError, "unknown route"):
            validate_pipe_geometry_definition(d)

    def test_requires_both_inlet_and_outlet_roles(self):
        d = self.load("pipe_s_bend.json")
        d["ports"].pop()
        with self.assertRaisesRegex(PipeGeometryContractError, "both inlet and outlet"):
            validate_pipe_geometry_definition(d)

    def test_rejects_non_circular_cross_section_until_adapter_exists(self):
        d = self.load("pipe_s_bend.json")
        d["geometry"]["cross_section"]["kind"] = "rectangular"
        with self.assertRaisesRegex(PipeGeometryContractError, "requires a circular"):
            validate_pipe_geometry_definition(d)

    def test_rejects_stage_reordering(self):
        d = self.load("pipe_s_bend.json"); d["stages"].reverse()
        with self.assertRaisesRegex(PipeGeometryContractError, "shared order"):
            validate_pipe_geometry_definition(d)

    def test_does_not_mutate_input(self):
        d = self.load("pipe_s_bend.json"); original = copy.deepcopy(d)
        validate_pipe_geometry_definition(d)
        self.assertEqual(d, original)


if __name__ == "__main__":
    unittest.main()
