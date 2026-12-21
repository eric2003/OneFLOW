from __future__ import annotations

import json
import tempfile
import unittest
from pathlib import Path

from grid.stl_to_gmsh.planar_cut import linear_duct_cut_arguments


class LinearDuctPlanarCutTests(unittest.TestCase):
    def _config(self, directory: Path, *, length=10.0, inlet=0.1, outlet=0.1) -> Path:
        path = directory / "stage.json"
        path.write_text(json.dumps({
            "generator": {"parameters": {"length": length}},
            "surface_cut": {
                "inlet_offset_fraction": inlet,
                "outlet_offset_fraction": outlet,
            },
        }), encoding="utf-8")
        return path

    def test_builds_opposed_end_cuts_from_shared_contract(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            arguments = linear_duct_cut_arguments(
                root / "source.stl", root / "cut", self._config(root),
                geometry_name="Test duct",
            )
        self.assertEqual(arguments[arguments.index("--inlet-point") + 1:][:3], ["1", "0", "0"])
        self.assertEqual(arguments[arguments.index("--outlet-point") + 1:][:3], ["9", "0", "0"])
        self.assertEqual(arguments[-4:], ["--inlet-keep", "positive", "--outlet-keep", "negative"])

    def test_accepts_distinct_cut_planes_with_large_end_offsets(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            config = self._config(root, inlet=0.3, outlet=0.3)
            arguments = linear_duct_cut_arguments(
                root / "source.stl", root / "cut", config, geometry_name="Test duct"
            )
        self.assertEqual(arguments[arguments.index("--inlet-point") + 1], "3")
        self.assertEqual(arguments[arguments.index("--outlet-point") + 1], "7")

    def test_rejects_non_finite_and_invalid_fractions(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            for fraction in (0.0, 0.5, float("nan")):
                config = self._config(root, inlet=fraction)
                with self.subTest(fraction=fraction), self.assertRaisesRegex(ValueError, "fractions"):
                    linear_duct_cut_arguments(root / "source.stl", root / "cut", config, geometry_name="Test duct")


if __name__ == "__main__":
    unittest.main()
