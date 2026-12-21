"""Tests for route-scoped Gmsh topology controls on the 90-degree Manual STL bend."""
from __future__ import annotations

import importlib.util
from pathlib import Path
import unittest

ROOT = Path(__file__).resolve().parents[4]
RUNNER = (
    ROOT / "grid/stl_to_gmsh/3d/pipe_bend/90_degree"
    / "automatic_tetrahedra/run_pipe_bend_case.py"
)
SPEC = importlib.util.spec_from_file_location("pipe_bend_mesh_option_runner", RUNNER)
assert SPEC and SPEC.loader
MODULE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(MODULE)


class PipeBendMeshOptionsTest(unittest.TestCase):
    def test_reparametrize_remains_the_explicit_baseline(self):
        command = MODULE.build_volume_mesh_command(
            "python", Path("generate_volume_mesh.py"), Path("bend.stl"),
            Path("bend.msh"), "gmsh", 0.2,
        )
        self.assertEqual(
            command[command.index("--region-surface-topology") + 1],
            "reparametrize",
        )

    def test_preserve_can_be_selected_without_changing_other_mesh_options(self):
        common = (
            "python", Path("generate_volume_mesh.py"), Path("bend.stl"),
            Path("bend.msh"), "gmsh", 0.2,
        )
        baseline = MODULE.build_volume_mesh_command(*common, "reparametrize")
        preserved = MODULE.build_volume_mesh_command(*common, "preserve")
        self.assertEqual(
            [value for value in baseline if value != "reparametrize"],
            [value for value in preserved if value != "preserve"],
        )
        self.assertEqual(
            preserved[preserved.index("--region-surface-topology") + 1],
            "preserve",
        )

    def test_invalid_topology_mode_is_rejected(self):
        with self.assertRaisesRegex(ValueError, "region_surface_topology"):
            MODULE.build_volume_mesh_command(
                "python", Path("generate_volume_mesh.py"), Path("bend.stl"),
                Path("bend.msh"), "gmsh", 0.2, "automatic",
            )


if __name__ == "__main__":
    unittest.main()
