from __future__ import annotations

import importlib.util
import unittest
from pathlib import Path


ROOT = Path(__file__).resolve().parents[4]
RUNNER = (
    ROOT / "grid/stl_to_gmsh/3d/pipe_tee/oecd_nea_vattenfall"
    / "experiments/occ_to_stl_reconstruction/run_case.py"
)
SPEC = importlib.util.spec_from_file_location("oecd_occ_to_stl_reconstruction", RUNNER)
if SPEC is None or SPEC.loader is None:
    raise RuntimeError(f"Cannot load OECD OCC-to-STL reconstruction experiment: {RUNNER}")
MODULE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(MODULE)


class OecdOccToStlReconstructionExperimentTest(unittest.TestCase):
    def test_geometry_contract_uses_benchmark_dimensions_in_metres(self):
        contract = MODULE.load_geometry_contract()
        self.assertEqual(contract["main_diameter"], 0.14)
        self.assertEqual(contract["branch_diameter"], 0.10)
        self.assertEqual(contract["main_inlet_length"], 1.22)
        self.assertEqual(contract["main_outlet_length"], 1.22)
        self.assertEqual(contract["branch_inlet_length"], 0.693)
        self.assertEqual(contract["containment_tolerance_m"], 1.0e-6)

    def test_gmsh_script_uses_classified_whole_shell_and_coarse_mesh(self):
        stl = Path("oecd input.stl")
        source = MODULE.geo_text(stl, 0.015, 0.035)
        self.assertIn("Merge ", source)
        self.assertIn("oecd input.stl", source)
        self.assertIn("CreateTopology;", source)
        self.assertIn("ClassifySurfaces{40*Pi/180, 1, 1, Pi};", source)
        self.assertIn("CreateGeometry;", source)
        self.assertIn("Surface Loop(1) = {surfaceEntities[]};", source)
        self.assertIn("Volume(1) = {1};", source)
        self.assertIn("Mesh.MeshSizeMin = 0.015;", source)
        self.assertIn("Mesh.MeshSizeMax = 0.035;", source)
        self.assertIn("Mesh.MeshSizeFromCurvature = 8;", source)
        self.assertIn("Mesh.MeshSizeExtendFromBoundary = 1;", source)
        self.assertIn("Mesh.Algorithm = 6;", source)
        self.assertIn("Mesh.Algorithm3D = 10;", source)
        self.assertNotIn("Mesh 3;", source)

    def test_raw_discrete_shell_skips_surface_classification_and_reparameterization(self):
        source = MODULE.geo_text(
            Path("oecd input.stl"), 0.015, 0.035, "raw_discrete_shell"
        )
        self.assertIn("CreateTopology;", source)
        self.assertIn("surfaceEntities[] = Surface{:};", source)
        self.assertIn("Surface Loop(1) = {surfaceEntities[]};", source)
        self.assertIn("Volume(1) = {1};", source)
        self.assertNotIn("ClassifySurfaces", source)
        self.assertNotIn("CreateGeometry", source)

    def test_unknown_reconstruction_mode_is_rejected(self):
        with self.assertRaises(ValueError):
            MODULE.geo_text(Path("input.stl"), 0.015, 0.035, "unknown")

    def test_gmsh_command_is_safe_for_headless_ci(self):
        command = MODULE.gmsh_command(
            "gmsh", Path("case.geo"), Path("case.log"), Path("case.msh")
        )
        self.assertEqual(command[0:2], ["gmsh", "case.geo"])
        self.assertIn("-nopopup", command)
        self.assertIn("-3", command)
        self.assertNotIn("-parse_and_exit", command)
        self.assertIn("-log", command)
        self.assertIn("case.log", command)
        self.assertEqual(command[-2:], ["-o", "case.msh"])

    def test_invalid_volume_size_range_is_rejected(self):
        with self.assertRaises(ValueError):
            MODULE.geo_text(Path("input.stl"), 0.035, 0.015)
        with self.assertRaises(ValueError):
            MODULE.geo_text(Path("input.stl"), 0.0, 0.035)


if __name__ == "__main__":
    unittest.main()
