from __future__ import annotations

import json
import os
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[4]
CONFIG = ROOT / "grid/stl_to_gmsh/3d/variable_section_duct/rectangular_straight_diffuser/geometry/configs/generic.json"


def geometry_executable() -> Path | None:
    configured = os.environ.get("ONEFLOW_GEOMETRY_EXECUTABLE", "").strip()
    candidates = [Path(configured)] if configured else []
    suffix = ".exe" if os.name == "nt" else ""
    for relative in ("build/bin/Debug", "build/bin/Release", "build/bin",
                     "build/Debug", "build/Release", "build", "bin"):
        candidates.append(ROOT / relative / f"OneFLOWGeometry{suffix}")
    located = shutil.which("OneFLOWGeometry") or shutil.which("OneFLOWGeometry.exe")
    if located:
        candidates.append(Path(located))
    return next((p.resolve() for p in candidates if p.expanduser().is_file()), None)


class RectangularDiffuserCppTests(unittest.TestCase):
    def test_native_cpp_sweep_writes_closed_shell_and_named_patches(self):
        executable = geometry_executable()
        if executable is None:
            self.skipTest("OneFLOWGeometry has not been built in this test environment")
        with tempfile.TemporaryDirectory() as temporary:
            output = Path(temporary) / "diffuser.stl"
            subprocess.run([
                str(executable), "rectangular-diffuser",
                "--config", str(CONFIG), "--output", str(output),
            ], cwd=ROOT, check=True, capture_output=True, text=True)
            self.assertTrue(output.is_file())
            manifest = json.loads(output.with_suffix(".geometry.json").read_text(encoding="utf-8"))
            self.assertEqual(manifest["geometry"], "straight_rectangular_diffuser")
            self.assertTrue(manifest["surface"]["watertight"])
            self.assertAlmostEqual(manifest["surface"]["signed_volume"], 0.0003866666666666667, places=9)
            self.assertEqual(manifest["surface"]["triangle_count"], 328)
            regions = json.loads((output.parent / "region_manifest.json").read_text(encoding="utf-8"))
            self.assertEqual(set(regions["regions"]), {"wall", "inflow", "outflow"})
            patches = json.loads((output.parent / "surface_patch_manifest.json").read_text(encoding="utf-8"))
            self.assertEqual(set(patches["patches"]),
                             {"wall_bottom", "wall_right", "wall_top", "wall_left", "inflow", "outflow"})
            for patch in patches["patches"].values():
                self.assertGreater(patch["triangle_count"], 0)
                self.assertTrue((output.parent / patch["file"]).is_file())

    def test_occ_native_cli_uses_the_same_interpolated_sections(self):
        executable = geometry_executable()
        if executable is None:
            self.skipTest("OneFLOWGeometry has not been built in this test environment")
        with tempfile.TemporaryDirectory() as temporary:
            geo = Path(temporary) / "rectangular_diffuser.geo"
            subprocess.run([
                str(executable), "rectangular-diffuser-occ-geo",
                "--config", str(CONFIG), "--output", str(geo),
            ], cwd=ROOT, check=True, capture_output=True, text=True)
            source = geo.read_text(encoding="utf-8")
            self.assertEqual(source.count("Point("), 164)
            self.assertIn("ThruSections(1)", source)
            self.assertIn("};\\noutlet[]", source)
            self.assertNotIn("\\\\n", source)
            self.assertIn('Physical Surface("wall", 1)', source)
            self.assertIn('Physical Surface("inflow", 2)', source)
            self.assertIn('Physical Surface("outflow", 3)', source)
            self.assertIn('Physical Volume("fluid_domain", 1)', source)


if __name__ == "__main__":
    unittest.main()
