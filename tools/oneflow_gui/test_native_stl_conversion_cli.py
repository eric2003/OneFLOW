"""Integration tests for the native C++ STL conversion command."""

from __future__ import annotations

import json
import os
import struct
import subprocess
import tempfile
import unittest
from pathlib import Path


ASCII_STL = """solid cli_fixture
facet normal 0 0 1
 outer loop
  vertex 0 0 0
  vertex 1.25 0 0
  vertex 0 2.5 0
 endloop
endfacet
endsolid cli_fixture
"""


class NativeStlConversionCliTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        configured = os.environ.get("ONEFLOW_GEOMETRY_EXECUTABLE", "").strip()
        if not configured:
            raise unittest.SkipTest(
                "ONEFLOW_GEOMETRY_EXECUTABLE is not set; native CLI integration "
                "runs in the C++ build workflow after the executable is built."
            )
        cls.executable = Path(configured).expanduser().resolve()
        if not cls.executable.is_file():
            raise unittest.SkipTest(
                f"Configured native geometry executable does not exist: {cls.executable}"
            )

    def _run(self, source: Path, target: Path, output_format: str) -> subprocess.CompletedProcess[str]:
        return subprocess.run(
            [
                str(self.executable), "convert-stl",
                "--input", str(source),
                "--output", str(target),
                "--format", output_format,
            ],
            check=False,
            capture_output=True,
            text=True,
            timeout=30,
        )

    def test_ascii_to_binary_to_ascii_runs_through_native_cli(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            source = root / "source_ascii.stl"
            binary = root / "converted_binary.stl"
            restored = root / "round_trip_ascii.stl"
            source.write_text(ASCII_STL, encoding="ascii")

            first = self._run(source, binary, "binary")
            self.assertEqual(first.returncode, 0, first.stdout + first.stderr)
            data = binary.read_bytes()
            self.assertEqual(len(data), 134)
            self.assertEqual(struct.unpack("<I", data[80:84])[0], 1)

            second = self._run(binary, restored, "ascii")
            self.assertEqual(second.returncode, 0, second.stdout + second.stderr)
            text = restored.read_text(encoding="ascii")
            self.assertIn("facet normal", text)
            self.assertIn("vertex 1.25 0 0", text)
            self.assertIn("vertex 0 2.5 0", text)

    def test_binary_header_starting_with_solid_is_detected_by_native_cli(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            source_ascii = root / "source.stl"
            binary = root / "solid_header_binary.stl"
            restored = root / "restored.stl"
            source_ascii.write_text(ASCII_STL, encoding="ascii")

            generated = self._run(source_ascii, binary, "binary")
            self.assertEqual(generated.returncode, 0, generated.stdout + generated.stderr)
            payload = bytearray(binary.read_bytes())
            payload[:80] = b"solid binary header".ljust(80, b" ")
            binary.write_bytes(payload)

            converted = self._run(binary, restored, "ascii")
            self.assertEqual(converted.returncode, 0, converted.stdout + converted.stderr)
            self.assertIn("vertex 1.25 0 0", restored.read_text(encoding="ascii"))

    def test_binary_facet_attribute_is_not_silently_discarded_by_cli(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            source_ascii = root / "source.stl"
            binary = root / "attributed_binary.stl"
            ascii_output = root / "lossy_output.stl"
            source_ascii.write_text(ASCII_STL, encoding="ascii")

            generated = self._run(source_ascii, binary, "binary")
            self.assertEqual(generated.returncode, 0, generated.stdout + generated.stderr)
            payload = bytearray(binary.read_bytes())
            payload[-2:] = struct.pack("<H", 0x1234)
            binary.write_bytes(payload)

            converted = self._run(binary, ascii_output, "ascii")
            self.assertNotEqual(converted.returncode, 0)
            self.assertFalse(ascii_output.exists())

    def test_inspect_stl_cli_emits_machine_readable_native_report(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            source = root / "inspection_input.stl"
            report_path = root / "reports" / "inspection.json"
            source.write_text(ASCII_STL, encoding="ascii")

            inspected = subprocess.run(
                [
                    str(self.executable), "inspect-stl",
                    "--input", str(source),
                    "--output", str(report_path),
                    "--topology-weld-tolerance", "1e-8",
                ],
                check=False,
                capture_output=True,
                text=True,
                timeout=30,
            )
            self.assertEqual(inspected.returncode, 0, inspected.stdout + inspected.stderr)
            report = json.loads(inspected.stdout)
            self.assertEqual(report["schema"], "oneflow.stl-inspection-report")
            self.assertEqual(report["version"], 1)
            self.assertEqual(report["triangle_count"], 1)
            self.assertTrue(report["has_bounds"])
            self.assertEqual(report["bounds_min"], [0.0, 0.0, 0.0])
            self.assertEqual(report["bounds_max"], [1.25, 2.5, 0.0])
            self.assertAlmostEqual(report["surface_area"], 1.5625)
            self.assertEqual(report["degenerate_triangle_count"], 0)
            self.assertEqual(report["normal_winding_mismatch_count"], 0)
            self.assertEqual(report["topology_assessment"], "evaluated")
            self.assertAlmostEqual(report["topology_weld_tolerance"], 1.0e-8)
            self.assertEqual(report["topology"]["boundary_edge_count"], 3)
            self.assertEqual(report["topology"]["non_manifold_edge_count"], 0)
            self.assertFalse(report["topology"]["is_closed_two_manifold"])
            self.assertEqual(report["cfd_readiness"], "not_assessed")
            self.assertEqual(json.loads(report_path.read_text(encoding="utf-8")), report)

            binary = root / "inspection_input_binary.stl"
            converted = self._run(source, binary, "binary")
            self.assertEqual(converted.returncode, 0, converted.stdout + converted.stderr)
            binary_inspected = subprocess.run(
                [str(self.executable), "inspect-stl", "--input", str(binary)],
                check=False, capture_output=True, text=True, timeout=30,
            )
            self.assertEqual(
                binary_inspected.returncode, 0,
                binary_inspected.stdout + binary_inspected.stderr,
            )
            binary_report = json.loads(binary_inspected.stdout)
            self.assertEqual(binary_report["triangle_count"], report["triangle_count"])
            self.assertEqual(binary_report["bounds_min"], report["bounds_min"])
            self.assertEqual(binary_report["bounds_max"], report["bounds_max"])
            self.assertAlmostEqual(binary_report["surface_area"], report["surface_area"])

    def test_inspector_preserves_facet_report_when_topology_is_unavailable(self) -> None:
        degenerate_stl = """solid degenerate
facet normal 0 0 1
 outer loop
  vertex 0 0 0
  vertex 1 0 0
  vertex 1 0 0
 endloop
endfacet
endsolid degenerate
"""
        with tempfile.TemporaryDirectory() as directory:
            source = Path(directory) / "degenerate.stl"
            source.write_text(degenerate_stl, encoding="ascii")
            inspected = subprocess.run(
                [str(self.executable), "inspect-stl", "--input", str(source)],
                check=False, capture_output=True, text=True, timeout=30,
            )
            self.assertEqual(inspected.returncode, 0, inspected.stdout + inspected.stderr)
            report = json.loads(inspected.stdout)
            self.assertEqual(report["triangle_count"], 1)
            self.assertEqual(report["degenerate_triangle_count"], 1)
            self.assertEqual(report["topology_assessment"], "unavailable")
            self.assertIn("zero-area", report["topology_error"])
            self.assertFalse(report["topology"]["is_closed_two_manifold"])
            self.assertEqual(report["cfd_readiness"], "not_assessed")

    def test_inspection_report_cannot_overwrite_source_stl(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            source = Path(directory) / "source.stl"
            source.write_text(ASCII_STL, encoding="ascii")
            original = source.read_bytes()
            inspected = subprocess.run(
                [str(self.executable), "inspect-stl", "--input", str(source),
                 "--output", str(source)],
                check=False, capture_output=True, text=True, timeout=30,
            )
            self.assertNotEqual(inspected.returncode, 0)
            self.assertEqual(source.read_bytes(), original)

    def test_cli_rejects_in_place_conversion_and_preserves_source(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            source = Path(directory) / "source.stl"
            source.write_text(ASCII_STL, encoding="ascii")
            original = source.read_bytes()

            converted = self._run(source, source, "binary")
            self.assertNotEqual(converted.returncode, 0)
            self.assertEqual(source.read_bytes(), original)


if __name__ == "__main__":
    unittest.main()
