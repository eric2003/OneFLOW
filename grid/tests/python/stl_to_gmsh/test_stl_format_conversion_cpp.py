from __future__ import annotations

import os
import struct
import subprocess
import tempfile
import unittest
from pathlib import Path

CLI = os.environ.get("ONEFLOW_GEOMETRY_EXECUTABLE", "")
HAS_CLI = bool(CLI and Path(CLI).is_file())


def write_ascii_stl(path: Path) -> None:
    path.write_text(
        "solid conversion_fixture\n"
        "  facet normal 0 0 1\n"
        "    outer loop\n"
        "      vertex 0 0 0\n"
        "      vertex 1 0 0\n"
        "      vertex 0 1 0\n"
        "    endloop\n"
        "  endfacet\n"
        "endsolid conversion_fixture\n",
        encoding="ascii",
    )


def write_binary_stl(path: Path, *, attribute: int = 0) -> None:
    # A legal binary STL header may begin with "solid"; detection must use
    # the declared facet count and exact file length, not the header prefix.
    header = b"solid binary conversion fixture".ljust(80, b"\0")
    triangle = struct.pack(
        "<12fH",
        0.0, 0.0, 1.0,
        0.0, 0.0, 0.0,
        1.0, 0.0, 0.0,
        0.0, 1.0, 0.0,
        attribute,
    )
    path.write_bytes(header + struct.pack("<I", 1) + triangle)


def read_binary_stl(path: Path):
    data = path.read_bytes()
    if len(data) < 84:
        raise AssertionError("binary STL is shorter than its 84-byte header")
    count = struct.unpack_from("<I", data, 80)[0]
    if len(data) != 84 + 50 * count:
        raise AssertionError("binary STL length does not match its facet count")
    records = [
        struct.unpack_from("<12fH", data, 84 + 50 * index)
        for index in range(count)
    ]
    return data[:80], records


def read_ascii_vertices(path: Path):
    values = []
    for line in path.read_text(encoding="ascii").splitlines():
        fields = line.split()
        if fields and fields[0].lower() == "vertex":
            values.extend(float(value) for value in fields[1:])
    return values


@unittest.skipUnless(HAS_CLI, "OneFLOW Geometry CLI is required for native STL conversion tests")
class StlFormatConversionCppTest(unittest.TestCase):
    def convert(self, source: Path, destination: Path, output_format: str):
        return subprocess.run(
            [
                CLI, "convert-stl",
                "--input", str(source),
                "--output", str(destination),
                "--format", output_format,
            ],
            check=False,
            capture_output=True,
            text=True,
        )

    def test_ascii_to_binary_and_binary_to_ascii(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            ascii_source = root / "source_ascii.stl"
            binary_output = root / "converted_binary.stl"
            ascii_output = root / "roundtrip_ascii.stl"
            write_ascii_stl(ascii_source)

            first = self.convert(ascii_source, binary_output, "binary")
            self.assertEqual(first.returncode, 0, first.stdout + first.stderr)
            _header, records = read_binary_stl(binary_output)
            self.assertEqual(len(records), 1)
            self.assertEqual(records[0][-1], 0)

            second = self.convert(binary_output, ascii_output, "ascii")
            self.assertEqual(second.returncode, 0, second.stdout + second.stderr)
            self.assertTrue(ascii_output.read_text(encoding="ascii").startswith("solid "))
            self.assertEqual(
                read_ascii_vertices(ascii_output),
                [0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0],
            )

    def test_binary_header_starting_with_solid_is_detected_as_binary(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            source = root / "solid_header_binary.stl"
            output = root / "converted_ascii.stl"
            write_binary_stl(source)
            result = self.convert(source, output, "ascii")
            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
            self.assertEqual(
                read_ascii_vertices(output),
                [0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0],
            )

    def test_binary_ascii_binary_roundtrip_preserves_triangle_geometry(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            source = root / "source.stl"
            ascii_path = root / "intermediate_ascii.stl"
            result_path = root / "roundtrip_binary.stl"
            write_binary_stl(source)
            first = self.convert(source, ascii_path, "ascii")
            self.assertEqual(first.returncode, 0, first.stdout + first.stderr)
            second = self.convert(ascii_path, result_path, "binary")
            self.assertEqual(second.returncode, 0, second.stdout + second.stderr)
            _source_header, source_records = read_binary_stl(source)
            _result_header, result_records = read_binary_stl(result_path)
            self.assertEqual(len(result_records), len(source_records))
            for source_value, result_value in zip(source_records[0][:12], result_records[0][:12]):
                self.assertAlmostEqual(source_value, result_value, places=6)
            self.assertEqual(result_records[0][-1], 0)

    def test_ascii_conversion_rejects_binary_facet_attributes_without_data_loss(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            source = root / "attributed_binary.stl"
            output = root / "must_not_be_written.stl"
            write_binary_stl(source, attribute=7)
            result = self.convert(source, output, "ascii")
            self.assertNotEqual(result.returncode, 0)
            self.assertIn("cannot preserve", (result.stdout + result.stderr).lower())
            self.assertFalse(output.exists())


if __name__ == "__main__":
    unittest.main()
