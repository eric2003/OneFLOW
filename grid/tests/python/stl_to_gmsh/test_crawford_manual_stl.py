from __future__ import annotations

import json
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[4]
CASE = ROOT / "grid/stl_to_gmsh/3d/pipe_y_junction/crawford_2005"
sys.path.insert(0, str(CASE / "geometry/python"))
sys.path.insert(0, str(CASE / "automatic_tetrahedra/manual_stl/python"))

from source_stl import generate_source_stl
from grid.stl_import.reader import read_stl
from grid.stl_import.validation import analyze_surface
from grid.stl_to_gmsh.converter import convert


def model(configuration: str):
    directions = {
        "leg_1": (-0.8660254037844386, 0.5, 0.0),
        "leg_2": (-0.8660254037844386, -0.5, 0.0),
        "leg_3": (1.0, 0.0, 0.0),
    }
    roles = (
        {"leg_3": "inflow", "leg_1": "outflow", "leg_2": "outflow"}
        if configuration == "dividing"
        else {"leg_1": "inflow", "leg_2": "inflow", "leg_3": "outflow"}
    )
    return (
        {"radius_mm": 10.0, "junction_core_half_length_mm": 20.0},
        {"legs": {key: {"direction": direction, "length_mm": 50.0}
                  for key, direction in directions.items()}},
        {"port_boundary_roles": roles},
    )


class CrawfordManualStlGeneratorTests(unittest.TestCase):
    def test_dividing_source_is_closed_and_has_three_named_ports(self):
        with tempfile.TemporaryDirectory() as temporary:
            output = Path(temporary) / "dividing.stl"
            junction, domain, mapping = model("dividing")
            report = generate_source_stl(output, junction, domain, mapping, 2.5)
            topology = analyze_surface(read_stl(output))
            self.assertEqual(topology.get("status"), "valid")
            self.assertIs(topology.get("closed"), True)
            self.assertIs(topology.get("edge_manifold"), True)
            self.assertIs(topology.get("consistently_oriented"), True)
            self.assertEqual(topology.get("connected_component_count"), 1)
            self.assertGreater(report["triangle_count"], 0)
            manifest = json.loads((output.parent / "region_manifest.json").read_text())
            self.assertEqual(set(manifest["regions"]), {"wall", "inflow", "outflow"})
            self.assertEqual(
                {name: item["parent_region"] for name, item in manifest["subregions"].items()},
                {"leg_1_outflow": "outflow", "leg_2_outflow": "outflow",
                 "leg_3_inflow": "inflow"},
            )

    def test_combining_reverses_only_the_flow_roles(self):
        with tempfile.TemporaryDirectory() as temporary:
            output = Path(temporary) / "combining.stl"
            junction, domain, mapping = model("combining")
            generate_source_stl(output, junction, domain, mapping, 2.5)
            manifest = json.loads((output.parent / "region_manifest.json").read_text())
            self.assertEqual(
                {name: item["parent_region"] for name, item in manifest["subregions"].items()},
                {"leg_1_inflow": "inflow", "leg_2_inflow": "inflow",
                 "leg_3_outflow": "outflow"},
            )

    def test_voxel_wall_is_imported_as_one_connected_gmsh_patch(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            output = root / "dividing.stl"
            junction, domain, mapping = model("dividing")
            generate_source_stl(output, junction, domain, mapping, 2.5)
            sidecar = root / "layout.json"
            sidecar.write_text(json.dumps({
                "volume_mesh": "region_aware_closed_surface_automatic_tetrahedra",
                "mesh_dimension": 3,
                "region_manifest": str(root / "region_manifest.json"),
                "surface_organization": "partitioned",
                "mesh_size_min": 5.0,
                "mesh_size_max": 5.0,
                "surface_angle_degrees": 90.0,
                "region_surface_topology": "reparametrize_uniform",
                "physical_subregions": [
                    "leg_1_outflow", "leg_2_outflow", "leg_3_inflow"
                ],
            }), encoding="utf-8")
            report = convert(output, sidecar, root / "volume.geo")
            self.assertEqual(report["gmsh_import_patch_count"], 4)
            self.assertEqual(report["region_subregion_counts"], {
                "inflow": 1, "outflow": 2
            })
            geo = (root / "volume.geo").read_text(encoding="utf-8")
            self.assertIn("CreateGeometry;", geo)
            self.assertIn("Mesh.MeshSizeFromPoints = 0;", geo)
            self.assertIn("Mesh.MeshSizeExtendFromBoundary = 0;", geo)
            self.assertIn("Mesh.Algorithm3D = 10;", geo)

    def test_rejects_non_positive_source_grid(self):
        junction, domain, mapping = model("dividing")
        with tempfile.TemporaryDirectory() as temporary:
            with self.assertRaisesRegex(ValueError, "grid_size_mm"):
                generate_source_stl(Path(temporary) / "bad.stl", junction, domain, mapping, 0.0)


if __name__ == "__main__":
    unittest.main()
