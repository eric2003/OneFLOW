from __future__ import annotations
import json, math, os, shutil, sys, tempfile, unittest
from pathlib import Path
ROOT=Path(__file__).resolve().parents[4]
sys.path.insert(0,str(ROOT/"grid/stl_to_gmsh/3d/pipe_bend/s_bend/geometry/python"))
from generate_s_bend import DEFAULT_PARAMETERS,build_centerline,build_surface,generate,inspect_surface

class SBendGeometryTest(unittest.TestCase):
    def test_parallel_ends_and_reference_offset(self):
        p=DEFAULT_PARAMETERS
        stations=build_centerline(**{k:p[k] for k in ("centerline_radius","inlet_length","outlet_length","arc_angle_degrees","arc_divisions","inlet_divisions","outlet_divisions")})
        self.assertAlmostEqual(stations[0][1][0],stations[-1][1][0],places=12)
        self.assertAlmostEqual(stations[0][1][1],stations[-1][1][1],places=12)
        expected=2*5.0*(1-math.cos(math.radians(30)))
        self.assertAlmostEqual(stations[-1][0][1],expected,places=12)
        self.assertAlmostEqual(expected/1.0,1.3397459621556136,places=12)

    def test_surface_is_closed_connected_oriented_and_non_degenerate(self):
        vertices,faces,_=build_surface()
        explicit_vertices,explicit_faces,_=build_surface(**DEFAULT_PARAMETERS)
        self.assertEqual(vertices,explicit_vertices)
        self.assertEqual(faces,explicit_faces)
        report=inspect_surface(vertices,faces)
        self.assertTrue(report["watertight"],report)
        self.assertEqual(report["connected_component_count"],1)
        self.assertEqual(report["boundary_or_nonmanifold_edge_count"],0)
        self.assertEqual(report["inconsistently_oriented_edge_count"],0)
        self.assertEqual(report["degenerate_triangle_count"],0)
        self.assertGreater(report["signed_volume"],0)
        analytic=math.pi*.5**2*(6+5.0*math.pi/3)
        self.assertLess(abs(report["signed_volume"]-analytic)/analytic,.03)

    def test_generation_emits_named_regions_and_provenance(self):
        with tempfile.TemporaryDirectory() as temp:
            out=Path(temp)/"s_bend.stl"; result=generate(out)
            for name in ("wall","inflow","outflow"): self.assertTrue((Path(temp)/f"s_bend.{name}.stl").is_file())
            region=json.loads(result["region_manifest_path"].read_text())
            self.assertEqual(set(region["regions"]),{"wall","inflow","outflow"})
            self.assertEqual(sum(x["triangle_count"] for x in region["regions"].values()),result["surface"]["triangle_count"])
            manifest=json.loads(result["manifest"].read_text())
            self.assertEqual(manifest["parameters"]["arc_angle_degrees"],30)
            self.assertAlmostEqual(manifest["parameters"]["centerline_radius"]/(2*manifest["parameters"]["radius"]),5)
            self.assertEqual(manifest["intended_gmsh_physical_groups"]["volume"],["fluid_domain"])

    @unittest.skipUnless(
        os.environ.get("ONEFLOW_RUN_GMSH_TESTS") == "1"
        and (shutil.which("gmsh") or shutil.which("gmsh.exe")),
        "Set ONEFLOW_RUN_GMSH_TESTS=1 and install Gmsh for this integration test",
    )
    def test_gmsh_generates_s_bend_volume_with_named_physical_groups(self):
        from grid.stl_to_gmsh.generate_volume_mesh import generate as generate_volume_mesh

        gmsh = shutil.which("gmsh") or shutil.which("gmsh.exe")
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            stl = root / "input" / "s_bend.stl"
            generate(stl)
            report = generate_volume_mesh(
                stl,
                root / "results" / "s_bend.msh",
                gmsh,
                0.30,
                0.30,
            )
            self.assertEqual(report["stages"]["geometry"]["status"], "PASS")
            self.assertEqual(report["stages"]["gmsh"]["status"], "PASS")
            self.assertEqual(report["stages"]["mesh_structure"]["status"], "PASS")
            self.assertEqual(report["stages"]["physical_groups"]["status"], "PASS")
            self.assertGreater(report["mesh_summary"]["tetrahedron_elements"], 0)
            self.assertGreater(report["mesh_summary"]["triangle_elements"], 0)
            groups = {
                (item["dimension"], item["name"])
                for item in report["mesh_summary"]["physical_groups"]
            }
            self.assertEqual(groups, {
                (2, "wall"),
                (2, "inflow"),
                (2, "outflow"),
                (3, "fluid_domain"),
            })
            counts = {
                (item["dimension"], item["name"]): item.get("element_count", 0)
                for item in report["mesh_summary"]["physical_groups"]
            }
            self.assertTrue(all(counts[group] > 0 for group in groups))

    def test_invalid_parameters_are_rejected(self):
        with self.assertRaisesRegex(ValueError,"centerline_radius must exceed"): build_surface(centerline_radius=.4)
        with self.assertRaisesRegex(ValueError,"arc_angle_degrees"): build_centerline(arc_angle_degrees=90)

if __name__=="__main__": unittest.main()
