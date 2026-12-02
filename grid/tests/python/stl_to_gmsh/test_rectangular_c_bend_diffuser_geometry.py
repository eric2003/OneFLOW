from __future__ import annotations
import importlib.util, json, math, tempfile, unittest
from pathlib import Path

ROOT=Path(__file__).resolve().parents[4]
GENERATOR=ROOT/"grid/stl_to_gmsh/3d/variable_section_duct/rectangular_c_bend_diffuser/geometry/python/generate_c_bend.py"
spec=importlib.util.spec_from_file_location("oneflow_c_bend_geometry_test",GENERATOR)
if spec is None or spec.loader is None: raise RuntimeError("Cannot load C-bend geometry generator")
module=importlib.util.module_from_spec(spec); spec.loader.exec_module(module)

class RectangularCBendGeometryTest(unittest.TestCase):
    def test_centreline_endpoints_and_frames(self):
        p=module._validate_parameters(); r=p["centerline_radius"]
        start=module.centreline_frame(r,0.0); end=module.centreline_frame(r,math.pi/2)
        self.assertEqual(start[0],(0.0,0.0,0.0))
        self.assertAlmostEqual(end[0][0],r); self.assertAlmostEqual(end[0][1],r)
        self.assertEqual(start[1],(1.0,0.0,0.0))
        self.assertAlmostEqual(end[1][0],0.0,places=12); self.assertAlmostEqual(end[1][1],1.0)
    def test_piecewise_linear_section_dimensions(self):
        p=module._validate_parameters(); length=p["centerline_radius"]*math.pi/2
        for i in range(5):
            width,height=module.interpolate_section(length*i/4,p["station_width_height_pairs"])
            self.assertAlmostEqual(width,0.05+0.0125*i); self.assertAlmostEqual(height,0.1)
    def test_analytic_volume(self):
        self.assertAlmostEqual(module.analytic_volume(),0.004500331476267379,places=12)
    def test_manual_shell_closed_and_matches_analytic_volume(self):
        vertices,faces,labels=module.build_swept_section_surface(module.build_stations())
        metrics=module.inspect_swept_surface(vertices,faces)
        self.assertTrue(metrics["watertight"],metrics)
        self.assertEqual(set(labels),{"wall","inflow","outflow"})
        self.assertLess(abs(metrics["signed_volume"]-module.analytic_volume())/module.analytic_volume(),0.01)
    def test_stl_regions_and_provenance(self):
        with tempfile.TemporaryDirectory() as temp:
            output=Path(temp)/"c_bend.stl"; result=module.generate(output)
            manifest=json.loads(result["manifest"].read_text(encoding="utf-8"))
            regions=json.loads(result["region_manifest_path"].read_text(encoding="utf-8"))
            self.assertEqual(set(regions["regions"]),{"wall","inflow","outflow"})
            self.assertEqual(sum(x["triangle_count"] for x in regions["regions"].values()),manifest["surface"]["triangle_count"])
            self.assertEqual(manifest["asset_id"],"geometry.variable_section_duct.rectangular_c_bend_diffuser")
            self.assertIn("surface_remeshing",manifest)
    def test_occ_geo_uses_shared_sections_and_named_groups(self):
        geo=module.build_occ_geo(mesh_size=0.02)
        self.assertIn('SetFactory("OpenCASCADE")',geo); self.assertIn("ThruSections(1)",geo)
        for name in ("wall","inflow","outflow"): self.assertIn(f'Physical Surface("{name}"',geo)
        self.assertIn('Physical Volume("fluid_domain"',geo); self.assertNotIn(".stl",geo.lower())
    def test_profile_must_cover_complete_arc(self):
        p=dict(module.DEFAULT_PARAMETERS); p["station_width_height_pairs"]=list(p["station_width_height_pairs"])
        p["station_width_height_pairs"][-1]=(0.61,0.1,0.1)
        with self.assertRaisesRegex(ValueError,"span the complete curved centreline"): module.build_stations(p)

if __name__=="__main__": unittest.main()
