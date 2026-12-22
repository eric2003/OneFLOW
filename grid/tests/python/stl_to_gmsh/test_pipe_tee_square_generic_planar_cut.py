from __future__ import annotations
import importlib.util, json, shutil, tempfile, unittest
from pathlib import Path
from grid.stl_to_gmsh.converter import inspect_msh4
ROOT = Path(__file__).resolve().parents[4]
RUNNER = ROOT / "grid/stl_to_gmsh/3d/pipe_tee/square_duct/automatic_tetrahedra/run_square_tee_generic_planar_cut_case.py"
SPEC = importlib.util.spec_from_file_location("square_tee_generic_planar_cut", RUNNER)
assert SPEC and SPEC.loader
MODULE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(MODULE)
CPP_RUNNER = ROOT / "grid/stl_to_gmsh/3d/pipe_tee/square_duct/automatic_tetrahedra/run_square_tee_cpp_case.py"
CPP_SPEC = importlib.util.spec_from_file_location("square_tee_native_cpp", CPP_RUNNER)
assert CPP_SPEC and CPP_SPEC.loader
CPP_MODULE = importlib.util.module_from_spec(CPP_SPEC)
CPP_SPEC.loader.exec_module(CPP_MODULE)
class SquarePipeTeeGenericPlanarCutTest(unittest.TestCase):
    def test_cut_planes_match_all_operating_modes_and_exact_terminal_faces(self):
        points={"main_left":(-2.0,0.0,0.0),"main_right":(2.0,0.0,0.0),"branch":(0.0,0.0,2.5)}
        normals={"main_left":(1.0,0.0,0.0),"main_right":(1.0,0.0,0.0),"branch":(0.0,0.0,1.0)}
        keeps={"main_left":True,"main_right":False,"branch":False}
        regions={
            "main_left_branch_inlets":{"main_left":"inflow","main_right":"outflow","branch":"inflow"},
            "main_inlets":{"main_left":"inflow","main_right":"inflow","branch":"outflow"},
            "branch_inlet":{"main_left":"outflow","main_right":"outflow","branch":"inflow"},
        }
        for mode, expected_regions in regions.items():
            planes=MODULE.build_cut_planes(mode)
            self.assertEqual([p["name"] for p in planes],["main_left","main_right","branch"])
            for plane in planes:
                name=plane["name"]
                self.assertEqual(tuple(plane["point"]),points[name])
                self.assertEqual(tuple(plane["normal"]),normals[name])
                self.assertEqual(plane["keep_positive"],keeps[name])
                self.assertNotIn("parent_region",plane)
                self.assertNotIn("subregion",plane)
            request=MODULE.build_cut_request(mode, 1.0e-8)
            boundaries={plane["name"]:plane.get("boundary") for plane in request["planes"]}
            self.assertEqual(set(boundaries),set(points))
            self.assertNotIn("region_assignments",request)
            for name,parent in expected_regions.items():
                self.assertEqual(boundaries[name]["parent_region"],parent)
                self.assertTrue(boundaries[name]["subregion_name"])
    def test_source_cap_validation_uses_nested_plane_boundaries(self):
        request=MODULE.build_cut_request("main_left_branch_inlets",1.0e-8)
        planes=request["planes"]
        boundaries={plane["name"]:plane["boundary"] for plane in planes}
        self.assertEqual(
            {name:boundary["subregion_name"] for name,boundary in boundaries.items()},
            {"main_left":"main_left_inflow",
             "main_right":"main_right_outflow",
             "branch":"branch_inflow"},
        )
        caps={
            boundary["subregion_name"]:{
                "reused_from_source":True,"generated":False,"omitted":False,
            }
            for boundary in boundaries.values()
        }
        MODULE.validate_source_cap_reuse({"caps":caps},planes)
        with self.assertRaisesRegex(RuntimeError,"Unexpected source-cap reuse"):
            broken=dict(caps)
            broken["branch_inflow"]={"reused_from_source":False}
            MODULE.validate_source_cap_reuse({"caps":broken},planes)
        incomplete=[dict(plane) for plane in planes]
        incomplete[0].pop("boundary")
        with self.assertRaisesRegex(RuntimeError,"nested boundary assignment"):
            MODULE.validate_source_cap_reuse({"caps":caps},incomplete)

    def test_cut_tolerance_is_derived_from_float32_precision_and_local_mesh_scale(self):
        triangles = [
            ((0.0,0.0,0.0),(1.0,0.0,0.0),(0.0,1.0,0.0)),
            ((0.0,0.0,0.0),(0.0,1.0,0.0),(0.0,0.0,1.0)),
            ((0.0,0.0,0.0),(0.0,0.0,1.0),(1.0,0.0,0.0)),
            ((1.0,0.0,0.0),(0.0,0.0,1.0),(0.0,1.0,0.0)),
        ]
        diagnostics = MODULE.derive_cut_tolerance(
            triangles,
            [{"name":"x0","point":[0.0,0.0,0.0],"normal":[1.0,0.0,0.0]}],
        )
        self.assertEqual(diagnostics["coordinate_precision"],"binary_stl_float32")
        self.assertGreater(diagnostics["effective_tolerance"],0.0)
        self.assertLess(diagnostics["effective_tolerance"],
                        0.5 * diagnostics["protected_minimum_feature"])
        self.assertEqual(diagnostics["source_edge_lengths"]["count"],6)
        self.assertGreater(diagnostics["near_plane_edge_lengths"]["x0"]["count"],0)
        self.assertGreater(diagnostics["near_plane_triangle_altitudes"]["x0"]["count"],0)
        self.assertEqual(MODULE.DEFAULT_MESH_SIZE,0.75)
    def test_catalog_registers_python_generic_planar_cut_route(self):
        catalog=json.loads((ROOT/"grid/case_catalog.json").read_text(encoding="utf-8"))
        case=next(x for x in catalog["cases"] if x["id"]=="stl_to_gmsh_pipe_tee_square_duct_generic_planar_cut")
        self.assertEqual(case["geometry_variant"],"square_duct")
        self.assertEqual(case["geometry_source"],"generic_planar_cut")
        self.assertEqual(case["execution"]["kind"],"python")
        self.assertTrue((ROOT/case["execution"]["script"]).is_file())
        expected=json.loads((ROOT/case["directory"]/"expected.json").read_text(encoding="utf-8"))
        self.assertEqual(expected["artifact"]["mesh_file"],"square_tee.msh")
        self.assertEqual(case["required_physical_groups"], expected["physical_groups"])
    @unittest.skipUnless(shutil.which("gmsh"),"Gmsh is required for Generic Planar Cut integration")
    def test_generic_planar_cut_builds_closed_tetrahedral_mesh_and_reuses_all_caps(self):
        with tempfile.TemporaryDirectory() as temporary:
            mesh=MODULE.run_case(Path(temporary),shutil.which("gmsh"),0.75,"main_left_branch_inlets")
            summary=MODULE.inspect_msh4(mesh)
            groups={(x["dimension"],x["name"]) for x in summary["physical_groups"]}
            self.assertEqual(groups,{(2,"wall"),(2,"main_left_inflow"),(2,"main_right_outflow"),(2,"branch_inflow"),(3,"fluid_domain")})
            self.assertGreater(summary["tetrahedron_elements"],0)
            self.assertGreater(summary["triangle_elements"],0)
            report=json.loads(mesh.with_suffix(".geometry-validation.json").read_text(encoding="utf-8"))
            self.assertEqual(report["route"],"generic_planar_cut")
            self.assertEqual(report["geometry_input_policy"],"blind_input_no_geometry_metadata_or_source_region_manifest")
            self.assertEqual(report["boundary_geometry"]["status"],"PASS")
            self.assertAlmostEqual(report["boundary_geometry"]["boundary_area"],26.0,places=7)
            self.assertEqual(report["boundary_geometry"]["coordinate_bounds"],{
                "xmin":-2.0,"xmax":2.0,"ymin":-0.5,"ymax":0.5,"zmin":-0.5,"zmax":2.5})
            caps=report["cut_report"]["caps"]
            self.assertEqual(set(caps),{"main_left_inflow","main_right_outflow","branch_inflow"})
            for name, cap in caps.items():
                with self.subTest(cap=name):
                    self.assertTrue(cap["reused_from_source"])
                    self.assertFalse(cap["generated"])
                    self.assertFalse(cap["omitted"])
            self.assertFalse(report["cut_report"]["analytic_geometry_metadata_read"])
            self.assertFalse(report["cut_report"]["source_region_manifest_read"])
            tolerance = report["cut_report"]["tolerance_derivation"]
            self.assertEqual(tolerance["coordinate_precision"],"binary_stl_float32")
            self.assertLess(tolerance["effective_tolerance"],
                            0.5 * tolerance["protected_minimum_feature"])
    def test_all_square_tee_routes_register_native_cpp_implementations(self):
        catalog = json.loads((ROOT / "grid/case_catalog.json").read_text(encoding="utf-8"))
        routes = {
            "stl_to_gmsh_pipe_tee_square_duct": "manual_stl",
            "stl_to_gmsh_pipe_tee_square_duct_occ_native": "occ_native",
            "stl_to_gmsh_pipe_tee_square_duct_occ_to_stl": "occ_to_stl",
            "stl_to_gmsh_pipe_tee_square_duct_generic_planar_cut": "generic_planar_cut",
        }
        cases = {item["id"]: item for item in catalog["cases"]}
        for case_id, route in routes.items():
            implementations = cases[case_id]["execution"]["implementations"]
            selected = {item["id"]: item for item in implementations}
            self.assertEqual(set(selected), {"python_reference", "hybrid", "native_cpp_geometry"})
            cpp = selected["native_cpp_geometry"]
            self.assertEqual(cpp["kind"], "cpp")
            self.assertEqual(cpp["geometry"], route)
            self.assertEqual(cpp["compiler_standard"], "c++20")
            self.assertTrue((ROOT / cpp["script"]).is_file())

    @unittest.skipUnless(shutil.which("gmsh"), "Gmsh is required for native Manual STL integration")
    def test_native_cpp_manual_stl_completes_all_core_stages(self):
        try:
            geometry_cli = CPP_MODULE.discover_geometry_executable()
        except FileNotFoundError:
            self.skipTest("OneFLOW_Geometry_CLI has not been built")

        with tempfile.TemporaryDirectory() as temporary:
            case_directory = Path(temporary)
            mesh = CPP_MODULE.run_case(
                case_directory,
                gmsh=shutil.which("gmsh"),
                mesh_size=0.75,
                operating_mode="main_left_branch_inlets",
                route="manual_stl",
                executable=geometry_cli,
            )
            summary = inspect_msh4(mesh)
            self.assertGreater(summary["tetrahedron_elements"], 0)
            self.assertGreater(summary["triangle_elements"], 0)
            self.assertEqual(
                {(item["dimension"], item["name"]) for item in summary["physical_groups"]},
                {
                    (2, "wall"), (2, "main_left_inflow"),
                    (2, "main_right_outflow"), (2, "branch_inflow"),
                    (3, "fluid_domain"),
                },
            )

            route_report = json.loads(
                mesh.with_suffix(".geometry-validation.json").read_text(encoding="utf-8")
            )
            self.assertEqual(route_report["route"], "manual_stl")
            self.assertTrue(route_report["validated"])
            self.assertEqual(route_report["boundary_geometry"]["status"], "PASS")
            native_volume_report = route_report["native_volume_mesh_report"]
            self.assertEqual(native_volume_report["status"], "success")
            self.assertTrue(native_volume_report["validated"])

            implementation_id = "stl_to_gmsh.pipe_tee.square_duct.manual_stl"
            for stage in (
                "source_stl_generation",
                "volume_mesh_generation",
                "mesh_validation",
            ):
                with self.subTest(stage=stage):
                    event_path = case_directory / "events" / f"{stage}.events.jsonl"
                    records = [
                        json.loads(line)
                        for line in event_path.read_text(encoding="utf-8").splitlines()
                    ]
                    self.assertEqual({record["language"] for record in records}, {"cpp"})
                    self.assertEqual({record["role"] for record in records}, {"core"})
                    self.assertEqual(
                        {record["implementation_id"] for record in records},
                        {implementation_id},
                    )
                    self.assertEqual(
                        {record["event"] for record in records},
                        {"stage_start", "stage_end"},
                    )
                    self.assertIn(
                        "PASS",
                        {
                            record["status"]
                            for record in records
                            if record["event"] == "stage_end"
                        },
                    )


if __name__ == "__main__":
    unittest.main()
