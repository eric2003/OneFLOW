from __future__ import annotations
import importlib.util, json, math, os, shutil, sys, tempfile, unittest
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
    def test_generic_planar_cut_is_a_peer_route_with_its_own_plane_adapter(self):
        geometry_dir=GENERATOR.parent
        sys.path.insert(0,str(geometry_dir))
        try:
            from cut_planes import build_c_bend_cut_planes
            planes=build_c_bend_cut_planes(module.DEFAULT_PARAMETERS)
        finally:
            sys.path.pop(0)
        self.assertTrue(planes["inlet"]["keep_positive"])
        self.assertFalse(planes["outlet"]["keep_positive"])
        for port in ("inlet","outlet"):
            self.assertEqual(len(planes[port]["point"]),3)
            self.assertEqual(len(planes[port]["normal"]),3)
            self.assertAlmostEqual(math.sqrt(sum(v*v for v in planes[port]["normal"])),1.0)
        self.assertNotEqual(planes["inlet"]["point"],planes["outlet"]["point"])
        # Cuts must lie between sweep rings, not on the triangulated end rings.
        first_step=math.radians(module.DEFAULT_PARAMETERS["arc_angles_degrees"][0])/module.DEFAULT_PARAMETERS["arc_divisions_per_segment"]
        total_angle=math.radians(sum(module.DEFAULT_PARAMETERS["arc_angles_degrees"]))
        last_step=math.radians(module.DEFAULT_PARAMETERS["arc_angles_degrees"][-1])/module.DEFAULT_PARAMETERS["arc_divisions_per_segment"]
        radius=module.DEFAULT_PARAMETERS["centerline_radius"]
        inlet_expected=module.centreline_frame(radius,0.5*first_step)[0]
        outlet_expected=module.centreline_frame(radius,total_angle-0.5*last_step)[0]
        for actual,expected_point in ((planes["inlet"]["point"],inlet_expected),(planes["outlet"]["point"],outlet_expected)):
            for actual_value,expected_value in zip(actual,expected_point):
                self.assertAlmostEqual(actual_value,expected_value,places=12)

    def test_occ_geo_uses_shared_sections_and_named_groups(self):
        geo=module.build_occ_geo(mesh_size=0.02)
        self.assertIn('SetFactory("OpenCASCADE")',geo); self.assertIn("ThruSections(1)",geo)
        for name in ("wall","inflow","outflow"): self.assertIn(f'Physical Surface("{name}"',geo)
        self.assertIn('Physical Volume("fluid_domain"',geo); self.assertNotIn(".stl",geo.lower())
    def test_profile_must_cover_complete_arc(self):
        p=dict(module.DEFAULT_PARAMETERS); p["station_width_height_pairs"]=list(p["station_width_height_pairs"])
        p["station_width_height_pairs"][-1]=(0.61,0.1,0.1)
        with self.assertRaisesRegex(ValueError,"span the complete curved centreline"): module.build_stations(p)


    @unittest.skipUnless(
        os.environ.get("ONEFLOW_RUN_GMSH_TESTS") == "1" and shutil.which("gmsh"),
        "Gmsh route integration runs in the dedicated geometry CI job",
    )
    def test_all_four_routes_generate_valid_volume_meshes(self):
        geometry_dir=GENERATOR.parent
        case_root=ROOT/"grid/stl_to_gmsh/3d/variable_section_duct/rectangular_c_bend_diffuser"
        expected={(2,"wall"),(2,"inflow"),(2,"outflow"),(3,"fluid_domain")}
        original_path=sys.path[:]
        try:
            sys.path.insert(0,str(geometry_dir))
            for route in ("occ_native","occ_to_stl","manual_stl","generic_planar_cut"):
                route_dir=case_root/route/"automatic_tetrahedra"
                sys.path.insert(0,str(route_dir))
                runner=route_dir/"run_case.py"
                route_spec=importlib.util.spec_from_file_location("oneflow_c_bend_"+route,runner)
                if route_spec is None or route_spec.loader is None:
                    raise RuntimeError("Cannot load route runner: "+str(runner))
                route_module=importlib.util.module_from_spec(route_spec)
                route_spec.loader.exec_module(route_module)
                with tempfile.TemporaryDirectory() as temp:
                    mesh=route_module.run_case(Path(temp),shutil.which("gmsh"),mesh_size=0.05)
                    self.assertTrue(mesh.is_file(),route)
                    report=json.loads(mesh.with_suffix(".route-report.json").read_text(encoding="utf-8"))
                    self.assertTrue(report["validated"],route)
                    self.assertEqual(report["route"],route)
                    if route=="generic_planar_cut":
                        self.assertEqual(report["geometry_source"],"blind-input generic planar-cut route")
                        self.assertTrue(Path(report["source_surface_file"]).is_file())
                        self.assertEqual(Path(report["source_surface_file"]).name,"generic_planar_cut_source.stl")
                        self.assertIsNone(report["gmsh_volume_options"])
                        cut_report_path=Path(report["surface_file"]).parent/"cut_report.json"
                        self.assertTrue(cut_report_path.is_file())
                        cut_report=json.loads(cut_report_path.read_text(encoding="utf-8"))
                        self.assertIsInstance(cut_report,dict)
                    groups={(item["dimension"],item["name"]) for item in report["mesh_summary"]["physical_groups"]}
                    self.assertEqual(groups,expected,route)
                    self.assertGreater(report["mesh_summary"]["tetrahedron_elements"],0,route)
                    self.assertGreater(report["mesh_summary"]["triangle_elements"],0,route)
                    if route=="occ_native":
                        self.assertFalse(report["surface_remeshing"]["applies"])
                    else:
                        self.assertTrue(report["surface_remeshing"]["applies"])
                        self.assertEqual(report["surface_remeshing"]["region_surface_topology"],"reparametrize")
                sys.path.pop(0)
        finally:
            sys.path[:]=original_path

        # Run the same four route contracts through the native C++ producer.
        import subprocess
        from tools.oneflow_gui.executable_discovery import discover_geometry_executable
        cpp_executable=discover_geometry_executable(ROOT)
        for route in ("occ_native","occ_to_stl","manual_stl","generic_planar_cut"):
            cpp_runner=case_root/route/"automatic_tetrahedra"/"cpp"/"run_case.py"
            with tempfile.TemporaryDirectory() as temp:
                completed=subprocess.run(
                    [sys.executable,str(cpp_runner),"--case-directory",temp,"--gmsh",shutil.which("gmsh"),
                     "--mesh-size","0.08","--geometry-executable",str(cpp_executable)],
                    cwd=ROOT,capture_output=True,text=True,timeout=600,
                )
                self.assertEqual(completed.returncode,0,completed.stdout+"\\n"+completed.stderr)
                mesh=Path(temp)/"results"/"rectangular_c_bend_diffuser.msh"
                self.assertTrue(mesh.is_file(),route)
                report=json.loads(mesh.with_suffix(".route-report.json").read_text(encoding="utf-8"))
                self.assertTrue(report["validated"],route)
                self.assertEqual(report["route"],route)
                groups={(item["dimension"],item["name"]) for item in report["mesh_summary"]["physical_groups"]}
                self.assertEqual(groups,expected,route)
                self.assertGreater(report["mesh_summary"]["tetrahedron_elements"],0,route)
                self.assertGreater(report["mesh_summary"]["triangle_elements"],0,route)
                if route=="manual_stl":
                    native_report=report["native_volume_mesh_report"]
                    self.assertEqual(native_report["status"],"success")
                    self.assertTrue(native_report["validated"])
                    implementation_id="stl_to_gmsh.variable_section_duct.rectangular_c_bend_diffuser.manual_stl"
                    for stage in ("source_stl_generation","volume_mesh_generation"):
                        with self.subTest(native_cpp_stage=stage):
                            event_path=Path(temp)/"events"/f"{stage}.events.jsonl"
                            events=[json.loads(line) for line in event_path.read_text(encoding="utf-8").splitlines()]
                            self.assertEqual({event["language"] for event in events},{"cpp"})
                            self.assertEqual({event["role"] for event in events},{"core"})
                            self.assertEqual({event["implementation_id"] for event in events},{implementation_id})
                            self.assertIn("PASS",{event["status"] for event in events if event["event"]=="stage_end"})
                    self.assertFalse((Path(temp)/"events"/"mesh_validation.events.jsonl").exists())


    def test_cpp_builder_matches_python_contract_and_analytic_volume(self):
        import subprocess
        from tools.oneflow_gui.executable_discovery import discover_geometry_executable
        try: executable=discover_geometry_executable(ROOT)
        except FileNotFoundError: self.skipTest("Unified OneFLOW_Geometry_CLI executable is not built")
        config=ROOT/"tools/mesh_contracts/examples/pipe_c_bend_rectangular_diffuser.json"
        with tempfile.TemporaryDirectory() as tmp:
            d=Path(tmp);cpp=d/"cpp"/"rectangular_c_bend_diffuser.stl";py=d/"python"/"rectangular_c_bend_diffuser.stl"
            subprocess.run([str(executable),"rectangular-c-bend-diffuser","--config",str(config),"--output",str(cpp)],cwd=ROOT,check=True,capture_output=True,text=True,timeout=30)
            result=module.generate(py);cm=json.loads(cpp.with_suffix(".geometry.json").read_text());pm=json.loads(result["manifest"].read_text());expected=module.analytic_volume()
            self.assertEqual(cm["asset_id"],"geometry.variable_section_duct.rectangular_c_bend_diffuser");self.assertTrue(cm["surface"]["watertight"])
            self.assertAlmostEqual(cm["surface"]["analytic_volume"],expected,places=12);self.assertAlmostEqual(cm["surface"]["signed_volume"],expected,delta=expected*.01)
            self.assertAlmostEqual(cm["surface"]["signed_volume"],pm["surface"]["signed_volume"],delta=expected*.01)
            self.assertEqual(cm["definition"],pm["definition"])
            self.assertEqual(cm["definition_sha256"],pm["definition_sha256"])
            self.assertEqual(cm["generator"]["name"],"oneflow_rectangular_c_bend_cpp")
            self.assertEqual(len(cm["generator"]["source_sha256"]),64)
            regions=json.loads((cpp.parent/"region_manifest.json").read_text());self.assertEqual(set(regions["regions"]),{"wall","inflow","outflow"})
            self.assertEqual(sum(v["triangle_count"] for v in regions["regions"].values()),cm["surface"]["triangle_count"])


    def test_cpp_occ_geo_command_emits_inspectable_physical_groups(self):
        import subprocess
        from tools.oneflow_gui.executable_discovery import discover_geometry_executable
        try: executable=discover_geometry_executable(ROOT)
        except FileNotFoundError: self.skipTest("Unified OneFLOW_Geometry_CLI executable is not built")
        config=ROOT/"tools/mesh_contracts/examples/pipe_c_bend_rectangular_diffuser.json"
        with tempfile.TemporaryDirectory() as tmp:
            geo=Path(tmp)/"rectangular_c_bend_diffuser.geo"
            subprocess.run([str(executable),"rectangular-c-bend-diffuser-occ-geo","--config",str(config),
                            "--output",str(geo),"--mesh-size","0.08","--msh-version","4.1"],
                           cwd=ROOT,check=True,capture_output=True,text=True,timeout=30)
            source=geo.read_text(encoding="utf-8")
            self.assertIn('SetFactory("OpenCASCADE")',source)
            self.assertIn("ThruSections(1)",source)
            for group in ('Physical Surface("wall"', 'Physical Surface("inflow"',
                          'Physical Surface("outflow"', 'Physical Volume("fluid_domain"'):
                self.assertIn(group,source)
            self.assertGreaterEqual(source.count("Curve Loop("),2)

    def test_cpp_implementations_are_registered_for_all_routes(self):
        catalog=json.loads((ROOT/"grid/case_catalog.json").read_text(encoding="utf-8"))
        for route in ("occ_native","occ_to_stl","manual_stl","generic_planar_cut"):
            entry=next(x for x in catalog["cases"] if x["id"]==f"stl_to_gmsh_rectangular_c_bend_diffuser_{route}")
            impl=entry["execution"]["implementations"]
            self.assertEqual({x["id"] for x in impl},{"python_reference","hybrid","native_cpp_geometry"})
            cpp=next(x for x in impl if x["id"]=="native_cpp_geometry")
            self.assertEqual(cpp["kind"],"cpp")
            self.assertEqual(cpp["geometry_executable_argument"],"--geometry-executable")
            self.assertTrue((ROOT/cpp["script"]).is_file())
            self.assertEqual(entry["required_implementation_kinds"],["python","cpp"])
            from tools.oneflow_gui.mesh_validation import mesh_case_implementation_options
            self.assertEqual({x[0] for x in mesh_case_implementation_options(ROOT,entry["id"])},{"python_reference","hybrid","native_cpp_geometry"})


    def test_route_runner_records_actual_core_stage_languages(self):
        runner = ROOT / "grid/stl_to_gmsh/3d/variable_section_duct/rectangular_c_bend_diffuser/geometry/python/run_routes.py"
        source = runner.read_text(encoding="utf-8")
        self.assertIn("ImplementationStageEvent", source)
        self.assertIn('events_directory=root/"events"', source)
        for stage in (
            "source_geometry_generation", "source_stl_generation",
            "surface_stl_export", "surface_cut", "surface_validation",
            "volume_mesh_generation", "mesh_validation",
        ):
            self.assertIn(f'"{stage}"', source)
        self.assertIn('"cpp" if geometry_executable is not None else "python"', source)
        self.assertIn("run_native_cpp_stl_volume_mesh", source)
        self.assertIn("native_cpp_volume_mesh", source)
        cpp_adapter=(ROOT/"grid/stl_to_gmsh/3d/variable_section_duct/rectangular_c_bend_diffuser/manual_stl/automatic_tetrahedra/cpp/run_case.py").read_text(encoding="utf-8")
        hybrid_adapter=(ROOT/"grid/stl_to_gmsh/3d/variable_section_duct/rectangular_c_bend_diffuser/manual_stl/automatic_tetrahedra/hybrid/run_case.py").read_text(encoding="utf-8")
        self.assertIn("native_cpp_volume_mesh=True", cpp_adapter)
        self.assertNotIn("native_cpp_volume_mesh", hybrid_adapter)

if __name__=="__main__": unittest.main()
