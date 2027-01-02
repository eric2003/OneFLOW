from __future__ import annotations
import hashlib, importlib.util, json, math, os, shutil, sys, tempfile, unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[4]
GENERATOR = ROOT / "grid/stl_to_gmsh/3d/variable_section_duct/rectangular_straight_diffuser/geometry/python/generate_diffuser.py"
SPEC = importlib.util.spec_from_file_location("rectangular_straight_diffuser_test", GENERATOR)
if SPEC is None or SPEC.loader is None:
    raise RuntimeError("Cannot load rectangular straight diffuser generator")
MODULE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(MODULE)

class RectangularStraightDiffuserGeometryTest(unittest.TestCase):
    def test_station_layout_and_endpoint_sections(self):
        stations = MODULE.build_stations()
        p = MODULE.DEFAULT_PARAMETERS
        self.assertEqual(len(stations), p["inlet_divisions"]+p["diffuser_divisions"]+p["outlet_divisions"]+1)
        self.assertAlmostEqual(stations[0][0][0], -p["inlet_length"])
        self.assertAlmostEqual(stations[-1][0][0], p["diffuser_length"]+p["outlet_length"])
        self.assertEqual(stations[0][3], MODULE._section(p["inlet_width"], p["inlet_height"]))
        self.assertEqual(stations[-1][3], MODULE._section(p["outlet_width"], p["outlet_height"]))

    def test_width_and_height_can_change_independently(self):
        p = {"inlet_width": 1.0, "outlet_width": 3.0, "inlet_height": .5,
             "outlet_height": .5, "diffuser_divisions": 4}
        stations = MODULE.build_stations(p)[2:7]
        widths = [s[3][1][0]-s[3][0][0] for s in stations]
        self.assertEqual([round(v, 8) for v in widths], [1, 1.5, 2, 2.5, 3])
        self.assertTrue(all(math.isclose(s[3][2][1]-s[3][1][1], .5) for s in stations))

        height_only = MODULE.build_stations({
            "inlet_width": 1.0, "outlet_width": 1.0,
            "inlet_height": .5, "outlet_height": 1.0,
            "diffuser_divisions": 4,
        })[2:7]
        heights = [s[3][2][1]-s[3][1][1] for s in height_only]
        widths = [s[3][1][0]-s[3][0][0] for s in height_only]
        self.assertEqual([round(v, 8) for v in heights], [.5, .625, .75, .875, 1.0])
        self.assertTrue(all(math.isclose(width, 1.0) for width in widths))

    def test_analytic_volume_and_watertight_shell(self):
        from grid.stl_to_gmsh.swept_surface import build_swept_section_surface, inspect_swept_surface
        vertices, faces, _ = build_swept_section_surface(MODULE.build_stations())
        metrics = inspect_swept_surface(vertices, faces)
        self.assertTrue(metrics["watertight"], metrics)
        expected = MODULE.analytic_volume()
        self.assertLess(abs(metrics["signed_volume"]-expected)/expected, .01)

    def test_configuration_drives_inspectable_occ_native_geometry(self):
        geometry_path = ROOT / "grid/stl_to_gmsh/3d/variable_section_duct/rectangular_straight_diffuser/geometry/python/rectangular_diffuser.py"
        config_path = ROOT / "grid/stl_to_gmsh/3d/variable_section_duct/rectangular_straight_diffuser/geometry/configs/generic.json"
        spec = importlib.util.spec_from_file_location("rectangular_diffuser_config_geometry_test", geometry_path)
        self.assertIsNotNone(spec)
        self.assertIsNotNone(spec.loader)
        geometry = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(geometry)
        config = geometry.load_config(config_path)
        geo = geometry.build_occ_geo(config, config["discretization"]["mesh_size"])
        self.assertIn('SetFactory("OpenCASCADE")', geo)
        self.assertIn("ThruSections(1)", geo)
        for declaration in (
            'Physical Surface("wall", 1)',
            'Physical Surface("inflow", 2)',
            'Physical Surface("outflow", 3)',
            'Physical Volume("fluid_domain", 1)',
        ):
            self.assertIn(declaration, geo)
        self.assertNotIn("STL", geo.upper())

    def test_occ_native_route_is_registered_as_a_direct_occ_execution(self):
        route = ROOT / "grid/stl_to_gmsh/3d/variable_section_duct/rectangular_straight_diffuser/occ_native/automatic_tetrahedra/run_case.py"
        source = route.read_text(encoding="utf-8")
        self.assertIn("build_occ_geo", source)
        self.assertIn("inspect_msh4", source)
        self.assertIn('"route": "occ_native"', source)
        self.assertNotIn("generate_manual_surface", source)

    def test_configuration_generator_preserves_six_wall_and_terminal_patches(self):
        geometry_path = ROOT / "grid/stl_to_gmsh/3d/variable_section_duct/rectangular_straight_diffuser/geometry/python/rectangular_diffuser.py"
        config_path = ROOT / "grid/stl_to_gmsh/3d/variable_section_duct/rectangular_straight_diffuser/geometry/configs/generic.json"
        original_path = sys.path[:]
        try:
            sys.path.insert(0, str(geometry_path.parent))
            spec = importlib.util.spec_from_file_location("rectangular_diffuser_patch_test", geometry_path)
            geometry = importlib.util.module_from_spec(spec)
            spec.loader.exec_module(geometry)
        finally:
            sys.path[:] = original_path
        with tempfile.TemporaryDirectory() as temp:
            output = Path(temp) / "config_manual.stl"
            geometry.generate_stl(config_path, output)
            patch_manifest = json.loads((output.parent / "surface_patch_manifest.json").read_text())
            self.assertEqual(
                set(patch_manifest["patches"]),
                {"wall_bottom", "wall_right", "wall_top", "wall_left", "inflow", "outflow"},
            )
            self.assertEqual(
                set(patch_manifest["physical_groups"]["wall"]),
                {"wall_bottom", "wall_right", "wall_top", "wall_left"},
            )
            self.assertTrue(all((output.parent / record["file"]).is_file()
                                for record in patch_manifest["patches"].values()))
            regions = json.loads((output.parent / "region_manifest.json").read_text())
            self.assertGreater(regions["regions"]["wall"]["triangle_count"], 0)
            self.assertGreater(regions["regions"]["inflow"]["triangle_count"], 0)
            self.assertGreater(regions["regions"]["outflow"]["triangle_count"], 0)

    def test_generic_planar_cut_planes_align_with_terminal_station_rings(self):
        geometry_dir = ROOT / "grid/stl_to_gmsh/3d/variable_section_duct/rectangular_straight_diffuser/geometry/python"
        config_path = geometry_dir.parent / "configs" / "generic.json"
        spec = importlib.util.spec_from_file_location("rectangular_diffuser_cut_plane_test", geometry_dir / "rectangular_diffuser.py")
        original_path = sys.path[:]
        try:
            sys.path.insert(0, str(geometry_dir))
            geometry = importlib.util.module_from_spec(spec)
            spec.loader.exec_module(geometry)
            config = geometry.load_config(config_path)
            cut_spec = importlib.util.spec_from_file_location("rectangular_diffuser_cut_planes_test", geometry_dir / "cut_planes.py")
            cut_module = importlib.util.module_from_spec(cut_spec)
            cut_spec.loader.exec_module(cut_module)
        finally:
            sys.path[:] = original_path
        planes = cut_module.build_cut_planes(config)
        self.assertTrue(planes["inlet"]["keep_positive"])
        self.assertFalse(planes["outlet"]["keep_positive"])
        self.assertEqual(planes["inlet"]["normal"], [1.0, 0.0, 0.0])
        self.assertEqual(planes["outlet"]["normal"], [1.0, 0.0, 0.0])
        self.assertLess(planes["inlet"]["point"][0], planes["outlet"]["point"][0])

        first, second = config["geometry"]["stations"][:2]
        penultimate, last = config["geometry"]["stations"][-2:]
        inlet_step = (second["x"] - first["x"]) / first["divisions_to_next"]
        outlet_step = (last["x"] - penultimate["x"]) / penultimate["divisions_to_next"]
        self.assertAlmostEqual(
            planes["inlet"]["point"][0], first["x"] + inlet_step
        )
        self.assertAlmostEqual(
            planes["outlet"]["point"][0], last["x"] - outlet_step
        )
        sampled_x = [section[0][0] for section in geometry.sample_stations(config)]
        for plane in (planes["inlet"], planes["outlet"]):
            matches = [
                x for x in sampled_x
                if math.isclose(plane["point"][0], x, abs_tol=1.0e-12)
            ]
            self.assertEqual(
                len(matches), 1,
                "Each cut plane must reuse exactly one existing sampled station ring",
            )

    def test_generic_planar_cut_caps_match_the_configured_station_rings(self):
        geometry_dir = ROOT / "grid/stl_to_gmsh/3d/variable_section_duct/rectangular_straight_diffuser/geometry/python"
        case_root = ROOT / "grid/stl_to_gmsh/3d/variable_section_duct/rectangular_straight_diffuser"
        config_path = geometry_dir.parent / "configs" / "generic.json"
        original_path = sys.path[:]
        try:
            sys.path.insert(0, str(geometry_dir))
            geometry_spec = importlib.util.spec_from_file_location(
                "rectangular_diffuser_station_cap_test", geometry_dir / "rectangular_diffuser.py"
            )
            geometry = importlib.util.module_from_spec(geometry_spec)
            geometry_spec.loader.exec_module(geometry)
            cut_spec = importlib.util.spec_from_file_location(
                "rectangular_diffuser_station_cap_planes_test", geometry_dir / "cut_planes.py"
            )
            cut_module = importlib.util.module_from_spec(cut_spec)
            cut_spec.loader.exec_module(cut_module)
            runner_path = case_root / "generic_planar_cut/automatic_tetrahedra/run_case.py"
            runner_spec = importlib.util.spec_from_file_location(
                "rectangular_diffuser_station_cap_runner_test", runner_path
            )
            runner = importlib.util.module_from_spec(runner_spec)
            runner_spec.loader.exec_module(runner)
        finally:
            sys.path[:] = original_path

        config = geometry.load_config(config_path)
        planes = cut_module.build_cut_planes(config)
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            source = root / "source.stl"
            geometry.generate_stl(config_path, source)
            cut_directory = root / "cut"
            runner.cut_independent_source(source, cut_directory, planes)
            checks = runner.validate_station_caps(cut_directory, config, planes)

        self.assertTrue(checks["inlet"]["matches_station_ring"])
        self.assertTrue(checks["outlet"]["matches_station_ring"])
        self.assertEqual(checks["inlet"]["vertex_count"], 4)
        self.assertEqual(checks["outlet"]["vertex_count"], 4)
        self.assertGreater(checks["inlet"]["cap_area"], 0.0)
        self.assertGreater(checks["outlet"]["cap_area"], 0.0)

    def test_all_four_route_adapters_are_independent_and_share_the_group_contract(self):
        case_root = ROOT / "grid/stl_to_gmsh/3d/variable_section_duct/rectangular_straight_diffuser"
        route_sources = {
            "occ_native": ("build_occ_geo", "inspect_msh4"),
            "occ_to_stl": ("export_msh4_surface", "generate_volume_mesh"),
            "manual_stl": ("generate_stl", "generate_volume_mesh"),
            "generic_planar_cut": ("cut_surface_main", "generate_stl"),
        }
        for route, required_symbols in route_sources.items():
            source = (case_root / route / "automatic_tetrahedra" / "run_case.py").read_text()
            for symbol in required_symbols:
                self.assertIn(symbol, source, (route, symbol))
            self.assertIn(f'"route": "{route}"', source)
            self.assertIn('"wall"', source)
            self.assertIn('"inflow"', source)
            self.assertIn('"outflow"', source)
            self.assertIn('"fluid_domain"', source)
        generic = (case_root / "generic_planar_cut/automatic_tetrahedra/run_case.py").read_text()
        self.assertIn("generic_planar_cut_source", generic)
        self.assertIn("Never read the Manual STL route", generic)
        self.assertNotIn("manual_stl/automatic_tetrahedra", generic)

    @unittest.skipUnless(
        os.environ.get("ONEFLOW_RUN_GMSH_TESTS") == "1" and shutil.which("gmsh"),
        "Gmsh integration is enabled in the dedicated geometry CI job",
    )
    def test_all_four_routes_generate_valid_gmsh_volume_meshes(self):
        case_root = ROOT / "grid/stl_to_gmsh/3d/variable_section_duct/rectangular_straight_diffuser"
        geometry_dir = case_root / "geometry/python"
        config = geometry_dir.parent / "configs/generic.json"
        original_path = sys.path[:]
        try:
            sys.path.insert(0, str(geometry_dir))
            for route in ("occ_native", "occ_to_stl", "manual_stl", "generic_planar_cut"):
                route_dir = case_root / route / "automatic_tetrahedra"
                sys.path.insert(0, str(route_dir))
                try:
                    spec = importlib.util.spec_from_file_location(
                        f"rectangular_straight_diffuser_{route}_runner", route_dir / "run_case.py"
                    )
                    module = importlib.util.module_from_spec(spec)
                    spec.loader.exec_module(module)
                finally:
                    sys.path.remove(str(route_dir))
                diagnostics_root = os.environ.get("ONEFLOW_GMSH_DIAGNOSTICS_DIR")
                with tempfile.TemporaryDirectory() as temp:
                    try:
                        mesh = module.run_case(Path(temp), shutil.which("gmsh"), config, mesh_size=0.01)
                        self.assertTrue(mesh.is_file(), route)
                        report = json.loads(mesh.with_suffix(".route-report.json").read_text())
                        self.assertTrue(report["validated"], route)
                        self.assertEqual(report["route"], route)
                        self.assertEqual(report["configuration_sha256"], hashlib.sha256(config.read_bytes()).hexdigest())
                        groups = {
                            (item["dimension"], item["name"])
                            for item in report["mesh_summary"]["physical_groups"]
                        }
                        self.assertEqual(groups, {(2, "wall"), (2, "inflow"), (2, "outflow"), (3, "fluid_domain")})
                        self.assertGreater(report["mesh_summary"]["tetrahedron_elements"], 0)
                        if route == "generic_planar_cut":
                            events = Path(temp) / "events"
                            execution_log = (events / "implementation_execution.log").read_text(
                                encoding="utf-8"
                            )
                            for stage in (
                                "source_stl_generation",
                                "surface_cut",
                                "surface_validation",
                                "volume_mesh_generation",
                                "mesh_validation",
                            ):
                                self.assertIn(f"stage={stage}", execution_log)
                                stage_events = [
                                    json.loads(line)
                                    for line in (events / f"{stage}.events.jsonl").read_text(
                                        encoding="utf-8"
                                    ).splitlines()
                                ]
                                self.assertEqual(
                                    [event["event"] for event in stage_events],
                                    ["stage_start", "stage_end"],
                                )
                                self.assertEqual(stage_events[-1]["status"], "PASS")
                    finally:
                        if diagnostics_root:
                            destination = Path(diagnostics_root) / "rectangular_straight_diffuser" / route
                            shutil.copytree(temp, destination, dirs_exist_ok=True)
        finally:
            sys.path[:] = original_path

    def test_invalid_values_are_rejected(self):
        for values, message in (({"inlet_width": 0}, "inlet_width"),
                                ({"diffuser_divisions": 0}, "diffuser_divisions"),
                                ({"outlet_height": float("nan")}, "outlet_height")):
            with self.subTest(values=values), self.assertRaisesRegex(ValueError, message):
                MODULE.build_stations(values)

    def test_generation_writes_six_distinct_patches_and_grouped_regions(self):
        with tempfile.TemporaryDirectory() as temp:
            output = Path(temp)/"diffuser.stl"
            result = MODULE.generate(output)
            patches = json.loads(result["surface_patch_manifest_path"].read_text())
            self.assertEqual(set(patches["patches"]), set(MODULE.SURFACE_PATCHES))
            self.assertEqual(set(patches["physical_groups"]["wall"]), set(MODULE.WALL_PATCHES))
            self.assertTrue(all((output.parent/item["file"]).is_file() for item in patches["patches"].values()))
            regions = json.loads(result["region_manifest_path"].read_text())
            self.assertEqual(set(regions["regions"]), {"wall", "inflow", "outflow"})
            self.assertEqual(sum(x["triangle_count"] for x in regions["regions"].values()),
                             result["surface"]["triangle_count"])
            geometry = json.loads(result["manifest"].read_text())
            self.assertEqual(geometry["asset_id"], "geometry.variable_section_duct.rectangular_straight_diffuser")

    def test_occ_to_stl_route_uses_msh41_consistently(self):
        route = ROOT / "grid/stl_to_gmsh/3d/variable_section_duct/rectangular_straight_diffuser/occ_to_stl/automatic_tetrahedra/run_case.py"
        source = route.read_text(encoding="utf-8")
        self.assertIn("build_occ_geo(config, float(size), msh_version=4.1)", source)
        self.assertIn('"-format", "msh4"', source)


if __name__ == "__main__":
    unittest.main()
