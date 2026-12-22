from __future__ import annotations
import hashlib, json, math, os, platform, runpy, shutil, subprocess, sys, tempfile, unittest
from pathlib import Path
import importlib.util
from unittest import mock
ROOT=Path(__file__).resolve().parents[4]
sys.path.insert(0,str(ROOT/"grid/stl_to_gmsh/3d/pipe_bend/s_bend/geometry/python"))
from generate_s_bend import DEFAULT_PARAMETERS,build_centerline,build_surface,generate,inspect_surface
from grid.stl_import.cut_surface_cli import main as cut_surface_main
from grid.stl_to_gmsh.converter import inspect_msh4

PATCH_EXPERIMENT_PATH = ROOT / "grid/stl_to_gmsh/3d/pipe_bend/s_bend/parametrization/run_gmsh_patch_experiment.py"
PATCH_EXPERIMENT_SPEC = importlib.util.spec_from_file_location("s_bend_gmsh_patch_experiment", PATCH_EXPERIMENT_PATH)
PATCH_EXPERIMENT = importlib.util.module_from_spec(PATCH_EXPERIMENT_SPEC)
PATCH_EXPERIMENT_SPEC.loader.exec_module(PATCH_EXPERIMENT)


class SBendGeometryTest(unittest.TestCase):
    def test_manual_stl_cpp_entrypoint_selects_cpp_pipeline(self):
        route_root = ROOT / "grid/stl_to_gmsh/3d/pipe_bend/s_bend/automatic_tetrahedra"
        sys.path.insert(0, str(route_root))
        import run_s_bend_route

        entrypoint = ROOT / "grid/stl_to_gmsh/3d/pipe_bend/s_bend/manual_stl/automatic_tetrahedra/cpp/run_case.py"
        with mock.patch.object(run_s_bend_route, "main", return_value=0) as route_main:
            with self.assertRaises(SystemExit) as result:
                runpy.run_path(str(entrypoint), run_name="__main__")
        self.assertEqual(result.exception.code, 0)
        route_main.assert_called_once_with("manual_stl", use_cpp_geometry=True)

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
            self.assertEqual(region["organization"], "partitioned")
            self.assertEqual(sum(x["triangle_count"] for x in region["regions"].values()),result["surface"]["triangle_count"])
            unified = json.loads(result["unified_region_manifest_path"].read_text())
            self.assertEqual(unified["organization"], "unified")
            self.assertEqual(set(unified["regions"]), {"wall", "inflow", "outflow"})
            self.assertEqual(sorted(index for record in unified["regions"].values() for index in record["triangle_indices"]), list(range(result["surface"]["triangle_count"])))
            manifest=json.loads(result["manifest"].read_text())
            self.assertEqual(manifest["parameters"]["arc_angle_degrees"],30)
            self.assertAlmostEqual(manifest["parameters"]["centerline_radius"]/(2*manifest["parameters"]["radius"]),5)
            self.assertEqual(manifest["intended_gmsh_physical_groups"]["volume"],["fluid_domain"])

    def test_unified_surface_manifest_generates_region_patches_from_checked_indices(self):
        from grid.stl_to_gmsh.converter import convert, Stl2DError
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            stl = root / "s_bend.stl"
            generated = generate(stl)
            sidecar = root / "layout.json"
            config = {"mesh_dimension": 3, "volume_mesh": "region_aware_closed_surface_automatic_tetrahedra",
                      "region_manifest": str(generated["unified_region_manifest_path"]),
                      "surface_organization": "unified", "mesh_size_min": 0.30,
                      "mesh_size_max": 0.30, "region_surface_topology": "reparametrize"}
            sidecar.write_text(json.dumps(config), encoding="utf-8")
            geo = root / "unified" / "s_bend.geo"
            report = convert(stl, sidecar, geo, tolerance=1.0e-10)
            self.assertEqual(report["surface_organization"], "unified")
            self.assertEqual(report["region_triangle_counts"], generated["region_triangle_counts"])
            geo_text = geo.read_text(encoding="utf-8")
            self.assertIn("CreateGeometry;", geo_text)
            self.assertNotIn("CreateTopology{0,1};", geo_text)
            source_directory = geo.parent / "s_bend_regions"
            for name in ("wall", "inflow", "outflow"):
                source_patch = source_directory / f"{name}.stl"
                self.assertTrue(source_patch.is_file())
                self.assertNotIn(source_patch.as_posix(), geo_text)
            normalized_patches = sorted(source_directory.glob("gmsh_patch_*.stl"))
            self.assertEqual(len(normalized_patches), report["gmsh_import_patch_count"])
            self.assertGreaterEqual(len(normalized_patches), 3)
            for region in ("wall", "inflow", "outflow"):
                self.assertTrue(any(f"_{region}_" in patch.name for patch in normalized_patches))
            for patch in normalized_patches:
                self.assertIn(patch.as_posix(), geo_text)
                self.assertGreater(patch.stat().st_size, 84)
            self.assertEqual(
                report["gmsh_import_stl_encoding"],
                "binary_float32_shared_node_canonicalized",
            )
            self.assertIn('Physical Surface("wall")', geo_text)
            self.assertIn('Physical Surface("inflow")', geo_text)
            self.assertIn('Physical Surface("outflow")', geo_text)
            manifest_path = generated["unified_region_manifest_path"]
            manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
            manifest["regions"]["wall"]["triangle_indices"].append(manifest["regions"]["wall"]["triangle_indices"][0])
            manifest_path.write_text(json.dumps(manifest), encoding="utf-8")
            with self.assertRaisesRegex(Stl2DError, "duplicates|partition"):
                convert(stl, sidecar, geo, tolerance=1.0e-10)

    def _cut_s_bend_with_generic_planes(self, source_stl: Path, output: Path):
        offset = 2.0 * DEFAULT_PARAMETERS["centerline_radius"] * (
            1.0 - math.cos(math.radians(DEFAULT_PARAMETERS["arc_angle_degrees"]))
        )
        # Cut one axial surface station inside each original cap. This makes
        # the generic cutter discover fresh loops instead of reusing coplanar
        # source cap triangles.
        inlet_x = -DEFAULT_PARAMETERS["inlet_length"] + (
            DEFAULT_PARAMETERS["inlet_length"] / DEFAULT_PARAMETERS["inlet_divisions"]
        )
        outlet_x = (
            2.0 * DEFAULT_PARAMETERS["centerline_radius"]
            * math.sin(math.radians(DEFAULT_PARAMETERS["arc_angle_degrees"]))
            + DEFAULT_PARAMETERS["outlet_length"]
            - DEFAULT_PARAMETERS["outlet_length"] / DEFAULT_PARAMETERS["outlet_divisions"]
        )
        arguments = [
            "--input", str(source_stl),
            "--output-directory", str(output),
            "--inlet-point", str(inlet_x), "0", "0",
            "--inlet-normal", "1", "0", "0",
            "--outlet-point", str(outlet_x), str(offset), "0",
            "--outlet-normal", "1", "0", "0",
            "--inlet-keep", "positive",
            "--outlet-keep", "negative",
        ]
        import contextlib
        import io
        with contextlib.redirect_stdout(io.StringIO()):
            self.assertEqual(cut_surface_main(arguments), 0)
        return json.loads((output / "cut_report.json").read_text(encoding="utf-8"))

    def test_generic_planar_cut_creates_fresh_s_bend_ports_without_geometry_metadata(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            source = root / "source" / "s_bend.stl"
            generate(source)
            output = root / "generic_cut"
            report = self._cut_s_bend_with_generic_planes(source, output)
            self.assertFalse(report["analytic_geometry_metadata_read"])
            self.assertGreater(report["counts"]["inlet_loop_vertex_count"], 8)
            self.assertGreater(report["counts"]["outlet_loop_vertex_count"], 8)
            self.assertGreater(report["counts"]["inlet_cap_triangle_count"], 0)
            self.assertGreater(report["counts"]["outlet_cap_triangle_count"], 0)
            manifest = json.loads(
                (output / "region_manifest.json").read_text(encoding="utf-8")
            )
            self.assertEqual(set(manifest["regions"]), {"wall", "inflow", "outflow"})
            self.assertTrue(all(
                item["triangle_count"] > 0
                for item in manifest["regions"].values()
            ))

    def test_generic_cut_unified_manifest_partitions_the_closed_shell(self):
        from grid.stl_import.reader import read_stl

        route_directory = ROOT / "grid/stl_to_gmsh/3d/pipe_bend/s_bend/automatic_tetrahedra"
        sys.path.insert(0, str(route_directory))
        from run_s_bend_route import _write_unified_cut_manifest

        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            source = root / "source" / "s_bend.stl"
            generate(source)
            cut_directory = root / "generic_cut"
            self._cut_s_bend_with_generic_planes(source, cut_directory)
            manifest_path = _write_unified_cut_manifest(cut_directory)
            manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
            triangles = read_stl(cut_directory / "closed_surface.stl")
            indices = [
                index
                for region in ("wall", "inflow", "outflow")
                for index in manifest["regions"][region]["triangle_indices"]
            ]
            self.assertEqual(manifest["closed_surface_sha256"], hashlib.sha256(
                (cut_directory / "closed_surface.stl").read_bytes()
            ).hexdigest())
            self.assertEqual(sorted(indices), list(range(len(triangles))))
            self.assertEqual(len(indices), len(set(indices)))
            self.assertTrue(all(
                manifest["regions"][region]["triangle_indices"]
                for region in ("wall", "inflow", "outflow")
            ))

    def _preserve_gmsh_diagnostics(self, root: Path, gmsh: str, scenario: str) -> None:
        """Keep each S-bend route independently reproducible across CI platforms."""
        configured = os.environ.get("ONEFLOW_GMSH_DIAGNOSTICS_DIR", "").strip()
        if not configured:
            return
        destination = Path(configured) / f"s_bend_{scenario}"
        destination.parent.mkdir(parents=True, exist_ok=True)
        shutil.copytree(root, destination, dirs_exist_ok=True)
        version = subprocess.run(
            [gmsh, "--version"], check=False, capture_output=True, text=True, timeout=15
        )
        stl_hashes = {}
        for path in sorted(destination.rglob("*.stl")):
            stl_hashes[str(path.relative_to(destination)).replace("\\", "/")] = hashlib.sha256(
                path.read_bytes()
            ).hexdigest()
        mesh_reports = {}
        for report_path in sorted(destination.rglob("*.report.json")):
            try:
                report = json.loads(report_path.read_text(encoding="utf-8"))
            except (OSError, json.JSONDecodeError):
                continue
            mesh_name = report_path.name.removesuffix(".report.json") + ".msh"
            mesh_path = report_path.with_name(mesh_name)
            mesh = report.get("mesh_summary") or {}
            quality = mesh.get("tetrahedron_quality") or {}
            mesh_reports[str(report_path.relative_to(destination)).replace("\\", "/")] = {
                "status": report.get("status"),
                "exit_code": report.get("exit_code"),
                "mesh_sha256": (
                    hashlib.sha256(mesh_path.read_bytes()).hexdigest()
                    if mesh_path.is_file() else None
                ),
                "nodes": mesh.get("nodes"),
                "tetrahedron_elements": mesh.get("tetrahedron_elements"),
                "triangle_elements": mesh.get("triangle_elements"),
                "minimum_tetrahedron_quality": quality.get("minimum_quality"),
                "mean_tetrahedron_quality": quality.get("mean_quality"),
                "physical_groups": mesh.get("physical_groups", []),
                "stages": {
                    name: value.get("status")
                    for name, value in (report.get("stages") or {}).items()
                },
            }
        metadata = {
            "scenario": scenario,
            "repeat_count": len(mesh_reports),
            "platform": platform.platform(),
            "system": platform.system(),
            "python": platform.python_version(),
            "python_executable": sys.executable,
            "gmsh_executable": gmsh,
            "gmsh_version_exit_code": version.returncode,
            "gmsh_version_stdout": version.stdout.strip(),
            "gmsh_version_stderr": version.stderr.strip(),
            "stl_sha256": stl_hashes,
            "mesh_reports": mesh_reports,
        }
        (destination / "cross_platform_diagnostics.json").write_text(
            json.dumps(metadata, indent=2, sort_keys=True) + "\n", encoding="utf-8"
        )

    @unittest.skipUnless(
        os.environ.get("ONEFLOW_RUN_GMSH_TESTS") == "1"
        and (shutil.which("gmsh") or shutil.which("gmsh.exe")),
        "Set ONEFLOW_RUN_GMSH_TESTS=1 and install Gmsh for the unified-shell S-bend integration test",
    )
    def test_gmsh_generates_remeshed_s_bend_volume_from_unified_shell(self):
        from grid.stl_to_gmsh.generate_volume_mesh import generate as generate_volume_mesh
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            gmsh = shutil.which("gmsh") or shutil.which("gmsh.exe")
            try:
                stl = root / "source" / "s_bend.stl"
                generated = generate(stl)
                report = generate_volume_mesh(
                    stl, root / "results" / "unified" / "s_bend.msh",
                    gmsh, 0.30, 0.30,
                    gmsh_timeout_seconds=120,
                    surface_organization="unified",
                )
                self.assertTrue(report["validated"], report)
                self.assertEqual(report["surface_organization"], "unified")
                self.assertGreater(report["mesh_summary"]["tetrahedron_elements"], 0)
                self.assertNotEqual(
                    report["mesh_summary"]["triangle_elements"],
                    generated["surface"]["triangle_count"],
                    "unified-shell Gmsh conversion must remesh, not merely retain the imported STL facets",
                )
                groups = {
                    (item["dimension"], item["name"]): item.get("element_count", 0)
                    for item in report["mesh_summary"]["physical_groups"]
                }
                self.assertEqual(set(groups), {
                    (2, "wall"), (2, "inflow"), (2, "outflow"), (3, "fluid_domain")
                })
                self.assertTrue(all(count > 0 for count in groups.values()))
            finally:
                self._preserve_gmsh_diagnostics(root, gmsh, "unified_surface_shell")

    @unittest.skipUnless(
        os.environ.get("ONEFLOW_RUN_GMSH_TESTS") == "1"
        and (shutil.which("gmsh") or shutil.which("gmsh.exe")),
        "Set ONEFLOW_RUN_GMSH_TESTS=1 and install Gmsh for the generic-cut S-bend integration test",
    )
    def test_gmsh_generates_s_bend_volume_after_generic_planar_cut(self):
        route_directory = ROOT / "grid/stl_to_gmsh/3d/pipe_bend/s_bend/automatic_tetrahedra"
        sys.path.insert(0, str(route_directory))
        from run_s_bend_route import run_case

        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            gmsh = shutil.which("gmsh") or shutil.which("gmsh.exe")
            try:
                mesh_path = run_case(
                    root / "generic_planar_cut", gmsh,
                    "generic_planar_cut", mesh_size=0.30,
                )
                route_report = json.loads(
                    mesh_path.with_suffix(".route-report.json").read_text(encoding="utf-8")
                )
                patch_report = route_report["parametrization_report"]
                self.assertTrue(route_report["validated"], route_report)
                self.assertEqual(patch_report["status"], "PASS", patch_report)
                patch_counts = patch_report["patch_entity_counts"]
                self.assertGreaterEqual(
                    patch_counts["wall"], 1,
                    "the wall must contain one or more independently parameterized patches",
                )
                self.assertGreaterEqual(
                    patch_counts["inflow"], 1,
                    "the inlet must be independently parameterized",
                )
                self.assertGreaterEqual(
                    patch_counts["outflow"], 1,
                    "the outlet must be independently parameterized",
                )
                self.assertEqual(
                    sum(patch_counts.values()),
                    patch_report["surface_entity_count"],
                    "every classified surface must belong to exactly one semantic patch region",
                )
                self.assertEqual(patch_report["for_reparametrization"], True)
                mesh = route_report["mesh_summary"]
                self.assertGreater(mesh["tetrahedron_elements"], 0)
                groups = {
                    (item["dimension"], item["name"]): item.get("element_count", 0)
                    for item in mesh["physical_groups"]
                }
                expected = {
                    (2, "wall"), (2, "inflow"), (2, "outflow"),
                    (3, "fluid_domain"),
                }
                self.assertEqual(set(groups), expected)
                self.assertTrue(all(groups[group] > 0 for group in expected))

                cut_report = json.loads(
                    (mesh_path.parent.parent / "input/generic_planar_cut/cut_report.json")
                    .read_text(encoding="utf-8")
                )
                self.assertNotEqual(
                    groups[(2, "inflow")],
                    cut_report["counts"]["inlet_cap_triangle_count"],
                    "inflow must be regenerated at the target mesh size, not copied from STL",
                )
                self.assertNotEqual(
                    groups[(2, "outflow")],
                    cut_report["counts"]["outlet_cap_triangle_count"],
                    "outflow must be regenerated at the target mesh size, not copied from STL",
                )
                route_source = (route_directory / "run_s_bend_route.py").read_text(encoding="utf-8")
                self.assertNotIn('region_surface_topology="preserve"', route_source)
            finally:
                self._preserve_gmsh_diagnostics(root, gmsh, "generic_planar_cut")

    def test_occ_native_geo_is_an_inspectable_open_cascade_sweep(self):
        route_directory = ROOT / "grid/stl_to_gmsh/3d/pipe_bend/s_bend/automatic_tetrahedra"
        sys.path.insert(0, str(route_directory))
        from run_s_bend_route import build_occ_geo

        geo = build_occ_geo(0.30)
        self.assertIn('SetFactory("OpenCASCADE")', geo)
        self.assertIn("Spline(1001)", geo)
        self.assertIn("Wire(1001)", geo)
        self.assertIn("Extrude { Surface{1000}; } Using Wire {1001};", geo)
        self.assertIn('Physical Surface("wall", 1)', geo)
        self.assertIn('Physical Surface("inflow", 2)', geo)
        self.assertIn('Physical Surface("outflow", 3)', geo)
        self.assertIn('Physical Volume("fluid_domain", 1)', geo)
        self.assertIn("Abs(Boundary{ Volume{fluid[]}; })", geo)
        self.assertIn("fluid[] = Volume{:};", geo)
        self.assertIn("Delete { Surface{1000}; }", geo)
        self.assertIn("inlet[] = Surface In BoundingBox", geo)
        self.assertNotIn("&=", geo)
        self.assertIn("outlet[] = Surface In BoundingBox", geo)
        self.assertNotIn("&=", geo)
        self.assertNotIn("inlet[] = {1000};", geo)
        self.assertIn("Mesh.MshFileVersion = 4.1;", geo)
        self.assertIn("Mesh.MshFileVersion = 2.2;", build_occ_geo(0.30, msh_version=2.2))
        self.assertNotIn("STL", geo)

    def test_four_s_bend_routes_are_independent_mesh_to_cfd_cases(self):
        root = ROOT
        catalog = json.loads((root / "grid/case_catalog.json").read_text(encoding="utf-8"))
        routes = ("occ_native", "occ_to_stl", "manual_stl", "generic_planar_cut")
        entries = {
            item["geometry_source"]: item
            for item in catalog["cases"]
            if item.get("benchmark_family") == "pipe_bend"
            and item.get("geometry_variant") == "s_bend"
            and item.get("geometry_source") in routes
        }
        self.assertEqual(set(entries), set(routes))
        for route in routes:
            entry = entries[route]
            self.assertEqual(entry["mesh_validation"], "cfd_smoke")
            self.assertEqual(entry["volume_mesh_method"], "automatic_tetrahedra")
            self.assertEqual(entry["operating_mode"], "inlet_outlet")
            self.assertEqual(
                {(item["dimension"], item["name"]) for item in entry["required_physical_groups"]},
                {(2, "wall"), (2, "inflow"), (2, "outflow"), (3, "fluid_domain")},
            )
            case_directory = root / entry["directory"]
            self.assertTrue((case_directory / "expected.json").is_file())
            self.assertTrue((case_directory / "run_case.py").is_file())
        from tools.oneflow_gui.mesh_validation import build_mesh_validation_cases
        for route, entry in entries.items():
            steps = build_mesh_validation_cases(
                root, entry["id"], "laminar_flat_plate",
                implementation_id="python_reference",
            )
            self.assertEqual(
                [step["id"] for step in steps],
                ["stl_to_gmsh", "gmsh_to_cgns", "cgns_to_oneflow", "oneflow_cfd_solve"],
            )

    def _preserve_s_bend_route_failure(
        self, root: Path, route: str, gmsh: str, error: BaseException
    ) -> None:
        """Preserve the exact failing route workspace before TemporaryDirectory cleanup."""
        configured = os.environ.get("ONEFLOW_GMSH_DIAGNOSTICS_DIR", "").strip()
        if not configured:
            return
        destination = Path(configured) / f"s_bend_route_{route}"
        destination.parent.mkdir(parents=True, exist_ok=True)
        shutil.copytree(root, destination, dirs_exist_ok=True)
        version = subprocess.run(
            [gmsh, "--version"], check=False, capture_output=True, text=True, timeout=15
        )
        files = {}
        for path in sorted(destination.rglob("*")):
            if path.is_file():
                relative = str(path.relative_to(destination)).replace("\\", "/")
                files[relative] = {
                    "size_bytes": path.stat().st_size,
                    "sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
                }
        metadata = {
            "schema": "oneflow.s_bend.route-failure-diagnostics",
            "version": 1,
            "route": route,
            "error_type": type(error).__name__,
            "error": str(error),
            "platform": platform.platform(),
            "python": platform.python_version(),
            "gmsh_executable": gmsh,
            "gmsh_version_exit_code": version.returncode,
            "gmsh_version_stdout": version.stdout.strip(),
            "gmsh_version_stderr": version.stderr.strip(),
            "files": files,
        }
        (destination / "route_failure_diagnostics.json").write_text(
            json.dumps(metadata, indent=2, sort_keys=True) + "\n", encoding="utf-8"
        )

    @unittest.skipUnless(
        os.environ.get("ONEFLOW_RUN_GMSH_TESTS") == "1"
        and (shutil.which("gmsh") or shutil.which("gmsh.exe")),
        "Set ONEFLOW_RUN_GMSH_TESTS=1 and install Gmsh to run all S-bend geometry routes",
    )
    def test_all_s_bend_routes_generate_valid_volume_meshes(self):
        route_directory = ROOT / "grid/stl_to_gmsh/3d/pipe_bend/s_bend/automatic_tetrahedra"
        sys.path.insert(0, str(route_directory))
        from run_s_bend_route import run_case, build_s_bend_cut_planes

        self.assertEqual(build_s_bend_cut_planes.__module__, "oneflow_s_bend_cut_planes")
        gmsh = shutil.which("gmsh") or shutil.which("gmsh.exe")
        occ_native_elapsed_seconds = None
        failures = []
        for route in ("occ_native", "occ_to_stl", "manual_stl", "generic_planar_cut"):
            with self.subTest(route=route), tempfile.TemporaryDirectory() as temporary:
                root = Path(temporary)
                try:
                    mesh_path = run_case(
                        root / route, gmsh, route, 0.30,
                        occ_native_elapsed_seconds=occ_native_elapsed_seconds,
                    )
                    self.assertTrue(mesh_path.is_file())
                    route_report = json.loads(
                        mesh_path.with_suffix(".route-report.json").read_text(encoding="utf-8")
                    )
                    if route == "occ_native":
                        occ_native_elapsed_seconds = route_report["occ_native_elapsed_seconds"]
                    self.assertEqual(
                        route_report["gmsh_timeout_seconds"],
                        max(120.0, 10.0 * (occ_native_elapsed_seconds or 0.0)),
                    )
                    if route == "manual_stl":
                        # The shared STL converter report contains the generated
                        # GEO path. Generic Planar Cut uses a different report
                        # schema from the classified-patch worker; its detailed
                        # parametrization contract is tested independently below.
                        mesh_report = json.loads(
                            mesh_path.with_suffix(".report.json").read_text(encoding="utf-8")
                        )
                        generated_geo = Path(mesh_report["geometry"]).read_text(encoding="utf-8")
                        self.assertFalse(mesh_report["gmsh_mesh_only_empty"])
                        self.assertNotIn("Mesh.MeshOnlyEmpty = 1;", generated_geo)
                        self.assertEqual(mesh_report["region_surface_topology"], "reparametrize")
                        self.assertIn("CreateTopology;", generated_geo)
                        self.assertIn("CreateGeometry;", generated_geo)
                    summary = inspect_msh4(mesh_path)
                    self.assertGreater(summary["tetrahedron_elements"], 0)
                    groups = {
                        (item["dimension"], item["name"]): item.get("element_count", 0)
                        for item in summary["physical_groups"]
                    }
                    self.assertEqual(set(groups), {
                        (2, "wall"), (2, "inflow"), (2, "outflow"), (3, "fluid_domain")
                    })
                    self.assertTrue(all(value > 0 for value in groups.values()))
                except Exception as error:
                    self._preserve_s_bend_route_failure(root, route, gmsh, error)
                    failures.append(f"{route}: {error}")
                    print(f"FAIL: S-bend {route}: {error}", flush=True)
                    continue
        if failures:
            self.fail("S-bend route failures (remaining routes were still attempted): " + "; ".join(failures))

    @unittest.skipUnless(
        os.environ.get("ONEFLOW_RUN_GMSH_TESTS") == "1"
        and (shutil.which("gmsh") or shutil.which("gmsh.exe")),
        "Set ONEFLOW_RUN_GMSH_TESTS=1 and install Gmsh to run native S-bend routes",
    )
    def test_all_s_bend_native_cpp_routes_generate_valid_volume_meshes(self):
        from grid.stl_to_gmsh.run_pipe_geometry_case import discover_geometry_executable
        route_directory = ROOT / "grid/stl_to_gmsh/3d/pipe_bend/s_bend/automatic_tetrahedra"
        sys.path.insert(0, str(route_directory))
        from run_s_bend_route import run_case
        try:
            geometry_executable = discover_geometry_executable()
        except RuntimeError as error:
            self.skipTest(str(error))
        gmsh = shutil.which("gmsh") or shutil.which("gmsh.exe")
        for route in ("occ_native", "occ_to_stl", "manual_stl", "generic_planar_cut"):
            with self.subTest(route=route), tempfile.TemporaryDirectory() as temporary:
                root = Path(temporary)
                if route == "manual_stl":
                    cpp_entrypoint = ROOT / "grid/stl_to_gmsh/3d/pipe_bend/s_bend/manual_stl/automatic_tetrahedra/cpp/run_case.py"
                    subprocess.run(
                        [
                            sys.executable, str(cpp_entrypoint),
                            "--case-directory", str(root / route),
                            "--gmsh", gmsh, "--mesh-size", "0.30",
                            "--geometry-executable", str(geometry_executable),
                        ],
                        cwd=ROOT, check=True, capture_output=True, text=True,
                    )
                    mesh_path = root / route / "results" / "s_bend.msh"
                else:
                    mesh_path = run_case(
                        root / route, gmsh, route, 0.30,
                        geometry_executable=geometry_executable,
                    )
                self.assertTrue(mesh_path.is_file())
                summary = inspect_msh4(mesh_path)
                self.assertGreater(summary["tetrahedron_elements"], 0)
                groups = {
                    (item["dimension"], item["name"]): item.get("element_count", 0)
                    for item in summary["physical_groups"]
                }
                self.assertEqual(set(groups), {
                    (2, "wall"), (2, "inflow"), (2, "outflow"), (3, "fluid_domain")
                })
                self.assertTrue(all(value > 0 for value in groups.values()))
                events_directory = root / route / "events"
                self.assertTrue(events_directory.is_dir(), route)
                expected_events = {
                    "occ_native": {
                        "source_geometry_generation": "cpp",
                        "mesh_validation": "cpp",
                    },
                    "occ_to_stl": {
                        "source_geometry_generation": "cpp",
                        "surface_stl_export": "cpp",
                        "volume_mesh_generation": "cpp",
                    },
                    "manual_stl": {
                        "source_stl_generation": "cpp",
                        "volume_mesh_generation": "cpp",
                    },
                    "generic_planar_cut": {
                        "source_stl_generation": "cpp",
                        "surface_cut": "cpp",
                        "volume_mesh_generation": "cpp",
                    },
                }[route]
                for stage_id, expected_language in expected_events.items():
                    event_path = events_directory / f"{stage_id}.events.jsonl"
                    self.assertTrue(event_path.is_file(), f"{route}: missing {event_path.name}")
                    records = [
                        json.loads(line)
                        for line in event_path.read_text(encoding="utf-8").splitlines()
                        if line.strip()
                    ]
                    self.assertTrue(all(record["language"] == expected_language for record in records))
                    self.assertEqual(records[0]["event"], "stage_start")
                    self.assertEqual(records[-1]["event"], "stage_end")
                    self.assertTrue(all(record["implementation_id"] == f"stl_to_gmsh.s_bend.{route}" for record in records))

                if route == "generic_planar_cut":
                    cut_report = json.loads(
                        (root / route / "input/generic_planar_cut/cut_report.json").read_text(
                            encoding="utf-8"
                        )
                    )
                    self.assertFalse(cut_report["analytic_geometry_metadata_read"])

    def test_s_bend_timeout_scales_from_occ_native_with_two_minute_floor(self):
        route_directory = ROOT / "grid/stl_to_gmsh/3d/pipe_bend/s_bend/automatic_tetrahedra"
        sys.path.insert(0, str(route_directory))
        from run_s_bend_route import s_bend_gmsh_timeout_seconds

        self.assertEqual(s_bend_gmsh_timeout_seconds(0.18), 120.0)
        self.assertEqual(s_bend_gmsh_timeout_seconds(12.0), 120.0)
        self.assertEqual(s_bend_gmsh_timeout_seconds(15.0), 150.0)
        self.assertEqual(s_bend_gmsh_timeout_seconds(None), 120.0)
        for invalid in (-0.1, float("nan"), float("inf")):
            with self.assertRaises(ValueError):
                s_bend_gmsh_timeout_seconds(invalid)

    def test_cpp_s_bend_cli_writes_shared_sweep_geometry_contract(self):
        from grid.stl_to_gmsh.run_pipe_geometry_case import discover_geometry_executable

        try:
            executable = discover_geometry_executable()
        except RuntimeError as error:
            self.skipTest(str(error))

        with tempfile.TemporaryDirectory() as temporary:
            output = Path(temporary) / "s_bend.stl"
            result = subprocess.run(
                [str(executable), "s-bend", "--output", str(output)],
                check=True, capture_output=True, text=True,
            )
            self.assertIn("PASS:", result.stdout)
            self.assertTrue(output.is_file())
            manifest = json.loads(output.with_suffix(".geometry.json").read_text())
            regions = json.loads((output.parent / "region_manifest.json").read_text())
            self.assertEqual(manifest["asset_id"], "geometry.pipe_bend.s_bend.constant_diameter")
            self.assertEqual(manifest["generator"]["name"], "oneflow_s_bend_geometry")
            self.assertEqual(manifest["geometry"], "pipe_bend_s_bend_constant_diameter")
            self.assertEqual(manifest["parameters"], DEFAULT_PARAMETERS)
            self.assertEqual(set(regions["regions"]), {"wall", "inflow", "outflow"})
            self.assertEqual(
                sum(item["triangle_count"] for item in regions["regions"].values()),
                manifest["surface"]["triangle_count"],
            )

    def test_cpp_s_bend_parameters_match_python_contract_for_defaults_and_overrides(self):
        from grid.stl_to_gmsh.run_pipe_geometry_case import discover_geometry_executable

        try:
            executable = discover_geometry_executable()
        except RuntimeError as error:
            self.skipTest(str(error))

        overrides = {
            "radius": 0.4,
            "centerline_radius": 7.0,
            "inlet_length": 4.2,
            "outlet_length": 5.1,
            "arc_angle_degrees": 22.0,
            "circumferential_divisions": 36,
            "arc_divisions": 18,
            "inlet_divisions": 9,
            "outlet_divisions": 11,
        }
        with tempfile.TemporaryDirectory() as temporary:
            output = Path(temporary) / "s_bend_custom.stl"
            arguments = [str(executable), "s-bend", "--output", str(output)]
            for name, value in overrides.items():
                arguments.extend(("--" + name.replace("_", "-"), str(value)))
            result = subprocess.run(arguments, check=True, capture_output=True, text=True)
            self.assertIn("PASS:", result.stdout)
            manifest = json.loads(output.with_suffix(".geometry.json").read_text(encoding="utf-8"))
            expected = {**DEFAULT_PARAMETERS, **overrides}
            self.assertEqual(manifest["parameters"], expected)

            # The same parameter document must drive the Python surface and
            # cut-plane adapter; this prevents a C++ default/CLI drift from
            # silently moving the inlet or outlet away from the generated shell.
            from cut_planes import build_s_bend_cut_planes
            planes = build_s_bend_cut_planes(manifest["parameters"])
            inlet = planes["inlet"]["point"]
            outlet = planes["outlet"]["point"]
            self.assertAlmostEqual(inlet[0], -expected["inlet_length"] +
                                   expected["inlet_length"] / expected["inlet_divisions"])
            self.assertAlmostEqual(outlet[0],
                                   2.0 * expected["centerline_radius"] *
                                   math.sin(math.radians(expected["arc_angle_degrees"])) +
                                   expected["outlet_length"] -
                                   expected["outlet_length"] / expected["outlet_divisions"])
            self.assertAlmostEqual(outlet[1],
                                   2.0 * expected["centerline_radius"] *
                                   (1.0 - math.cos(math.radians(expected["arc_angle_degrees"]))))

    def test_cpp_s_bend_occ_geo_cli_uses_the_shared_centerline(self):
        from grid.stl_to_gmsh.run_pipe_geometry_case import discover_geometry_executable

        try:
            executable = discover_geometry_executable()
        except RuntimeError as error:
            self.skipTest(str(error))
        with tempfile.TemporaryDirectory() as temporary:
            output = Path(temporary) / "s_bend_occ.geo"
            result = subprocess.run(
                [str(executable), "occ-geo", "--geometry", "s-bend", "--output", str(output),
                 "--mesh-size", "0.30", "--msh-version", "4.1"],
                check=True, capture_output=True, text=True,
            )
            self.assertIn("s-bend OCC geometry", result.stdout)
            geo = output.read_text(encoding="ascii")
            self.assertIn('SetFactory("OpenCASCADE")', geo)
            self.assertIn('Physical Surface("wall", 1)', geo)
            self.assertIn('Physical Surface("inflow", 2)', geo)
            self.assertIn('Physical Surface("outflow", 3)', geo)
            self.assertIn('Physical Volume("fluid_domain", 1)', geo)

    def test_s_bend_native_cpp_routes_are_registered_without_per_case_builders(self):
        catalog = json.loads((ROOT / "grid/case_catalog.json").read_text(encoding="utf-8"))
        for route in ("occ_native", "occ_to_stl", "manual_stl", "generic_planar_cut"):
            case_id = f"stl_to_gmsh_pipe_bend_s_bend_{route}"
            entry = next(item for item in catalog["cases"] if item["id"] == case_id)
            implementation = next(
                item for item in entry["execution"]["implementations"]
                if item["id"] == "native_cpp_geometry"
            )
            self.assertEqual(implementation["status"], "Implemented")
            self.assertTrue(implementation["script"].endswith("/cpp/run_case.py"))
            self.assertTrue((ROOT / implementation["script"]).is_file())
            if route == "manual_stl":
                self.assertEqual(
                    implementation["script"],
                    "grid/stl_to_gmsh/3d/pipe_bend/s_bend/manual_stl/automatic_tetrahedra/cpp/run_case.py",
                )

    def test_invalid_parameters_are_rejected(self):
        with self.assertRaisesRegex(ValueError,"centerline_radius must exceed"): build_surface(centerline_radius=.4)
        with self.assertRaisesRegex(ValueError,"arc_angle_degrees"): build_centerline(arc_angle_degrees=90)



class SBendCutPlaneTest(unittest.TestCase):
    def test_cut_planes_are_built_by_geometry_adapter(self):
        from cut_planes import build_s_bend_cut_planes

        planes = build_s_bend_cut_planes(DEFAULT_PARAMETERS)
        inlet = planes["inlet"]
        outlet = planes["outlet"]
        self.assertAlmostEqual(inlet["point"][0], -3.0 + 3.0 / 12.0)
        self.assertAlmostEqual(outlet["point"][0], 2.0 * 5.0 * math.sin(math.radians(30.0)) + 3.0 - 3.0 / 12.0)
        self.assertAlmostEqual(outlet["point"][1], 2.0 * 5.0 * (1.0 - math.cos(math.radians(30.0))))
        self.assertEqual(inlet["normal"], [1.0, 0.0, 0.0])
        self.assertEqual(outlet["normal"], [1.0, 0.0, 0.0])
        self.assertTrue(inlet["keep_positive"])
        self.assertFalse(outlet["keep_positive"])

    def test_cut_planes_follow_case_parameters_not_global_constants(self):
        from cut_planes import build_s_bend_cut_planes

        parameters = dict(DEFAULT_PARAMETERS)
        parameters.update({
            "centerline_radius": 8.0,
            "inlet_length": 4.0,
            "outlet_length": 6.0,
            "arc_angle_degrees": 20.0,
            "inlet_divisions": 8,
            "outlet_divisions": 10,
        })
        planes = build_s_bend_cut_planes(parameters)
        self.assertAlmostEqual(planes["inlet"]["point"][0], -3.5)
        self.assertAlmostEqual(planes["outlet"]["point"][0], 16.0 * math.sin(math.radians(20.0)) + 5.4)
        self.assertAlmostEqual(planes["outlet"]["point"][1], 16.0 * (1.0 - math.cos(math.radians(20.0))))

    def test_invalid_cut_plane_parameters_are_rejected(self):
        from cut_planes import build_s_bend_cut_planes

        parameters = dict(DEFAULT_PARAMETERS)
        parameters["outlet_divisions"] = 0
        with self.assertRaises(ValueError):
            build_s_bend_cut_planes(parameters)


class FakeMesh:
    def __init__(self, surfaces):
        self.surfaces = surfaces
        self.nodes = {
            node_tag: point
            for elements in surfaces.values()
            for node_tag, point in elements["nodes"].items()
        }

    def getElements(self, dimension, surface_tag):
        elements = self.surfaces[surface_tag]
        return [2], [list(range(1, len(elements["triangles"]) + 1))], [
            [node for triangle in elements["triangles"] for node in triangle]
        ]

    def getNode(self, node_tag):
        return self.nodes[node_tag], [], []


class FakeGmsh:
    def __init__(self, surfaces):
        self.model = type("Model", (), {})()
        self.model.mesh = FakeMesh(surfaces)


def fixture():
    triangles = [
        ((0.0, 0.0, 0.0), (1.0, 0.0, 0.0), (0.0, 1.0, 0.0)),
        ((2.0, 0.0, 0.0), (3.0, 0.0, 0.0), (2.0, 1.0, 0.0)),
        ((4.0, 0.0, 0.0), (5.0, 0.0, 0.0), (4.0, 1.0, 0.0)),
    ]
    manifest = {
        "schema": "oneflow.stl-surface-regions",
        "regions": {
            "wall": {"triangle_indices": [0]},
            "inflow": {"triangle_indices": [1]},
            "outflow": {"triangle_indices": [2]},
        },
    }
    return triangles, manifest


def gmsh_surface(tag, triangle, node_start):
    node_tags = (node_start, node_start + 1, node_start + 2)
    nodes = dict(zip(node_tags, triangle))
    return tag, {"nodes": nodes, "triangles": [node_tags]}


class SBendGmshPatchProvenanceTest(unittest.TestCase):
    def test_maps_each_classified_patch_to_its_source_region(self):
        triangles, manifest = fixture()
        source = PATCH_EXPERIMENT.build_source_region_index(triangles, manifest)
        surfaces = dict(
            gmsh_surface(tag, triangles[index], tag * 10)
            for tag, index in enumerate((0, 1, 2), start=1)
        )
        regions, report = PATCH_EXPERIMENT.map_gmsh_surface_regions(
            FakeGmsh(surfaces), [1, 2, 3], source
        )
        self.assertEqual(regions, {"wall": [1], "inflow": [2], "outflow": [3]})
        self.assertEqual(report["mapped_triangles"], 3)

    def test_rejects_surface_mixing_semantic_regions(self):
        triangles, manifest = fixture()
        source = PATCH_EXPERIMENT.build_source_region_index(triangles, manifest)
        node_data = {}
        tri_nodes = []
        next_tag = 1
        for index in (0, 1):
            tags = (next_tag, next_tag + 1, next_tag + 2)
            node_data.update(dict(zip(tags, triangles[index])))
            tri_nodes.append(tags)
            next_tag += 3
        surface = {7: {"nodes": node_data, "triangles": tri_nodes}}
        with self.assertRaisesRegex(ValueError, "mixes semantic regions"):
            PATCH_EXPERIMENT.map_gmsh_surface_regions(FakeGmsh(surface), [7], source)

    def test_rejects_incomplete_manifest_partition(self):
        triangles, manifest = fixture()
        manifest["regions"]["outflow"]["triangle_indices"] = []
        with self.assertRaisesRegex(ValueError, "does not cover"):
            PATCH_EXPERIMENT.build_source_region_index(triangles, manifest)

    def test_rejects_overlapping_manifest_partition(self):
        triangles, manifest = fixture()
        manifest["regions"]["wall"]["triangle_indices"] = [0, 1]
        with self.assertRaisesRegex(ValueError, "multiple regions"):
            PATCH_EXPERIMENT.build_source_region_index(triangles, manifest)




class SBendParametrizationComparisonTest(unittest.TestCase):
    @unittest.skipUnless(
        os.environ.get("ONEFLOW_RUN_GMSH_TESTS") == "1"
        and importlib.util.find_spec("gmsh") is not None
        and (shutil.which("gmsh") or shutil.which("gmsh.exe")),
        "Requires ONEFLOW_RUN_GMSH_TESTS=1, Gmsh 4.15.2 CLI and Python API",
    )
    def test_compare_whole_wall_and_gmsh_wall_patches(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            source = root / "source" / "s_bend.stl"
            generated = generate(source)
            output = root / "parametrization_comparison"
            gmsh = shutil.which("gmsh") or shutil.which("gmsh.exe")
            script = (
                ROOT / "grid/stl_to_gmsh/3d/pipe_bend/s_bend/"
                "parametrization/compare_parametrization.py"
            )
            command = [
                sys.executable, str(script),
                "--stl", str(source),
                "--region-manifest", str(generated["unified_region_manifest_path"]),
                "--output-directory", str(output),
                "--gmsh", gmsh,
                "--mesh-size", "0.30",
                "--timeout-seconds", "120",
                "--mode", "compare",
            ]
            result = subprocess.run(
                command, check=False, capture_output=True, text=True, timeout=270
            )
            comparison_path = output / "comparison.report.json"
            self.assertTrue(
                comparison_path.is_file(),
                f"comparison report missing; returncode={result.returncode}; "
                f"stdout={result.stdout}; stderr={result.stderr}",
            )
            comparison = json.loads(comparison_path.read_text(encoding="utf-8"))
            diagnostics = os.environ.get("ONEFLOW_GMSH_DIAGNOSTICS_DIR", "").strip()
            if diagnostics:
                destination = Path(diagnostics) / "s_bend_parametrization_comparison"
                shutil.copytree(output, destination, dirs_exist_ok=True)
                shutil.copy2(source, destination / "s_bend_source.stl")
                shutil.copy2(
                    generated["unified_region_manifest_path"],
                    destination / "region_manifest_unified.json",
                )
            whole_wall = comparison["routes"]["whole_wall_reparametrization"]
            wall_patches = comparison["routes"]["gmsh_classified_wall_patches"]
            self.assertIn(whole_wall["status"], {"PASS", "FAIL"})
            self.assertEqual(wall_patches["status"], "PASS", wall_patches["report"])
            self.assertEqual(
                result.returncode, 0,
                f"comparison runner returned {result.returncode}; "
                f"stdout={result.stdout}; stderr={result.stderr}",
            )
            report = wall_patches["report"]
            self.assertGreater(report["patch_entity_counts"]["wall"], 1)
            self.assertEqual(report["patch_entity_counts"]["inflow"], 1)
            self.assertEqual(report["patch_entity_counts"]["outflow"], 1)
            self.assertEqual(report["mesh"]["tetrahedron_elements"] > 0, True)
            self.assertIsNotNone(report["mesh"]["tetrahedral_topology"])
            self.assertEqual(
                {(item["dimension"], item["name"])
                 for item in report["mesh"]["physical_groups"]},
                {(2, "wall"), (2, "inflow"), (2, "outflow"), (3, "fluid_domain")},
            )



ADAPTIVE_SCRIPT_PATH = (
    ROOT / "grid/stl_to_gmsh/3d/pipe_bend/s_bend/parametrization/"
    "compare_parametrization.py"
)
ADAPTIVE_SCRIPT_SPEC = importlib.util.spec_from_file_location(
    "s_bend_adaptive_parametrization", ADAPTIVE_SCRIPT_PATH
)
ADAPTIVE_PARAMETRIZATION = importlib.util.module_from_spec(ADAPTIVE_SCRIPT_SPEC)
assert ADAPTIVE_SCRIPT_SPEC and ADAPTIVE_SCRIPT_SPEC.loader
ADAPTIVE_SCRIPT_SPEC.loader.exec_module(ADAPTIVE_PARAMETRIZATION)


class SBendAdaptiveParametrizationTest(unittest.TestCase):
    def test_only_explicit_gmsh_parametrization_errors_trigger_fallback(self):
        report = {
            "stages": {"gmsh": {"status": "FAIL"}},
            "gmsh_stderr_tail": "Error: Could not create geometry for surface 12",
        }
        self.assertTrue(
            ADAPTIVE_PARAMETRIZATION._is_parametrization_failure(report)
        )

    def test_generic_mesh_or_preprocessing_failures_do_not_trigger_fallback(self):
        generic_mesh_error = {
            "stages": {"gmsh": {"status": "FAIL"}},
            "gmsh_stderr_tail": "Error: 3D mesh generation failed",
        }
        preprocessing_error = {
            "stages": {"geometry": {"status": "FAIL"}},
            "gmsh_stderr_tail": "Could not create geometry",
        }
        self.assertFalse(
            ADAPTIVE_PARAMETRIZATION._is_parametrization_failure(generic_mesh_error)
        )
        self.assertFalse(
            ADAPTIVE_PARAMETRIZATION._is_parametrization_failure(preprocessing_error)
        )

    def _inputs(self, root):
        stl = root / "s_bend.stl"
        manifest = root / "region_manifest_unified.json"
        stl.write_bytes(b"test-stl")
        manifest.write_text("{}", encoding="utf-8")
        return stl, manifest

    def test_successful_whole_region_route_skips_classification(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            stl, manifest = self._inputs(root)
            with (
                mock.patch.object(
                    ADAPTIVE_PARAMETRIZATION, "generate_volume_mesh",
                    return_value={"validated": True, "status": "PASS"},
                ),
                mock.patch.object(
                    ADAPTIVE_PARAMETRIZATION, "_run_classified_patches"
                ) as fallback,
            ):
                report = ADAPTIVE_PARAMETRIZATION.run_adaptive(
                    stl, manifest, root / "out", "gmsh", 0.3, 30
                )
            fallback.assert_not_called()
            self.assertEqual(report["status"], "PASS")
            self.assertEqual(
                report["selected_route"], "whole_wall_reparametrization"
            )
            self.assertEqual(len(report["attempts"]), 1)

    def test_parametrization_failure_uses_classified_patch_fallback(self):
        whole_report = {
            "status": "FAIL",
            "stages": {"gmsh": {"status": "FAIL"}},
            "gmsh_stderr_tail": "Could not create geometry for surface 4",
        }
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            stl, manifest = self._inputs(root)
            with (
                mock.patch.object(
                    ADAPTIVE_PARAMETRIZATION, "generate_volume_mesh",
                    side_effect=RuntimeError("Gmsh parametrization failed"),
                ),
                mock.patch.object(
                    ADAPTIVE_PARAMETRIZATION, "_read_report",
                    return_value=whole_report,
                ),
                mock.patch.object(
                    ADAPTIVE_PARAMETRIZATION, "_run_classified_patches",
                    return_value={"status": "PASS", "validated": True},
                ) as fallback,
            ):
                report = ADAPTIVE_PARAMETRIZATION.run_adaptive(
                    stl, manifest, root / "out", "gmsh", 0.3, 30
                )
            fallback.assert_called_once()
            self.assertEqual(report["status"], "PASS")
            self.assertEqual(
                report["selected_route"], "gmsh_classified_wall_patches"
            )
            self.assertEqual(len(report["attempts"]), 2)

    def test_unrelated_whole_region_failure_is_not_hidden_by_fallback(self):
        unrelated_report = {
            "status": "FAIL",
            "stages": {"gmsh": {"status": "FAIL"}},
            "gmsh_stderr_tail": "Error: 3D mesh generation failed",
        }
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            stl, manifest = self._inputs(root)
            with (
                mock.patch.object(
                    ADAPTIVE_PARAMETRIZATION, "generate_volume_mesh",
                    side_effect=RuntimeError("Gmsh mesh generation failed"),
                ),
                mock.patch.object(
                    ADAPTIVE_PARAMETRIZATION, "_read_report",
                    return_value=unrelated_report,
                ),
                mock.patch.object(
                    ADAPTIVE_PARAMETRIZATION, "_run_classified_patches"
                ) as fallback,
            ):
                report = ADAPTIVE_PARAMETRIZATION.run_adaptive(
                    stl, manifest, root / "out", "gmsh", 0.3, 30
                )
            fallback.assert_not_called()
            self.assertEqual(report["status"], "FAIL")
            self.assertIsNone(report["selected_route"])
            self.assertEqual(len(report["attempts"]), 1)


if __name__ == "__main__":
    unittest.main()
