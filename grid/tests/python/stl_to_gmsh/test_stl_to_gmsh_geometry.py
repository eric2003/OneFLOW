from __future__ import annotations
import json, shutil, struct, subprocess, tempfile, unittest
from pathlib import Path
import sys
from grid.tests.python.stl_to_gmsh.fixture_paths import THREE_D_FIXTURE_ROOT
from grid.stl_to_gmsh.converter import (
    Stl2DError, _validate_tetrahedral_boundary, _weld_vertices,
    build_geo, convert, extract_boundary, inspect_msh4, read_stl,
    validate_closed_genus_zero_surface,
)

ROOT = Path(__file__).resolve().parents[4]
DATA = ROOT / "grid" / "tests" / "fixtures" / "stl_to_gmsh" / "legacy_square"

class Stl2DGmshTest(unittest.TestCase):
    def test_tetrahedral_boundary_validation_accepts_arbitrary_two_cell_mesh(self):
        elements = [
            (3, 4, (1, 2, 3, 4)),
            (3, 4, (1, 3, 2, 5)),
            (2, 2, (1, 2, 4)),
            (2, 2, (2, 3, 4)),
            (2, 2, (1, 3, 4)),
            (2, 2, (1, 2, 5)),
            (2, 2, (2, 3, 5)),
            (2, 2, (1, 3, 5)),
        ]
        report = _validate_tetrahedral_boundary(elements)
        self.assertEqual(report["tetrahedron_cells"], 2)
        self.assertEqual(report["exterior_faces"], 6)
        self.assertEqual(report["internal_faces"], 1)
        self.assertEqual(report["surface_triangles"], 6)

    def test_tetrahedral_boundary_validation_rejects_unmatched_surface_triangle(self):
        elements = [
            (3, 4, (1, 2, 3, 4)),
            (3, 4, (1, 3, 2, 5)),
            (2, 2, (2, 4, 5)),
            (2, 2, (2, 3, 4)),
            (2, 2, (1, 3, 4)),
            (2, 2, (1, 2, 5)),
            (2, 2, (2, 3, 5)),
            (2, 2, (1, 3, 5)),
        ]
        with self.assertRaisesRegex(Stl2DError, "does not match any TETRA_4 face"):
            _validate_tetrahedral_boundary(elements)

    def test_ascii_square_extracts_four_boundary_edges(self):
        tris = read_stl(DATA / "square.stl")
        self.assertEqual(len(tris), 2)
        self.assertEqual(len(extract_boundary(tris)), 4)

    def test_binary_stl_is_supported(self):
        tris = [((0.,0.,0.),(1.,0.,0.),(1.,1.,0.)),((0.,0.,0.),(1.,1.,0.),(0.,1.,0.))]
        data = bytearray(80) + bytearray(struct.pack("<I",2))
        for tri in tris: data.extend(struct.pack("<12fH",0,0,1,*tri[0],*tri[1],*tri[2],0))
        with tempfile.TemporaryDirectory() as temp:
            path = Path(temp) / "square.stl"; path.write_bytes(data)
            self.assertEqual(len(extract_boundary(read_stl(path))),4)

    def test_geo_has_quad_and_four_physical_boundary_groups(self):
        with tempfile.TemporaryDirectory() as temp:
            geo = Path(temp) / "square.geo"
            report = convert(DATA/"square.stl",DATA/"square.boundary.json",geo)
            content = geo.read_text()
            self.assertEqual(report["boundary_edges"],4)
            for name in ("Inlet","Outlet","Symmetry","Farfield"):
                self.assertIn(f'Physical Curve("{name}")',content)
            self.assertIn("Transfinite Surface {1};",content)
            self.assertIn("Recombine Surface {1};",content)
            self.assertIn('Physical Surface("Fluid")',content)

    def test_gmsh_cli_generates_one_quad_and_four_boundary_lines(self):
        gmsh = shutil.which("gmsh")
        if not gmsh:
            self.skipTest("Gmsh executable is not installed")
        with tempfile.TemporaryDirectory() as temp:
            geo = Path(temp) / "square.geo"
            msh = Path(temp) / "square.msh"
            convert(DATA/"square.stl", DATA/"square.boundary.json", geo)
            subprocess.run([gmsh, str(geo), "-2", "-format", "msh4", "-o", str(msh)], check=True)
            summary = inspect_msh4(msh)
            self.assertEqual(summary["format"], "4.1")
            self.assertEqual(summary["nodes"], 4)
            self.assertEqual(summary["quadrilateral_elements"], 1)
            self.assertEqual(summary["line_elements"], 4)
            names = {group["name"] for group in summary["physical_groups"]}
            self.assertEqual(names, {"Inlet", "Outlet", "Symmetry", "Farfield", "Fluid"})

    def test_two_quad_layout_splits_the_horizontal_edges_into_two_cells(self):
        config = json.loads((DATA / "square.boundary.json").read_text(encoding="utf-8"))
        config.pop("one_quad_cell", None)
        config["transfinite_cells"] = {"x": 2, "y": 1}
        with tempfile.TemporaryDirectory() as temp:
            sidecar = Path(temp) / "layout.json"
            geo = Path(temp) / "two_quads.geo"
            sidecar.write_text(json.dumps(config), encoding="utf-8")
            report = convert(DATA / "square.stl", sidecar, geo)
            content = geo.read_text(encoding="utf-8")
            self.assertEqual(report["structured_cells"], {"x": 2, "y": 1, "total": 2})
            self.assertIn("Transfinite Curve {1, 3} = 3;", content)
            self.assertIn("Transfinite Curve {2, 4} = 2;", content)
            self.assertIn("Transfinite Surface {1};", content)
            self.assertIn("Recombine Surface {1};", content)

    def test_transfinite_cell_counts_must_be_positive_integers(self):
        config = json.loads((DATA / "square.boundary.json").read_text(encoding="utf-8"))
        config.pop("one_quad_cell", None)
        config["transfinite_cells"] = {"x": 0, "y": 1}
        with tempfile.TemporaryDirectory() as temp:
            sidecar = Path(temp) / "invalid.json"
            sidecar.write_text(json.dumps(config), encoding="utf-8")
            with self.assertRaisesRegex(Stl2DError, "positive integers"):
                convert(DATA / "square.stl", sidecar, Path(temp) / "invalid.geo")

    def test_gmsh_cli_generates_two_adjacent_square_cells_and_boundary_groups(self):
        gmsh = shutil.which("gmsh")
        if not gmsh:
            self.skipTest("Gmsh executable is not installed")
        case = ROOT / "grid" / "stl_to_gmsh" / "2d" / "two_square_cells" / "python"
        with tempfile.TemporaryDirectory() as temp:
            geo = Path(temp) / "two_quads.geo"
            msh = Path(temp) / "two_quads.msh"
            convert(
                case / "input" / "model.stl",
                case / "script" / "layout.json",
                geo,
            )
            subprocess.run([gmsh, str(geo), "-2", "-format", "msh4", "-o", str(msh)], check=True)
            summary = inspect_msh4(msh)
            self.assertEqual(summary["format"], "4.1")
            self.assertEqual(summary["nodes"], 6)
            self.assertEqual(summary["line_elements"], 6)
            self.assertEqual(summary["quadrilateral_elements"], 2)
            names = {group["name"] for group in summary["physical_groups"]}
            self.assertEqual(names, {"inflow", "outflow", "symmetry", "farfield", "fluid_domain"})

    def test_stl_to_gmsh_case_uses_two_adjacent_unit_square_cells(self):
        case = ROOT / "grid" / "stl_to_gmsh" / "2d" / "two_square_cells" / "python"
        triangles = read_stl(case / "input" / "model.stl")
        loop = extract_boundary(triangles)
        self.assertEqual(len(loop), 4)
        self.assertEqual((min(p[0] for p in loop), max(p[0] for p in loop)), (0.0, 2.0))
        self.assertEqual((min(p[1] for p in loop), max(p[1] for p in loop)), (0.0, 1.0))
        with tempfile.TemporaryDirectory() as temp:
            report = convert(
                case / "input" / "model.stl",
                case / "script" / "layout.json",
                Path(temp) / "two_quads.geo",
            )
        self.assertEqual(report["structured_cells"], {"x": 2, "y": 1, "total": 2})

    def test_inspect_msh4_reads_element_blocks_and_boundary_names(self):
        content = """$MeshFormat
4.1 0 8
$EndMeshFormat
$PhysicalNames
5
1 1 "inflow"
1 2 "outflow"
1 3 "symmetry"
1 4 "farfield"
2 5 "fluid_domain"
$EndPhysicalNames
$Nodes
4 4 1 4
0 1 0 1
1
0 0 0
0 2 0 1
2
1 0 0
0 3 0 1
3
1 1 0
0 4 0 1
4
0 1 0
$EndNodes
$Elements
5 5 1 5
1 1 1 1
1 1 2
1 2 1 1
2 2 3
1 3 1 1
3 3 4
1 4 1 1
4 4 1
2 1 3 1
5 1 2 3 4
$EndElements
"""
        with tempfile.TemporaryDirectory() as temp:
            path = Path(temp) / "square.msh"
            path.write_text(content, encoding="utf-8")
            summary = inspect_msh4(path)
        self.assertEqual(summary["nodes"], 4)
        self.assertEqual(summary["line_elements"], 4)
        self.assertEqual(summary["quadrilateral_elements"], 1)
        self.assertEqual(
            {group["name"] for group in summary["physical_groups"]},
            {"inflow", "outflow", "symmetry", "farfield", "fluid_domain"},
        )

    def test_inspect_msh4_reports_tetrahedron_mean_ratio_and_volume(self):
        content = """$MeshFormat
4.1 0 8
$EndMeshFormat
$PhysicalNames
0
$EndPhysicalNames
$Nodes
4 4 1 4
0 1 0 1
1
0 0 0
0 2 0 1
2
1 0 0
0 3 0 1
3
0 1 0
0 4 0 1
4
0 0 1
$EndNodes
$Elements
5 5 1 5
2 1 2 1
1 1 2 3
2 2 2 1
2 1 2 4
2 3 2 1
3 2 3 4
2 4 2 1
4 1 3 4
3 5 4 1
5 1 2 3 4
$EndElements
"""
        with tempfile.TemporaryDirectory() as temporary:
            path = Path(temporary) / "tetrahedron.msh"
            path.write_text(content, encoding="utf-8")
            summary = inspect_msh4(path)
        quality = summary["tetrahedron_quality"]
        self.assertEqual(quality["metric"], "mean_ratio")
        self.assertEqual(quality["degenerate_count"], 0)
        self.assertGreater(quality["minimum_quality"], 0.8)
        self.assertLess(quality["minimum_quality"], 0.9)
        self.assertAlmostEqual(quality["minimum_volume"], 1.0 / 6.0)
        self.assertAlmostEqual(quality["total_volume"], 1.0 / 6.0)
        self.assertEqual(
            quality["quality_percentiles"],
            {
                "p05": quality["minimum_quality"],
                "p50": quality["minimum_quality"],
                "p95": quality["minimum_quality"],
            },
        )
        self.assertEqual(
            quality["quality_below_threshold_counts"],
            {"0.1": 0, "0.2": 0, "0.3": 0},
        )
        self.assertEqual(len(quality["worst_elements"]), 1)
        self.assertEqual(quality["worst_elements"][0]["element_tag"], 5)
        self.assertEqual(quality["worst_elements"][0]["node_tags"], [1, 2, 3, 4])
        self.assertEqual(quality["worst_elements"][0]["centroid"], [0.25, 0.25, 0.25])

    def test_inspect_msh4_reports_degenerate_tetrahedron_without_blocking(self):
        content = """$MeshFormat
4.1 0 8
$EndMeshFormat
$PhysicalNames
0
$EndPhysicalNames
$Nodes
4 4 1 4
0 1 0 1
1
0 0 0
0 2 0 1
2
1 0 0
0 3 0 1
3
0 1 0
0 4 0 1
4
1 1 0
$EndNodes
$Elements
5 5 1 5
2 1 2 1
1 1 2 3
2 2 2 1
2 1 2 4
2 3 2 1
3 2 3 4
2 4 2 1
4 1 3 4
3 5 4 1
5 1 2 3 4
$EndElements
"""
        with tempfile.TemporaryDirectory() as temporary:
            path = Path(temporary) / "degenerate.msh"
            path.write_text(content, encoding="utf-8")
            summary = inspect_msh4(path)
        quality = summary["tetrahedron_quality"]
        self.assertEqual(summary["tetrahedron_elements"], 1)
        self.assertEqual(quality["degenerate_count"], 1)
        self.assertEqual(quality["minimum_quality"], 0.0)
        self.assertEqual(quality["minimum_volume"], 0.0)
        self.assertEqual(quality["quality_below_threshold_counts"]["0.3"], 1)
        self.assertEqual(len(quality["worst_elements"]), 1)
        self.assertEqual(quality["worst_elements"][0]["element_tag"], 5)

    def test_unit_sphere_stl_is_closed_outward_and_genus_zero(self):
        case = THREE_D_FIXTURE_ROOT / "sphere" / "automatic_tetrahedra" / "python"
        triangles = read_stl(case / "input" / "model.stl")
        report = validate_closed_genus_zero_surface(triangles, 1.0e-10)
        self.assertEqual(report["triangles"], 1280)
        self.assertEqual(report["euler_characteristic"], 2)
        self.assertGreater(report["signed_volume"], 0.0)
        points = [point for triangle in triangles for point in triangle]
        self.assertAlmostEqual(min(point[0] for point in points), -1.0, delta=1.0e-6)
        self.assertAlmostEqual(max(point[0] for point in points), 1.0, delta=1.0e-6)
        for point in points:
            self.assertAlmostEqual(sum(value * value for value in point), 1.0, delta=2.0e-6)


    def test_six_to_one_prolate_spheroid_uses_generic_closed_surface_path(self):
        sphere_case = ROOT / "grid" / "stl_to_gmsh" / "3d" / "sphere" / "automatic_tetrahedra" / "python"
        sphere_triangles = read_stl(sphere_case / "input" / "model.stl")
        # Stretch the unit-sphere reference mesh along its major axis and
        # contract both transverse axes: a/b = 3/0.5 = 6.
        spheroid = [
            tuple((point[0] * 3.0, point[1] * 0.5, point[2] * 0.5) for point in triangle)
            for triangle in sphere_triangles
        ]
        sphere_topology = validate_closed_genus_zero_surface(sphere_triangles, 1.0e-10)
        topology = validate_closed_genus_zero_surface(spheroid, 1.0e-10)
        self.assertEqual(topology["euler_characteristic"], 2)
        self.assertEqual(topology["triangles"], 1280)
        self.assertAlmostEqual(topology["signed_volume"], sphere_topology["signed_volume"] * 0.75, delta=1.0e-9)

        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            stl = root / "prolate_spheroid_6_to_1.stl"
            with stl.open("w", encoding="ascii", newline="\n") as stream:
                stream.write("solid prolate_spheroid_6_to_1\n")
                for triangle in spheroid:
                    a, b, c = triangle
                    ab = tuple(b[i] - a[i] for i in range(3))
                    ac = tuple(c[i] - a[i] for i in range(3))
                    normal = (
                        ab[1] * ac[2] - ab[2] * ac[1],
                        ab[2] * ac[0] - ab[0] * ac[2],
                        ab[0] * ac[1] - ab[1] * ac[0],
                    )
                    length = sum(value * value for value in normal) ** 0.5
                    normal = tuple(value / length for value in normal)
                    stream.write(" facet normal " + " ".join(f"{v:.9g}" for v in normal) + "\n")
                    stream.write("  outer loop\n")
                    for point in triangle:
                        stream.write("   vertex " + " ".join(f"{v:.9g}" for v in point) + "\n")
                    stream.write("  endloop\n endfacet\n")
                stream.write("endsolid prolate_spheroid_6_to_1\n")
            sidecar = root / "layout.json"
            sidecar.write_text(json.dumps({
                "volume_mesh": "closed_surface_automatic_tetrahedra",
                "mesh_dimension": 3,
                "mesh_size": 0.25,
                "surface_name": "fluid_domain",
                "boundary_name": "wall",
                "surface_angle_degrees": 40.0,
                "curve_angle_degrees": 180.0,
            }), encoding="utf-8")
            geo = root / "prolate_spheroid_6_to_1.geo"
            report = convert(stl, sidecar, geo, tolerance=1.0e-8)
            generated = geo.read_text(encoding="utf-8")
            self.assertEqual(report["euler_characteristic"], 2)
            self.assertIn("Merge ", generated)
            self.assertIn("CreateGeometry;", generated)
            self.assertIn("Volume(1) = {1};", generated)
            self.assertIn('Physical Surface("wall")', generated)
            self.assertIn('Physical Volume("fluid_domain")', generated)

    def test_unit_sphere_geo_uses_stl_classification_and_one_volume(self):
        case = ROOT / "grid" / "stl_to_gmsh" / "3d" / "sphere" / "automatic_tetrahedra" / "python"
        with tempfile.TemporaryDirectory() as temp:
            geo = Path(temp) / "sphere.geo"
            report = convert(
                case / "input/model.stl",
                case / "script/layout.json",
                geo,
                tolerance=1.0e-10,
            )
            content = geo.read_text(encoding="utf-8")
        self.assertEqual(report["euler_characteristic"], 2)
        self.assertIn("Merge ", content)
        self.assertGreater(len(content.splitlines()), 10)
        self.assertIn("ClassifySurfaces{", content)
        self.assertIn(", 1, 1,", content)
        self.assertIn("CreateGeometry;", content)
        self.assertIn("Surface Loop(1) = {surfaceEntities[]};", content)
        self.assertIn("Volume(1) = {1};", content)
        self.assertIn('Physical Surface("wall")', content)
        self.assertIn('Physical Volume("fluid_domain")', content)
        self.assertIn("Mesh.MeshSizeMax = 0.25;", content)
        self.assertFalse((case / "results").exists())

    def test_unit_sphere_geo_supports_independent_mesh_size_bounds(self):
        case = ROOT / "grid" / "stl_to_gmsh" / "3d" / "sphere" / "automatic_tetrahedra" / "python"
        with tempfile.TemporaryDirectory() as temporary:
            sidecar = Path(temporary) / "layout.json"
            geo = Path(temporary) / "sphere.geo"
            config = json.loads((case / "script/layout.json").read_text(encoding="utf-8"))
            config.pop("mesh_size", None)
            config["mesh_size_min"] = 0.08
            config["mesh_size_max"] = 0.20
            sidecar.write_text(json.dumps(config), encoding="utf-8")
            report = convert(case / "input/model.stl", sidecar, geo, tolerance=1.0e-10)
            generated = geo.read_text(encoding="utf-8")
        self.assertEqual(report["mesh_size_min"], 0.08)
        self.assertEqual(report["mesh_size_max"], 0.20)
        self.assertIn("Mesh.MeshSizeMin = 0.08;", generated)
        self.assertIn("Mesh.MeshSizeMax = 0.2;", generated)
        self.assertFalse((case / "results").exists())

    def test_direct_stl_volume_mesh_command_generates_tetrahedra(self):
        gmsh = shutil.which("gmsh")
        if not gmsh:
            self.skipTest("Gmsh executable is not installed")
        source = ROOT / "grid" / "stl_to_gmsh" / "3d" / "sphere" / "automatic_tetrahedra" / "python" / "input" / "model.stl"
        runner = ROOT / "grid" / "stl_to_gmsh" / "generate_volume_mesh.py"
        with tempfile.TemporaryDirectory() as temporary:
            output = Path(temporary) / "sphere.msh"
            result = subprocess.run(
                [
                    sys.executable, str(runner),
                    "--stl", str(source),
                    "--output", str(output),
                    "--mesh-size", "0.2",
                    "--gmsh", gmsh,
                ],
                cwd=ROOT,
                text=True,
                capture_output=True,
                check=False,
            )
            self.assertEqual(result.returncode, 0, msg=result.stdout + "\\n" + result.stderr)
            report = json.loads(output.with_suffix(".report.json").read_text(encoding="utf-8"))
            self.assertTrue(report["validated"])
            self.assertGreater(report["mesh_summary"]["tetrahedron_elements"], 0)
            self.assertGreater(report["mesh_summary"]["triangle_elements"], 0)
            self.assertTrue(output.with_suffix(".geo").is_file())

    def test_unit_sphere_mesh_refinement_reuses_one_stl(self):
        gmsh = shutil.which("gmsh")
        if not gmsh:
            self.skipTest("Gmsh executable is not installed")
        source = ROOT / "grid" / "stl_to_gmsh" / "3d" / "sphere" / "automatic_tetrahedra" / "python"
        source_stl = (source / "input/model.stl").read_bytes()
        counts = []
        with tempfile.TemporaryDirectory() as temp:
            for level, size in (("coarse", 0.40), ("medium", 0.20), ("fine", 0.10)):
                staged = Path(temp) / level
                shutil.copytree(source, staged)
                self.assertEqual((staged / "input/model.stl").read_bytes(), source_stl)
                layout_path = staged / "script/layout.json"
                layout = json.loads(layout_path.read_text(encoding="utf-8"))
                layout["mesh_size"] = size
                layout_path.write_text(
                    json.dumps(layout, indent=2) + "\n",
                    encoding="utf-8",
                    newline="\n",
                )
                result = subprocess.run(
                    [
                        sys.executable,
                        str(ROOT / "grid/stl_to_gmsh/run_python_case.py"),
                        "--case-directory",
                        str(staged),
                        "--gmsh",
                        gmsh,
                    ],
                    cwd=staged,
                    text=True,
                    capture_output=True,
                    check=False,
                )
                diagnostic = result.stdout + "\n" + result.stderr
                geo_path = staged / "results/sphere_automatic_tetrahedra.geo"
                if geo_path.is_file():
                    diagnostic += "\nGenerated GEO:\n" + geo_path.read_text(encoding="utf-8")
                self.assertEqual(result.returncode, 0, msg=diagnostic)
                mesh = inspect_msh4(staged / "results/sphere_automatic_tetrahedra.msh")
                self.assertGreater(mesh["tetrahedron_elements"], 0)
                self.assertGreater(mesh["triangle_elements"], 0)
                self.assertEqual(mesh["hexahedron_elements"], 0)
                groups = {(item["dimension"], item["name"]) for item in mesh["physical_groups"]}
                self.assertEqual(groups, {(2, "wall"), (3, "fluid_domain")})
                counts.append((mesh["nodes"], mesh["tetrahedron_elements"]))
        self.assertLess(counts[0][0], counts[1][0])
        self.assertLess(counts[1][0], counts[2][0])
        self.assertLess(counts[0][1], counts[1][1])
        self.assertLess(counts[1][1], counts[2][1])
        self.assertFalse((source / "results").exists())

    def test_cube_single_hex_uses_layout_boundary_groups_for_all_six_faces(self):
        case = THREE_D_FIXTURE_ROOT / "cube" / "single_hex" / "python"
        with tempfile.TemporaryDirectory() as temp:
            geo = Path(temp) / "cube_single_hex.geo"
            report = convert(
                case / "input" / "model.stl",
                case / "script" / "layout.json",
                geo,
            )
            geometry = geo.read_text(encoding="utf-8")
        expected = {
            "xmin_inflow": 3,
            "xmax_outflow": 4,
            "ymin_wall": 5,
            "ymax_farfield": 6,
            "zmin_symmetry": 1,
            "zmax_symmetry": 2,
        }
        for name, surface_id in expected.items():
            self.assertIn(f'Physical Surface("{name}") = {{{surface_id}}};', geometry)
        self.assertEqual(report["physical_groups"], sorted([*expected, "fluid_domain"]))
        self.assertEqual(geometry.count('Physical Surface("'), 6)
        self.assertIn('Physical Volume("fluid_domain") = {1};', geometry)


    def test_cube_volume_mesh_strategies_keep_the_same_geometry_and_distinct_topology(self):
        root = ROOT / "grid" / "stl_to_gmsh" / "3d" / "cube"
        gmsh = shutil.which("gmsh")
        cases = {
            "single_hex": ("axis_aligned_cube_single_hex", 1, True),
            "six_tetrahedra": ("axis_aligned_cube_six_tetrahedra", 6, False),
            "automatic_tetrahedra": ("axis_aligned_cube_automatic_tetrahedra", None, False),
        }
        source_stl = (root / "single_hex/python/input/model.stl").read_bytes()
        for name, (strategy, expected_tetrahedra, recombine) in cases.items():
            case = root / name / "python"
            self.assertEqual((case / "input/model.stl").read_bytes(), source_stl)
            layout = json.loads((case / "script/layout.json").read_text(encoding="utf-8"))
            self.assertEqual(layout["volume_mesh"], strategy)
            with tempfile.TemporaryDirectory() as temp:
                geo = Path(temp) / f"{name}.geo"
                convert(case / "input/model.stl", case / "script/layout.json", geo)
                geometry = geo.read_text(encoding="utf-8")
                self.assertIn('Physical Volume("fluid_domain")', geometry)
                if recombine:
                    self.assertIn("Recombine Volume {1};", geometry)
                elif name == "six_tetrahedra":
                    self.assertIn("Transfinite Volume {1} = {1, 2, 3, 4, 5, 6, 7, 8};", geometry)
                    self.assertNotIn("Recombine Volume", geometry)
                    self.assertNotIn("Recombine Surface", geometry)
                else:
                    self.assertIn("Mesh.MeshSizeMin = 0.5;", geometry)
                    self.assertNotIn("Transfinite Volume", geometry)
                if gmsh is None:
                    continue
                msh = Path(temp) / f"{name}.msh"
                subprocess.run([gmsh, str(geo), "-3", "-format", "msh4", "-o", str(msh)],
                               check=True, capture_output=True, text=True)
                summary = inspect_msh4(msh)
                groups = {
                    (item["dimension"], item["name"])
                    for item in summary["physical_groups"]
                }
                self.assertEqual(groups, {
                    (2, "xmin_inflow"), (2, "xmax_outflow"),
                    (2, "ymin_wall"), (2, "ymax_farfield"),
                    (2, "zmin_symmetry"), (2, "zmax_symmetry"),
                    (3, "fluid_domain"),
                })
                if name == "single_hex":
                    self.assertEqual(summary["hexahedron_elements"], 1)
                elif name == "six_tetrahedra":
                    self.assertEqual(summary["nodes"], 8)
                    self.assertEqual(summary["triangle_elements"], 12)
                    self.assertEqual(summary["tetrahedron_elements"], 6)
                else:
                    self.assertGreater(summary["tetrahedron_elements"], 0)
                    self.assertGreater(summary["triangle_elements"], 0)
                    self.assertEqual(summary["quadrilateral_elements"], 0)
                    self.assertEqual(summary["hexahedron_elements"], 0)


    def test_cube_volume_mesh_strategies_keep_the_same_geometry_and_distinct_topology(self):
        root = ROOT / "grid" / "stl_to_gmsh" / "3d" / "cube"
        gmsh = shutil.which("gmsh")
        cases = {
            "single_hex": "axis_aligned_cube_single_hex",
            "six_tetrahedra": "axis_aligned_cube_six_tetrahedra",
            "automatic_tetrahedra": "axis_aligned_cube_automatic_tetrahedra",
        }
        source_stl = (root / "single_hex" / "python/input/model.stl").read_bytes()
        for name, strategy in cases.items():
            case = root / name / "python"
            self.assertEqual((case / "input/model.stl").read_bytes(), source_stl)
            layout = json.loads((case / "script/layout.json").read_text(encoding="utf-8"))
            self.assertEqual(layout["volume_mesh"], strategy)
            with tempfile.TemporaryDirectory() as temp:
                geo = Path(temp) / f"{name}.geo"
                convert(case / "input/model.stl", case / "script/layout.json", geo)
                geometry = geo.read_text(encoding="utf-8")
                self.assertIn('Physical Volume("fluid_domain")', geometry)
                if name == "single_hex":
                    self.assertIn("Recombine Volume {1};", geometry)
                elif name == "six_tetrahedra":
                    self.assertIn("Transfinite Volume {1} = {1, 2, 3, 4, 5, 6, 7, 8};", geometry)
                    self.assertNotIn("Recombine Volume", geometry)
                    self.assertNotIn("Recombine Surface", geometry)
                else:
                    self.assertIn("Mesh.MeshSizeMin = 0.5;", geometry)
                    self.assertNotIn("Transfinite Volume", geometry)
                if gmsh is None:
                    continue
                msh = Path(temp) / f"{name}.msh"
                subprocess.run(
                    [gmsh, str(geo), "-3", "-format", "msh4", "-o", str(msh)],
                    check=True, capture_output=True, text=True,
                )
                summary = inspect_msh4(msh)
                groups = {(item["dimension"], item["name"]) for item in summary["physical_groups"]}
                self.assertEqual(groups, {
                    (2, "xmin_inflow"), (2, "xmax_outflow"), (2, "ymin_wall"),
                    (2, "ymax_farfield"), (2, "zmin_symmetry"),
                    (2, "zmax_symmetry"), (3, "fluid_domain"),
                })
                if name == "single_hex":
                    self.assertEqual(summary["hexahedron_elements"], 1)
                    self.assertEqual(summary["quadrilateral_elements"], 6)
                elif name == "six_tetrahedra":
                    self.assertEqual(summary["nodes"], 8)
                    self.assertEqual(summary["triangle_elements"], 12)
                    self.assertEqual(summary["tetrahedron_elements"], 6)
                else:
                    self.assertGreater(summary["tetrahedron_elements"], 0)
                    self.assertGreater(summary["triangle_elements"], 0)
                    self.assertEqual(summary["quadrilateral_elements"], 0)
                    self.assertEqual(summary["hexahedron_elements"], 0)

    def test_cube_single_hex_rejects_incomplete_boundary_groups(self):
        case = ROOT / "grid" / "stl_to_gmsh" / "3d/fixtures/cube/single_hex" / "python"
        config = json.loads(
            (case / "script" / "layout.json").read_text(encoding="utf-8")
        )
        config["boundary_groups"].pop("zmax")
        with tempfile.TemporaryDirectory() as temp:
            sidecar = Path(temp) / "invalid_cube.json"
            sidecar.write_text(json.dumps(config), encoding="utf-8")
            with self.assertRaisesRegex(Stl2DError, "must define xmin"):
                convert(
                    case / "input" / "model.stl",
                    sidecar,
                    Path(temp) / "invalid.geo",
                )

    def test_non_planar_stl_is_rejected(self):
        with self.assertRaisesRegex(Stl2DError,"constant-Z"):
            extract_boundary([((0.,0.,0.),(1.,0.,0.),(1.,1.,0.1))])

    def test_disconnected_loops_are_rejected(self):
        tris=[((0.,0.,0.),(1.,0.,0.),(0.,1.,0.)),((2.,0.,0.),(3.,0.,0.),(2.,1.,0.))]
        with self.assertRaises(Stl2DError): extract_boundary(tris)

    def test_sidecar_must_assign_every_edge(self):
        cfg=json.loads((DATA/"square.boundary.json").read_text()); cfg["boundaries"].pop()
        with tempfile.TemporaryDirectory() as temp:
            sidecar=Path(temp)/"partial.json"; sidecar.write_text(json.dumps(cfg))
            with self.assertRaisesRegex(Stl2DError,"every outer edge"):
                convert(DATA/"square.stl",sidecar,Path(temp)/"out.geo")

    def test_one_quad_requires_four_vertices(self):
        loop=[(0.,0.,0.),(1.,0.,0.),(1.,1.,0.),(0.5,1.5,0.),(0.,1.,0.)]
        with self.assertRaisesRegex(Stl2DError,"exactly four"):
            build_geo(loop,{},{"one_quad_cell":True})


    def test_stl_body_generates_outer_fluid_domain_and_five_physical_groups(self):
        config = {
            "surface_name": "Fluid",
            "mesh_size": 0.25,
            "domain": {
                "xmin": -1.0, "xmax": 2.0, "ymin": -1.0, "ymax": 2.0,
                "boundaries": {
                    "left": "Inlet",
                    "right": "Outlet",
                    "bottom": "Symmetry",
                    "top": "Farfield"
                }
            },
            "body_boundary_name": "Wall"
        }
        with tempfile.TemporaryDirectory() as temp:
            sidecar = Path(temp) / "domain.json"
            geo = Path(temp) / "body_domain.geo"
            sidecar.write_text(json.dumps(config), encoding="utf-8")
            report = convert(DATA / "square.stl", sidecar, geo)
            content = geo.read_text(encoding="utf-8")
            self.assertEqual(report["body_boundary_edges"], 4)
            self.assertIn("Curve Loop(1) = {5, 6, 7, 8};", content)
            self.assertIn("Curve Loop(2) = {1, 2, 3, 4};", content)
            self.assertIn("Plane Surface(1) = {1, 2};", content)
            for name in ("Wall", "Inlet", "Outlet", "Symmetry", "Farfield", "Fluid"):
                self.assertIn(f'Physical Curve("{name}")' if name != "Fluid"
                              else f'Physical Surface("{name}")', content)

    def test_outer_domain_must_strictly_enclose_stl_body(self):
        config = {
            "domain": {
                "xmin": 0.0, "xmax": 2.0, "ymin": -1.0, "ymax": 2.0,
                "boundaries": {
                    "left": "Inlet", "right": "Outlet",
                    "bottom": "Symmetry", "top": "Farfield"
                }
            }
        }
        with tempfile.TemporaryDirectory() as temp:
            sidecar = Path(temp) / "domain.json"
            sidecar.write_text(json.dumps(config), encoding="utf-8")
            with self.assertRaisesRegex(Stl2DError, "strictly enclose"):
                convert(DATA / "square.stl", sidecar, Path(temp) / "invalid.geo")

    def test_outer_domain_allows_shared_physical_group_for_multiple_sides(self):
        config = {
            "domain": {
                "xmin": -1.0, "xmax": 2.0, "ymin": -1.0, "ymax": 2.0,
                "boundaries": {
                    "left": "Inlet", "right": "Outlet",
                    "bottom": "Farfield", "top": "Farfield"
                }
            }
        }
        with tempfile.TemporaryDirectory() as temp:
            sidecar = Path(temp) / "domain.json"
            geo = Path(temp) / "domain.geo"
            sidecar.write_text(json.dumps(config), encoding="utf-8")
            convert(DATA / "square.stl", sidecar, geo)
            content = geo.read_text(encoding="utf-8")
            self.assertEqual(content.count('Physical Curve("Farfield")'), 1)
            farfield = next(
                line for line in content.splitlines()
                if 'Physical Curve("Farfield")' in line
            )
            curve_ids = farfield.split("{", 1)[1].split("}", 1)[0].split(",")
            self.assertEqual(len(curve_ids), 2)
            self.assertIn('Physical Curve("Inlet")', content)
            self.assertIn('Physical Curve("Outlet")', content)


    def test_gmsh_cli_generates_external_flow_domain_physical_groups(self):
        gmsh = shutil.which("gmsh")
        if not gmsh:
            self.skipTest("Gmsh executable is not installed")
        config = {
            "mesh_size": 0.5,
            "domain": {
                "xmin": -1.0, "xmax": 2.0, "ymin": -1.0, "ymax": 2.0,
                "boundaries": {
                    "left": "Inlet", "right": "Outlet",
                    "bottom": "Symmetry", "top": "Farfield"
                }
            },
            "body_boundary_name": "Wall"
        }
        with tempfile.TemporaryDirectory() as temp:
            sidecar = Path(temp) / "domain.json"
            geo = Path(temp) / "body_domain.geo"
            msh = Path(temp) / "body_domain.msh"
            sidecar.write_text(json.dumps(config), encoding="utf-8")
            convert(DATA / "square.stl", sidecar, geo)
            subprocess.run([gmsh, str(geo), "-2", "-format", "msh4", "-o", str(msh)], check=True)
            summary = inspect_msh4(msh)
            names = {group["name"] for group in summary["physical_groups"]}
            self.assertEqual(names, {"Wall", "Inlet", "Outlet", "Symmetry", "Farfield", "Fluid"})
            self.assertGreater(summary["line_elements"], 0)
            self.assertGreater(summary["triangle_elements"], 0)

    def test_stl_inspection_case_writes_report_without_touching_source_tree(self):
        import sys
        script = ROOT / "grid" / "stl_import" / "inspect.py"
        with tempfile.TemporaryDirectory() as temp:
            report = Path(temp) / "stl_report.json"
            subprocess.run(
                [sys.executable, str(script), "--input", str(DATA / "square.stl"),
                 "--output", str(report)],
                check=True,
            )
            result = json.loads(report.read_text(encoding="utf-8"))
            self.assertEqual(result["format"], "ascii")
            self.assertEqual(result["triangle_count"], 2)
            self.assertTrue(result["planar_xy"])
            self.assertEqual(result["constant_z"], 0.0)


    def test_welding_matches_across_rounding_cell_boundary(self):
        raw = [
            (0.0, 0.0, 0.0), (0.2, 0.0, 0.0), (0.2, 0.2, 0.0),
            (0.201, 0.2, 0.0), (0.0, 0.2, 0.0), (0.001, 0.0, 0.0),
        ]
        points, triangles = _weld_vertices(raw, 0.1)
        self.assertEqual(len(points), 4)
        self.assertEqual(triangles[0][0], triangles[1][2])
        self.assertEqual(triangles[0][2], triangles[1][0])

    def test_welding_rejects_false_merge_within_rounded_cell(self):
        raw = [
            (0.49, 0.49, 0.0), (2.0, 0.0, 0.0), (0.0, 2.0, 0.0),
            (-0.49, -0.49, 0.0), (2.0, 1.0, 0.0), (0.0, 2.0, 1.0),
        ]
        points, triangles = _weld_vertices(raw, 1.0)
        self.assertNotEqual(triangles[0][0], triangles[1][0])
        self.assertEqual(len(points), 6)

    def test_welding_does_not_merge_at_exact_tolerance(self):
        points, triangles = _weld_vertices(
            [(0.0, 0.0, 0.0), (3.0, 0.0, 0.0), (0.0, 3.0, 0.0),
             (1.0, 0.0, 0.0), (4.0, 0.0, 0.0), (0.0, 4.0, 0.0)],
            1.0,
        )
        self.assertNotEqual(triangles[0][0], triangles[1][0])

    def test_welding_does_not_take_transitive_closure(self):
        raw = [
            (0.0, 0.0, 0.0), (4.0, 0.0, 0.0), (0.0, 4.0, 0.0),
            (0.75, 0.0, 0.0), (4.0, 1.0, 0.0), (0.0, 4.0, 1.0),
            (1.5, 0.0, 0.0), (5.0, 0.0, 0.0), (0.0, 5.0, 0.0),
        ]
        points, triangles = _weld_vertices(raw, 1.0)
        self.assertEqual(triangles[0][0], triangles[1][0])
        self.assertNotEqual(triangles[0][0], triangles[2][0])

if __name__ == "__main__": unittest.main()
