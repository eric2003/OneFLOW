from __future__ import annotations

import hashlib
import json
import math
import shutil
import tempfile
import unittest
from pathlib import Path


def _box_facets():
    """Return a closed 4 x 1 x 0.8 box as twelve outward-oriented STL triangles."""
    faces = (
        # x-min, x-max, y-min, y-max, z-min, z-max
        ((0, 0, 0), (0, 0, 0.8), (0, 1, 0.8), (0, 1, 0)),
        ((4, 0, 0), (4, 1, 0), (4, 1, 0.8), (4, 0, 0.8)),
        ((0, 0, 0), (4, 0, 0), (4, 0, 0.8), (0, 0, 0.8)),
        ((0, 1, 0), (0, 1, 0.8), (4, 1, 0.8), (4, 1, 0)),
        ((0, 0, 0), (0, 1, 0), (4, 1, 0), (4, 0, 0)),
        ((0, 0, 0.8), (4, 0, 0.8), (4, 1, 0.8), (0, 1, 0.8)),
    )
    return [(face[0], face[1], face[2]) for face in faces] + [
        (face[0], face[2], face[3]) for face in faces
    ]


def _write_sparse_box_stl(path: Path) -> None:
    facets = _box_facets()
    with path.open("w", encoding="ascii", newline="\n") as stream:
        stream.write("solid sparse_box\n")
        for triangle in facets:
            a, b, c = triangle
            ab = tuple(b[i] - a[i] for i in range(3))
            ac = tuple(c[i] - a[i] for i in range(3))
            normal = (
                ab[1] * ac[2] - ab[2] * ac[1],
                ab[2] * ac[0] - ab[0] * ac[2],
                ab[0] * ac[1] - ab[1] * ac[0],
            )
            length = math.sqrt(sum(value * value for value in normal))
            normal = tuple(value / length for value in normal)
            stream.write("  facet normal {:.17g} {:.17g} {:.17g}\n".format(*normal))
            stream.write("    outer loop\n")
            for point in triangle:
                stream.write("      vertex {:.17g} {:.17g} {:.17g}\n".format(*point))
            stream.write("    endloop\n  endfacet\n")
        stream.write("endsolid sparse_box\n")


def _tetrahedron_volume(a, b, c, d):
    ab = tuple(b[i] - a[i] for i in range(3))
    ac = tuple(c[i] - a[i] for i in range(3))
    ad = tuple(d[i] - a[i] for i in range(3))
    cross = (
        ac[1] * ad[2] - ac[2] * ad[1],
        ac[2] * ad[0] - ac[0] * ad[2],
        ac[0] * ad[1] - ac[1] * ad[0],
    )
    determinant = sum(ab[i] * cross[i] for i in range(3))
    return abs(determinant) / 6.0


class CircularTeeReferenceIsolationTest(unittest.TestCase):
    def test_standalone_reference_fixture_keeps_frozen_analytic_generator(self):
        from grid.stl_to_gmsh.remesh_sparse_surface import (
            read_stl_surface_statistics,
            write_circular_tee_intersection_wall,
        )

        repository_root = Path(__file__).resolve().parents[4]
        generator_path = (
            repository_root / "grid" / "stl_to_gmsh" / "3d" / "pipe_tee"
            / "circular_duct" / "geometry" / "python"
            / "generate_circular_tee_reference.py"
        )
        generator_bytes = generator_path.read_bytes().replace(b"\r\n", b"\n")
        git_blob = hashlib.sha1(
            b"blob " + str(len(generator_bytes)).encode("ascii") + b"\0"
            + generator_bytes
        ).hexdigest()
        self.assertEqual(
            git_blob,
            "0de6fcf0f537902e36995ae7ad3520059687b50e",
            "The standalone remeshing reference generator is a frozen analytic baseline",
        )

        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            source = root / "circular_tee_intersection_wall.stl"
            write_circular_tee_intersection_wall(source)

            fixture = json.loads(
                source.with_suffix(".fixture.json").read_text(encoding="utf-8")
            )
            geometry_path = Path(fixture["source_geometry_manifest"])
            geometry = json.loads(geometry_path.read_text(encoding="utf-8"))

            self.assertEqual(fixture["source_edge_length"], 0.12)
            self.assertEqual(
                fixture["source_discretization"]["requested_max_edge_length"],
                0.12,
            )
            self.assertLessEqual(
                fixture["source_discretization"]["actual_max_edge_length"],
                0.12 * 1.05,
            )
            self.assertEqual(geometry["units"], "m")
            self.assertAlmostEqual(geometry["parameters"]["main_pipe_diameter"], 1.0)
            self.assertAlmostEqual(geometry["parameters"]["branch_pipe_diameter"], 1.0)
            self.assertAlmostEqual(geometry["parameters"]["main_length"], 4.0)
            self.assertAlmostEqual(geometry["parameters"]["branch_start_plane_z"], 0.0)
            self.assertAlmostEqual(geometry["parameters"]["branch_end_plane_z"], 2.5)
            self.assertEqual(
                geometry["generator"]["kind"],
                "analytic_cylinder_intersection_parametric_triangulation",
            )
            self.assertEqual(
                geometry["generator"]["surface_method"],
                "analytic_cylinder_intersection_parametric_triangulation",
            )
            self.assertEqual(
                fixture["source_surface_topology"]["euler_characteristic"],
                2,
            )

            statistics = read_stl_surface_statistics(source)
            self.assertEqual(
                statistics["triangle_count"],
                15562,
                "The frozen analytic reference wall must retain the historical known-good source discretization",
            )


@unittest.skipUnless(shutil.which("gmsh"), "Gmsh integration requires the Gmsh executable")
class GenericStlRemeshingTest(unittest.TestCase):
    def test_geo_preserves_boundary_derived_sizes_for_discrete_surfaces(self):
        from grid.stl_to_gmsh.remesh_sparse_surface import write_geo

        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            geo = root / "boundary_aware.geo"
            write_geo(
                root / "input.stl",
                root / "output.msh",
                geo,
                mesh_size=0.5,
            )
            generated = geo.read_text(encoding="utf-8")
            self.assertIn("Mesh.MeshSizeFromPoints = 1;", generated)
            self.assertIn("Mesh.MeshSizeExtendFromBoundary = 1;", generated)

    def test_closed_surface_validator_accepts_minimal_twelve_triangle_box(self):
        from grid.stl_to_gmsh.converter import validate_closed_genus_zero_surface

        report = validate_closed_genus_zero_surface(_box_facets(), tolerance=1.0e-10)
        self.assertEqual(report["triangles"], 12)
        self.assertEqual(report["euler_characteristic"], 2)
        self.assertAlmostEqual(report["signed_volume"], 3.2, delta=1.0e-12)

    def test_sparse_twelve_triangle_stl_is_classified_and_remeshed(self):
        try:
            import gmsh
        except ImportError as error:
            self.skipTest(f"Gmsh Python module is unavailable: {error}")

        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            source = root / "sparse_box.stl"
            output = root / "sparse_box_remeshed.msh"
            _write_sparse_box_stl(source)
            self.assertEqual(len(_box_facets()), 12)

            initialized = False
            try:
                gmsh.initialize()
                initialized = True
                gmsh.option.setNumber("General.Terminal", 0)
                gmsh.option.setNumber("Mesh.MshFileVersion", 4.1)
                gmsh.option.setNumber("Mesh.Binary", 0)
                gmsh.option.setNumber("Mesh.ElementOrder", 1)
                gmsh.option.setNumber("Mesh.MeshSizeMin", 0.25)
                gmsh.option.setNumber("Mesh.MeshSizeMax", 0.25)
                gmsh.option.setNumber("Mesh.MeshSizeFromPoints", 1)
                gmsh.option.setNumber("Mesh.MeshSizeFromCurvature", 0)
                gmsh.option.setNumber("Mesh.MeshSizeExtendFromBoundary", 1)

                gmsh.model.add("generic_sparse_stl_remesh")
                gmsh.merge(str(source))
                input_types, input_tags, _ = gmsh.model.mesh.getElements(2)
                input_triangle_count = sum(
                    len(tags) for element_type, tags in zip(input_types, input_tags)
                    if element_type == 2
                )
                self.assertEqual(input_triangle_count, 12)

                gmsh.model.mesh.classifySurfaces(
                    math.radians(40.0),
                    boundary=True,
                    forReparametrization=True,
                    curveAngle=math.pi,
                )
                gmsh.model.mesh.createGeometry()
                surfaces = [tag for dim, tag in gmsh.model.getEntities(2)]
                self.assertGreaterEqual(len(surfaces), 6)

                surface_loop = gmsh.model.geo.addSurfaceLoop(surfaces)
                volume = gmsh.model.geo.addVolume([surface_loop])
                gmsh.model.geo.synchronize()
                gmsh.model.mesh.generate(3)

                final_surface_triangles = 0
                for surface in surfaces:
                    types, element_tags, _ = gmsh.model.mesh.getElements(2, surface)
                    final_surface_triangles += sum(
                        len(tags) for element_type, tags in zip(types, element_tags)
                        if element_type == 2
                    )
                self.assertGreater(
                    final_surface_triangles,
                    input_triangle_count,
                    "Gmsh must regenerate the boundary mesh, not preserve the 12 input facets",
                )

                element_types, element_tags, element_nodes = gmsh.model.mesh.getElements(3, volume)
                tetrahedra = []
                for element_type, tags, node_blocks in zip(element_types, element_tags, element_nodes):
                    self.assertEqual(element_type, 4, "linear tetrahedra (TETRA_4) are expected")
                    tetrahedra.extend(
                        tuple(node_blocks[offset:offset + 4])
                        for offset in range(0, len(node_blocks), 4)
                    )
                self.assertTrue(tetrahedra, "Gmsh produced no volume tetrahedra")

                node_tags, coordinates, _ = gmsh.model.mesh.getNodes()
                points = {
                    int(node_tags[index]): tuple(coordinates[3 * index:3 * index + 3])
                    for index in range(len(node_tags))
                }
                xs = [point[0] for point in points.values()]
                ys = [point[1] for point in points.values()]
                zs = [point[2] for point in points.values()]
                bounds = (min(xs), max(xs), min(ys), max(ys), min(zs), max(zs))
                expected_bounds = (0.0, 4.0, 0.0, 1.0, 0.0, 0.8)
                for actual, expected in zip(bounds, expected_bounds):
                    self.assertAlmostEqual(actual, expected, delta=1.0e-8)

                boundary_node_tags = set()
                for surface in surfaces:
                    surface_types, _, surface_node_blocks = gmsh.model.mesh.getElements(2, surface)
                    for element_type, node_block in zip(surface_types, surface_node_blocks):
                        if element_type == 2:
                            boundary_node_tags.update(int(tag) for tag in node_block)
                self.assertTrue(boundary_node_tags)
                for tag in boundary_node_tags:
                    x, y, z = points[tag]
                    distance_to_box_planes = min(
                        abs(x), abs(x - 4.0), abs(y), abs(y - 1.0),
                        abs(z), abs(z - 0.8),
                    )
                    self.assertLessEqual(
                        distance_to_box_planes,
                        1.0e-8,
                        f"boundary node {tag} drifted away from all six source planes: {(x, y, z)}",
                    )

                total_volume = 0.0
                for tetrahedron in tetrahedra:
                    vertices = [points[int(tag)] for tag in tetrahedron]
                    for point in vertices:
                        self.assertGreaterEqual(point[0], -1.0e-8)
                        self.assertLessEqual(point[0], 4.0 + 1.0e-8)
                        self.assertGreaterEqual(point[1], -1.0e-8)
                        self.assertLessEqual(point[1], 1.0 + 1.0e-8)
                        self.assertGreaterEqual(point[2], -1.0e-8)
                        self.assertLessEqual(point[2], 0.8 + 1.0e-8)
                    total_volume += _tetrahedron_volume(*vertices)
                self.assertAlmostEqual(total_volume, 3.2, delta=3.2e-6)
                print(
                    "GENERIC_STL_REMESH_PASS "
                    f"source_triangles={input_triangle_count} "
                    f"surface_triangles={final_surface_triangles} "
                    f"tetrahedra={len(tetrahedra)} "
                    f"volume={total_volume:.12g}"
                )

                gmsh.write(str(output))
                self.assertTrue(output.is_file())
            finally:
                if initialized:
                    gmsh.finalize()

    def test_production_python_converter_remeshes_sparse_stl(self):
        gmsh_executable = shutil.which("gmsh")
        if not gmsh_executable:
            self.skipTest("Gmsh executable is not installed")

        from grid.stl_to_gmsh.generate_volume_mesh import generate
        from grid.stl_to_gmsh.converter import inspect_msh4

        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            source = root / "rectangular_box.stl"
            output = root / "rectangular_box.msh"
            _write_sparse_box_stl(source)

            report = generate(
                source,
                output,
                gmsh_executable,
                0.25,
                0.25,
                gmsh_num_threads=1,
                gmsh_algorithm_3d=4,
                gmsh_random_factor_3d=0.0,
                gmsh_random_seed=1,
                gmsh_timeout_seconds=60.0,
            )
            self.assertTrue(report["validated"])
            self.assertGreater(report["mesh_summary"]["triangle_elements"], 12)
            self.assertGreater(report["mesh_summary"]["tetrahedron_elements"], 0)
            self.assertEqual(
                {(item["dimension"], item["name"]) for item in report["mesh_summary"]["physical_groups"]},
                {(2, "wall"), (3, "fluid_domain")},
            )
            geometry = output.with_suffix(".geo").read_text(encoding="utf-8")
            self.assertIn("ClassifySurfaces{", geometry)
            self.assertIn("CreateGeometry;", geometry)
            self.assertNotIn("Box(", geometry)
            self.assertNotIn("Point(", geometry)

            summary = inspect_msh4(output)
            bounds = summary["coordinate_bounds"]
            expected_bounds = ((0.0, 0.0, 0.0), (4.0, 1.0, 0.8))
            for actual, expected in zip(
                (*bounds["minimum"], *bounds["maximum"]),
                (*expected_bounds[0], *expected_bounds[1]),
            ):
                self.assertAlmostEqual(actual, expected, delta=1.0e-8)

            initialized = False
            try:
                import gmsh
                gmsh.initialize()
                initialized = True
                gmsh.option.setNumber("General.Terminal", 0)
                gmsh.open(str(output))
                element_types, element_tags, element_nodes = gmsh.model.mesh.getElements(3)
                tetrahedra = []
                for element_type, tags, nodes in zip(element_types, element_tags, element_nodes):
                    self.assertEqual(element_type, 4)
                    tetrahedra.extend(
                        tuple(nodes[offset:offset + 4])
                        for offset in range(0, len(nodes), 4)
                    )
                node_tags, coordinates, _ = gmsh.model.mesh.getNodes()
                points = {
                    int(node_tags[index]): tuple(coordinates[3 * index:3 * index + 3])
                    for index in range(len(node_tags))
                }
                total_volume = sum(
                    _tetrahedron_volume(*(points[int(tag)] for tag in tetrahedron))
                    for tetrahedron in tetrahedra
                )
                self.assertAlmostEqual(total_volume, 3.2, delta=3.2e-6)
            finally:
                if initialized:
                    gmsh.finalize()

    def test_region_aware_production_path_remeshes_box_without_face_specific_patches(self):
        gmsh_executable = shutil.which("gmsh")
        if not gmsh_executable:
            self.skipTest("Gmsh executable is not installed")

        from grid.stl_to_gmsh.generate_volume_mesh import generate

        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            source = root / "rectangular_box.stl"
            output = root / "rectangular_box_regions.msh"
            _write_sparse_box_stl(source)
            region_manifest = {
                "schema": "oneflow.stl-surface-regions",
                "version": 1,
                "organization": "unified",
                "closed_surface_sha256": hashlib.sha256(source.read_bytes()).hexdigest(),
                "regions": {
                    "wall": {"triangle_indices": [2, 3, 4, 5, 8, 9, 10, 11]},
                    "inflow": {"triangle_indices": [0, 6]},
                    "outflow": {"triangle_indices": [1, 7]},
                },
            }
            (root / "region_manifest_unified.json").write_text(
                json.dumps(region_manifest, indent=2, sort_keys=True) + "\n",
                encoding="utf-8",
            )

            report = generate(
                source,
                output,
                gmsh_executable,
                0.25,
                0.25,
                gmsh_num_threads=1,
                gmsh_algorithm_3d=4,
                gmsh_random_factor_3d=0.0,
                gmsh_random_seed=1,
                gmsh_timeout_seconds=60.0,
                surface_organization="unified",
                region_surface_topology="reparametrize",
            )
            self.assertTrue(report["validated"])
            self.assertEqual(
                report["geometry_validation"]["region_subregion_counts"],
                {"wall": 4},
            )
            mesh = report["mesh_summary"]
            self.assertGreater(mesh["triangle_elements"], 12)
            self.assertGreater(mesh["tetrahedron_elements"], 0)
            self.assertEqual(
                {(item["dimension"], item["name"]) for item in mesh["physical_groups"]},
                {(2, "wall"), (2, "inflow"), (2, "outflow"), (3, "fluid_domain")},
            )
            bounds = mesh["coordinate_bounds"]
            for actual, expected in zip(
                (*bounds["minimum"], *bounds["maximum"]),
                (0.0, 0.0, 0.0, 4.0, 1.0, 0.8),
            ):
                self.assertAlmostEqual(actual, expected, delta=2.0e-8)

            initialized = False
            try:
                import gmsh
                gmsh.initialize()
                initialized = True
                gmsh.option.setNumber("General.Terminal", 0)
                gmsh.open(str(output))
                element_types, _, element_nodes = gmsh.model.mesh.getElements(3)
                tetrahedra = []
                for element_type, nodes in zip(element_types, element_nodes):
                    self.assertEqual(element_type, 4)
                    tetrahedra.extend(
                        tuple(nodes[offset:offset + 4])
                        for offset in range(0, len(nodes), 4)
                    )
                node_tags, coordinates, _ = gmsh.model.mesh.getNodes()
                points = {
                    int(node_tags[index]): tuple(coordinates[3 * index:3 * index + 3])
                    for index in range(len(node_tags))
                }
                total_volume = sum(
                    _tetrahedron_volume(*(points[int(tag)] for tag in tetrahedron))
                    for tetrahedron in tetrahedra
                )
                self.assertAlmostEqual(total_volume, 3.2, delta=3.2e-6)
            finally:
                if initialized:
                    gmsh.finalize()


    def test_cli_remesh_roundtrip_checks_msh_and_stl_outputs(self):
        from grid.stl_to_gmsh.remesh_sparse_surface import (
            run, write_radial_fan_rectangle,
        )

        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            source = root / "radial_fan.stl"
            output = root / "remeshed"
            write_radial_fan_rectangle(source)
            original_hash = hashlib.sha256(source.read_bytes()).hexdigest()

            report = run(source, output, shutil.which("gmsh"), 0.5)

            self.assertEqual(report["status"], "PASS")
            self.assertEqual(
                report["method"],
                "Gmsh ClassifySurfaces + CreateGeometry + Mesh 2",
            )
            self.assertGreater(
                report["mesh_statistics"]["triangle_count"],
                report["input_mesh_statistics"]["triangle_count"],
            )
            self.assertEqual(
                report["output_stl_statistics"]["triangle_count"],
                report["mesh_statistics"]["triangle_count"],
            )
            self.assertTrue(report["output_consistency"]["msh_stl_triangle_count_equal"])
            self.assertLessEqual(
                report["output_consistency"]["surface_area_relative_error"],
                report["output_consistency"]["surface_area_relative_error_tolerance"],
            )
            self.assertEqual(
                hashlib.sha256(source.read_bytes()).hexdigest(), original_hash,
                "Gmsh remeshing must never overwrite or mutate the original STL",
            )
            self.assertTrue(Path(report["output_stl"]).is_file())
            self.assertTrue(Path(report["output_msh"]).is_file())
            persisted = json.loads(
                Path(report["output_stl"]).with_suffix(".report.json").read_text(
                    encoding="utf-8"
                )
            )
            self.assertEqual(
                persisted["output_consistency"], report["output_consistency"]
            )


if __name__ == "__main__":
    unittest.main()
