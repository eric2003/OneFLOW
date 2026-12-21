"""Safety and geometry-contract tests for the isolated pipe-tee cross-over tool."""
from __future__ import annotations

import importlib.util
from pathlib import Path
import unittest
from grid.stl_to_gmsh.converter import _t_junction_sample_membership
from unittest import mock

ROOT = Path(__file__).resolve().parents[4]
SCRIPT = (
    ROOT / "grid/stl_to_gmsh/3d/pipe_tee/experiments/cross_over/run_cross_over.py"
)
SPEC = importlib.util.spec_from_file_location("pipe_tee_cross_over_experiment", SCRIPT)
if SPEC is None or SPEC.loader is None:
    raise ImportError(f"Cannot load cross-over experiment script: {SCRIPT}")
EXPERIMENT = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(EXPERIMENT)


class PipeTeeCrossOverExperimentTest(unittest.TestCase):
    def test_t_junction_sample_membership_reports_cylinder_margins(self):
        inside_main = _t_junction_sample_membership(
            (0.0, 0.0, 0.25), 0.5, 0.5, 2.0, 2.0, 2.5, 1.0e-8
        )
        self.assertTrue(inside_main["inside_union"])
        self.assertTrue(inside_main["inside_main_bore"])
        self.assertEqual(inside_main["main_radial_excess"], 0.0)

        outside_both = _t_junction_sample_membership(
            (0.75, 0.0, 1.0), 0.5, 0.5, 2.0, 2.0, 2.5, 1.0e-8
        )
        self.assertFalse(outside_both["inside_union"])
        self.assertAlmostEqual(outside_both["main_radial_excess"], 0.5 - 1.0e-8)
        self.assertAlmostEqual(outside_both["branch_radial_excess"], 0.25 - 1.0e-8)

    def test_target_geometry_dimensions_remain_distinct_and_unchanged(self):
        circular = EXPERIMENT._geometry("circular_duct")
        oecd = EXPERIMENT._geometry("oecd_nea_vattenfall")

        self.assertEqual(circular["main_diameter"], 0.02)
        self.assertEqual(circular["branch_diameter"], 0.016)
        self.assertEqual(circular["main_left"], 0.03)
        self.assertEqual(circular["main_right"], 0.03)
        self.assertEqual(circular["branch_end"], 0.04)

        self.assertEqual(oecd["main_diameter"], 0.14)
        self.assertEqual(oecd["branch_diameter"], 0.10)
        self.assertEqual(oecd["main_left"], 1.22)
        self.assertEqual(oecd["main_right"], 1.22)
        self.assertEqual(oecd["branch_end"], 0.693)

    def test_each_method_keeps_its_own_surface_group_contract(self):
        geometry = EXPERIMENT._geometry("oecd_nea_vattenfall")
        circular_geo = EXPERIMENT._geo_text(geometry, "circular")
        oecd_geo = EXPERIMENT._geo_text(geometry, "oecd")

        self.assertIn('Physical Surface("main_left", 2)', circular_geo)
        self.assertIn('Physical Surface("main_right", 3)', circular_geo)
        self.assertIn('Physical Surface("branch", 4)', circular_geo)
        self.assertIn(f"Mesh.MshFileVersion = {EXPERIMENT.SURFACE_MSH_VERSION};", circular_geo)
        self.assertIn(f"Mesh.MshFileVersion = {EXPERIMENT.SURFACE_MSH_VERSION};", oecd_geo)
        self.assertEqual(EXPERIMENT.SURFACE_MSH_VERSION, "4.1")
        self.assertEqual(EXPERIMENT.SURFACE_MSH_FORMAT, "msh4")

        self.assertIn('Physical Surface("main_inflow", 2)', oecd_geo)
        self.assertIn('Physical Surface("outflow", 3)', oecd_geo)
        self.assertIn('Physical Surface("branch_inflow", 4)', oecd_geo)

    def test_mesh_resolution_uses_smallest_port_and_is_equal_for_both_strategies(self):
        circular = EXPERIMENT._geometry("circular_duct")
        oecd = EXPERIMENT._geometry("oecd_nea_vattenfall")

        self.assertAlmostEqual(
            circular["mesh_size"],
            EXPERIMENT.CROSS_OVER_MESH_SIZE_RATIO * min(
                circular["main_diameter"], circular["branch_diameter"]
            ),
        )
        self.assertAlmostEqual(
            oecd["mesh_size"],
            EXPERIMENT.CROSS_OVER_MESH_SIZE_RATIO * min(
                oecd["main_diameter"], oecd["branch_diameter"]
            ),
        )
        for geometry in (circular, oecd):
            self.assertEqual(
                EXPERIMENT._surface_mesh_size(geometry, "circular"),
                EXPERIMENT._surface_mesh_size(geometry, "oecd"),
            )
            self.assertEqual(
                EXPERIMENT._surface_mesh_size(geometry, "circular"),
                geometry["mesh_size"],
            )
        self.assertAlmostEqual(oecd["mesh_size"], 0.02)
        self.assertAlmostEqual(oecd["mesh_size"] / oecd["branch_diameter"], 0.20)

    def test_circular_method_selector_tolerance_scales_for_small_target_geometry(self):
        geometry = EXPERIMENT._geometry("oecd_nea_vattenfall")
        geo = EXPERIMENT._geo_text(geometry, "circular")
        expected_eps = max(1.0e-7, EXPERIMENT._surface_mesh_size(geometry, "circular") * 1.0e-3)
        self.assertIn(f"{-geometry['main_left'] - expected_eps:.12g}", geo)
        self.assertIn(f"{geometry['branch_end'] + expected_eps:.12g}", geo)
        self.assertGreater(expected_eps, 1.0e-7)


    def test_cross_over_cfd_command_reuses_shared_mesh_validation_pipeline(self):
        command = EXPERIMENT.build_cfd_validation_command(
            ROOT, "oecd_nea_vattenfall",
            Path("mesh.msh"), Path("project"), Path("validation"),
            Path("OneFLOW.exe"), "gmsh.exe", 3,
        )
        self.assertIn(str(ROOT / "tools/oneflow_gui/mesh_validation.py"), command)
        self.assertEqual(
            command[command.index("--mesh-case-id") + 1],
            "stl_to_gmsh_pipe_tee_oecd_nea_vattenfall_occ_to_stl",
        )
        self.assertEqual(command[command.index("--mesh-file") + 1], "mesh.msh")
        self.assertEqual(command[command.index("--project-directory") + 1], "project")
        self.assertEqual(command[command.index("--max-steps") + 1], "3")
        self.assertEqual(command[command.index("--operating-mode") + 1],
                         "main_left_branch_inlets")

    def test_cross_over_project_manifest_preserves_region_and_geometry_identity(self):
        import hashlib
        import json
        import tempfile

        with tempfile.TemporaryDirectory() as temporary:
            case_dir = Path(temporary)
            input_dir = case_dir / "input"
            input_dir.mkdir()
            stl = input_dir / "cross_over_surface.stl"
            stl.write_text("solid placeholder\nendsolid placeholder\n", encoding="ascii")
            region_records = {}
            for name in ("wall", "inflow", "outflow"):
                region_file = input_dir / f"{name}.stl"
                region_file.write_text(f"solid {name}\nendsolid {name}\n", encoding="ascii")
                region_records[name] = {
                    "file": region_file.name,
                    "sha256": hashlib.sha256(region_file.read_bytes()).hexdigest(),
                }
            subregion_records = {}
            for name, parent in (
                ("main_left_inflow", "inflow"),
                ("branch_inflow", "inflow"),
                ("main_right_outflow", "outflow"),
            ):
                region_file = input_dir / f"{name}.stl"
                region_file.write_text(f"solid {name}\nendsolid {name}\n", encoding="ascii")
                subregion_records[name] = {
                    "file": region_file.name,
                    "sha256": hashlib.sha256(region_file.read_bytes()).hexdigest(),
                    "parent_region": parent,
                }
            (input_dir / "region_manifest.json").write_text(json.dumps({
                "schema": "oneflow.stl-surface-regions",
                "version": 1,
                "closed_surface_sha256": hashlib.sha256(stl.read_bytes()).hexdigest(),
                "regions": region_records,
                "subregions": subregion_records,
            }), encoding="utf-8")
            path = EXPERIMENT._write_project_manifest(
                case_dir, "oecd_nea_vattenfall", "circular",
                EXPERIMENT._geometry("oecd_nea_vattenfall"), stl,
            )
            manifest = json.loads(path.read_text(encoding="utf-8"))
            self.assertEqual(manifest["schema"], "oneflow.mesh-generation-project")
            self.assertEqual(manifest["geometry_variant"], "oecd_nea_vattenfall")
            self.assertEqual(manifest["geometry_source"], "occ_to_stl")
            self.assertEqual(manifest["cross_over_generation_method"], "circular")
            self.assertEqual(manifest["boundary_regions"], ["inflow", "outflow", "wall"])
            self.assertEqual(
                manifest["boundary_subregions"],
                ["branch_inflow", "main_left_inflow", "main_right_outflow"],
            )

    def test_cross_over_project_manifest_rejects_region_checksum_mismatch(self):
        import json
        import tempfile

        with tempfile.TemporaryDirectory() as temporary:
            case_dir = Path(temporary)
            input_dir = case_dir / "input"
            input_dir.mkdir()
            stl = input_dir / "cross_over_surface.stl"
            stl.write_text("solid placeholder\nendsolid placeholder\n", encoding="ascii")
            (input_dir / "region_manifest.json").write_text(json.dumps({
                "schema": "oneflow.stl-surface-regions",
                "regions": {"wall": {}, "inflow": {}, "outflow": {}},
                "subregions": {"main_left_inflow": {"parent_region": "inflow"}},
                "closed_surface_sha256": "incorrect",
            }), encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "checksum"):
                EXPERIMENT._write_project_manifest(
                    case_dir, "circular_duct", "circular",
                    EXPERIMENT._geometry("circular_duct"), stl,
                )

    def test_residual_summary_reads_solver_residuals_and_iteration_range(self):
        import tempfile

        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            residual = root / "oneflow_cfd_solve" / "results" / "res.dat"
            residual.parent.mkdir(parents=True)
            residual.write_text(
                'Title="THE RESIDUAL OF ONEFLOW"\n'
                'Variables=\n"iter"\n"sub-iter"\n"res1"\n"res2"\n'
                '1 1 1.0e-3 2.0e-3\n'
                '2 1 5.0e-4 1.0e-3\n',
                encoding="utf-8",
            )
            report = {"artifacts": {"files": [{
                "path": "oneflow_cfd_solve/results/res.dat",
                "category": "CFD Results",
            }]}}
            summary = EXPERIMENT._residual_summary(report, root)
            self.assertIsNotNone(summary)
            self.assertTrue(summary["finite"])
            self.assertEqual(summary["row_count"], 2)
            self.assertEqual(summary["first_iteration"], 1.0)
            self.assertEqual(summary["last_iteration"], 2.0)
            self.assertEqual(summary["residuals_last"], {"res1": 5.0e-4, "res2": 1.0e-3})
            self.assertEqual(summary["last_to_first_ratio"], {"res1": 0.5, "res2": 0.5})

    def test_residual_summary_flags_non_finite_solver_values(self):
        import tempfile

        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            residual = root / "oneflow_cfd_solve" / "results" / "res.dat"
            residual.parent.mkdir(parents=True)
            residual.write_text(
                'Variables=\n"iter"\n"sub-iter"\n"res1"\n'
                '1 1 1.0e-3\n'
                '2 1 nan\n',
                encoding="utf-8",
            )
            report = {"artifacts": {"files": [{
                "path": "oneflow_cfd_solve/results/res.dat",
            }]}}
            summary = EXPERIMENT._residual_summary(report, root)
            self.assertIsNotNone(summary)
            self.assertFalse(summary["finite"])

    def test_existing_cross_over_meshes_are_reused_only_when_checksums_match(self):
        import json
        import tempfile

        with tempfile.TemporaryDirectory() as temporary:
            case_dir = Path(temporary)
            input_dir = case_dir / "input"
            result_dir = case_dir / "results"
            input_dir.mkdir()
            result_dir.mkdir()
            stl = input_dir / "cross_over_surface.stl"
            surface_msh = input_dir / "cross_over_surface.msh"
            volume_msh = result_dir / "cross_over_volume.msh"
            volume_report = volume_msh.with_suffix(".report.json")
            stl.write_text("stl", encoding="ascii")
            surface_msh.write_text("surface msh", encoding="ascii")
            (input_dir / "region_manifest.json").write_text("{}", encoding="ascii")
            stl.with_suffix(".geometry.json").write_text("{}", encoding="ascii")
            volume_msh.write_text("volume msh", encoding="ascii")
            volume_report.write_text('{"validated": true}', encoding="utf-8")
            (result_dir / "cross-over-result.json").write_text(json.dumps({
                "geometry_id": "circular_duct",
                "generation_method": "oecd",
                "status": "PROCESS_PASS",
                "operating_mode": EXPERIMENT.MODE,
                "geometry_parameters_m": EXPERIMENT._geometry("circular_duct"),
                "surface_mesh_size_m": EXPERIMENT._surface_mesh_size(
                    EXPERIMENT._geometry("circular_duct"), "oecd"
                ),
                "volume_mesh_size_m": EXPERIMENT._geometry("circular_duct")["mesh_size"],
                "stl_sha256": EXPERIMENT._sha(stl),
                "surface_msh_sha256": EXPERIMENT._sha(surface_msh),
            }), encoding="utf-8")
            with mock.patch.object(
                EXPERIMENT,
                "_inspect_cross_over_volume_mesh",
                return_value={
                    "geometry_validation": {
                        "status": "PASS",
                        "checked_tetrahedra": 1,
                    },
                    "tetrahedron_elements": 1,
                },
            ):
                result = EXPERIMENT._load_existing_cell_result(
                    case_dir, "circular_duct", "oecd"
                )
            self.assertTrue(result["reused_existing_mesh"])
            self.assertEqual(result["geometry_validation"]["status"], "PASS")
            self.assertEqual(Path(result["volume_mesh"]), volume_msh)
            self.assertEqual(result["volume_mesh_sha256"], EXPERIMENT._sha(volume_msh))

            surface_msh.write_text("changed", encoding="ascii")
            with self.assertRaisesRegex(ValueError, "surface MSH checksum"):
                EXPERIMENT._load_existing_cell_result(
                    case_dir, "circular_duct", "oecd"
                )

    def test_cross_over_cfd_command_rejects_zero_steps(self):
        with self.assertRaisesRegex(ValueError, "at least one"):
            EXPERIMENT.build_cfd_validation_command(
                ROOT, "circular_duct", Path("mesh.msh"), Path("project"),
                Path("validation"), Path("OneFLOW.exe"), "gmsh.exe", 0,
            )

    def test_all_generated_geo_variants_preserve_target_cylinder_dimensions(self):
        for geometry_id in ("circular_duct", "oecd_nea_vattenfall"):
            geometry = EXPERIMENT._geometry(geometry_id)
            for strategy in ("circular", "oecd"):
                geo = EXPERIMENT._geo_text(geometry, strategy)
                self.assertIn(f'{geometry["main_diameter"] / 2.0:.12g}', geo)
                self.assertIn(f'{geometry["branch_diameter"] / 2.0:.12g}', geo)
                self.assertIn(f'{geometry["branch_end"]:.12g}', geo)
                self.assertIn('Physical Volume("fluid_domain", 1)', geo)


if __name__ == "__main__":
    unittest.main()
