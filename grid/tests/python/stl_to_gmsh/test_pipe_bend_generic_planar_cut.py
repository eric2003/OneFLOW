"""Contract tests for the 90-degree Pipe Bend Generic Planar Cut route."""
from __future__ import annotations

import importlib.util
import json
from pathlib import Path
import tempfile
import unittest


ROOT = Path(__file__).resolve().parents[4]
RUNNER = (
    ROOT / "grid/stl_to_gmsh/3d/pipe_bend/90_degree/"
    "generic_planar_cut/automatic_tetrahedra/python/run_case.py"
)
SPEC = importlib.util.spec_from_file_location("pipe_bend_generic_planar_cut", RUNNER)
assert SPEC and SPEC.loader
MODULE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(MODULE)


class PipeBendGenericPlanarCutTest(unittest.TestCase):
    def test_python_route_cuts_at_exact_source_terminal_faces_and_records_stages(self):
        with tempfile.TemporaryDirectory(prefix="oneflow-pipe-bend-generic-cut-") as directory:
            case_directory = Path(directory) / "case"
            input_directory = case_directory / "input"
            input_directory.mkdir(parents=True)

            prepared = MODULE.prepare_cut_surface(input_directory, implementation="python")

            source_manifest = json.loads(
                prepared["source_stl"].with_suffix(".geometry.json").read_text(encoding="utf-8")
            )
            parameters = source_manifest["parameters"]
            self.assertEqual(parameters["inlet_length"], MODULE.PORT_LENGTH)
            self.assertEqual(parameters["outlet_length"], MODULE.PORT_LENGTH)

            planes = json.loads(prepared["planes_file"].read_text(encoding="utf-8"))
            self.assertEqual(planes["schema"], "oneflow.generic-multi-plane-cut-request")
            self.assertEqual(len(planes["planes"]), 2)
            self.assertEqual(
                {plane["name"] for plane in planes["planes"]}, {"inlet", "outlet"}
            )
            self.assertEqual(
                {plane["parent_region"] for plane in planes["planes"]},
                {"inflow", "outflow"},
            )

            report = prepared["cut_report"]
            self.assertTrue(report["closed_surface_is_closed"])
            # The cutter report names cap artifacts by their output region IDs.
            # Keep this contract aligned with prepare_cut_surface(), which validates
            # inlet_port/outlet_port rather than the plane names inlet/outlet.
            self.assertTrue(report["caps"]["inlet_port"]["reused_from_source"])
            self.assertTrue(report["caps"]["outlet_port"]["reused_from_source"])
            self.assertFalse(report["caps"]["inlet_port"]["generated"])
            self.assertFalse(report["caps"]["outlet_port"]["generated"])

            events_directory = case_directory / "events"
            expected_stages = {
                "source_stl_generation": "source_stl_generation.events.jsonl",
                "surface_cut": "surface_cut.events.jsonl",
            }
            for stage_id, filename in expected_stages.items():
                records = [
                    json.loads(line)
                    for line in (events_directory / filename).read_text(encoding="utf-8").splitlines()
                ]
                self.assertEqual(
                    [(item["event"], item["status"]) for item in records],
                    [("stage_start", "RUNNING"), ("stage_end", "PASS")],
                )
                self.assertTrue(all(item["stage_id"] == stage_id for item in records))
                self.assertTrue(all(item["language"] == "python" for item in records))
                self.assertTrue(
                    all(item["implementation_id"] == MODULE.IMPLEMENTATION_ID for item in records)
                )


    def test_cpp_route_uses_dedicated_native_pipeline(self):
        catalog = json.loads((ROOT / "grid/case_catalog.json").read_text(encoding="utf-8"))
        cases = {item["id"]: item for item in catalog["cases"]}
        case = cases["stl_to_gmsh_pipe_bend_90_degree_generic_planar_cut"]
        variants = {item["id"]: item for item in case["execution"]["implementations"]}
        cpp = variants["native_cpp_geometry"]
        expected_runner = (
            "grid/stl_to_gmsh/3d/pipe_bend/90_degree/"
            "generic_planar_cut/automatic_tetrahedra/cpp/run_case.py"
        )
        self.assertEqual(cpp["kind"], "cpp")
        self.assertEqual(cpp["script"], expected_runner)
        self.assertNotIn("implementation", cpp)
        self.assertTrue((ROOT / expected_runner).is_file())
        self.assertEqual(
            json.loads((ROOT / "grid/stl_to_gmsh/3d/pipe_bend/90_degree/"
                        "generic_planar_cut/automatic_tetrahedra/cpp/expected.json").read_text(encoding="utf-8")),
            json.loads((ROOT / "grid/stl_to_gmsh/3d/pipe_bend/90_degree/"
                        "generic_planar_cut/automatic_tetrahedra/expected.json").read_text(encoding="utf-8")),
        )

        source = (ROOT / expected_runner).read_text(encoding="utf-8")
        self.assertNotIn("generate_volume_mesh", source)
        for command in ('"pipe-bend"', '"cut"', '"inspect-stl"', '"mesh-stl-volume"'):
            self.assertIn(command, source)
        for stage in (
            "source_stl_generation", "surface_cut",
            "surface_validation", "volume_mesh_generation",
        ):
            self.assertIn(stage, source)
        self.assertIn('language="cpp"', source)


    def test_native_two_plane_cut_manifest_exposes_volume_mesher_port_subregions(self):
        source = (ROOT / "tools/geometry_cli/OneFLOW_Geometry_CLI.cpp").read_text(encoding="utf-8")
        start = source.index("int run_cut(")
        end = source.index("int run_cut_three(", start)
        two_plane_cut = source[start:end]
        # The two-plane CLI delegates all JSON and STL/manifest writing to the
        # shared exporter. Assert the request-to-region contract at the adapter
        # boundary instead of requiring the CLI to hand-write manifest JSON.
        self.assertIn("ONEFLOW::StlCutRequest request;", two_plane_cut)
        self.assertIn('{"inlet", "inlet_port", "inflow"}', two_plane_cut)
        self.assertIn('{"outlet", "outlet_port", "outflow"}', two_plane_cut)
        self.assertIn("ONEFLOW::StlCutExportOptions exportOptions;", two_plane_cut)
        self.assertIn("exportOptions.subregionFileNames", two_plane_cut)
        self.assertIn("ONEFLOW::ExportStlCutResult(", two_plane_cut)


    def test_native_cpp_route_event_directories_are_stable_and_complete(self):
        generic_cpp = ROOT / "grid/stl_to_gmsh/3d/pipe_bend/90_degree/generic_planar_cut/automatic_tetrahedra/cpp/run_case.py"
        occ_to_stl_cpp = ROOT / "grid/stl_to_gmsh/3d/pipe_bend/90_degree/occ_to_stl/automatic_tetrahedra/cpp/run_case.py"
        occ_native_runner = ROOT / "grid/stl_to_gmsh/3d/pipe_bend/90_degree/occ_native/automatic_tetrahedra/cpp/run_case.py"
        manual_cpp_runner = ROOT / "grid/stl_to_gmsh/run_pipe_geometry_native_cpp_case.py"
        shared_occ_runner = ROOT / "grid/stl_to_gmsh/3d/pipe_bend/90_degree/automatic_tetrahedra/run_pipe_bend_route.py"
        generic_source = generic_cpp.read_text(encoding="utf-8")
        occ_source = occ_to_stl_cpp.read_text(encoding="utf-8")
        occ_native_source = shared_occ_runner.read_text(encoding="utf-8")
        manual_source = manual_cpp_runner.read_text(encoding="utf-8")
        self.assertIn("refresh_implementation_event_directory(events_directory)", generic_source)
        self.assertIn("prepare_implementation_event_directory(events_dir)", occ_native_source)
        self.assertIn("prepare_implementation_event_directory(events_directory)", manual_source)
        self.assertIn("refresh_route_event_directory(eventsDirectory);", (ROOT / "tools/geometry_cli/OneFLOW_Geometry_CLI.cpp").read_text(encoding="utf-8"))
        self.assertNotIn('shutil.rmtree(events_directory)', generic_source)
        for stage in ("source_stl_generation", "surface_cut", "surface_validation", "volume_mesh_generation"):
            self.assertIn(f'"{stage}.events.jsonl"', generic_source)
        self.assertNotIn("ImplementationStageEvent", occ_source)
        self.assertIn('subprocess.run(command, cwd=ROOT, check=True, timeout=900)', occ_source)


if __name__ == "__main__":
    unittest.main()
