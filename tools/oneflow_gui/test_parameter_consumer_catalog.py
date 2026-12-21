"""Tests for the evidence-backed parameter consumer index."""
from __future__ import annotations

import unittest
from pathlib import Path

from tools.verification.curve_catalog import list_theory_entries

from tools.oneflow_gui.parameter_consumer_catalog import (
    ConsumerReadKind,
    ParameterConsumerCatalog,
    validate_parameter_consumer_sources,
)


class ParameterConsumerCatalogTest(unittest.TestCase):
    def setUp(self):
        self.catalog = ParameterConsumerCatalog()

    def test_known_parameter_returns_source_backed_consumer(self):
        consumers = self.catalog.find("MAXSTEPS")

        self.assertEqual(len(consumers), 1)
        self.assertEqual(consumers[0].source_path, "codes/global/src/Iteration.cpp")
        self.assertEqual(consumers[0].symbol, "Iteration::Init")
        self.assertEqual(consumers[0].read_kind, ConsumerReadKind.REQUIRED)
        self.assertIn("GetDataValue", consumers[0].read_expression)
        self.assertIn("termination", consumers[0].behavior)

    def test_max_time_links_time_threshold_to_outer_loop_termination(self):
        consumers = self.catalog.find("maxTime")

        self.assertEqual(len(consumers), 1)
        consumer = consumers[0]
        self.assertEqual(consumer.source_path, "codes/global/src/Ctrl.cpp")
        self.assertEqual(consumer.symbol, "Ctrl::Init")
        self.assertEqual(
            consumer.read_expression,
            'GetDataValue<Real>("maxTime")',
        )
        self.assertIn("currTime to zero", consumer.behavior)
        self.assertIn("iexitflag != 0", consumer.behavior)
        self.assertEqual(
            consumer.behavior_source_paths,
            ("codes/global/src/Iteration.cpp",),
        )
        self.assertEqual(
            consumer.behavior_symbols,
            ("SimuIterState::Running",),
        )

    def test_parameter_can_have_multiple_runtime_read_sites(self):
        consumers = self.catalog.find("time_integral")

        self.assertEqual(
            {(item.source_path, item.symbol) for item in consumers},
            {
                ("codes/global/src/Ctrl.cpp", "Ctrl::Init"),
                ("codes/ns/src/NsCtrl.cpp", "NsCtrl::Init"),
                ("codes/ins/src/INsCtrl.cpp", "INsCtrl::Init"),
                ("codes/turb/src/TurbCtrl.cpp", "TurbCtrl::Init"),
            },
        )

    def test_rk_stage_tracks_all_solver_control_read_sites(self):
        consumers = self.catalog.find("rk_stage")

        self.assertEqual(len(consumers), 4)
        self.assertTrue(all(item.read_kind is ConsumerReadKind.REQUIRED for item in consumers))
        self.assertTrue(all("1 / (stage + 1)" in item.behavior for item in consumers))

    def test_time_integration_behavior_links_to_dispatch_and_capability_sources(self):
        consumer = self.catalog.find("time_integral")[0]

        self.assertIn("MULTI_STAGE", consumer.behavior)
        self.assertIn("TimeIntegral.cpp", " ".join(consumer.behavior_source_paths))
        self.assertIn("EvaluateEulerRungeKuttaCapability", consumer.behavior_symbols)
        self.assertEqual(consumer.knowledge_ids, ("time_integral_rk_stage_weight",))
        self.assertEqual(
            self.catalog.find("rk_stage")[0].knowledge_ids,
            ("time_integral_rk_stage_weight",),
        )


    def test_dual_time_selector_is_optional_and_controls_cfl_index(self):
        consumers = self.catalog.find("idualtime")
        self.assertEqual(len(consumers), 1)
        consumer = consumers[0]
        self.assertEqual(consumer.read_kind, ConsumerReadKind.OPTIONAL)
        self.assertEqual(consumer.source_path, "codes/global/src/Iteration.cpp")
        self.assertEqual(consumer.symbol, "Iteration::Init")
        self.assertEqual(consumer.read_expression, 'FindDataEntry("idualtime")')
        self.assertIn("default value 0", consumer.behavior)
        self.assertIn("inner-step index", consumer.behavior)
        self.assertIn("CflIterationIndex", consumer.behavior_symbols)

    def test_cfl_ramp_parameters_link_to_iteration_index_and_schedule(self):
        for key, phrase in (
            ("cflst", "starting value"),
            ("cfled", "ending value"),
            ("ncfl", "ramp length"),
        ):
            with self.subTest(parameter=key):
                consumers = self.catalog.find(key)
                self.assertEqual(len(consumers), 1)
                consumer = consumers[0]
                self.assertEqual(consumer.source_path, "codes/global/src/Iteration.cpp")
                self.assertEqual(consumer.symbol, "Iteration::Init")
                self.assertIn(phrase, consumer.behavior)
                self.assertIn("CflAtIteration", consumer.behavior_symbols)
                self.assertIn("CflIterationIndex", consumer.behavior_symbols)

    def test_time_step_strategy_and_global_dt_are_traced_separately(self):
        strategy = self.catalog.find("timestepModel")
        self.assertEqual(len(strategy), 1)
        self.assertIn("0 local, 1 global", strategy[0].behavior)
        self.assertIn("UTimeStep::CalcLgTimeStep", strategy[0].behavior_symbols)

        global_steps = self.catalog.find("global_dt")
        self.assertEqual(len(global_steps), 4)
        self.assertEqual(
            {item.source_path for item in global_steps},
            {
                "codes/global/src/Ctrl.cpp",
                "codes/ns/src/NsCtrl.cpp",
                "codes/ins/src/INsCtrl.cpp",
                "codes/turb/src/TurbCtrl.cpp",
            },
        )
        self.assertTrue(all("Ctrl::pdt" in item.behavior for item in global_steps))
        self.assertTrue(all("UTimeStep::CalcGlobalTimeStep" in item.behavior_symbols for item in global_steps))



    def test_turbulence_inflow_parameters_link_to_inflow_initialization(self):
        for key, detail in (
            ("inflow_intensity", "k_e = 1.5"),
            ("inflow_viscosity", "eddy viscosity"),
        ):
            with self.subTest(parameter=key):
                consumers = self.catalog.find(key)
                self.assertEqual(len(consumers), 1)
                consumer = consumers[0]
                self.assertEqual(consumer.source_path, "codes/turb/src/TurbCom.cpp")
                self.assertEqual(consumer.symbol, "TurbCom::Init")
                self.assertIn(detail, consumer.behavior)
                self.assertIn("TurbCom::InitInflow", consumer.behavior_symbols)

    def test_turbulence_cfl_ratio_scales_unsteady_spectrum_time_step(self):
        consumers = self.catalog.find("turb_cfl_ratio")

        self.assertEqual(len(consumers), 1)
        consumer = consumers[0]
        self.assertEqual(consumer.source_path, "codes/turb/src/TurbCom.cpp")
        self.assertEqual(consumer.symbol, "TurbCom::Init")
        self.assertIn("local time-step", consumer.behavior)
        self.assertIn("dual-time", consumer.behavior)
        self.assertEqual(
            consumer.behavior_source_paths,
            ("codes/uturb/src/UTurbSpectrum.cpp",),
        )
        self.assertEqual(
            consumer.behavior_symbols,
            ("UTurbSpectrum::CalcUnsteadySpectrum",),
        )

    def test_sa_production_limiter_parameter_links_to_policy(self):
        consumers = self.catalog.find("rprod")
        self.assertEqual(len(consumers), 1)
        consumer = consumers[0]
        self.assertEqual(consumer.symbol, "TurbCom::Init")
        self.assertIn("min(rprod * production, diffusion)", consumer.behavior)
        self.assertIn("TurbSaPolicy.cpp", " ".join(consumer.behavior_source_paths))
        self.assertIn("SaLimitedDiffusion", consumer.behavior_symbols)

    def test_max_vis_ratio_records_read_without_inventing_downstream_semantics(self):
        consumers = self.catalog.find("max_vis_ratio")
        self.assertEqual(len(consumers), 1)
        consumer = consumers[0]
        self.assertEqual(consumer.symbol, "TurbCom::Init")
        self.assertIn("not yet been established", consumer.behavior)
        self.assertEqual(consumer.behavior_source_paths, ())
        self.assertEqual(consumer.behavior_symbols, ())

    def test_output_frequency_parameters_link_to_scheduler_consumers(self):
        for key, symbol in (
            ("nFieldSave", "kDumpRestartTaskName"),
            ("nVisualSave", "kVisualizationTaskName"),
            ("nResSave", "Iteration::ResOk"),
            ("nForceSave", "Iteration::ForceOk"),
        ):
            with self.subTest(parameter=key):
                consumers = self.catalog.find(key)
                self.assertEqual(len(consumers), 1)
                self.assertEqual(consumers[0].source_path, "codes/global/src/Iteration.cpp")
                self.assertIn(symbol, consumers[0].behavior_symbols)

    def test_catalog_read_and_behavior_evidence_resolves_to_current_sources(self):
        repository_root = Path(__file__).resolve().parents[2]

        issues = validate_parameter_consumer_sources(repository_root)

        self.assertEqual(issues, [], "\n".join(issues))

    def test_parameter_knowledge_references_resolve_in_formula_catalog(self):
        formula_ids = {entry.id for entry in list_theory_entries()}
        referenced_ids = {
            knowledge_id
            for consumer in self.catalog.consumers
            for knowledge_id in consumer.knowledge_ids
        }

        self.assertTrue(referenced_ids)
        self.assertEqual(referenced_ids - formula_ids, set())

    def test_lazy_consumer_is_not_misreported_as_eager(self):
        consumers = self.catalog.find("ptTol")

        self.assertEqual(len(consumers), 1)
        self.assertEqual(consumers[0].read_kind, ConsumerReadKind.LAZY)
        self.assertIn("first Tolerance::GetTol", consumers[0].behavior)

    def test_gmsh_executable_is_an_optional_grid_generation_parameter(self):
        consumers = self.catalog.find("gmshExecutable")
        self.assertEqual(len(consumers), 1)
        consumer = consumers[0]
        self.assertEqual(consumer.source_path, "codes/geometry/core/src/GridTypes.cpp")
        self.assertEqual(consumer.symbol, "GridConfig::FromDataBase")
        self.assertEqual(consumer.read_kind, ConsumerReadKind.OPTIONAL)
        self.assertIn("PATH", consumer.behavior)
        self.assertEqual(consumer.behavior_source_paths, ("codes/geometry/core/src/GridConversion.cpp",))
        self.assertEqual(consumer.behavior_symbols, ("ConvertStlToGmsh",))

    def test_stl_weld_tolerance_is_an_optional_geometry_parameter(self):
        consumers = self.catalog.find("stlWeldTolerance")
        self.assertEqual(len(consumers), 1)
        consumer = consumers[0]
        self.assertEqual(consumer.source_path, "codes/geometry/core/src/GridTypes.cpp")
        self.assertEqual(consumer.read_kind, ConsumerReadKind.OPTIONAL)
        self.assertIn("1.0e-10", consumer.behavior)
        self.assertEqual(consumer.behavior_symbols, ("ExtractStlPlanarBoundary", "ConvertStlToGmsh"))

    def test_native_stl_surface_cut_parameters_are_optional_and_source_backed(self):
        expected = {
            "stlSurfaceCutEnabled": "legacy STL conversion path",
            "stlSurfaceCutConfigFile": "inlet/outlet plane points",
            "stlSurfaceCutTolerance": "1.0e-8",
        }
        for key, phrase in expected.items():
            with self.subTest(parameter=key):
                consumers = self.catalog.find(key)
                self.assertEqual(len(consumers), 1)
                consumer = consumers[0]
                self.assertEqual(consumer.read_kind, ConsumerReadKind.OPTIONAL)
                self.assertEqual(consumer.source_path, "codes/geometry/core/src/GridTypes.cpp")
                self.assertIn(phrase, consumer.behavior)
                self.assertIn("PrepareStlSurfaceCut", consumer.behavior_symbols)

    def test_unknown_parameter_has_no_invented_consumer(self):
        self.assertEqual(self.catalog.find("vendorPrivateParameter"), ())
        self.assertFalse(self.catalog.has_verified_consumer("vendorPrivateParameter"))

    def test_multigrid_consumer_records_normalization_behavior(self):
        consumers = self.catalog.find("nmg")

        self.assertEqual(len(consumers), 1)
        self.assertIn("nmg <= 1", consumers[0].behavior)
        self.assertIn("smoothing", consumers[0].behavior)


if __name__ == "__main__":
    unittest.main()
