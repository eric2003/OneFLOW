"""Tests for shared runtime probing and workflow-scoped readiness."""

from __future__ import annotations

import unittest

from tools.oneflow_gui.runtime_environment import assess_runtime_capability


class RuntimeCapabilityAssessmentTest(unittest.TestCase):
    def setUp(self) -> None:
        self.document = {
            "schema_version": 1,
            "dependencies": [
                {"name": "CGNS", "status": "available", "enabled": True},
                {"name": "HDF5", "status": "not_detected", "enabled": False},
                {"name": "MPI", "status": "disabled", "enabled": False},
            ],
        }

    def test_required_available_dependency_is_ready(self) -> None:
        result = assess_runtime_capability(
            self.document, capability="mesh-to-cgns",
            required_dependencies=("CGNS",),
        )
        self.assertEqual(result.status, "ready")

    def test_disabled_required_dependency_blocks_only_declared_capability(self) -> None:
        result = assess_runtime_capability(
            self.document, capability="mpi-workflow",
            required_dependencies=("MPI",),
        )
        self.assertEqual(result.status, "blocked")
        self.assertEqual(result.required_unavailable, ("MPI",))

    def test_unknown_required_dependency_is_not_misreported_as_missing(self) -> None:
        result = assess_runtime_capability(
            self.document, capability="hdf5-workflow",
            required_dependencies=("HDF5",),
        )
        self.assertEqual(result.status, "unknown")
        self.assertEqual(result.required_unknown, ("HDF5",))

    def test_optional_unknown_dependency_degrades_without_blocking(self) -> None:
        result = assess_runtime_capability(
            self.document, capability="solver-with-optional-hdf5",
            required_dependencies=("CGNS",), optional_dependencies=("HDF5",),
        )
        self.assertEqual(result.status, "degraded")
        self.assertEqual(result.optional_unknown, ("HDF5",))

    def test_unknown_optional_dependency_does_not_block_required_core(self) -> None:
        result = assess_runtime_capability(
            self.document, capability="core-solver",
            optional_dependencies=("HDF5",),
        )
        self.assertEqual(result.status, "degraded")

    def test_no_declared_requirements_is_not_assumed_ready(self) -> None:
        result = assess_runtime_capability(
            self.document, capability="unregistered-workflow",
        )
        self.assertEqual(result.status, "not_assessed")

    def test_dependency_cannot_be_both_required_and_optional(self) -> None:
        with self.assertRaisesRegex(ValueError, "both required and optional"):
            assess_runtime_capability(
                self.document, capability="invalid",
                required_dependencies=("CGNS",), optional_dependencies=("cgns",),
            )


if __name__ == "__main__":
    unittest.main()
