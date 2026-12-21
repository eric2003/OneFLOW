"""Execute a workflow plan in isolated case directories."""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass, replace
from pathlib import Path
from typing import Protocol

from .process_execution import ProcessCleanupResult

from .workflow_case_runtime import (
    prepare_case_directory,
    prepare_case_directory_in_place,
)
from .workflow_plan import WorkflowExecutionPlan, WorkflowPlanStep


class ProcessStepOutcome(Protocol):
    """Structural contract accepted from the shared external-process runner."""

    status: str
    message: str
    return_code: int
    cleanup: ProcessCleanupResult | None
    output_errors: tuple[str, ...]


@dataclass(frozen=True, slots=True)
class CaseExecutionResult:
    case_id: str
    status: str
    message: str
    return_code: int | None = None
    cleanup: ProcessCleanupResult | None = None
    output_errors: tuple[str, ...] = ()


@dataclass(frozen=True, slots=True)
class WorkflowGraphRunResult:
    status: str
    cases: tuple[CaseExecutionResult, ...]


def run_case_graph(
    plan: WorkflowExecutionPlan,
    run_step: Callable[[WorkflowPlanStep], tuple[str, str] | ProcessStepOutcome],
    *,
    run_root: Path | str,
    is_cancelled: Callable[[], bool] = lambda: False,
    in_place: bool = False,
) -> WorkflowGraphRunResult:
    """Run cases in dependency order, either in place or in an isolated workspace.

    The callback receives case directories and input producer directories that
    match the selected execution mode. It returns either a legacy (status, message)
    pair or the shared structured process outcome.
    """
    results: list[CaseExecutionResult] = []
    dependency_ready_by_id: dict[str, bool] = {}
    runtime_directories: dict[str, Path] = {}
    cancellation_requested = False

    for step in plan.steps:
        if cancellation_requested or is_cancelled():
            results.append(CaseExecutionResult(step.case_id, "cancelled", "Run cancelled."))
            dependency_ready_by_id[step.case_id] = False
            continue

        failed_dependencies = [
            dependency for dependency in step.depends_on
            if not dependency_ready_by_id.get(dependency, False)
        ]
        if failed_dependencies:
            message = "Blocked by unsuccessful dependencies: " + ", ".join(failed_dependencies)
            results.append(CaseExecutionResult(step.case_id, "skipped", message))
            dependency_ready_by_id[step.case_id] = False
            continue

        missing_inputs: list[str] = []
        for binding in step.inputs:
            producer_directory = runtime_directories.get(binding.producer_id)
            if producer_directory is None:
                missing_inputs.append(str(binding.source_path))
            else:
                artifact_path = producer_directory / binding.relative_path
                if not artifact_path.is_file():
                    missing_inputs.append(str(artifact_path))
        if missing_inputs:
            message = "Required input artifacts are missing: " + ", ".join(missing_inputs)
            results.append(CaseExecutionResult(step.case_id, "failed", message))
            dependency_ready_by_id[step.case_id] = False
            continue

        try:
            staged_directory = (
                prepare_case_directory_in_place(step, runtime_directories)
                if in_place
                else prepare_case_directory(step, run_root, runtime_directories)
            )
        except (OSError, ValueError) as error:
            results.append(CaseExecutionResult(step.case_id, "failed", str(error)))
            dependency_ready_by_id[step.case_id] = False
            continue

        runtime_directories[step.case_id] = staged_directory
        staged_inputs = tuple(
            replace(
                binding,
                producer_directory=runtime_directories[binding.producer_id],
            )
            for binding in step.inputs
        )
        staged_step = replace(
            step,
            directory=staged_directory,
            inputs=staged_inputs,
        )

        step_outcome = run_step(staged_step)
        if isinstance(step_outcome, tuple):
            status, message = step_outcome
            return_code = None
            cleanup = None
            output_errors = ()
        else:
            status = step_outcome.status
            message = step_outcome.message
            return_code = getattr(step_outcome, "return_code", None)
            cleanup = getattr(step_outcome, "cleanup", None)
            output_errors = tuple(getattr(step_outcome, "output_errors", ()))
        if status not in {"succeeded", "failed", "cancelled"}:
            raise ValueError(f"Unsupported case execution status: {status!r}")
        if output_errors:
            status = "failed"
            output_message = "Process output stream failed: " + "; ".join(output_errors)
            if output_message not in message:
                message = f"{message} {output_message}".strip()
        if cleanup is not None and not cleanup.complete:
            cleanup_state = "failed" if not cleanup.success else "incomplete"
            cleanup_message = f"Process cleanup {cleanup_state}: {cleanup.message}"
            message = f"{message} {cleanup_message}".strip()
        if status == "succeeded":
            missing_outputs = [
                str(staged_directory / output.relative_path)
                for output in step.outputs
                if not (staged_directory / output.relative_path).exists()
            ]
            if missing_outputs:
                status = "failed"
                message = "Declared output artifacts were not produced: " + ", ".join(missing_outputs)
        results.append(
            CaseExecutionResult(step.case_id, status, message, return_code, cleanup, output_errors)
        )
        dependency_ready_by_id[step.case_id] = (
            status == "succeeded" and (cleanup is None or cleanup.complete)
        )
        if status == "cancelled":
            cancellation_requested = True

    if any(
        item.status == "failed"
        or (item.cleanup is not None and not item.cleanup.complete)
        for item in results
    ):
        overall_status = "failed"
    elif any(item.status == "cancelled" for item in results):
        overall_status = "cancelled"
    elif any(item.status == "skipped" for item in results):
        overall_status = "failed"
    else:
        overall_status = "succeeded"
    return WorkflowGraphRunResult(overall_status, tuple(results))
