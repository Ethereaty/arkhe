"""Persistent phase 5 workflow state machine with dynamic pauses."""

from __future__ import annotations

from dataclasses import dataclass
from datetime import datetime
from enum import Enum
import platform
from pathlib import Path
import traceback
from typing import Callable, Mapping

from .brand import ARKHE_VERSION
from .project import now_iso, read_json_object, write_json_atomic
from .workflow_builder import (
    BI_ROOTING,
    CLIPKIT,
    COI_PARTITIONS,
    COMPARISON,
    CONCATENATION,
    FASTA_QC,
    MARKER_QC,
    INPUT_VALIDATION,
    IQTREE,
    IQTREE_MODEL,
    MAFFT,
    ML_ROOTING,
    MRBAYES,
    MRBAYES_MODEL,
    MRBAYES_NEXUS,
    REPORT,
    SATURATION,
    TAXON_AUDIT,
    K2P_DISTANCE,
    ASAP,
    BARCODE_REPORT,
)
from .workflow_schema import AnalysisTarget, ResolvedWorkflow


class ExecutionState(str, Enum):
    PENDING = "PENDING"
    RUNNING = "RUNNING"
    COMPLETED = "COMPLETED"
    COMPLETED_WITH_WARNINGS = "COMPLETED_WITH_WARNINGS"
    FAILED = "FAILED"
    INTERRUPTED = "INTERRUPTED"
    BLOCKED = "BLOCKED"
    BLOCKED_TOOL_MISSING = "BLOCKED_TOOL_MISSING"
    WAITING_FOR_APPROVAL = "WAITING_FOR_APPROVAL"
    WAITING_FOR_SATURATION_RESULT = "WAITING_FOR_SATURATION_RESULT"
    SKIPPED = "SKIPPED"


@dataclass(frozen=True)
class StepOutcome:
    state: ExecutionState
    message: str = ""
    warnings: tuple[str, ...] = ()
    artifact_ids: tuple[str, ...] = ()
    reason_code: str = ""
    execution_attempted: bool = True

    @classmethod
    def completed(cls, message: str = "", *artifact_ids: str) -> "StepOutcome":
        return cls(ExecutionState.COMPLETED, message, (), tuple(artifact_ids))

    @classmethod
    def failed(cls, message: str, *warnings: str) -> "StepOutcome":
        return cls(
            ExecutionState.FAILED,
            message,
            tuple(warnings),
            (),
            "EXECUTION_FAILED",
            True,
        )

    @classmethod
    def tool_missing(cls, message: str, *warnings: str) -> "StepOutcome":
        return cls(
            ExecutionState.BLOCKED_TOOL_MISSING,
            message,
            tuple(warnings),
            (),
            "TOOL_MISSING",
            False,
        )


StepHandler = Callable[[str], StepOutcome]
ParallelHandler = Callable[[tuple[str, ...]], Mapping[str, StepOutcome]]


# This table is a compatibility contract, not the current workflow template.
# v0.6 resolved workflows did not persist edges, so changing even a
# scientifically incorrect legacy edge would silently reinterpret resume.
LEGACY_V1_DEPENDENCIES: Mapping[str, tuple[str, ...]] = {
    INPUT_VALIDATION: (),
    FASTA_QC: (INPUT_VALIDATION,),
    MARKER_QC: (FASTA_QC,),
    TAXON_AUDIT: (FASTA_QC,),
    MAFFT: (TAXON_AUDIT, MARKER_QC),
    CLIPKIT: (MAFFT,),
    COI_PARTITIONS: (CLIPKIT,),
    SATURATION: (COI_PARTITIONS,),
    CONCATENATION: (CLIPKIT,),
    IQTREE_MODEL: (CONCATENATION,),
    MRBAYES_MODEL: (CONCATENATION,),
    MRBAYES_NEXUS: (MRBAYES_MODEL,),
    IQTREE: (IQTREE_MODEL,),
    MRBAYES: (MRBAYES_NEXUS,),
    ML_ROOTING: (IQTREE,),
    BI_ROOTING: (MRBAYES,),
    COMPARISON: (ML_ROOTING, BI_ROOTING),
    REPORT: (),
    K2P_DISTANCE: (MAFFT,),
    ASAP: (K2P_DISTANCE,),
    BARCODE_REPORT: (K2P_DISTANCE, ASAP),
}

# Public compatibility alias for callers that imported the old module-level
# name.  New executor code must use the workflow-specific policy instead.
DEPENDENCIES = LEGACY_V1_DEPENDENCIES


_SUCCESS_STATES = frozenset(
    {
        ExecutionState.COMPLETED.value,
        ExecutionState.COMPLETED_WITH_WARNINGS.value,
        ExecutionState.SKIPPED.value,
    }
)
_DEPENDENCY_FAILURE_STATES = frozenset(
    {
        ExecutionState.FAILED.value,
        ExecutionState.INTERRUPTED.value,
        ExecutionState.BLOCKED.value,
        ExecutionState.BLOCKED_TOOL_MISSING.value,
    }
)
_TERMINAL_STATES = _SUCCESS_STATES | _DEPENDENCY_FAILURE_STATES


def _dependency_policy(
    workflow: ResolvedWorkflow,
) -> dict[str, tuple[str, ...]]:
    """Return frozen v1 semantics or the v2 graph persisted with the run."""
    if workflow.workflow_semantics_version == 1:
        return {
            step: tuple(
                dependency
                for dependency in LEGACY_V1_DEPENDENCIES.get(step, ())
                if dependency in workflow.steps
            )
            for step in workflow.steps
        }
    dependencies: dict[str, list[str]] = {
        step: [] for step in workflow.steps
    }
    for parent, child in workflow.dependency_edges:
        dependencies[child].append(parent)
    return {
        step: tuple(parents)
        for step, parents in dependencies.items()
    }


def available_pause_points(workflow: ResolvedWorkflow) -> tuple[str, ...]:
    target = workflow.source.analysis_target
    if target is AnalysisTarget.IQTREE_ONLY:
        return ("before_iqtree", "after_iqtree")
    if target is AnalysisTarget.MRBAYES_ONLY:
        return ("before_mrbayes", "after_mrbayes")
    if target is AnalysisTarget.BOTH_PARALLEL:
        return ("before_ml_bi", "after_ml_bi", "before_tree_processing")
    if target is AnalysisTarget.BOTH_SEQUENTIAL:
        return (
            "before_first_analysis",
            "between_analyses",
            "after_second_analysis",
            "before_tree_processing",
        )
    return ()


def _before_pause(step: str, workflow: ResolvedWorkflow) -> str | None:
    target = workflow.source.analysis_target
    if target is AnalysisTarget.IQTREE_ONLY and step == IQTREE:
        return "before_iqtree"
    if target is AnalysisTarget.MRBAYES_ONLY and step == MRBAYES:
        return "before_mrbayes"
    if target is AnalysisTarget.BOTH_PARALLEL and step in {IQTREE, MRBAYES}:
        return "before_ml_bi"
    if target is AnalysisTarget.BOTH_SEQUENTIAL:
        order = workflow.source.execution_order
        if order and step == order[0]:
            return "before_first_analysis"
        if len(order) == 2 and step == order[1]:
            return "between_analyses"
    if step in {ML_ROOTING, BI_ROOTING, COMPARISON}:
        return "before_tree_processing"
    return None


def _after_pause(step: str, workflow: ResolvedWorkflow) -> str | None:
    target = workflow.source.analysis_target
    if target is AnalysisTarget.IQTREE_ONLY and step == IQTREE:
        return "after_iqtree"
    if target is AnalysisTarget.MRBAYES_ONLY and step == MRBAYES:
        return "after_mrbayes"
    if target is AnalysisTarget.BOTH_PARALLEL and step in {IQTREE, MRBAYES}:
        return "after_ml_bi"
    if target is AnalysisTarget.BOTH_SEQUENTIAL:
        order = workflow.source.execution_order
        if len(order) == 2 and step == order[1]:
            return "after_second_analysis"
    return None


class WorkflowExecutor:
    def __init__(
        self,
        workflow: ResolvedWorkflow,
        run_dir: str | Path,
        step_handler: StepHandler,
        parallel_handler: ParallelHandler | None = None,
    ) -> None:
        self.workflow = workflow
        self.run_dir = Path(run_dir).expanduser().resolve()
        self.status_path = self.run_dir / "workflow_execution_status.json"
        self.step_handler = step_handler
        self.parallel_handler = parallel_handler
        self.dependencies = _dependency_policy(workflow)
        self.finalizer_waits_for = {
            step: tuple(waits)
            for step, waits in workflow.finalizer_waits_for.items()
        }

    def _initial_status(self) -> dict[str, object]:
        status: dict[str, object] = {
            "schema_version": (
                2 if self.workflow.workflow_semantics_version == 2 else 1
            ),
            "workflow_id": self.workflow.source.workflow_id,
            "project_id": self.workflow.source.project_id,
            "run_id": self.workflow.run_id,
            "overall_state": ExecutionState.PENDING.value,
            "active_pause": None,
            "approved_pauses": [],
            "steps": {
                step: {
                    "state": ExecutionState.PENDING.value,
                    "message": "",
                    "warnings": [],
                    "artifact_ids": [],
                    "updated_at": now_iso(),
                }
                for step in self.workflow.steps
            },
            "updated_at": now_iso(),
            "error_policy": "stop_dependents",
        }
        if self.workflow.workflow_semantics_version == 2:
            status["workflow_semantics_version"] = 2
            for record in status["steps"].values():
                record["reason_code"] = ""
                record["execution_attempted"] = False
        return status

    def load_status(self) -> dict[str, object]:
        if not self.status_path.is_file():
            return self._initial_status()
        value = read_json_object(self.status_path)
        if value.get("workflow_id") != self.workflow.source.workflow_id:
            raise ValueError("Execution status belongs to another workflow")
        if self.workflow.workflow_semantics_version == 2:
            if value.get("project_id") != self.workflow.source.project_id:
                raise ValueError("Execution status belongs to another project")
            if value.get("run_id") != self.workflow.run_id:
                raise ValueError("Execution status belongs to another analysis")
            if int(value.get("workflow_semantics_version", 0)) != 2:
                raise ValueError(
                    "Execution status does not use workflow semantics v2"
                )
            records = value.get("steps")
            if not isinstance(records, dict):
                raise ValueError("Execution status has no valid step records")
            if set(records) != set(self.workflow.steps):
                raise ValueError(
                    "Execution status steps do not match the resolved workflow"
                )
        return value

    def _save(self, status: dict[str, object]) -> None:
        status["updated_at"] = now_iso()
        write_json_atomic(self.status_path, status)

    def _descendants(self, seeds: set[str]) -> set[str]:
        found: set[str] = set()
        pending = list(seeds)
        while pending:
            current = pending.pop(0)
            for step in self.workflow.steps:
                if (
                    step not in seeds
                    and step not in found
                    and current in self.dependencies.get(step, ())
                ):
                    found.add(step)
                    pending.append(step)
        return found

    def _affected_finalizers(self, affected: set[str]) -> set[str]:
        return {
            finalizer
            for finalizer, waits in self.finalizer_waits_for.items()
            if finalizer in affected or affected.intersection(waits)
        }

    def invalidate_steps(
        self,
        steps: tuple[str, ...],
        *,
        reason: str,
        details: tuple[str, ...] = (),
    ) -> tuple[str, ...]:
        """Reopen invalid completed work and every dependent workflow step.

        Artifact discovery performs the hash and provenance checks.  This
        method translates those findings into execution state without deleting
        historical outputs or silently retrying an ordinary tool failure.
        """
        requested = {
            step for step in steps if step in self.workflow.steps
        }
        if not requested:
            return ()
        reopened = set(requested) | self._descendants(set(requested))
        if self.workflow.workflow_semantics_version == 1:
            if REPORT in self.workflow.steps and reopened - {REPORT}:
                reopened.add(REPORT)
        else:
            reopened.update(self._affected_finalizers(reopened))

        status = self.load_status()
        step_records = status["steps"]
        timestamp = now_iso()
        ordered = tuple(step for step in self.workflow.steps if step in reopened)
        for step in ordered:
            record = step_records[step]
            previous_state = str(record.get("state") or "")
            if previous_state not in {
                ExecutionState.PENDING.value,
                ExecutionState.RUNNING.value,
            }:
                history = list(record.get("attempt_history") or [])
                history.append(
                    {
                        "state": previous_state,
                        "message": record.get("message"),
                        "warnings": list(record.get("warnings") or []),
                        "artifact_ids": list(record.get("artifact_ids") or []),
                        "started_at": record.get("started_at"),
                        "ended_at": record.get("ended_at"),
                        "duration_seconds": record.get("duration_seconds"),
                        "updated_at": record.get("updated_at"),
                        "invalidated_by": reason,
                    }
                )
                record["attempt_history"] = history
            record.update(
                {
                    "state": ExecutionState.PENDING.value,
                    "message": reason,
                    "warnings": list(details),
                    "artifact_ids": [],
                    "started_at": None,
                    "ended_at": None,
                    "duration_seconds": None,
                    "updated_at": timestamp,
                }
            )
            if self.workflow.workflow_semantics_version == 2:
                record["reason_code"] = "INVALIDATED"
                record["execution_attempted"] = False
        invalidation_history = list(status.get("invalidation_history") or [])
        invalidation_history.append(
            {
                "reason": reason,
                "details": list(details),
                "requested_steps": [
                    step for step in self.workflow.steps if step in requested
                ],
                "reopened_steps": list(ordered),
                "recorded_at": timestamp,
            }
        )
        status["invalidation_history"] = invalidation_history
        status["overall_state"] = ExecutionState.PENDING.value
        status["active_pause"] = None
        status.pop("retry_step", None)
        self._save(status)
        return ordered

    def approve_active_pause(self) -> bool:
        status = self.load_status()
        active = status.get("active_pause")
        if not active:
            return False
        approved = list(status.get("approved_pauses") or [])
        if active not in approved:
            approved.append(active)
        status["approved_pauses"] = approved
        status["active_pause"] = None
        status["overall_state"] = ExecutionState.PENDING.value
        self._save(status)
        return True

    def complete_saturation_wait(self) -> bool:
        status = self.load_status()
        if status.get("overall_state") != ExecutionState.WAITING_FOR_SATURATION_RESULT.value:
            return False
        steps = status["steps"]
        steps[SATURATION]["state"] = ExecutionState.COMPLETED.value
        steps[SATURATION]["message"] = "Saturation result was recorded and user selected a dataset"
        steps[SATURATION]["updated_at"] = now_iso()
        status["overall_state"] = ExecutionState.PENDING.value
        self._save(status)
        return True

    def complete_saturation_with_branches(self, branch_run_ids: tuple[str, ...]) -> bool:
        """Finish this run at the human decision and leave downstream work to child runs."""
        status = self.load_status()
        if status.get("overall_state") != ExecutionState.WAITING_FOR_SATURATION_RESULT.value:
            return False
        steps = status["steps"]
        steps[SATURATION]["state"] = ExecutionState.COMPLETED.value
        steps[SATURATION]["message"] = "Saturation decision created independent branch runs"
        steps[SATURATION]["artifact_ids"] = list(branch_run_ids)
        steps[SATURATION]["updated_at"] = now_iso()
        reached = False
        for step in self.workflow.steps:
            if step == SATURATION:
                reached = True
                continue
            if reached and steps[step]["state"] == ExecutionState.PENDING.value:
                steps[step]["state"] = ExecutionState.SKIPPED.value
                steps[step]["message"] = "Moved to independent COI123/COI12 branch runs"
                steps[step]["updated_at"] = now_iso()
        status["branch_run_ids"] = list(branch_run_ids)
        status["overall_state"] = ExecutionState.COMPLETED.value
        self._save(status)
        return True

    def failed_steps(
        self,
        status: dict[str, object] | None = None,
    ) -> tuple[str, ...]:
        """Return failed steps in the immutable workflow order."""
        current = status or self.load_status()
        steps = current["steps"]
        return tuple(
            step
            for step in self.workflow.steps
            if steps[step]["state"]
            in {
                ExecutionState.FAILED.value,
                ExecutionState.INTERRUPTED.value,
                ExecutionState.BLOCKED_TOOL_MISSING.value,
            }
        )

    def retry_failed_step(self, step: str | None = None) -> str | None:
        """Reopen one failed step without rerunning completed predecessors.

        The previous failed record is retained under ``attempt_history``.
        Dependency-blocked downstream steps and the publication report are
        reopened and will be evaluated again after the selected step succeeds.
        """
        status = self.load_status()
        failed = self.failed_steps(status)
        selected = step or (failed[0] if failed else None)
        if selected is None:
            return None
        if selected not in failed:
            raise ValueError(
                f"Step is not failed/interrupted and cannot be retried: {selected}"
            )
        steps = status["steps"]
        record = steps[selected]
        history = list(record.get("attempt_history") or [])
        previous_attempt = {
            "state": record.get("state"),
            "message": record.get("message"),
            "warnings": list(record.get("warnings") or []),
            "artifact_ids": list(record.get("artifact_ids") or []),
            "started_at": record.get("started_at"),
            "ended_at": record.get("ended_at"),
            "duration_seconds": record.get("duration_seconds"),
            "updated_at": record.get("updated_at"),
        }
        if self.workflow.workflow_semantics_version == 2:
            previous_attempt.update(
                {
                    "reason_code": record.get("reason_code"),
                    "execution_attempted": record.get(
                        "execution_attempted"
                    ),
                }
            )
        history.append(previous_attempt)
        record.update(
            {
                "state": ExecutionState.PENDING.value,
                "message": "Retry requested after the previous failed attempt",
                "warnings": [],
                "artifact_ids": [],
                "attempt_history": history,
                "started_at": None,
                "ended_at": None,
                "duration_seconds": None,
                "updated_at": now_iso(),
            }
        )
        if self.workflow.workflow_semantics_version == 2:
            record["reason_code"] = "RETRY_REQUESTED"
            record["execution_attempted"] = False
            downstream_candidates = self._descendants({selected})
        else:
            # Preserve v1 behavior, which reopened every dependency-blocked
            # record because the resolved document had no persisted graph.
            downstream_candidates = set(self.workflow.steps)
        for downstream in self.workflow.steps:
            if downstream not in downstream_candidates:
                continue
            downstream_record = steps[downstream]
            if downstream_record["state"] == ExecutionState.BLOCKED.value:
                downstream_record.update(
                    {
                        "state": ExecutionState.PENDING.value,
                        "message": "Reopened after a failed dependency was selected for retry",
                        "warnings": [],
                        "updated_at": now_iso(),
                    }
                )
                if self.workflow.workflow_semantics_version == 2:
                    downstream_record["reason_code"] = "RETRY_UPSTREAM"
                    downstream_record["execution_attempted"] = False
        if self.workflow.workflow_semantics_version == 1:
            finalizers = {REPORT} if selected != REPORT and REPORT in steps else set()
        else:
            finalizers = self._affected_finalizers(
                {selected} | set(downstream_candidates)
            )
            finalizers.discard(selected)
        for finalizer in finalizers:
            report_record = steps[finalizer]
            if report_record["state"] in _TERMINAL_STATES:
                report_update = {
                    "state": ExecutionState.PENDING.value,
                    "message": (
                        "Reopened because a recovered workflow step can "
                        "change publication status and output indexes"
                    ),
                    "warnings": [],
                    "artifact_ids": [],
                    "updated_at": now_iso(),
                }
                if self.workflow.workflow_semantics_version == 2:
                    report_history = list(
                        report_record.get("attempt_history") or []
                    )
                    report_history.append(
                        {
                            "state": report_record.get("state"),
                            "message": report_record.get("message"),
                            "warnings": list(
                                report_record.get("warnings") or []
                            ),
                            "artifact_ids": list(
                                report_record.get("artifact_ids") or []
                            ),
                            "started_at": report_record.get("started_at"),
                            "ended_at": report_record.get("ended_at"),
                            "duration_seconds": report_record.get(
                                "duration_seconds"
                            ),
                            "updated_at": report_record.get("updated_at"),
                            "reason_code": report_record.get("reason_code"),
                            "execution_attempted": report_record.get(
                                "execution_attempted"
                            ),
                        }
                    )
                    report_update["attempt_history"] = report_history
                report_record.update(report_update)
                if self.workflow.workflow_semantics_version == 2:
                    report_record["reason_code"] = "RETRY_UPSTREAM"
                    report_record["execution_attempted"] = False
        status["overall_state"] = ExecutionState.PENDING.value
        status["active_pause"] = None
        status["retry_step"] = selected
        self._save(status)
        return selected

    def _failed_dependencies(
        self,
        status: dict[str, object],
        step: str,
    ) -> list[str]:
        steps = status["steps"]
        return [
            dependency
            for dependency in self.dependencies.get(step, ())
            if dependency in steps
            and steps[dependency]["state"] in _DEPENDENCY_FAILURE_STATES
        ]

    def _pause(self, status: dict[str, object], pause_id: str) -> bool:
        if pause_id not in self.workflow.source.pause_points:
            return False
        if pause_id in set(status.get("approved_pauses") or []):
            return False
        status["active_pause"] = pause_id
        status["overall_state"] = ExecutionState.WAITING_FOR_APPROVAL.value
        self._save(status)
        return True

    def _reopen_stale_report(self, status: dict[str, object]) -> None:
        """Reopen a completed report when another step changed afterwards."""
        steps = status.get("steps", {})
        if not isinstance(steps, dict):
            return
        report_steps = (
            tuple(self.finalizer_waits_for)
            if self.workflow.workflow_semantics_version == 2
            else ((REPORT,) if REPORT in steps else ())
        )
        for report_step in report_steps:
            report = steps.get(report_step)
            if not isinstance(report, dict) or report.get("state") not in {
                ExecutionState.COMPLETED.value,
                ExecutionState.COMPLETED_WITH_WARNINGS.value,
            }:
                continue
            report_updated = str(report.get("updated_at") or "")
            watched_steps = (
                self.finalizer_waits_for.get(report_step, ())
                if self.workflow.workflow_semantics_version == 2
                else tuple(step for step in steps if step != report_step)
            )
            later_steps = [
                str(steps[step].get("updated_at") or "")
                for step in watched_steps
                if step in steps
                and isinstance(steps[step], dict)
                and str(steps[step].get("updated_at") or "") > report_updated
            ]
            if not later_steps:
                continue
            history = list(report.get("attempt_history") or [])
            previous_report = {
                "state": report.get("state"),
                "message": report.get("message"),
                "warnings": list(report.get("warnings") or []),
                "artifact_ids": list(report.get("artifact_ids") or []),
                "started_at": report.get("started_at"),
                "ended_at": report.get("ended_at"),
                "duration_seconds": report.get("duration_seconds"),
                "updated_at": report.get("updated_at"),
            }
            if self.workflow.workflow_semantics_version == 2:
                previous_report.update(
                    {
                        "reason_code": report.get("reason_code"),
                        "execution_attempted": report.get(
                            "execution_attempted"
                        ),
                    }
                )
            history.append(previous_report)
            report.update(
                {
                    "state": ExecutionState.PENDING.value,
                    "message": (
                        "Reopened because workflow state or outputs changed after "
                        "the previous report was generated"
                    ),
                    "warnings": [],
                    "artifact_ids": [],
                    "attempt_history": history,
                    "started_at": None,
                    "ended_at": None,
                    "duration_seconds": None,
                    "updated_at": now_iso(),
                }
            )
            if self.workflow.workflow_semantics_version == 2:
                report["reason_code"] = "STALE_FINALIZER"
                report["execution_attempted"] = False

    def _record_outcome(
        self,
        status: dict[str, object],
        step: str,
        outcome: StepOutcome,
    ) -> None:
        record = status["steps"][step]
        ended_at = now_iso()
        duration_seconds: float | None = None
        started_at = record.get("started_at")
        if started_at:
            try:
                duration_seconds = max(
                    0.0,
                    (
                        datetime.fromisoformat(ended_at)
                        - datetime.fromisoformat(str(started_at))
                    ).total_seconds(),
                )
            except ValueError:
                duration_seconds = None
        record.update(
            {
                "state": outcome.state.value,
                "message": outcome.message,
                "warnings": list(outcome.warnings),
                "artifact_ids": list(outcome.artifact_ids),
                "ended_at": ended_at,
                "duration_seconds": duration_seconds,
                "updated_at": ended_at,
            }
        )
        if self.workflow.workflow_semantics_version == 2:
            record["reason_code"] = outcome.reason_code
            record["execution_attempted"] = outcome.execution_attempted

    def _record_exception(
        self,
        step: str,
        error: BaseException,
        *,
        error_code: str,
    ) -> Path:
        """Persist the original exception and traceback beside the run."""
        error_dir = self.run_dir / "logs" / "errors"
        error_dir.mkdir(parents=True, exist_ok=True)
        safe_step = "".join(
            character if character.isalnum() or character in "._-" else "_"
            for character in step
        )
        path = error_dir / f"{safe_step}_{error_code}.json"
        completed = [
            item
            for item, record in self.load_status()["steps"].items()
            if record["state"]
            in {
                ExecutionState.COMPLETED.value,
                ExecutionState.COMPLETED_WITH_WARNINGS.value,
            }
        ]
        write_json_atomic(
            path,
            {
                "schema_version": 1,
                "error_code": error_code,
                "step": step,
                "exception_type": type(error).__name__,
                "exception_message": str(error),
                "traceback": "".join(
                    traceback.format_exception(
                        type(error),
                        error,
                        error.__traceback__,
                    )
                ),
                "arkhe_version": ARKHE_VERSION,
                "python_version": platform.python_version(),
                "platform": platform.platform(),
                "run_id": self.workflow.run_id,
                "workflow_id": self.workflow.source.workflow_id,
                "completed_steps_preserved": completed,
                "recorded_at": now_iso(),
            },
        )
        return path

    def run(self) -> dict[str, object]:
        status = self.load_status()
        if status.get("active_pause"):
            return status
        self._reopen_stale_report(status)
        step_records = status.get("steps", {})
        completed_states = (
            _TERMINAL_STATES
            if self.workflow.workflow_semantics_version == 2
            else _SUCCESS_STATES
        )
        if (
            status.get("overall_state")
            in {
                ExecutionState.COMPLETED.value,
                ExecutionState.COMPLETED_WITH_WARNINGS.value,
            }
            and isinstance(step_records, dict)
            and all(
                isinstance(record, dict)
                and record.get("state") in completed_states
                for record in step_records.values()
            )
        ):
            # A validated completed run is a true no-op: do not even rewrite
            # the status timestamp.  Artifact verification and explicit
            # invalidation happen before the executor is entered.
            return status
        status["overall_state"] = ExecutionState.RUNNING.value
        self._save(status)
        processed_parallel_groups: set[tuple[str, ...]] = set()
        for step in self.workflow.steps:
            step_record = status["steps"][step]
            if step_record["state"] in {
                ExecutionState.COMPLETED.value,
                ExecutionState.COMPLETED_WITH_WARNINGS.value,
                ExecutionState.FAILED.value,
                ExecutionState.INTERRUPTED.value,
                ExecutionState.BLOCKED.value,
                ExecutionState.BLOCKED_TOOL_MISSING.value,
                ExecutionState.SKIPPED.value,
            }:
                continue
            if step in self.finalizer_waits_for:
                waited_states = [
                    status["steps"][waited]["state"]
                    for waited in self.finalizer_waits_for[step]
                ]
                if any(state not in _TERMINAL_STATES for state in waited_states):
                    continue
            failed_dependencies = self._failed_dependencies(status, step)
            if failed_dependencies:
                self._record_outcome(
                    status,
                    step,
                    StepOutcome(
                        ExecutionState.BLOCKED,
                        "Blocked by failed dependency: " + ", ".join(failed_dependencies),
                        reason_code="UPSTREAM_FAILED",
                        execution_attempted=False,
                    ),
                )
                continue
            pause_id = _before_pause(step, self.workflow)
            if pause_id and self._pause(status, pause_id):
                return status
            group = next(
                (group for group in self.workflow.parallel_groups if step in group),
                None,
            )
            if group is not None:
                if group in processed_parallel_groups:
                    continue
                if self.parallel_handler is None:
                    raise RuntimeError("Parallel workflow requires a parallel handler")
                runnable: list[str] = []
                for member in group:
                    member_state = status["steps"][member]["state"]
                    if member_state in {
                        ExecutionState.COMPLETED.value,
                        ExecutionState.COMPLETED_WITH_WARNINGS.value,
                        ExecutionState.FAILED.value,
                        ExecutionState.INTERRUPTED.value,
                        ExecutionState.BLOCKED.value,
                        ExecutionState.BLOCKED_TOOL_MISSING.value,
                        ExecutionState.SKIPPED.value,
                    }:
                        continue
                    member_failed_dependencies = self._failed_dependencies(status, member)
                    if member_failed_dependencies:
                        self._record_outcome(
                            status,
                            member,
                            StepOutcome(
                                ExecutionState.BLOCKED,
                                "Blocked by failed dependency: " + ", ".join(member_failed_dependencies),
                                reason_code="UPSTREAM_FAILED",
                                execution_attempted=False,
                            ),
                        )
                    else:
                        runnable.append(member)
                parallel_started_at = now_iso()
                for member in runnable:
                    status["steps"][member].update(
                        {
                            "state": ExecutionState.RUNNING.value,
                            "started_at": parallel_started_at,
                            "ended_at": None,
                            "duration_seconds": None,
                            "updated_at": parallel_started_at,
                        }
                    )
                if runnable:
                    self._save(status)
                try:
                    outcomes = self.parallel_handler(tuple(runnable)) if runnable else {}
                except Exception as error:
                    error_path = self._record_exception(
                        "parallel_" + "_".join(runnable),
                        error,
                        error_code="ARKHE-EXEC-002",
                    )
                    outcomes = {
                        member: StepOutcome.failed(
                            f"ARKHE-EXEC-002: parallel execution failed; "
                            f"completed results were preserved; details: {error_path}",
                            f"{type(error).__name__}: {error}",
                        )
                        for member in runnable
                    }
                for member in runnable:
                    outcome = outcomes.get(member) or StepOutcome.failed(
                        "Parallel handler returned no outcome"
                    )
                    self._record_outcome(status, member, outcome)
                processed_parallel_groups.add(group)
                self._save(status)
                pause_id = "after_ml_bi"
                if self._pause(status, pause_id):
                    return status
                continue
            if step == SATURATION:
                self._record_outcome(
                    status,
                    step,
                    StepOutcome(
                        ExecutionState.WAITING_FOR_SATURATION_RESULT,
                        "Waiting for DAMBE/Xia results and explicit user dataset decision",
                    ),
                )
                status["overall_state"] = ExecutionState.WAITING_FOR_SATURATION_RESULT.value
                self._save(status)
                return status
            step_record["state"] = ExecutionState.RUNNING.value
            step_started_at = now_iso()
            step_record["started_at"] = step_started_at
            step_record["ended_at"] = None
            step_record["duration_seconds"] = None
            step_record["updated_at"] = step_started_at
            self._save(status)
            try:
                outcome = self.step_handler(step)
            except KeyboardInterrupt as error:
                error_path = self._record_exception(
                    step,
                    error,
                    error_code="ARKHE-EXEC-003",
                )
                outcome = StepOutcome(
                    ExecutionState.INTERRUPTED,
                    f"ARKHE-EXEC-003: {step} was interrupted; completed results "
                    f"were preserved; details: {error_path}",
                )
                self._record_outcome(status, step, outcome)
                status["overall_state"] = ExecutionState.INTERRUPTED.value
                self._save(status)
                return status
            except Exception as error:
                error_path = self._record_exception(
                    step,
                    error,
                    error_code="ARKHE-EXEC-001",
                )
                outcome = StepOutcome.failed(
                    f"ARKHE-EXEC-001: {step} failed; completed results were "
                    f"preserved; details: {error_path}",
                    f"{type(error).__name__}: {error}",
                    "Correct the reported input, dependency, or parameter problem, "
                    "then retry this step.",
                )
            self._record_outcome(status, step, outcome)
            self._save(status)
            pause_id = _after_pause(step, self.workflow)
            if pause_id and self._pause(status, pause_id):
                return status
        states = [record["state"] for record in status["steps"].values()]
        if (
            self.workflow.workflow_semantics_version == 2
            and any(state not in _TERMINAL_STATES for state in states)
        ):
            status["overall_state"] = ExecutionState.BLOCKED.value
        else:
            status["overall_state"] = (
                ExecutionState.FAILED.value
                if ExecutionState.FAILED.value in states
                else ExecutionState.INTERRUPTED.value
                if ExecutionState.INTERRUPTED.value in states
                else ExecutionState.COMPLETED_WITH_WARNINGS.value
                if (
                    ExecutionState.BLOCKED.value in states
                    or ExecutionState.BLOCKED_TOOL_MISSING.value in states
                    or ExecutionState.COMPLETED_WITH_WARNINGS.value in states
                )
                else ExecutionState.COMPLETED.value
            )
        self._save(status)
        return status
