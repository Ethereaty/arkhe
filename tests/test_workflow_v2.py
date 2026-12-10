from __future__ import annotations

import json
import tempfile
import unittest
from pathlib import Path

from arkhe.workflow_builder import (
    ASAP,
    BARCODE_REPORT,
    K2P_DISTANCE,
    MAFFT,
)
from arkhe.workflow_executor import (
    ExecutionState,
    LEGACY_V1_DEPENDENCIES,
    StepOutcome,
    WorkflowExecutor,
)
from arkhe.workflow_schema import (
    AnalysisTarget,
    ResolvedWorkflow,
    WorkflowSchemaError,
    WorkflowSource,
)


COI_ALIGNMENT = "coi_alignment"
COI_ML_TREE = "coi_ml_tree"
BPTP = "bptp"


class WorkflowV2ContractTests(unittest.TestCase):
    @staticmethod
    def source(semantics: int = 2) -> WorkflowSource:
        return WorkflowSource.create(
            "arkhe_project",
            AnalysisTarget.COI_EXPLORATION,
            genes=("COI",),
            workflow_semantics_version=semantics,
        )

    @classmethod
    def workflow(cls) -> ResolvedWorkflow:
        source = cls.source()
        steps = (
            COI_ALIGNMENT,
            K2P_DISTANCE,
            ASAP,
            COI_ML_TREE,
            BPTP,
            BARCODE_REPORT,
        )
        return ResolvedWorkflow(
            source=source,
            run_id="run-v2",
            steps=steps,
            auto_added_steps=(COI_ALIGNMENT, COI_ML_TREE),
            reusable_artifact_ids=(),
            parallel_groups=(),
            resolved_parameters={},
            warnings=(),
            workflow_semantics_version=2,
            selected_nodes=steps,
            dependency_edges=(
                (COI_ALIGNMENT, K2P_DISTANCE),
                (COI_ALIGNMENT, ASAP),
                (COI_ALIGNMENT, COI_ML_TREE),
                (COI_ML_TREE, BPTP),
            ),
            finalizer_waits_for={
                BARCODE_REPORT: (
                    COI_ALIGNMENT,
                    K2P_DISTANCE,
                    ASAP,
                    COI_ML_TREE,
                    BPTP,
                )
            },
        )

    def test_v2_round_trip_freezes_explicit_dag_and_finalizer(self) -> None:
        workflow = self.workflow()
        source_document = workflow.source.to_dict()
        resolved_document = workflow.to_dict()

        self.assertEqual(2, source_document["workflow_semantics_version"])
        self.assertEqual(2, resolved_document["workflow_semantics_version"])
        self.assertIn([COI_ALIGNMENT, ASAP], resolved_document["dependency_edges"])
        self.assertNotIn(
            [K2P_DISTANCE, ASAP],
            resolved_document["dependency_edges"],
        )

        source = WorkflowSource.from_dict(source_document)
        loaded = ResolvedWorkflow.from_dict(resolved_document, source)
        self.assertEqual(workflow.selected_nodes, loaded.selected_nodes)
        self.assertEqual(workflow.dependency_edges, loaded.dependency_edges)
        self.assertEqual(
            workflow.finalizer_waits_for,
            loaded.finalizer_waits_for,
        )

    def test_missing_semantics_fields_are_strictly_legacy_v1(self) -> None:
        source = self.source(1)
        workflow = ResolvedWorkflow(
            source,
            "run-v1",
            (MAFFT, K2P_DISTANCE, ASAP, BARCODE_REPORT),
            (),
            (),
            (),
            {},
            (),
        )
        source_document = source.to_dict()
        resolved_document = workflow.to_dict()
        self.assertNotIn("workflow_semantics_version", source_document)
        self.assertNotIn("workflow_semantics_version", resolved_document)
        self.assertNotIn("dependency_edges", resolved_document)

        loaded_source = WorkflowSource.from_dict(source_document)
        loaded = ResolvedWorkflow.from_dict(resolved_document, loaded_source)
        self.assertEqual(1, loaded.workflow_semantics_version)
        self.assertEqual((K2P_DISTANCE,), LEGACY_V1_DEPENDENCIES[ASAP])

    def test_v2_requires_selected_nodes_to_match_steps(self) -> None:
        source = self.source()
        with self.assertRaises(WorkflowSchemaError):
            ResolvedWorkflow(
                source,
                "run-v2",
                (COI_ALIGNMENT, ASAP),
                (),
                (),
                (),
                {},
                (),
                workflow_semantics_version=2,
                selected_nodes=(ASAP,),
                dependency_edges=((COI_ALIGNMENT, ASAP),),
            )

    def test_v2_rejects_unknown_or_non_topological_edges(self) -> None:
        source = self.source()
        common = {
            "source": source,
            "run_id": "run-v2",
            "steps": (COI_ALIGNMENT, ASAP),
            "auto_added_steps": (),
            "reusable_artifact_ids": (),
            "parallel_groups": (),
            "resolved_parameters": {},
            "warnings": (),
            "workflow_semantics_version": 2,
            "selected_nodes": (COI_ALIGNMENT, ASAP),
        }
        with self.assertRaises(WorkflowSchemaError):
            ResolvedWorkflow(
                **common,
                dependency_edges=(("unknown", ASAP),),
            )
        with self.assertRaises(WorkflowSchemaError):
            ResolvedWorkflow(
                **common,
                dependency_edges=((ASAP, COI_ALIGNMENT),),
            )

    def test_v2_finalizer_cannot_be_a_hard_dependency(self) -> None:
        source = self.source()
        with self.assertRaises(WorkflowSchemaError):
            ResolvedWorkflow(
                source=source,
                run_id="run-v2",
                steps=(COI_ALIGNMENT, BARCODE_REPORT),
                auto_added_steps=(),
                reusable_artifact_ids=(),
                parallel_groups=(),
                resolved_parameters={},
                warnings=(),
                workflow_semantics_version=2,
                selected_nodes=(COI_ALIGNMENT, BARCODE_REPORT),
                dependency_edges=((COI_ALIGNMENT, BARCODE_REPORT),),
                finalizer_waits_for={
                    BARCODE_REPORT: (COI_ALIGNMENT,)
                },
            )

    def test_resolved_semantics_must_match_source(self) -> None:
        source = self.source(2)
        with self.assertRaises(WorkflowSchemaError):
            ResolvedWorkflow(
                source,
                "run-v2",
                (),
                (),
                (),
                (),
                {},
                (),
                workflow_semantics_version=1,
            )


class WorkflowV2ExecutorTests(unittest.TestCase):
    def run_workflow(
        self,
        handler,
    ) -> tuple[dict[str, object], list[str], WorkflowExecutor]:
        calls: list[str] = []

        def recording_handler(step: str) -> StepOutcome:
            calls.append(step)
            return handler(step)

        self.temporary = tempfile.TemporaryDirectory()
        executor = WorkflowExecutor(
            WorkflowV2ContractTests.workflow(),
            Path(self.temporary.name),
            recording_handler,
        )
        return executor.run(), calls, executor

    def tearDown(self) -> None:
        temporary = getattr(self, "temporary", None)
        if temporary is not None:
            temporary.cleanup()

    def test_k2p_failure_does_not_block_asap_tree_or_bptp(self) -> None:
        status, calls, _executor = self.run_workflow(
            lambda step: (
                StepOutcome.failed("distance failed")
                if step == K2P_DISTANCE
                else StepOutcome.completed(step)
            )
        )

        self.assertEqual(ExecutionState.FAILED.value, status["overall_state"])
        self.assertEqual(
            ExecutionState.FAILED.value,
            status["steps"][K2P_DISTANCE]["state"],
        )
        for step in (ASAP, COI_ML_TREE, BPTP, BARCODE_REPORT):
            self.assertIn(step, calls)
            self.assertEqual(
                ExecutionState.COMPLETED.value,
                status["steps"][step]["state"],
            )

    def test_tree_failure_blocks_only_bptp_and_report_still_runs(self) -> None:
        status, calls, _executor = self.run_workflow(
            lambda step: (
                StepOutcome.failed("tree failed")
                if step == COI_ML_TREE
                else StepOutcome.completed(step)
            )
        )

        self.assertEqual(
            ExecutionState.COMPLETED.value,
            status["steps"][K2P_DISTANCE]["state"],
        )
        self.assertEqual(
            ExecutionState.COMPLETED.value,
            status["steps"][ASAP]["state"],
        )
        self.assertNotIn(BPTP, calls)
        self.assertEqual(
            ExecutionState.BLOCKED.value,
            status["steps"][BPTP]["state"],
        )
        self.assertEqual(
            "UPSTREAM_FAILED",
            status["steps"][BPTP]["reason_code"],
        )
        self.assertFalse(status["steps"][BPTP]["execution_attempted"])
        self.assertEqual(
            ExecutionState.COMPLETED.value,
            status["steps"][BARCODE_REPORT]["state"],
        )

    def test_tool_missing_is_terminal_reportable_and_explicitly_retryable(self) -> None:
        available = False
        calls: list[str] = []

        def handler(step: str) -> StepOutcome:
            calls.append(step)
            if step == ASAP and not available:
                return StepOutcome.tool_missing("ASAP executable missing")
            return StepOutcome.completed(step)

        with tempfile.TemporaryDirectory() as temporary:
            executor = WorkflowExecutor(
                WorkflowV2ContractTests.workflow(),
                Path(temporary),
                handler,
            )
            first = executor.run()
            self.assertEqual(
                ExecutionState.BLOCKED_TOOL_MISSING.value,
                first["steps"][ASAP]["state"],
            )
            self.assertEqual(
                "TOOL_MISSING",
                first["steps"][ASAP]["reason_code"],
            )
            self.assertFalse(first["steps"][ASAP]["execution_attempted"])
            self.assertEqual(
                ExecutionState.COMPLETED.value,
                first["steps"][BARCODE_REPORT]["state"],
            )
            before = (Path(temporary) / "workflow_execution_status.json").read_bytes()
            self.assertEqual(first, executor.run())
            self.assertEqual(
                before,
                (Path(temporary) / "workflow_execution_status.json").read_bytes(),
            )

            available = True
            self.assertEqual(ASAP, executor.retry_failed_step(ASAP))
            recovered = executor.run()
            self.assertEqual(
                ExecutionState.COMPLETED.value,
                recovered["steps"][ASAP]["state"],
            )
            self.assertEqual(2, calls.count(ASAP))
            self.assertEqual(2, calls.count(BARCODE_REPORT))
            self.assertEqual(1, calls.count(K2P_DISTANCE))

    def test_v2_invalidation_uses_explicit_descendants_and_finalizer(self) -> None:
        calls: list[str] = []
        with tempfile.TemporaryDirectory() as temporary:
            executor = WorkflowExecutor(
                WorkflowV2ContractTests.workflow(),
                Path(temporary),
                lambda step: calls.append(step) or StepOutcome.completed(step),
            )
            executor.run()
            calls.clear()

            reopened = executor.invalidate_steps(
                (K2P_DISTANCE,),
                reason="distance input changed",
            )
            status = executor.run()

            self.assertEqual(
                (K2P_DISTANCE, BARCODE_REPORT),
                reopened,
            )
            self.assertEqual([K2P_DISTANCE, BARCODE_REPORT], calls)
            self.assertEqual(
                ExecutionState.COMPLETED.value,
                status["steps"][ASAP]["state"],
            )
            self.assertEqual(
                ExecutionState.COMPLETED.value,
                status["steps"][COI_ML_TREE]["state"],
            )

    def test_v1_resume_keeps_k2p_to_asap_dependency(self) -> None:
        source = WorkflowSource.create(
            "arkhe_project",
            AnalysisTarget.COI_EXPLORATION,
            genes=("COI",),
        )
        workflow = ResolvedWorkflow(
            source,
            "run-v1",
            (MAFFT, K2P_DISTANCE, ASAP, BARCODE_REPORT),
            (),
            (),
            (),
            {},
            (),
        )
        calls: list[str] = []

        def handler(step: str) -> StepOutcome:
            calls.append(step)
            if step == K2P_DISTANCE:
                return StepOutcome.failed("legacy distance failure")
            return StepOutcome.completed(step)

        with tempfile.TemporaryDirectory() as temporary:
            executor = WorkflowExecutor(workflow, Path(temporary), handler)
            status = executor.run()

        self.assertEqual([MAFFT, K2P_DISTANCE], calls)
        self.assertEqual(
            ExecutionState.BLOCKED.value,
            status["steps"][ASAP]["state"],
        )
        self.assertEqual(
            ExecutionState.BLOCKED.value,
            status["steps"][BARCODE_REPORT]["state"],
        )

    def test_v2_status_identity_and_step_set_are_checked_on_resume(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            run_dir = Path(temporary)
            executor = WorkflowExecutor(
                WorkflowV2ContractTests.workflow(),
                run_dir,
                lambda step: StepOutcome.completed(step),
            )
            status = executor.run()
            status["steps"].pop(ASAP)
            (run_dir / "workflow_execution_status.json").write_text(
                json.dumps(status),
                encoding="utf-8",
            )
            with self.assertRaises(ValueError):
                executor.load_status()


if __name__ == "__main__":
    unittest.main()
