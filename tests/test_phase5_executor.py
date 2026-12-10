from __future__ import annotations

import json
import sys
import tempfile
import unittest
from pathlib import Path

from arkhe.parallel_runner import CommandTask, run_parallel_commands
from arkhe.project import ProjectStore
from arkhe.workflow_builder import (
    BI_ROOTING,
    COMPARISON,
    FASTA_QC,
    INPUT_VALIDATION,
    IQTREE,
    IQTREE_MODEL,
    ML_ROOTING,
    MRBAYES,
    MRBAYES_MODEL,
    MRBAYES_NEXUS,
    REPORT,
    SATURATION,
    TAXON_AUDIT,
    ProjectCapabilities,
    resolve_workflow,
)
from arkhe.workflow_executor import (
    ExecutionState,
    StepOutcome,
    WorkflowExecutor,
    available_pause_points,
)
from arkhe.workflow_schema import AnalysisTarget, ResolvedWorkflow, WorkflowSource


class ParallelRunnerTests(unittest.TestCase):
    def test_parallel_processes_keep_independent_outputs_logs_and_status(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            root = Path(temporary_directory)
            good_dir = root / "iqtree"
            bad_dir = root / "mrbayes"
            good = CommandTask(
                "iqtree",
                (sys.executable, "-c", "from pathlib import Path; Path('treefile').write_text('ok'); print('Analysis completed')"),
                good_dir,
                good_dir / "stdout.log",
                good_dir / "stderr.log",
                expected_outputs=(good_dir / "treefile",),
                completion_markers=("Analysis completed",),
            )
            bad = CommandTask(
                "mrbayes",
                (sys.executable, "-c", "from pathlib import Path; Path('partial').write_text('kept'); raise SystemExit(7)"),
                bad_dir,
                bad_dir / "stdout.log",
                bad_dir / "stderr.log",
                expected_outputs=(bad_dir / "partial",),
                completion_markers=("Analysis completed",),
            )
            results = run_parallel_commands((good, bad))
            self.assertTrue(results["iqtree"].succeeded)
            self.assertFalse(results["mrbayes"].succeeded)
            self.assertEqual(7, results["mrbayes"].returncode)
            self.assertTrue((good_dir / "treefile").is_file())
            self.assertTrue((bad_dir / "partial").is_file())
            self.assertNotEqual(results["iqtree"].stdout_path, results["mrbayes"].stdout_path)

    def test_completion_marker_may_come_from_tool_owned_log(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            root = Path(temporary_directory)
            task = CommandTask(
                "tool",
                (
                    sys.executable,
                    "-c",
                    "from pathlib import Path; Path('result.txt').write_text('x'); Path('tool.log').write_text('Normal termination')",
                ),
                root,
                root / "stdout.log",
                root / "stderr.log",
                expected_globs=("result.*",),
                completion_markers=("Normal termination",),
                completion_log_paths=(root / "tool.log",),
            )
            result = run_parallel_commands((task,))["tool"]
            self.assertTrue(result.succeeded, result.warnings)


class WorkflowExecutorTests(unittest.TestCase):
    def workflow(
        self,
        root: Path,
        target: AnalysisTarget,
        steps: tuple[str, ...],
        *,
        pauses: tuple[str, ...] = (),
        groups: tuple[tuple[str, ...], ...] = (),
        order: tuple[str, ...] = (),
    ) -> ResolvedWorkflow:
        source = WorkflowSource.create(
            "twproj_test",
            target,
            pause_points=pauses,
            execution_order=order,
            custom_steps=steps if target is AnalysisTarget.CUSTOM else (),
        )
        return ResolvedWorkflow(source, "run-a", steps, (), (), groups, {}, ())

    def test_dynamic_pause_options_match_analysis_shape(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            root = Path(temporary_directory)
            parallel = self.workflow(root, AnalysisTarget.BOTH_PARALLEL, (IQTREE, MRBAYES))
            sequential = self.workflow(
                root,
                AnalysisTarget.BOTH_SEQUENTIAL,
                (IQTREE, MRBAYES),
                order=("iqtree", "mrbayes"),
            )
            self.assertEqual(
                ("before_ml_bi", "after_ml_bi", "before_tree_processing"),
                available_pause_points(parallel),
            )
            self.assertIn("between_analyses", available_pause_points(sequential))

    def test_active_pause_persists_and_only_explicit_approval_resumes(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            run_dir = Path(temporary_directory)
            workflow = self.workflow(
                run_dir,
                AnalysisTarget.IQTREE_ONLY,
                (IQTREE,),
                pauses=("before_iqtree",),
            )
            calls: list[str] = []
            executor = WorkflowExecutor(
                workflow,
                run_dir,
                lambda step: calls.append(step) or StepOutcome.completed("done"),
            )
            first = executor.run()
            self.assertEqual(ExecutionState.WAITING_FOR_APPROVAL.value, first["overall_state"])
            self.assertEqual([], calls)
            self.assertEqual(first, executor.run())
            self.assertTrue(executor.approve_active_pause())
            final = executor.run()
            self.assertEqual(ExecutionState.COMPLETED.value, final["overall_state"])
            self.assertEqual([IQTREE], calls)

    def test_saturation_always_waits_without_running_downstream(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            run_dir = Path(temporary_directory)
            workflow = self.workflow(
                run_dir,
                AnalysisTarget.SATURATION,
                (SATURATION, REPORT),
            )
            calls: list[str] = []
            executor = WorkflowExecutor(
                workflow,
                run_dir,
                lambda step: calls.append(step) or StepOutcome.completed(),
            )
            waiting = executor.run()
            self.assertEqual(ExecutionState.WAITING_FOR_SATURATION_RESULT.value, waiting["overall_state"])
            self.assertEqual([], calls)
            self.assertTrue(executor.complete_saturation_wait())
            final = executor.run()
            self.assertEqual(ExecutionState.COMPLETED.value, final["overall_state"])
            self.assertEqual([REPORT], calls)

    def test_parallel_failure_does_not_kill_sibling_and_blocks_comparison(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            run_dir = Path(temporary_directory)
            workflow = self.workflow(
                run_dir,
                AnalysisTarget.BOTH_PARALLEL,
                (IQTREE, MRBAYES, ML_ROOTING, BI_ROOTING, COMPARISON, REPORT),
                groups=((IQTREE, MRBAYES),),
            )
            called: list[str] = []

            def step_handler(step: str) -> StepOutcome:
                called.append(step)
                return StepOutcome.completed(step)

            executor = WorkflowExecutor(
                workflow,
                run_dir,
                step_handler,
                lambda _group: {
                    IQTREE: StepOutcome.failed("ML failed"),
                    MRBAYES: StepOutcome.completed("BI completed"),
                },
            )
            status = executor.run()
            steps = status["steps"]
            self.assertEqual(ExecutionState.FAILED.value, steps[IQTREE]["state"])
            self.assertEqual(ExecutionState.COMPLETED.value, steps[MRBAYES]["state"])
            self.assertEqual(ExecutionState.BLOCKED.value, steps[ML_ROOTING]["state"])
            self.assertEqual(ExecutionState.COMPLETED.value, steps[BI_ROOTING]["state"])
            self.assertEqual(ExecutionState.BLOCKED.value, steps[COMPARISON]["state"])
            self.assertEqual(ExecutionState.COMPLETED.value, steps[REPORT]["state"])
            self.assertTrue((run_dir / "workflow_execution_status.json").is_file())

    def test_failed_step_is_not_automatically_retried(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            run_dir = Path(temporary_directory)
            workflow = self.workflow(run_dir, AnalysisTarget.CUSTOM, (IQTREE, REPORT))
            calls: list[str] = []

            def handler(step: str) -> StepOutcome:
                calls.append(step)
                return StepOutcome.failed("no") if step == IQTREE else StepOutcome.completed()

            executor = WorkflowExecutor(workflow, run_dir, handler)
            executor.run()
            executor.run()
            self.assertEqual(1, calls.count(IQTREE))

    def test_records_start_end_and_duration_for_each_executed_step(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            run_dir = Path(temporary_directory)
            workflow = self.workflow(
                run_dir,
                AnalysisTarget.CUSTOM,
                (INPUT_VALIDATION, FASTA_QC),
            )
            status = WorkflowExecutor(
                workflow,
                run_dir,
                lambda step: StepOutcome.completed(step),
            ).run()
            for step in workflow.steps:
                with self.subTest(step=step):
                    record = status["steps"][step]
                    self.assertIsNotNone(record["started_at"])
                    self.assertIsNotNone(record["ended_at"])
                    self.assertIsInstance(record["duration_seconds"], float)
                    self.assertGreaterEqual(record["duration_seconds"], 0.0)

    def test_completed_workflow_is_a_byte_for_byte_status_no_op(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            run_dir = Path(temporary_directory)
            workflow = self.workflow(
                run_dir,
                AnalysisTarget.CUSTOM,
                (INPUT_VALIDATION, FASTA_QC, REPORT),
            )
            calls: list[str] = []
            executor = WorkflowExecutor(
                workflow,
                run_dir,
                lambda step: calls.append(step) or StepOutcome.completed(step),
            )
            first = executor.run()
            status_path = run_dir / "workflow_execution_status.json"
            before = status_path.read_bytes()

            second = executor.run()

            self.assertEqual(first, second)
            self.assertEqual(before, status_path.read_bytes())
            self.assertEqual(
                [INPUT_VALIDATION, FASTA_QC, REPORT],
                calls,
            )

    def test_unhandled_exception_keeps_traceback_in_structured_error_log(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            run_dir = Path(temporary_directory)
            workflow = self.workflow(
                run_dir,
                AnalysisTarget.CUSTOM,
                (INPUT_VALIDATION,),
            )

            def fail(_step: str) -> StepOutcome:
                raise RuntimeError("traceback sentinel")

            status = WorkflowExecutor(workflow, run_dir, fail).run()
            error_path = (
                run_dir
                / "logs"
                / "errors"
                / "input_validation_ARKHE-EXEC-001.json"
            )
            record = json.loads(error_path.read_text(encoding="utf-8"))

            self.assertEqual(ExecutionState.FAILED.value, status["overall_state"])
            self.assertEqual("ARKHE-EXEC-001", record["error_code"])
            self.assertIn("traceback sentinel", record["traceback"])
            self.assertIn(str(error_path), status["steps"][INPUT_VALIDATION]["message"])

    def test_interruption_is_persisted_and_requires_explicit_retry(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            run_dir = Path(temporary_directory)
            workflow = self.workflow(
                run_dir,
                AnalysisTarget.CUSTOM,
                (INPUT_VALIDATION,),
            )
            calls = 0

            def interrupt(_step: str) -> StepOutcome:
                nonlocal calls
                calls += 1
                if calls == 1:
                    raise KeyboardInterrupt()
                return StepOutcome.completed("resumed")

            executor = WorkflowExecutor(workflow, run_dir, interrupt)
            interrupted = executor.run()
            self.assertEqual(
                ExecutionState.INTERRUPTED.value,
                interrupted["overall_state"],
            )
            self.assertEqual(1, calls)
            executor.run()
            self.assertEqual(1, calls)
            self.assertEqual(INPUT_VALIDATION, executor.retry_failed_step())
            completed = executor.run()
            self.assertEqual(ExecutionState.COMPLETED.value, completed["overall_state"])
            self.assertEqual(2, calls)

    def test_explicit_retry_resumes_failed_step_without_rerunning_predecessors(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            run_dir = Path(temporary_directory)
            workflow = self.workflow(
                run_dir,
                AnalysisTarget.CUSTOM,
                (INPUT_VALIDATION, FASTA_QC, TAXON_AUDIT),
            )
            calls: list[str] = []
            fasta_attempts = 0

            def handler(step: str) -> StepOutcome:
                nonlocal fasta_attempts
                calls.append(step)
                if step == FASTA_QC:
                    fasta_attempts += 1
                    if fasta_attempts == 1:
                        return StepOutcome.failed("temporary QC failure")
                return StepOutcome.completed(step)

            executor = WorkflowExecutor(workflow, run_dir, handler)
            failed = executor.run()
            self.assertEqual(ExecutionState.FAILED.value, failed["overall_state"])
            self.assertEqual(ExecutionState.BLOCKED.value, failed["steps"][TAXON_AUDIT]["state"])

            self.assertEqual(FASTA_QC, executor.retry_failed_step())
            completed = executor.run()

            self.assertEqual(ExecutionState.COMPLETED.value, completed["overall_state"])
            self.assertEqual(1, calls.count(INPUT_VALIDATION))
            self.assertEqual(2, calls.count(FASTA_QC))
            self.assertEqual(1, calls.count(TAXON_AUDIT))
            history = completed["steps"][FASTA_QC]["attempt_history"]
            self.assertEqual(ExecutionState.FAILED.value, history[0]["state"])
            self.assertEqual("temporary QC failure", history[0]["message"])

    def test_recovery_regenerates_report_without_rerunning_completed_predecessor(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            run_dir = Path(temporary_directory)
            workflow = self.workflow(
                run_dir,
                AnalysisTarget.CUSTOM,
                (INPUT_VALIDATION, FASTA_QC, REPORT),
            )
            calls: list[str] = []
            qc_attempts = 0

            def handler(step: str) -> StepOutcome:
                nonlocal qc_attempts
                calls.append(step)
                if step == FASTA_QC:
                    qc_attempts += 1
                    if qc_attempts == 1:
                        return StepOutcome.failed("temporary QC failure")
                return StepOutcome.completed(step)

            executor = WorkflowExecutor(workflow, run_dir, handler)
            first = executor.run()
            self.assertEqual(ExecutionState.FAILED.value, first["overall_state"])
            self.assertEqual(1, calls.count(REPORT))

            executor.retry_failed_step(FASTA_QC)
            completed = executor.run()

            self.assertEqual(ExecutionState.COMPLETED.value, completed["overall_state"])
            self.assertEqual(1, calls.count(INPUT_VALIDATION))
            self.assertEqual(2, calls.count(FASTA_QC))
            self.assertEqual(2, calls.count(REPORT))

    def test_parallel_retry_does_not_rerun_completed_sibling(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            run_dir = Path(temporary_directory)
            workflow = self.workflow(
                run_dir,
                AnalysisTarget.BOTH_PARALLEL,
                (IQTREE, MRBAYES),
                groups=((IQTREE, MRBAYES),),
            )
            groups: list[tuple[str, ...]] = []

            def parallel_handler(group: tuple[str, ...]) -> dict[str, StepOutcome]:
                groups.append(group)
                return {
                    step: (
                        StepOutcome.failed("temporary ML failure")
                        if step == IQTREE and len(groups) == 1
                        else StepOutcome.completed(step)
                    )
                    for step in group
                }

            executor = WorkflowExecutor(
                workflow,
                run_dir,
                lambda step: StepOutcome.completed(step),
                parallel_handler,
            )
            executor.run()
            executor.retry_failed_step(IQTREE)
            completed = executor.run()

            self.assertEqual(((IQTREE, MRBAYES), (IQTREE,)), tuple(groups))
            self.assertEqual(ExecutionState.COMPLETED.value, completed["steps"][MRBAYES]["state"])

    def test_changed_input_reopens_only_the_invalid_step_and_dependents(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            run_dir = Path(temporary_directory)
            workflow = self.workflow(
                run_dir,
                AnalysisTarget.CUSTOM,
                (
                    INPUT_VALIDATION,
                    FASTA_QC,
                    TAXON_AUDIT,
                    IQTREE,
                    REPORT,
                ),
            )
            calls: list[str] = []
            executor = WorkflowExecutor(
                workflow,
                run_dir,
                lambda step: calls.append(step) or StepOutcome.completed(step),
            )
            executor.run()
            calls.clear()

            reopened = executor.invalidate_steps(
                (FASTA_QC,),
                reason="Input hash changed",
                details=("gene=COI",),
            )
            completed = executor.run()

            self.assertEqual(
                (FASTA_QC, TAXON_AUDIT, REPORT),
                reopened,
            )
            self.assertEqual(
                [FASTA_QC, TAXON_AUDIT, REPORT],
                calls,
            )
            self.assertEqual(
                ExecutionState.COMPLETED.value,
                completed["steps"][INPUT_VALIDATION]["state"],
            )
            self.assertEqual(
                ExecutionState.COMPLETED.value,
                completed["steps"][IQTREE]["state"],
            )
            self.assertEqual(
                "Input hash changed",
                completed["invalidation_history"][0]["reason"],
            )


class SequentialWorkflowOrderTests(unittest.TestCase):
    def test_mrbayes_first_order_changes_actual_step_order(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            store = ProjectStore(Path(temporary_directory) / "project")
            project = store.create("Order")
            source = WorkflowSource.create(
                project.project_id,
                AnalysisTarget.BOTH_SEQUENTIAL,
                execution_order=("mrbayes", "iqtree"),
                presets={"mafft": "AUTO", "iqtree": "TEST", "mrbayes": "TEST"},
            )
            resolved = resolve_workflow(
                source,
                store,
                "run-a",
                ProjectCapabilities(True, ("matrix",), ("partition",), ()),
            )
            self.assertLess(resolved.steps.index(MRBAYES), resolved.steps.index(IQTREE))
            self.assertLess(resolved.steps.index(MRBAYES_NEXUS), resolved.steps.index(MRBAYES))
            self.assertLess(resolved.steps.index(MRBAYES_MODEL), resolved.steps.index(MRBAYES_NEXUS))
            self.assertLess(resolved.steps.index(IQTREE_MODEL), resolved.steps.index(IQTREE))


if __name__ == "__main__":
    unittest.main()
