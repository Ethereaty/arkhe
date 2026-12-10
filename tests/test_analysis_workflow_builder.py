from __future__ import annotations

import tempfile
import unittest
from pathlib import Path

from arkhe.project import ProjectStore
from arkhe.workflow_builder import (
    ASAP,
    BARCODE_REPORT,
    BPTP,
    COI_AWARE_ALIGNMENT,
    COI_ML_TREE,
    K2P_DISTANCE,
    MARKER_QC,
    P_DISTANCE,
    WorkflowBuildError,
    resolve_workflow,
)
from arkhe.workflow_schema import (
    AnalysisTarget,
    WorkflowSchemaError,
    WorkflowSource,
)


class AnalysisWorkflowBuilderTests(unittest.TestCase):
    def setUp(self) -> None:
        self.temporary = tempfile.TemporaryDirectory()
        self.store = ProjectStore(Path(self.temporary.name) / "project")
        self.project = self.store.create("Analysis-first project", genes=())

    def tearDown(self) -> None:
        self.temporary.cleanup()

    def source(
        self,
        *,
        analysis_id: str = "coi-analysis",
        modules: dict[str, bool] | None = None,
        dataset_hash: str = "a" * 64,
    ) -> WorkflowSource:
        return WorkflowSource.create(
            self.project.project_id,
            AnalysisTarget.COI_BARCODE,
            genes=("COI",),
            presets={"mafft": "AUTO"},
            custom_parameters={
                "analysis_context": {
                    "analysis_id": analysis_id,
                    "analysis_type": "coi_barcode",
                    "analysis_goal": "barcode",
                    "dataset_id": "arkheds_test",
                    "dataset_hash": dataset_hash,
                },
                "coi": {"modules": modules or {}},
            },
            workflow_semantics_version=2,
        )

    def test_new_coi_target_cannot_use_legacy_semantics(self) -> None:
        with self.assertRaisesRegex(
            WorkflowSchemaError,
            "requires workflow semantics version 2",
        ):
            WorkflowSource.create(
                self.project.project_id,
                AnalysisTarget.COI_BARCODE,
                genes=("COI",),
            )

    def test_default_distance_and_asap_nodes_are_siblings(self) -> None:
        workflow = resolve_workflow(
            self.source(),
            self.store,
            "coi-analysis",
        )
        self.assertEqual(2, workflow.workflow_semantics_version)
        for child in (P_DISTANCE, K2P_DISTANCE, ASAP):
            self.assertIn(
                (COI_AWARE_ALIGNMENT, child),
                workflow.dependency_edges,
            )
        self.assertNotIn((K2P_DISTANCE, ASAP), workflow.dependency_edges)
        self.assertNotIn(BPTP, workflow.steps)
        self.assertEqual(
            tuple(step for step in workflow.steps if step != BARCODE_REPORT),
            workflow.finalizer_waits_for[BARCODE_REPORT],
        )

    def test_bptp_auto_adds_current_analysis_tree_only(self) -> None:
        workflow = resolve_workflow(
            self.source(
                modules={
                    "p_distance": False,
                    "k2p": False,
                    "asap": False,
                    "coi_ml_tree": False,
                    "bptp": True,
                }
            ),
            self.store,
            "coi-analysis",
        )
        self.assertIn(COI_ML_TREE, workflow.steps)
        self.assertIn(COI_ML_TREE, workflow.auto_added_steps)
        self.assertIn((COI_ML_TREE, BPTP), workflow.dependency_edges)
        self.assertNotIn((K2P_DISTANCE, BPTP), workflow.dependency_edges)

    def test_qc_only_does_not_force_alignment(self) -> None:
        workflow = resolve_workflow(
            self.source(
                modules={
                    "coi_aware_alignment": False,
                    "p_distance": False,
                    "k2p": False,
                    "asap": False,
                    "coi_ml_tree": False,
                    "bptp": False,
                }
            ),
            self.store,
            "coi-analysis",
        )
        self.assertEqual(
            ("input_validation", MARKER_QC, BARCODE_REPORT),
            workflow.steps,
        )

    def test_dataset_context_is_bound_to_analysis_directory(self) -> None:
        with self.assertRaisesRegex(
            WorkflowBuildError,
            "analysis_id must match",
        ):
            resolve_workflow(
                self.source(analysis_id="another-analysis"),
                self.store,
                "coi-analysis",
            )
        with self.assertRaisesRegex(WorkflowBuildError, "dataset_hash"):
            resolve_workflow(
                self.source(dataset_hash="not-a-hash"),
                self.store,
                "coi-analysis",
            )

    def test_coi_target_rejects_multimarker_dataset(self) -> None:
        source = WorkflowSource.create(
            self.project.project_id,
            AnalysisTarget.COI_BARCODE,
            genes=("COI", "16S"),
            presets={"mafft": "AUTO"},
            custom_parameters=self.source().custom_parameters,
            workflow_semantics_version=2,
        )
        with self.assertRaisesRegex(WorkflowBuildError, "only COI"):
            resolve_workflow(source, self.store, "coi-analysis")

    def test_abgd_is_a_reserved_interface_not_a_fake_node(self) -> None:
        with self.assertRaisesRegex(
            WorkflowBuildError,
            "reserved extension interface",
        ):
            resolve_workflow(
                self.source(modules={"abgd": True}),
                self.store,
                "coi-analysis",
            )


if __name__ == "__main__":
    unittest.main()
