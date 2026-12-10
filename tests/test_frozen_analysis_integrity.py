from __future__ import annotations

import copy
import hashlib
import json
import tempfile
import unittest
from dataclasses import replace
from pathlib import Path

from arkhe.analysis_service import create_coi_analysis, create_multilocus_analysis
from arkhe.project import ProjectGeneConfig, ProjectStore
from arkhe.repository import RepositoryIntegrityError, SequenceRepository
from arkhe.workflow_schema import (
    AnalysisTarget,
    ResolvedWorkflow,
    WorkflowSchemaError,
    WorkflowSource,
    load_run_workflow,
    validate_run_workflow,
    write_workflow_documents,
)


class FrozenAnalysisIntegrityTests(unittest.TestCase):
    def setUp(self) -> None:
        self.temporary = tempfile.TemporaryDirectory()
        self.root = Path(self.temporary.name) / "project"
        self.store = ProjectStore(self.root)
        self.store.create("Frozen analysis", genes=(
            ProjectGeneConfig("COI", "input/COI.fasta", "protein-coding"),
            ProjectGeneConfig("16S", "input/16S.fasta", "rDNA"),
        ))
        for marker, sequence in (("COI", "ATGAAAATG"), ("16S", "ACGTACGT")):
            (self.root / "input" / f"{marker}.fasta").write_text(
                f">Taxon_a\n{sequence}\n>Taxon_b\n{sequence}\n", encoding="ascii"
            )

    def tearDown(self) -> None:
        self.temporary.cleanup()

    @staticmethod
    def rewrite(path: Path, document: dict) -> None:
        path.write_text(json.dumps(document), encoding="utf-8")

    @staticmethod
    def read(path: Path) -> dict:
        return json.loads(path.read_text(encoding="utf-8"))

    def state(self) -> dict:
        return {
            path.relative_to(self.root).as_posix(): (path.read_bytes(), path.stat().st_mtime_ns)
            for path in self.root.rglob("*") if path.is_file() and not path.is_symlink()
        }

    def create_coi(self):
        return create_coi_analysis(self.store, parameters={"coi": {"genetic_code": 9}}, analysis_id="coi-integrity", modules={
            "coi_aware_alignment": False, "p_distance": False, "k2p": False,
            "asap": False, "coi_ml_tree": False, "bptp": False,
        })

    def create_multilocus(self):
        return create_multilocus_analysis(
            self.store, parameters={"coi": {"genetic_code": 9}}, analysis_id="multi-integrity", analysis_goal="prepared_matrix"
        )

    def assert_load_rejected_without_writes(self, run: Path, message: str) -> None:
        before = self.state()
        with self.assertRaisesRegex(WorkflowSchemaError, message):
            load_run_workflow(run)
        self.assertEqual(before, self.state())

    def test_genetic_code_drift_is_rejected_even_if_both_resolved_copies_change(self) -> None:
        created = self.create_coi()
        run = created.project_run.run_dir
        document = self.read(run / "workflow.resolved.json")
        self.assertEqual(9, document["resolved_parameters"]["coi"]["genetic_code"])
        document["resolved_parameters"]["coi"]["genetic_code"] = 1
        for name in ("workflow.resolved.json", "resolved_workflow.json"):
            self.rewrite(run / name, document)
        self.assert_load_rejected_without_writes(run, "resolved_parameters")

    def test_valid_native_v2_reopens_without_writes_or_replanning(self) -> None:
        created = self.create_multilocus()
        before = self.state()
        workflow = load_run_workflow(created.project_run.run_dir)
        self.assertEqual(json.loads(json.dumps(created.resolved_workflow.to_dict())), workflow.to_dict())
        self.assertEqual(before, self.state())

    def test_historical_v2_uses_existing_binding_without_new_fields_or_rewrite(self) -> None:
        created = self.create_coi()
        run = created.project_run.run_dir
        config = self.read(run / "run_config.json")
        config["overrides"].pop("resolved_workflow")
        self.rewrite(run / "run_config.json", config)
        before = self.state()
        self.assertEqual(json.loads(json.dumps(created.resolved_workflow.to_dict())), load_run_workflow(run).to_dict())
        self.assertEqual(before, self.state())

    def test_new_run_graph_changes_cannot_be_hidden_by_editing_both_copies(self) -> None:
        created = self.create_coi()
        run = created.project_run.run_dir
        document = self.read(run / "workflow.resolved.json")
        document["dependency_edges"] = []  # Structurally valid, scientifically different.
        for name in ("workflow.resolved.json", "resolved_workflow.json"):
            self.rewrite(run / name, document)
        self.assert_load_rejected_without_writes(run, "resolved graph configuration")

    def test_source_graph_values_cannot_drift_from_frozen_configuration(self) -> None:
        created = self.create_coi()
        run = created.project_run.run_dir
        document = self.read(run / "workflow.original.yaml")
        document["custom_parameters"]["coi"]["modules"]["asap"] = True
        self.rewrite(run / "workflow.original.yaml", document)
        self.assert_load_rejected_without_writes(run, "source configuration")

    def test_api_workflow_objects_are_validated_against_disk(self) -> None:
        created = self.create_coi()
        parameters = copy.deepcopy(created.resolved_workflow.resolved_parameters)
        parameters["coi"]["genetic_code"] = 1
        changed = replace(created.resolved_workflow, resolved_parameters=parameters)
        before = self.state()
        with self.assertRaisesRegex(WorkflowSchemaError, "resolved snapshot"):
            validate_run_workflow(changed, created.project_run.run_dir)
        self.assertEqual(before, self.state())

    def test_native_v2_cannot_bypass_validation_by_relabelling_object_v1(self) -> None:
        created = self.create_multilocus()
        changed = replace(
            created.resolved_workflow,
            source=replace(created.workflow_source, workflow_semantics_version=1),
            workflow_semantics_version=1,
            selected_nodes=(), dependency_edges=(), finalizer_waits_for={},
        )
        before = self.state()
        with self.assertRaisesRegex(WorkflowSchemaError, "cannot execute with legacy v1"):
            validate_run_workflow(changed, created.project_run.run_dir)
        self.assertEqual(before, self.state())

    def test_v1_load_does_not_require_native_v2_metadata(self) -> None:
        source = WorkflowSource.create(self.store.load().project_id, AnalysisTarget.PREPARED_DATA)
        workflow = ResolvedWorkflow(source, "legacy-v1", (), (), (), (), {}, ())
        run = self.root / "runs" / workflow.run_id
        run.mkdir()
        write_workflow_documents(source, workflow, self.root, run)
        before = self.state()
        self.assertEqual(workflow.to_dict(), load_run_workflow(run).to_dict())
        self.assertEqual(before, self.state())

    def test_missing_marker_is_rejected_without_repairing_or_writing(self) -> None:
        created = self.create_multilocus()
        inputs = created.project_run.run_dir / "inputs"
        manifest = inputs / "materialization_manifest.json"
        document = self.read(manifest)
        document["marker_files"].pop("16S")
        self.rewrite(manifest, document)
        before = self.state()
        with self.assertRaisesRegex(RepositoryIntegrityError, "marker set"):
            SequenceRepository(self.root).materialize_snapshot(created.dataset_snapshot, inputs)
        self.assertEqual(before, self.state())

    def test_changed_fasta_and_updated_manifest_hash_still_fail_snapshot_validation(self) -> None:
        created = self.create_multilocus()
        inputs = created.project_run.run_dir / "inputs"
        fasta = inputs / "COI.fasta"
        fasta.write_text(fasta.read_text().replace("ATGAAAATG", "ATGAAGATG"), encoding="ascii")
        manifest = inputs / "materialization_manifest.json"
        document = self.read(manifest)
        document["marker_files"]["COI"]["sha256"] = hashlib.sha256(fasta.read_bytes()).hexdigest()
        self.rewrite(manifest, document)
        before = self.state()
        with self.assertRaisesRegex(RepositoryIntegrityError, "frozen repository sequences"):
            SequenceRepository(self.root).materialize_snapshot(created.dataset_snapshot, inputs)
        self.assertEqual(before, self.state())

    def test_manifest_sequence_ids_and_header_mapping_are_not_trusted(self) -> None:
        created = self.create_multilocus()
        inputs = created.project_run.run_dir / "inputs"
        manifest = inputs / "materialization_manifest.json"
        original = self.read(manifest)
        for field, value in (("sequence_ids", []), ("header_to_sequence_id", {}), ("header_mode", "sequence_id")):
            with self.subTest(field=field):
                document = copy.deepcopy(original)
                document["marker_files"]["COI"][field] = value
                self.rewrite(manifest, document)
                before = self.state()
                with self.assertRaisesRegex(RepositoryIntegrityError, field):
                    SequenceRepository(self.root).materialize_snapshot(created.dataset_snapshot, inputs)
                self.assertEqual(before, self.state())

    def test_manifest_cannot_retarget_marker_path_inside_or_outside_inputs(self) -> None:
        created = self.create_multilocus()
        inputs = created.project_run.run_dir / "inputs"
        manifest = inputs / "materialization_manifest.json"
        original = self.read(manifest)
        for relative in ("../COI.fasta", str(inputs / "COI.fasta"), "16S.fasta"):
            with self.subTest(path=relative):
                document = copy.deepcopy(original)
                document["marker_files"]["COI"]["path"] = relative
                self.rewrite(manifest, document)
                before = self.state()
                with self.assertRaisesRegex(RepositoryIntegrityError, "path"):
                    SequenceRepository(self.root).materialize_snapshot(created.dataset_snapshot, inputs)
                self.assertEqual(before, self.state())

    def test_project_internal_symlink_cannot_replace_materialized_marker(self) -> None:
        created = self.create_multilocus()
        inputs = created.project_run.run_dir / "inputs"
        fasta = inputs / "COI.fasta"
        other = created.project_run.run_dir / "same-content.fasta"
        other.write_bytes(fasta.read_bytes())
        fasta.unlink()
        fasta.symlink_to(other)
        before = self.state()
        with self.assertRaisesRegex(RepositoryIntegrityError, "symlink"):
            SequenceRepository(self.root).materialize_snapshot(created.dataset_snapshot, inputs)
        self.assertTrue(fasta.is_symlink())
        self.assertEqual(before, self.state())

    def test_materialized_inputs_reopen_exactly_without_writes(self) -> None:
        created = self.create_multilocus()
        inputs = created.project_run.run_dir / "inputs"
        before = self.state()
        materialized = SequenceRepository(self.root).materialize_snapshot(created.dataset_snapshot, inputs)
        self.assertEqual({"COI", "16S"}, set(materialized.marker_files))
        self.assertEqual(before, self.state())


if __name__ == "__main__":
    unittest.main()
