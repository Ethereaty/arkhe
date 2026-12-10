from __future__ import annotations

import tempfile
import unittest
from pathlib import Path

from arkhe.accession_input import (
    AccessionCandidate,
    AccessionRequest,
    AccessionStatus,
    confirm_accession_candidates,
    write_accession_audit,
)
from arkhe.artifact_registry import ArtifactRegistry, ArtifactRegistryError
from arkhe.input_standardization import add_local_focal_sequences
from arkhe.prepared_data import export_prepared_dataset
from arkhe.project import ProjectError, ProjectStore
from arkhe.project_scope import ProjectScopeError
from arkhe.provenance_reports import generate_publication_reports
from arkhe.workflow_schema import (
    AnalysisTarget,
    ResolvedWorkflow,
    WorkflowSource,
    write_workflow_documents,
)


class ProjectWriteSymlinkSafetyTests(unittest.TestCase):
    def setUp(self) -> None:
        self.temporary = tempfile.TemporaryDirectory()
        self.base = Path(self.temporary.name)
        self.root = self.base / "project"
        self.store = ProjectStore(self.root)
        self.project = self.store.create("Safe project")
        self.site_packages = self.base / "site-packages"
        self.site_packages.mkdir()

    def tearDown(self) -> None:
        self.temporary.cleanup()

    def outside_directory(self, name: str) -> Path:
        path = self.site_packages / name
        path.mkdir()
        return path

    def replace_empty_directory_with_symlink(self, path: Path, target: Path) -> None:
        path.rmdir()
        path.symlink_to(target, target_is_directory=True)

    def workflow(self, run_id: str) -> tuple[WorkflowSource, ResolvedWorkflow]:
        source = WorkflowSource.create(
            self.project.project_id,
            AnalysisTarget.PREPARED_DATA,
            workflow_name="safe-workflow",
        )
        resolved = ResolvedWorkflow(
            source=source,
            run_id=run_id,
            steps=(),
            auto_added_steps=(),
            reusable_artifact_ids=(),
            parallel_groups=(),
            resolved_parameters={},
            warnings=(),
        )
        return source, resolved

    def test_project_creation_refuses_a_preexisting_input_symlink(self) -> None:
        root = self.base / "new-project"
        root.mkdir()
        outside = self.outside_directory("project-create-output")
        (root / "input").symlink_to(outside, target_is_directory=True)

        with self.assertRaises(ProjectError):
            ProjectStore(root).create("Escaping project")

        self.assertEqual([], list(outside.iterdir()))
        self.assertFalse((root / "project.json").exists())

    def test_run_creation_refuses_a_runs_symlink(self) -> None:
        outside = self.outside_directory("run-create-output")
        self.replace_empty_directory_with_symlink(self.root / "runs", outside)

        with self.assertRaises(ProjectError):
            self.store.create_run("escaping-run")

        self.assertEqual([], list(outside.iterdir()))
        self.assertIsNone(self.store.load().last_run_id)

    def test_accession_audit_refuses_input_accessions_symlink(self) -> None:
        outside = self.outside_directory("accession-output")
        self.replace_empty_directory_with_symlink(
            self.root / "input" / "accessions",
            outside,
        )

        with self.assertRaises(ProjectScopeError):
            write_accession_audit(self.root, "KC869850\n", ())

        self.assertEqual([], list(outside.iterdir()))

    def test_local_focal_import_refuses_input_raw_symlink(self) -> None:
        outside = self.outside_directory("raw-output")
        self.replace_empty_directory_with_symlink(
            self.root / "input" / "raw",
            outside,
        )

        with self.assertRaises(ProjectScopeError):
            add_local_focal_sequences(
                self.store,
                {"COI": ">Taxon_safe\nACGT\n"},
            )

        self.assertEqual([], list(outside.iterdir()))

    def test_confirmed_accession_refuses_input_raw_symlink(self) -> None:
        outside = self.outside_directory("confirmed-accession-output")
        self.replace_empty_directory_with_symlink(
            self.root / "input" / "raw",
            outside,
        )
        candidate = AccessionCandidate(
            request=AccessionRequest("KC869850"),
            accession_version="KC869850.1",
            organism="Safe species",
            gene="COI",
            sequence="ACGT",
            feature_coordinates="1..4",
            strand=1,
            record_type="nucleotide",
            taxonomy=(),
            definition="safe record",
            molecule_type="DNA",
            extraction_method="feature_extract",
            suggested_role="unassigned",
            warnings=(),
            status=AccessionStatus.CONFIRMED,
        )

        with self.assertRaises(ProjectScopeError):
            confirm_accession_candidates(
                self.store,
                (candidate,),
                (candidate.extraction_id,),
            )

        self.assertEqual([], list(outside.iterdir()))

    def test_workflow_documents_refuse_workflows_symlink(self) -> None:
        run = self.store.create_run("run-workflow")
        outside = self.outside_directory("workflow-output")
        (self.root / "workflows").symlink_to(outside, target_is_directory=True)
        source, resolved = self.workflow(run.run_id)

        with self.assertRaises(ProjectScopeError):
            write_workflow_documents(source, resolved, self.root, run.run_dir)

        self.assertEqual([], list(outside.iterdir()))
        self.assertFalse((run.run_dir / "workflow.original.yaml").exists())

    def test_publication_reports_refuse_reports_symlink(self) -> None:
        run = self.store.create_run("run-reports")
        outside = self.outside_directory("report-output")
        (run.run_dir / "reports").symlink_to(outside, target_is_directory=True)
        _source, resolved = self.workflow(run.run_id)

        with self.assertRaises(ProjectScopeError):
            generate_publication_reports(self.store, run.run_dir, resolved)

        self.assertEqual([], list(outside.iterdir()))

    def test_prepared_export_refuses_results_symlink(self) -> None:
        outside = self.outside_directory("prepared-output")
        self.replace_empty_directory_with_symlink(self.root / "results", outside)

        with self.assertRaises(ProjectScopeError):
            export_prepared_dataset(
                self.store,
                self.root / "results" / "dataset",
                {},
                source_run_id="run-source",
                dataset_label="safe",
            )

        self.assertEqual([], list(outside.iterdir()))

    def test_artifact_indexes_revalidate_destination_before_write(self) -> None:
        run = self.store.create_run("run-registry")
        registry = ArtifactRegistry(
            self.root,
            run.run_id,
            project_id=self.project.project_id,
        )
        outside = self.outside_directory("registry-output")
        indexes = self.root / "indexes"
        indexes.symlink_to(outside, target_is_directory=True)

        with self.assertRaises(ArtifactRegistryError):
            registry.write_indexes(
                tsv_path=indexes / "artifact_index.tsv",
                markdown_path=indexes / "artifact_index.md",
            )

        self.assertEqual([], list(outside.iterdir()))

    def test_artifact_registry_revalidates_destination_before_save(self) -> None:
        run = self.store.create_run("run-registry-save")
        destination = self.root / "registry-output"
        registry = ArtifactRegistry(
            self.root,
            run.run_id,
            registry_path=destination / "artifact_registry.json",
            project_id=self.project.project_id,
        )
        outside = self.outside_directory("registry-save-output")
        destination.symlink_to(outside, target_is_directory=True)

        with self.assertRaises(ArtifactRegistryError):
            registry.save()

        self.assertEqual([], list(outside.iterdir()))


if __name__ == "__main__":
    unittest.main()
