from __future__ import annotations

import csv
import tempfile
import unittest
from dataclasses import replace
from pathlib import Path
from unittest import mock

from arkhe import application
from arkhe.analysis_service import create_multilocus_analysis
from arkhe.project import ProjectGeneConfig, ProjectStore
from arkhe.taxa import GeneTaxonFile, TaxonRecord, write_taxa_tsv
from arkhe.workflow_builder import FASTA_QC, INPUT_VALIDATION, TAXON_AUDIT, resolve_workflow


class _Adapter:
    def __init__(self) -> None:
        self.messages: list[str] = []

    def write(self, value: str) -> None:
        self.messages.append(str(value))


class AnalysisFirstTaxonAuditTests(unittest.TestCase):
    def setUp(self) -> None:
        self.temporary = tempfile.TemporaryDirectory()
        self.root = Path(self.temporary.name) / "project"
        self.store = ProjectStore(self.root)
        self.store.create(
            "analysis taxon audit",
            genes=(
                ProjectGeneConfig("COI", "input/COI.fasta", "protein-coding"),
                ProjectGeneConfig("ITS2", "input/ITS2.fasta", "rDNA"),
                ProjectGeneConfig("28S", "input/28S.fasta", "rDNA"),
            ),
        )
        input_dir = self.root / "input"
        input_dir.mkdir(parents=True, exist_ok=True)
        for marker in ("COI", "ITS2", "28S"):
            (input_dir / f"{marker}.fasta").write_text(
                ">Taxon_a\nACGTACGTACGT\n"
                ">Taxon_b\nACGTACGTACGA\n",
                encoding="utf-8",
            )
        self.store.update(
            focal_taxa=("Taxon_a",),
            biological_outgroups=("Taxon_b",),
            rooting_reference="Taxon_b",
        )
        self.previous_context = application.get_project_context()
        self.previous_workflow = application.ACTIVE_RESOLVED_WORKFLOW

    def tearDown(self) -> None:
        application.ACTIVE_RESOLVED_WORKFLOW = self.previous_workflow
        application.activate_project_context(self.previous_context)
        self.temporary.cleanup()

    def test_v2_execution_audits_only_snapshot_markers_without_project_writeback(
        self,
    ) -> None:
        def audit_only_fixture(*args, **kwargs):
            return replace(
                resolve_workflow(*args, **kwargs),
                steps=(INPUT_VALIDATION, FASTA_QC, TAXON_AUDIT),
                selected_nodes=(INPUT_VALIDATION, FASTA_QC, TAXON_AUDIT),
                auto_added_steps=(INPUT_VALIDATION, FASTA_QC, TAXON_AUDIT),
                dependency_edges=(
                    (INPUT_VALIDATION, FASTA_QC),
                    (FASTA_QC, TAXON_AUDIT),
                ),
                parallel_groups=(),
                finalizer_waits_for={},
            )

        # The fixture graph is persisted coherently before execution; changes
        # to the editable project below must not change its frozen input roles.
        with mock.patch("arkhe.analysis_service.resolve_workflow", side_effect=audit_only_fixture):
            created = create_multilocus_analysis(
                self.store,
                analysis_id="its2-only-analysis",
                analysis_goal="maximum_likelihood",
                markers=("ITS2",),
            )
        workflow = created.resolved_workflow

        # Project-level roles remain editable after an AnalysisInstance has
        # frozen its own roles. Execution must neither read them as authority
        # nor rewrite them from the snapshot.
        self.store.update(
            focal_taxa=("Taxon_b",),
            biological_outgroups=("Taxon_a",),
            rooting_reference="Taxon_a",
        )
        project_taxa_path = self.store.taxon_metadata_path()
        project_taxa_before = project_taxa_path.read_bytes()

        context = application.context_from_saved_run(
            self.store.load(),
            created.project_run,
        )
        application.activate_project_context(context)
        application.initialize_active_run_session()
        status = application.execute_resolved_workflow(
            self.store,
            created.project_run,
            workflow,
            _Adapter(),
            non_interactive=True,
        )
        application.finalize_manifest()

        self.assertEqual("COMPLETED", status["overall_state"])
        self.assertEqual(
            "COMPLETED",
            status["steps"][TAXON_AUDIT]["state"],
        )
        validation_path = (
            created.project_run.run_dir
            / "01_cleaned"
            / "taxon_metadata_validation_report.tsv"
        )
        with validation_path.open(encoding="utf-8", newline="") as handle:
            validation_rows = list(csv.DictReader(handle, delimiter="\t"))
        self.assertNotIn(
            "expected_gene_not_configured",
            {row["code"] for row in validation_rows},
        )

        matrix_path = (
            created.project_run.run_dir
            / "01_cleaned"
            / "taxon_gene_matrix.tsv"
        )
        with matrix_path.open(encoding="utf-8", newline="") as handle:
            fieldnames = tuple(csv.DictReader(handle, delimiter="\t").fieldnames or ())
        self.assertIn("ITS2", fieldnames)
        self.assertNotIn("COI", fieldnames)
        self.assertNotIn("28S", fieldnames)

        frozen_taxa = (
            created.project_run.run_dir / "inputs" / "taxa.snapshot.tsv"
        )
        self.assertTrue(frozen_taxa.is_file())
        self.assertEqual(project_taxa_before, project_taxa_path.read_bytes())
        project_after = self.store.load()
        self.assertEqual(("Taxon_b",), project_after.focal_taxa)
        self.assertEqual(("Taxon_a",), project_after.biological_outgroups)
        self.assertEqual(("Taxon_a",), project_after.rooting_reference_taxa)

    def test_project_level_v1_audit_retains_four_marker_and_cache_behavior(
        self,
    ) -> None:
        application.ACTIVE_RESOLVED_WORKFLOW = None
        write_taxa_tsv(
            self.store.taxon_metadata_path(),
            (
                TaxonRecord(
                    "Taxon_a",
                    "Taxon a",
                    "ingroup",
                    "yes",
                ),
                TaxonRecord(
                    "Taxon_b",
                    "Taxon b",
                    "outgroup",
                    "no",
                ),
            ),
        )
        self.store.update(
            focal_taxa=("Taxon_b",),
            biological_outgroups=("Taxon_a",),
            rooting_reference="Taxon_a",
        )

        _project, result, _paths, taxa_path = (
            application.perform_project_taxa_audit(
                self.store,
                self.root / "reports",
                [
                    GeneTaxonFile(
                        "ITS2",
                        self.root / "input" / "ITS2.fasta",
                    )
                ],
            )
        )

        missing_markers = {
            issue.gene_name
            for issue in result.issues
            if issue.code == "expected_gene_not_configured"
        }
        self.assertEqual({"COI", "16S", "18S", "28S"}, missing_markers)
        self.assertEqual(self.store.taxon_metadata_path(), taxa_path)
        project_after = self.store.load()
        self.assertEqual(("Taxon_a",), project_after.focal_taxa)
        self.assertEqual(("Taxon_b",), project_after.biological_outgroups)


if __name__ == "__main__":
    unittest.main()
