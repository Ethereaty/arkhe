"""Mutable project edits must not invalidate independent frozen analyses."""
from __future__ import annotations

import tempfile
import unittest
from dataclasses import replace
from pathlib import Path
from unittest import mock

from arkhe import application
from arkhe.analysis_service import create_coi_analysis, create_multilocus_analysis
from arkhe.artifact_registry import (
    ArtifactClass,
    ArtifactStatus,
    discover_project_artifacts,
    successful_artifact_parameters,
)
from arkhe.project import ProjectGeneConfig, ProjectStore
from arkhe.repository import SequenceRepository
from arkhe.taxa import TaxonRecord, write_taxa_tsv
from arkhe.workflow_builder import FASTA_QC, INPUT_VALIDATION, MARKER_QC, TAXON_AUDIT, resolve_workflow


class _Adapter:
    def write(self, text):
        pass


class NativeArtifactIsolationTests(unittest.TestCase):
    def setUp(self) -> None:
        self.temporary = tempfile.TemporaryDirectory()
        self.store = ProjectStore(Path(self.temporary.name) / "project")
        self.store.create("Frozen artifact isolation", genes=(
            ProjectGeneConfig("COI", "input/COI.fasta", "protein-coding"),
        ))
        self.raw = self.store.project_root / "input/COI.fasta"
        self.raw.write_text(
            ">Taxon_a\nGCTAAGTTTGCAGTAATTAACCGACATCTT\n"
            ">Taxon_b\nGCTAAGTTTGCAGTAATTAACCGACATCTA\n"
        )
        write_taxa_tsv(self.store.taxon_metadata_path(), (
            TaxonRecord("Taxon_a", "Taxon a", "ingroup", "yes"),
            TaxonRecord("Taxon_b", "Taxon b", "outgroup", "no"),
        ))
        self.created = create_coi_analysis(self.store, parameters={"coi": {"genetic_code": 9}}, analysis_id="frozen-case", modules={
            "coi_aware_alignment": False, "p_distance": False, "k2p": False,
            "asap": False, "coi_ml_tree": False, "bptp": False,
        })
        self.run = self.created.project_run.run_dir
        self.previous = application.get_project_context()
        application.activate_project_context(application.context_from_saved_run(
            self.store.load(), self.created.project_run,
        ))
        application.initialize_active_run_session()
        self.status = application.execute_resolved_workflow(
            self.store, self.created.project_run, self.created.resolved_workflow,
            _Adapter(), non_interactive=True,
        )
        self.assertEqual("COMPLETED", self.status["overall_state"])
        self.initial = discover_project_artifacts(self.store, self.created.analysis_id)

    def tearDown(self) -> None:
        application.finalize_manifest()
        application.activate_project_context(self.previous)
        self.temporary.cleanup()

    def native_primary(self, registry):
        return {
            item.artifact_id: (item.output_hash, item.status, item.source_artifact_ids, item.input_hashes)
            for item in registry.artifacts
            if item.run_id == self.created.analysis_id
            and item.artifact_class is ArtifactClass.PRIMARY
        }

    def assert_frozen_artifacts_unchanged(self):
        refreshed = discover_project_artifacts(self.store, self.created.analysis_id)
        self.assertEqual(self.native_primary(self.initial), self.native_primary(refreshed))
        invalid, _details = application._completed_run_invalid_steps(
            self.store, self.created.analysis_id, set(self.status["steps"]),
        )
        self.assertEqual((), invalid)

    def test_editing_project_raw_does_not_reopen_frozen_analysis(self):
        self.raw.write_bytes(self.raw.read_bytes().replace(b"GCTAAG", b"GCCAAG"))
        self.assert_frozen_artifacts_unchanged()

    def test_editing_project_taxa_does_not_reopen_frozen_analysis(self):
        write_taxa_tsv(self.store.taxon_metadata_path(), (
            TaxonRecord("Taxon_a", "Renamed taxon", "outgroup", "no"),
            TaxonRecord("Taxon_b", "Taxon b", "ingroup", "yes"),
            TaxonRecord("Taxon_c", "New project-only taxon", "ingroup", "no"),
        ))
        self.assert_frozen_artifacts_unchanged()

    def test_native_artifact_that_really_depends_on_project_raw_still_invalidates(self):
        raw_artifact = next(
            item for item in self.initial.artifacts
            if item.run_id == "project" and item.artifact_type == "raw_fasta"
        )
        output = self.run / "explicit-live-dependency.txt"
        output.write_text("Diagnostic fixture that explicitly reads mutable input\n")
        dependent = self.initial.register_file(
            output, "report", ArtifactClass.PRIMARY, "diagnostic",
            source_artifact_ids=(raw_artifact.artifact_id,),
            input_hashes={raw_artifact.artifact_id: raw_artifact.output_hash},
            parameters=successful_artifact_parameters(),
        )
        self.initial.save()
        self.raw.write_bytes(self.raw.read_bytes().replace(b"GCTAAG", b"GCCAAG"))
        refreshed = discover_project_artifacts(self.store, self.created.analysis_id)
        self.assertEqual(ArtifactStatus.STALE, refreshed.get(dependent.artifact_id).status)
        self.assertIn("upstream artifact", refreshed.get(dependent.artifact_id).stale_reason)

    def test_multilocus_qc_warning_keeps_matching_registered_outputs_valid(self):
        self.store.update(
            genes=(
                ProjectGeneConfig("COI", "input/COI.fasta", "protein-coding"),
                ProjectGeneConfig("16S", "input/16S.fasta", "rDNA"),
            ),
            focal_taxa=("Taxon_a",), biological_outgroups=("Taxon_b",),
            rooting_reference="Taxon_b",
        )
        (self.store.project_root / "input/16S.fasta").write_text(
            ">Taxon_a\nACGTACGT\n>Taxon_b\nACGTNCGT\n"
        )
        repository = SequenceRepository(self.store.project_root)
        _specimens, coi_records = repository.load_records()
        for record in coi_records:
            repository.add_sequence(
                marker="16S",
                sequence="ACGTNCGT" if record.taxon_id == "Taxon_b" else "ACGTACGT",
                specimen_id=record.specimen_id, taxon_id=record.taxon_id,
            )

        def qc_only_fixture(*args, **kwargs):
            steps = (INPUT_VALIDATION, FASTA_QC, TAXON_AUDIT, MARKER_QC)
            return replace(
                resolve_workflow(*args, **kwargs),
                steps=steps, selected_nodes=steps, auto_added_steps=steps,
                dependency_edges=tuple(zip(steps, steps[1:])),
                parallel_groups=(), finalizer_waits_for={},
            )

        with mock.patch("arkhe.analysis_service.resolve_workflow", side_effect=qc_only_fixture):
            created = create_multilocus_analysis(
                self.store, parameters={"coi": {"genetic_code": 9}}, analysis_id="multilocus-warning", analysis_goal="prepared_matrix",
            )
        application.finalize_manifest()
        application.activate_project_context(application.context_from_saved_run(
            self.store.load(), created.project_run,
        ))
        application.initialize_active_run_session()
        status = application.execute_resolved_workflow(
            self.store, created.project_run, created.resolved_workflow,
            _Adapter(), non_interactive=True,
        )
        self.assertEqual("COMPLETED_WITH_WARNINGS", status["steps"][MARKER_QC]["state"])
        registry = discover_project_artifacts(self.store, created.analysis_id)
        validated = [
            item for item in registry.artifacts
            if item.run_id == created.analysis_id and item.artifact_type == "validated_marker_fasta"
        ]
        self.assertEqual({"COI", "16S"}, {item.gene for item in validated})
        self.assertTrue(all(item.status is ArtifactStatus.VALID for item in validated))
        # WARN permits interpretation with caveats; it does not permit a later
        # content change to bypass the original successful manifest hash.
        rrna = next(item for item in validated if item.gene == "16S")
        path = registry.resolve_path(rrna)
        path.write_bytes(path.read_bytes().replace(b"ACGTNCGT", b"ACGTACGT"))
        changed = discover_project_artifacts(self.store, created.analysis_id)
        self.assertEqual(ArtifactStatus.STALE, changed.get(rrna.artifact_id).status)


if __name__ == "__main__":
    unittest.main()
