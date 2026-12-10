from __future__ import annotations

import csv
import json
import tempfile
import unittest
from dataclasses import replace
from pathlib import Path

from arkhe.artifact_registry import (
    ArtifactRegistry,
    ArtifactRegistryError,
    discover_project_artifacts,
    project_identifier,
    register_external_file,
    sha256_file,
)
from arkhe.artifacts import (
    ArtifactClass,
    ArtifactQuery,
    ArtifactStatus,
    TaxonScope,
)
from arkhe.cli_adapter import build_project_menu_summary
from arkhe.project import ProjectStore
from arkhe.workflow import WorkflowPlanner


GENES = ("COI", "16S", "18S", "28S")


class ArtifactRegistryTests(unittest.TestCase):
    def setUp(self) -> None:
        self.temporary = tempfile.TemporaryDirectory()
        self.root = Path(self.temporary.name) / "project"
        self.store = ProjectStore(self.root)
        self.project = self.store.create("FourGene")
        self.run = self.store.create_run("run-a")
        self.registry = ArtifactRegistry(
            self.root,
            self.run.run_id,
            project_id=project_identifier(self.project),
        )

    def tearDown(self) -> None:
        self.temporary.cleanup()

    def file(self, name: str, text: str = ">Taxon_a\nACGT\n") -> Path:
        path = self.run.run_dir / "test-artifacts" / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(text, encoding="utf-8")
        return path

    def add(
        self,
        artifact_type: str,
        name: str,
        *,
        gene: str = "",
        artifact_class: ArtifactClass = ArtifactClass.PRIMARY,
        scope: TaxonScope = TaxonScope.NOT_APPLICABLE,
        producer: str = "test",
        sources: tuple[str, ...] = (),
        run_id: str | None = None,
        parameters: dict[str, object] | None = None,
    ):
        return self.registry.register_file(
            self.file(name),
            artifact_type,
            artifact_class,
            producer,
            gene=gene,
            taxon_scope=scope,
            source_artifact_ids=sources,
            run_id=run_id,
            parameters=parameters,
        )

    # 16
    def test_mafft_selects_valid_clean_all_fasta_for_gene(self) -> None:
        expected = self.add("clean_fasta", "COI.clean.all.fasta", gene="COI", scope=TaxonScope.ALL)
        choice = self.registry.select(ArtifactQuery(("clean_fasta",), gene="COI", taxon_scope=TaxonScope.ALL))
        self.assertEqual(expected.artifact_id, choice.recommended.artifact_id)

    # 17
    def test_clipkit_selects_valid_aligned_fasta(self) -> None:
        expected = self.add("aligned_fasta", "COI.aligned.fasta", gene="COI", scope=TaxonScope.ALL)
        choice = self.registry.select(ArtifactQuery(("aligned_fasta",), gene="COI"))
        self.assertEqual(expected.artifact_id, choice.recommended.artifact_id)

    # 18
    def test_concatenation_finds_four_trimmed_alignments(self) -> None:
        for gene in GENES:
            self.add("trimmed_alignment", f"{gene}.trimmed.fasta", gene=gene, scope=TaxonScope.ALL)
        selected = [
            self.registry.select(ArtifactQuery(("trimmed_alignment",), gene=gene)).recommended
            for gene in GENES
        ]
        self.assertEqual(list(GENES), [item.gene for item in selected])

    # 19
    def test_iqtree_and_mrbayes_select_same_concatenated_matrix(self) -> None:
        matrix = self.add("concatenated_matrix", "combined.fasta")
        planner = WorkflowPlanner(self.project, self.run.config, self.registry)
        iq_inputs = planner._inputs_for_step("iqtree")[0]
        mb_inputs = planner._inputs_for_step("mrbayes")[0]
        self.assertIn(matrix.artifact_id, [item.artifact_id for item in iq_inputs])
        self.assertIn(matrix.artifact_id, [item.artifact_id for item in mb_inputs])

    # 20
    def test_stale_artifact_is_not_recommended(self) -> None:
        artifact = self.add("aligned_fasta", "stale.fasta", gene="COI")
        self.registry.mark_stale((artifact.artifact_id,), "test", cascade=False)
        choice = self.registry.select(ArtifactQuery(("aligned_fasta",), gene="COI"))
        self.assertIsNone(choice.recommended)

    def test_successful_rerun_after_stale_refreshes_identical_output(self) -> None:
        artifact = self.add(
            "methods_draft",
            "methods_summary.md",
            producer="final_report",
            parameters={"step_fingerprint": "old"},
        )
        self.registry.mark_stale(
            (artifact.artifact_id,),
            "final_report fingerprint changed",
            cascade=False,
        )
        stale = self.registry.get(artifact.artifact_id)
        self.registry._artifacts[artifact.artifact_id] = replace(
            stale,
            updated_at="2026-01-01T00:00:00+00:00",
        )

        refreshed = self.registry.register_file(
            self.registry.resolve_path(stale),
            "methods_draft",
            ArtifactClass.DERIVED,
            "final_report",
            parameters={
                "provenance_verified": True,
                "producer_succeeded_at": "2026-01-01T00:00:01+00:00",
            },
        )
        self.assertEqual(ArtifactStatus.VALID, refreshed.status)
        self.assertNotIn("step_fingerprint", refreshed.parameters)

    def test_old_success_record_cannot_clear_fingerprint_staleness(self) -> None:
        artifact = self.add(
            "methods_draft",
            "old_methods_summary.md",
            producer="final_report",
            parameters={"step_fingerprint": "old"},
        )
        self.registry.mark_stale(
            (artifact.artifact_id,),
            "final_report fingerprint changed",
            cascade=False,
        )
        stale = self.registry.get(artifact.artifact_id)
        refreshed = self.registry.register_file(
            self.registry.resolve_path(stale),
            "methods_draft",
            ArtifactClass.DERIVED,
            "final_report",
            parameters={
                "provenance_verified": True,
                "producer_succeeded_at": stale.updated_at,
            },
        )
        self.assertEqual(ArtifactStatus.STALE, refreshed.status)
        self.assertEqual("old", refreshed.parameters["step_fingerprint"])

    def test_successful_rerun_can_restore_a_registered_content_hash(self) -> None:
        artifact = self.add(
            "trimmed_alignment",
            "restored.fasta",
            gene="COI",
            producer="clipkit",
            parameters={"step_fingerprint": "old"},
        )
        stale = artifact.updated(
            status=ArtifactStatus.STALE,
            stale_reason="file content hash changed after registration",
            updated_at="2026-01-01T00:00:00+00:00",
        )
        self.registry._artifacts[artifact.artifact_id] = stale
        refreshed = self.registry.register_file(
            self.registry.resolve_path(stale),
            "trimmed_alignment",
            ArtifactClass.PRIMARY,
            "clipkit",
            gene="COI",
            parameters={
                "provenance_verified": True,
                "producer_succeeded_at": "2026-01-01T00:00:01+00:00",
            },
        )
        self.assertEqual(ArtifactStatus.VALID, refreshed.status)
        self.assertNotIn("step_fingerprint", refreshed.parameters)

    # 21
    def test_missing_artifact_is_not_recommended(self) -> None:
        artifact = self.add("aligned_fasta", "missing.fasta", gene="COI")
        self.registry.resolve_path(artifact).unlink()
        self.registry.refresh_file_statuses()
        self.assertIsNone(self.registry.select(ArtifactQuery(("aligned_fasta",), gene="COI")).recommended)

    # 22
    def test_multiple_candidates_are_ranked_deterministically(self) -> None:
        old = self.add("aligned_fasta", "old.fasta", gene="COI", run_id="old-run")
        current = self.add("aligned_fasta", "current.fasta", gene="COI")
        choice = self.registry.select(ArtifactQuery(("aligned_fasta",), gene="COI"))
        self.assertEqual(current.artifact_id, choice.recommended.artifact_id)
        self.assertEqual((current.artifact_id, old.artifact_id), tuple(item.artifact_id for item in choice.candidates))

    # 23
    def test_external_file_can_be_registered(self) -> None:
        artifact = register_external_file(
            self.registry,
            self.file("external.fasta"),
            "aligned_fasta",
            ArtifactClass.PRIMARY,
            gene="COI",
            taxon_scope=TaxonScope.ALL,
            description="curated alignment",
        )
        self.assertEqual("external", artifact.source)
        self.assertEqual("external_import", artifact.producer_step)
        self.assertTrue(artifact.original_path)

    # 24
    def test_invalid_external_file_is_not_valid(self) -> None:
        artifact = register_external_file(
            self.registry,
            self.file("bad.fasta", ">bad taxon\nACGTX\n>bad taxon\nACG\n"),
            "aligned_fasta",
            ArtifactClass.PRIMARY,
            gene="COI",
        )
        self.assertEqual(ArtifactStatus.FAILED, artifact.status)
        self.assertFalse(artifact.validation["passed"])

    # 25
    def test_source_lineage_is_topologically_ordered(self) -> None:
        raw = self.add("raw_fasta", "raw.fasta", gene="COI")
        clean = self.add("clean_fasta", "clean.fasta", gene="COI", sources=(raw.artifact_id,))
        aligned = self.add("aligned_fasta", "aligned.fasta", gene="COI", sources=(clean.artifact_id,))
        self.assertEqual(
            (raw.artifact_id, clean.artifact_id, aligned.artifact_id),
            tuple(item.artifact_id for item in self.registry.lineage(aligned.artifact_id)),
        )

    # 26
    def test_primary_derived_and_audit_counts_are_separate(self) -> None:
        self.add("clean_fasta", "primary.fasta", artifact_class=ArtifactClass.PRIMARY)
        self.add("ingroup_taxon_list", "derived.txt", artifact_class=ArtifactClass.DERIVED)
        self.add("log", "audit.log", artifact_class=ArtifactClass.AUDIT)
        self.assertEqual((1, 1, 1), (self.registry.counts.primary, self.registry.counts.derived, self.registry.counts.audit))

    # 27
    def test_deleted_file_becomes_missing(self) -> None:
        artifact = self.add("iqtree_tree", "tree.treefile")
        self.registry.resolve_path(artifact).unlink()
        self.registry.refresh_file_statuses()
        self.assertEqual(ArtifactStatus.MISSING, self.registry.get(artifact.artifact_id).status)

    # 28
    def test_display_name_change_does_not_stale_tree_inference(self) -> None:
        tree = self.add("iqtree_tree", "iq.treefile")
        display = self.add("display_name_tree", "labels.treefile", artifact_class=ArtifactClass.DERIVED)
        self.registry.invalidate_for_change("display_name")
        self.assertEqual(ArtifactStatus.VALID, self.registry.get(tree.artifact_id).status)
        self.assertEqual(ArtifactStatus.STALE, self.registry.get(display.artifact_id).status)

    # 29
    def test_focal_change_does_not_stale_tree_inference(self) -> None:
        tree = self.add("mrbayes_tree", "bi.treefile")
        focal = self.add("focal_taxon_list", "focal.txt", artifact_class=ArtifactClass.DERIVED)
        self.registry.invalidate_for_change("focal")
        self.assertEqual(ArtifactStatus.VALID, self.registry.get(tree.artifact_id).status)
        self.assertEqual(ArtifactStatus.STALE, self.registry.get(focal.artifact_id).status)

    # 30
    def test_role_change_only_stales_role_views_rooting_and_reports(self) -> None:
        all_fasta = self.add("clean_fasta", "all.fasta", gene="COI", scope=TaxonScope.ALL)
        ingroup = self.add("clean_fasta", "ingroup.fasta", gene="COI", scope=TaxonScope.INGROUP, artifact_class=ArtifactClass.DERIVED)
        alignment = self.add("aligned_fasta", "aligned-role.fasta", gene="COI")
        rooted = self.add("rooted_tree", "rooted.treefile")
        self.registry.invalidate_for_change("role")
        self.assertEqual(ArtifactStatus.VALID, self.registry.get(all_fasta.artifact_id).status)
        self.assertEqual(ArtifactStatus.VALID, self.registry.get(alignment.artifact_id).status)
        self.assertEqual(ArtifactStatus.STALE, self.registry.get(ingroup.artifact_id).status)
        self.assertEqual(ArtifactStatus.STALE, self.registry.get(rooted.artifact_id).status)

    # 31
    def test_sequence_change_stales_gene_and_downstream(self) -> None:
        aligned = self.add("aligned_fasta", "COI-aligned.fasta", gene="COI")
        other = self.add("aligned_fasta", "16S-aligned.fasta", gene="16S")
        matrix = self.add("concatenated_matrix", "matrix.fasta")
        self.registry.invalidate_for_change("sequence", gene="COI")
        self.assertEqual(ArtifactStatus.STALE, self.registry.get(aligned.artifact_id).status)
        self.assertEqual(ArtifactStatus.VALID, self.registry.get(other.artifact_id).status)
        self.assertEqual(ArtifactStatus.STALE, self.registry.get(matrix.artifact_id).status)

    # 32
    def test_iqtree_parameter_change_does_not_stale_mrbayes(self) -> None:
        iq = self.add("iqtree_tree", "iq-param.treefile")
        mb = self.add("mrbayes_tree", "mb-param.treefile")
        self.registry.invalidate_for_change("iqtree_parameters")
        self.assertEqual(ArtifactStatus.STALE, self.registry.get(iq.artifact_id).status)
        self.assertEqual(ArtifactStatus.VALID, self.registry.get(mb.artifact_id).status)

    # 33
    def test_mrbayes_parameter_change_does_not_stale_iqtree(self) -> None:
        iq = self.add("iqtree_tree", "iq-keep.treefile")
        mb = self.add("mrbayes_tree", "mb-stale.treefile")
        self.registry.invalidate_for_change("mrbayes_parameters")
        self.assertEqual(ArtifactStatus.VALID, self.registry.get(iq.artifact_id).status)
        self.assertEqual(ArtifactStatus.STALE, self.registry.get(mb.artifact_id).status)

    # 34
    def test_ingroup_and_outgroup_fastas_are_derived(self) -> None:
        for scope in (TaxonScope.INGROUP, TaxonScope.OUTGROUP):
            artifact = self.add("clean_fasta", f"{scope.value}.fasta", scope=scope, artifact_class=ArtifactClass.DERIVED)
            self.assertEqual(ArtifactClass.DERIVED, artifact.artifact_class)

    # 35
    def test_clean_all_fasta_is_primary(self) -> None:
        artifact = self.add("clean_fasta", "clean-all.fasta", scope=TaxonScope.ALL)
        self.assertEqual(ArtifactClass.PRIMARY, artifact.artifact_class)

    # 36
    def test_audit_log_is_not_a_primary_dashboard_result(self) -> None:
        self.add("clean_fasta", "dash-primary.fasta")
        self.add("log", "runner.log", artifact_class=ArtifactClass.AUDIT)
        self.registry.save()
        summary = build_project_menu_summary(self.store, self.run.run_id)
        self.assertIn("runs/run-a/test-artifacts/dash-primary.fasta", summary.primary_artifacts)
        self.assertNotIn("runs/run-a/test-artifacts/runner.log", summary.primary_artifacts)

    # 37
    def test_artifact_index_tsv_has_schema_and_required_columns(self) -> None:
        artifact = self.add("clean_fasta", "index.fasta", gene="COI", scope=TaxonScope.ALL)
        tsv, _ = self.registry.write_indexes()
        with tsv.open(encoding="utf-8") as handle:
            rows = list(csv.DictReader(handle, delimiter="\t"))
        self.assertEqual("1", rows[0]["schema_version"])
        self.assertEqual(artifact.artifact_id, rows[0]["artifact_id"])
        self.assertIn("source_artifact_ids", rows[0])

    # 38
    def test_workflow_planner_uses_registry_for_recommended_inputs(self) -> None:
        expected = []
        for gene in GENES:
            expected.append(self.add("clean_fasta", f"{gene}.clean.fasta", gene=gene, scope=TaxonScope.ALL).artifact_id)
        selected = WorkflowPlanner(self.project, self.run.config, self.registry)._inputs_for_step("mafft")[0]
        self.assertEqual(expected, [item.artifact_id for item in selected])

    # 39
    def test_old_artifact_is_not_overwritten_in_new_run(self) -> None:
        old = self.add("aligned_fasta", "old-run.fasta", gene="COI", run_id="old-run")
        before = old.to_dict()
        current = self.add("aligned_fasta", "new-run.fasta", gene="COI")
        self.assertEqual(before, self.registry.get(old.artifact_id).to_dict())
        self.assertNotEqual(old.artifact_id, current.artifact_id)

    # 40
    def test_artifacts_from_different_projects_cannot_be_merged(self) -> None:
        other = ArtifactRegistry(self.root, "run-a", project_id="another-project")
        with self.assertRaises(ArtifactRegistryError):
            self.registry.merge_registry(other)

    def test_mutable_audit_file_supersedes_same_run_registry_record(self) -> None:
        path = self.file("mutable.log", "first\n")
        first = self.registry.register_file(
            path, "log", ArtifactClass.AUDIT, "runtime"
        )
        path.write_text("second\n", encoding="utf-8")
        second = self.registry.register_file(
            path, "log", ArtifactClass.AUDIT, "runtime"
        )
        logs = [item for item in self.registry.artifacts if item.artifact_type == "log"]
        self.assertEqual(1, len(logs))
        self.assertNotEqual(first.artifact_id, second.artifact_id)
        self.assertEqual(second.artifact_id, logs[0].artifact_id)

    def test_transitive_registry_copy_cannot_override_owner_status(self) -> None:
        owner = ArtifactRegistry(self.root, "owner-run", project_id=self.registry.project_id)
        path = self.file("owner.fasta")
        artifact = owner.register_file(
            path,
            "aligned_fasta",
            ArtifactClass.PRIMARY,
            "mafft",
            gene="COI",
            run_id="owner-run",
        )
        wrapper = ArtifactRegistry(self.root, "wrapper-run", project_id=self.registry.project_id)
        wrapper.merge_registry(owner)
        wrapper.mark_stale((artifact.artifact_id,), "wrapper-only decision", cascade=False)

        current = ArtifactRegistry(self.root, "current-run", project_id=self.registry.project_id)
        current.merge_registry(wrapper)
        current.merge_registry(owner)
        self.assertEqual(ArtifactStatus.VALID, current.get(artifact.artifact_id).status)

    def test_generated_mrbayes_nexus_stays_valid_when_execution_fails(self) -> None:
        nexus = self.run.run_dir / "08_mrbayes" / "validation_checked.nex"
        nexus.parent.mkdir(parents=True)
        nexus.write_text("#NEXUS\nBEGIN MRBAYES; END;\n", encoding="utf-8")
        status = {
            "execution": {
                "steps": {
                    "Generate MrBayes NEXUS file": {"state": "succeeded"},
                    "Run MrBayes": {"state": "failed"},
                }
            }
        }
        (self.run.run_dir / "status.json").write_text(
            json.dumps(status), encoding="utf-8"
        )
        manifest = {
            "output_files": {
                str(nexus.resolve()): {
                    "path": str(nexus.resolve()),
                    "sha256": sha256_file(nexus),
                }
            }
        }
        (self.run.run_dir / "manifest.json").write_text(
            json.dumps(manifest), encoding="utf-8"
        )
        discovered = discover_project_artifacts(self.store, self.run.run_id, False)
        artifacts = [
            item
            for item in discovered.artifacts
            if item.artifact_type == "mrbayes_checked_nexus"
        ]
        self.assertEqual(1, len(artifacts))
        self.assertEqual(ArtifactStatus.VALID, artifacts[0].status)
        self.assertEqual("mrbayes_nexus", artifacts[0].producer_step)

    def test_codon_and_rooted_outputs_have_precise_real_step_ownership(self) -> None:
        trimmed = self.run.run_dir / "03_clipkit" / "COI_trimmed.fasta"
        trimmed.parent.mkdir(parents=True)
        trimmed.write_text(">Taxon_a\nATGGCTGCT\n", encoding="utf-8")
        codon = self.run.run_dir / "05_codon_processing" / "COI_COI12.fasta"
        codon.parent.mkdir(parents=True)
        codon.write_text(">Taxon_a\nATGCTG\n", encoding="utf-8")
        final = self.run.run_dir / "09_final_tree"
        final.mkdir()
        iqtree = self.run.run_dir / "07_iqtree" / "validation.treefile"
        iqtree.parent.mkdir()
        iqtree.write_text("(Taxon_a:1,Taxon_b:1);\n", encoding="utf-8")
        mrbayes = self.run.run_dir / "08_mrbayes" / "validation.con.tre"
        mrbayes.parent.mkdir()
        mrbayes.write_text("(Taxon_a:1,Taxon_b:1);\n", encoding="utf-8")
        ml_rooted = final / "ML_independent_rooted.treefile"
        bi_rooted = final / "BI_independent_rooted.treefile"
        shared = final / "ML_BI_shared_clades.treefile"
        shared_rooted = final / "ML_BI_shared_clades_rooted.treefile"
        for path in (ml_rooted, bi_rooted, shared, shared_rooted):
            path.write_text("(Taxon_a:1,Taxon_b:1);\n", encoding="utf-8")
        status = {
            "execution": {
                "steps": {
                    "ClipKIT trimming": {"state": "succeeded"},
                    "COI third codon position removal": {"state": "succeeded"},
                    "Run IQ-TREE": {"state": "succeeded"},
                    "Run MrBayes": {"state": "succeeded"},
                    "Merge ML/BI support values": {"state": "succeeded"},
                }
            }
        }
        (self.run.run_dir / "status.json").write_text(
            json.dumps(status), encoding="utf-8"
        )
        outputs = {}
        for path in (
            trimmed, codon, iqtree, mrbayes, ml_rooted, bi_rooted, shared, shared_rooted
        ):
            outputs[str(path.resolve())] = {
                "path": str(path.resolve()),
                "sha256": sha256_file(path),
            }
        (self.run.run_dir / "manifest.json").write_text(
            json.dumps({"output_files": outputs}), encoding="utf-8"
        )

        discovered = discover_project_artifacts(self.store, self.run.run_id, False)
        codon_artifact = next(
            item for item in discovered.artifacts if item.artifact_type == "coi12_alignment"
        )
        self.assertEqual(ArtifactStatus.VALID, codon_artifact.status)
        self.assertEqual("codon_optional", codon_artifact.producer_step)
        self.assertEqual(1, len(codon_artifact.source_artifact_ids))
        rooted = [item for item in discovered.artifacts if item.artifact_type == "rooted_tree"]
        self.assertEqual(3, len(rooted))
        by_name = {Path(item.path).name: item for item in rooted}
        self.assertEqual("ml_rooting", by_name[ml_rooted.name].producer_step)
        self.assertEqual("iqtree", by_name[ml_rooted.name].parameters["tree_source"])
        self.assertEqual(1, len(by_name[ml_rooted.name].source_artifact_ids))
        self.assertEqual("bi_rooting", by_name[bi_rooted.name].producer_step)
        self.assertEqual("mrbayes", by_name[bi_rooted.name].parameters["tree_source"])
        self.assertEqual(1, len(by_name[bi_rooted.name].source_artifact_ids))
        shared_artifacts = [
            item for item in discovered.artifacts if item.artifact_type == "shared_clades_tree"
        ]
        self.assertEqual([shared.name], [Path(item.path).name for item in shared_artifacts])

    def test_output_from_failed_producer_is_failed_not_stale(self) -> None:
        log = self.run.run_dir / "07_iqtree" / "failed.log"
        log.parent.mkdir(parents=True)
        log.write_text("controlled nonzero exit\n", encoding="utf-8")
        status = {
            "execution": {
                "steps": {
                    "Run IQ-TREE": {"state": "failed"},
                }
            }
        }
        (self.run.run_dir / "status.json").write_text(
            json.dumps(status), encoding="utf-8"
        )
        manifest = {
            "output_files": {
                str(log.resolve()): {
                    "path": str(log.resolve()),
                    "sha256": sha256_file(log),
                }
            }
        }
        (self.run.run_dir / "manifest.json").write_text(
            json.dumps(manifest), encoding="utf-8"
        )

        discovered = discover_project_artifacts(self.store, self.run.run_id, False)
        artifacts = [
            item for item in discovered.artifacts if item.artifact_type == "iqtree_log"
        ]
        self.assertEqual(1, len(artifacts))
        self.assertEqual(ArtifactStatus.FAILED, artifacts[0].status)
        self.assertEqual("producer step failed", artifacts[0].stale_reason)

    def test_canonical_workflow_success_and_manifest_hash_validate_parallel_output(self) -> None:
        tree = self.run.run_dir / "07_iqtree" / "parallel.treefile"
        tree.parent.mkdir(parents=True)
        tree.write_text("(Taxon_a:1,Taxon_b:1);\n", encoding="utf-8")
        (self.run.run_dir / "workflow_execution_status.json").write_text(
            json.dumps(
                {
                    "steps": {
                        "iqtree": {
                            "state": "COMPLETED",
                            "updated_at": "2026-07-26T16:00:00+08:00",
                        }
                    }
                }
            ),
            encoding="utf-8",
        )
        (self.run.run_dir / "manifest.json").write_text(
            json.dumps(
                {
                    "output_files": {
                        str(tree.resolve()): {
                            "path": str(tree.resolve()),
                            "sha256": sha256_file(tree),
                        }
                    }
                }
            ),
            encoding="utf-8",
        )

        discovered = discover_project_artifacts(
            self.store,
            self.run.run_id,
            False,
        )
        artifact = next(
            item
            for item in discovered.artifacts
            if item.artifact_type == "iqtree_tree"
        )

        self.assertEqual(ArtifactStatus.VALID, artifact.status)
        self.assertTrue(artifact.parameters["provenance_verified"])

    def test_manifest_hash_remains_verifiable_after_project_is_moved(self) -> None:
        tree = self.run.run_dir / "07_iqtree" / "portable.treefile"
        tree.parent.mkdir(parents=True)
        tree.write_text("(Taxon_a:1,Taxon_b:1);\n", encoding="utf-8")
        (self.run.run_dir / "workflow_execution_status.json").write_text(
            json.dumps(
                {
                    "steps": {
                        "iqtree": {
                            "state": "COMPLETED",
                            "updated_at": "2026-07-26T16:00:00+08:00",
                        }
                    }
                }
            ),
            encoding="utf-8",
        )
        old_path = (
            Path("/previous/location/project")
            / "runs"
            / self.run.run_id
            / tree.relative_to(self.run.run_dir)
        )
        (self.run.run_dir / "manifest.json").write_text(
            json.dumps(
                {
                    "output_files": {
                        str(old_path): {
                            "path": str(old_path),
                            "sha256": sha256_file(tree),
                        }
                    }
                }
            ),
            encoding="utf-8",
        )

        discovered = discover_project_artifacts(
            self.store,
            self.run.run_id,
            False,
        )
        artifact = next(
            item
            for item in discovered.artifacts
            if item.artifact_type == "iqtree_tree"
        )

        self.assertEqual(ArtifactStatus.VALID, artifact.status)
        self.assertTrue(artifact.parameters["provenance_verified"])

    def test_changed_raw_relinks_stable_downstream_lineage_after_rerun(self) -> None:
        raw = self.root / "input" / "COI.fasta"
        raw.parent.mkdir(parents=True, exist_ok=True)
        raw.write_text(">Taxon_a\nATGGCT\n", encoding="utf-8")
        clean = self.run.run_dir / "01_cleaned" / "COI_clean.fasta"
        clean.parent.mkdir(parents=True)
        clean.write_text(">Taxon_a\nATGGCT\n", encoding="utf-8")
        codon = self.run.run_dir / "02_mafft" / "COI_codon_aligned.fasta"
        codon.parent.mkdir(parents=True)
        codon.write_text(">Taxon_a\nATGGCT\n", encoding="utf-8")

        def record_success(timestamp: str) -> None:
            (self.run.run_dir / "workflow_execution_status.json").write_text(
                json.dumps(
                    {
                        "steps": {
                            "fasta_qc": {
                                "state": "COMPLETED",
                                "updated_at": timestamp,
                            },
                            "mafft": {
                                "state": "COMPLETED",
                                "updated_at": timestamp,
                            },
                        }
                    }
                ),
                encoding="utf-8",
            )
            (self.run.run_dir / "manifest.json").write_text(
                json.dumps(
                    {
                        "output_files": {
                            str(path.resolve()): {
                                "path": str(path.resolve()),
                                "sha256": sha256_file(path),
                            }
                            for path in (clean, codon)
                        }
                    }
                ),
                encoding="utf-8",
            )

        record_success("2026-07-26T16:00:00+08:00")
        initial = discover_project_artifacts(self.store, self.run.run_id, False)
        first_raw = next(
            item
            for item in initial.artifacts
            if item.artifact_type == "raw_fasta" and item.gene == "COI"
        )
        initial_codon = next(
            item
            for item in initial.artifacts
            if item.artifact_type == "codon_alignment"
        )
        self.assertEqual(ArtifactStatus.VALID, initial_codon.status)

        raw.write_text(">Taxon_a\nGTGGCT\n", encoding="utf-8")
        changed = discover_project_artifacts(self.store, self.run.run_id, False)
        changed_codon = next(
            item
            for item in changed.artifacts
            if item.artifact_type == "codon_alignment"
        )
        current_raws = [
            item
            for item in changed.artifacts
            if item.artifact_type == "raw_fasta" and item.gene == "COI"
        ]
        self.assertEqual(ArtifactStatus.STALE, changed_codon.status)
        self.assertEqual(1, len(current_raws))
        self.assertNotEqual(first_raw.artifact_id, current_raws[0].artifact_id)

        clean.write_text(">Taxon_a\nGTGGCT\n", encoding="utf-8")
        record_success("2099-07-26T16:00:00+08:00")
        rerun = discover_project_artifacts(self.store, self.run.run_id, False)
        rerun_clean = next(
            item
            for item in rerun.artifacts
            if item.artifact_type == "clean_fasta" and item.gene == "COI"
        )
        rerun_codon = next(
            item
            for item in rerun.artifacts
            if item.artifact_type == "codon_alignment"
        )

        self.assertEqual(ArtifactStatus.VALID, rerun_clean.status)
        self.assertEqual(ArtifactStatus.VALID, rerun_codon.status)
        self.assertEqual(
            (rerun_clean.artifact_id,),
            rerun_codon.source_artifact_ids,
        )

    def test_failed_runner_log_stays_failed_after_successful_retry(self) -> None:
        log = self.run.run_dir / "07_iqtree" / "first_attempt.runner.log"
        log.parent.mkdir(parents=True)
        log.write_text("return code: 2\n", encoding="utf-8")
        status = {
            "execution": {
                "steps": {
                    "Run IQ-TREE": {"state": "succeeded"},
                }
            }
        }
        (self.run.run_dir / "status.json").write_text(
            json.dumps(status), encoding="utf-8"
        )
        manifest = {
            "output_files": {
                str(log.resolve()): {
                    "path": str(log.resolve()),
                    "sha256": sha256_file(log),
                }
            }
        }
        (self.run.run_dir / "manifest.json").write_text(
            json.dumps(manifest), encoding="utf-8"
        )

        discovered = discover_project_artifacts(self.store, self.run.run_id, False)
        artifact = next(
            item for item in discovered.artifacts if item.artifact_type == "iqtree_log"
        )
        self.assertEqual(ArtifactStatus.FAILED, artifact.status)
        self.assertEqual("producer command returned exit code 2", artifact.stale_reason)


if __name__ == "__main__":
    unittest.main()
