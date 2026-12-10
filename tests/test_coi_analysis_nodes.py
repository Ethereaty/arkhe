from __future__ import annotations

import json
import tempfile
import unittest
from pathlib import Path

from arkhe.artifact_registry import ArtifactRegistry, project_identifier
from arkhe.artifacts import ArtifactClass, ArtifactStatus, TaxonScope
from arkhe.bptp import run_bptp
from arkhe.coi_exploration import (
    run_asap_step,
    run_k2p_step,
    run_marker_qc_step,
    run_p_distance_step,
    write_barcode_report,
)
from arkhe.coi_tree import run_coi_ml_tree, validate_coi_tree
from arkhe.genetic_distance import (
    calculate_p_distance,
    write_p_distance_outputs,
)
from arkhe.marker_qc import MarkerSequence, QCStatus
from arkhe.project import ProjectStore
from arkhe.workflow_schema import (
    AnalysisTarget,
    ResolvedWorkflow,
    WorkflowSource,
)


class PDistanceTests(unittest.TestCase):
    def test_pairwise_deletion_is_explicit(self) -> None:
        pair = calculate_p_distance(
            (
                MarkerSequence("a", "ACGN"),
                MarkerSequence("b", "ATGA"),
            )
        ).pairs[0]
        self.assertEqual(3, pair.comparable_sites)
        self.assertEqual(1, pair.differences)
        self.assertAlmostEqual(1 / 3, pair.distance)
        self.assertEqual("OK", pair.status)

    def test_no_comparable_sites_and_outputs_are_machine_readable(self) -> None:
        result = calculate_p_distance(
            (
                MarkerSequence("a", "NN--"),
                MarkerSequence("b", "??NN"),
            )
        )
        self.assertIsNone(result.pairs[0].distance)
        self.assertEqual("NO_COMPARABLE_SITES", result.pairs[0].status)
        with tempfile.TemporaryDirectory() as temporary:
            matrix, pairs, summary = write_p_distance_outputs(result, temporary)
            self.assertIn("NA", matrix.read_text(encoding="utf-8"))
            self.assertIn("NO_COMPARABLE_SITES", pairs.read_text(encoding="utf-8"))
            self.assertEqual(
                "uncorrected p-distance",
                json.loads(summary.read_text(encoding="utf-8"))["method"],
            )


class CoiTreeContractTests(unittest.TestCase):
    def test_exact_tips_and_branch_lengths_are_required(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            valid = root / "valid.treefile"
            valid.write_text(
                "((a:0.1,b:0.2):0.3,c:0.4);\n",
                encoding="utf-8",
            )
            result = validate_coi_tree(valid, ("a", "b", "c"))
            self.assertTrue(result.passed)
            self.assertEqual(4, result.branch_length_count)

            branchless = root / "branchless.treefile"
            branchless.write_text("((a,b),c);\n", encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "topology-only"):
                validate_coi_tree(branchless, ("a", "b", "c"))
            with self.assertRaisesRegex(ValueError, "do not match"):
                validate_coi_tree(valid, ("a", "b", "different"))

    def test_missing_iqtree_is_blocked_with_audit_manifest(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            alignment = root / "coi.fasta"
            alignment.write_text(
                ">a\nAAAA\n>b\nAAAG\n>c\nAAGG\n",
                encoding="utf-8",
            )
            result, manifest = run_coi_ml_tree(
                alignment,
                root / "tree",
                analysis_id="analysis-1",
                dataset_id="dataset-1",
                alignment_artifact_id="alignment-artifact",
                expected_sequence_ids=("a", "b", "c"),
                executable=str(root / "missing-iqtree"),
            )
            self.assertEqual("BLOCKED_TOOL_MISSING", result.state)
            document = json.loads(manifest.read_text(encoding="utf-8"))
            self.assertEqual(result.state, document["state"])
            self.assertEqual("alignment-artifact", document["alignment_artifact_id"])
            self.assertFalse(Path(result.tree_path).exists())

    def test_fake_iqtree_output_is_validated_and_lineaged(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            alignment = root / "coi.fasta"
            alignment.write_text(
                ">a\nAAAA\n>b\nAAAG\n>c\nAAGG\n",
                encoding="utf-8",
            )
            executable = root / "iqtree-test"
            executable.write_text(
                "#!/bin/sh\n"
                "if [ \"$1\" = \"--version\" ]; then echo 'IQ-TREE test'; exit 0; fi\n"
                "prefix=''\n"
                "while [ \"$#\" -gt 0 ]; do\n"
                "  if [ \"$1\" = \"--prefix\" ]; then shift; prefix=\"$1\"; fi\n"
                "  shift\n"
                "done\n"
                "printf '((a:0.1,b:0.2):0.3,c:0.4);\\n' > \"${prefix}.treefile\"\n",
                encoding="utf-8",
            )
            executable.chmod(0o755)
            result, manifest = run_coi_ml_tree(
                alignment,
                root / "tree",
                analysis_id="analysis-1",
                dataset_id="dataset-1",
                alignment_artifact_id="alignment-artifact",
                expected_sequence_ids=("a", "b", "c"),
                executable=str(executable),
            )
            self.assertEqual("COMPLETED", result.state)
            self.assertEqual(1000, result.ufboot)
            self.assertIn("-B", result.command)
            self.assertEqual(
                "1000",
                result.command[result.command.index("-B") + 1],
            )
            self.assertTrue(result.tree_sha256)
            self.assertEqual({"a", "b", "c"}, set(result.tip_ids))
            manifest_document = json.loads(manifest.read_text(encoding="utf-8"))
            self.assertEqual(
                "arkhe.coi_tree.run_coi_ml_tree",
                manifest_document["producer"],
            )
            self.assertEqual(1000, manifest_document["ufboot"])


class BptpAdapterTests(unittest.TestCase):
    @staticmethod
    def _coi_tree(root: Path) -> tuple[Path, Path]:
        alignment = root / "coi.fasta"
        alignment.write_text(
            ">a\nAAAA\n>b\nAAAG\n>c\nAAGG\n",
            encoding="utf-8",
        )
        iqtree = root / "iqtree-test"
        iqtree.write_text(
            "#!/bin/sh\n"
            "if [ \"$1\" = \"--version\" ]; then echo 'IQ-TREE test'; exit 0; fi\n"
            "prefix=''\n"
            "while [ \"$#\" -gt 0 ]; do\n"
            "  if [ \"$1\" = \"--prefix\" ]; then shift; prefix=\"$1\"; fi\n"
            "  shift\n"
            "done\n"
            "printf '((a:0.1,b:0.2):0.3,c:0.4);\\n' > \"${prefix}.treefile\"\n",
            encoding="utf-8",
        )
        iqtree.chmod(0o755)
        result, manifest = run_coi_ml_tree(
            alignment,
            root / "tree",
            analysis_id="analysis-1",
            dataset_id="dataset-1",
            alignment_artifact_id="alignment-artifact",
            expected_sequence_ids=("a", "b", "c"),
            executable=str(iqtree),
        )
        if result.state != "COMPLETED":
            raise AssertionError(result.message)
        return Path(result.tree_path), manifest

    def test_missing_tool_never_fabricates_partition(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            tree, tree_manifest = self._coi_tree(root)
            result, manifest = run_bptp(
                tree,
                tree_manifest,
                root / "bptp",
                analysis_id="analysis-1",
                dataset_id="dataset-1",
                tree_artifact_id="tree-artifact",
                expected_sequence_ids=("a", "b", "c"),
                executable=str(root / "missing-bptp"),
            )
            self.assertEqual("BLOCKED_TOOL_MISSING", result.state)
            self.assertEqual("", result.partition_json_path)
            self.assertFalse((root / "bptp" / "species_partition.json").exists())
            self.assertEqual(
                "BLOCKED_TOOL_MISSING",
                json.loads(manifest.read_text(encoding="utf-8"))["state"],
            )

    def test_foreign_tree_manifest_is_rejected(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            tree, tree_manifest = self._coi_tree(root)
            document = json.loads(tree_manifest.read_text(encoding="utf-8"))
            document["producer"] = "external.import"
            tree_manifest.write_text(json.dumps(document), encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "only accepts"):
                run_bptp(
                    tree,
                    tree_manifest,
                    root / "bptp",
                    analysis_id="analysis-1",
                    dataset_id="dataset-1",
                    tree_artifact_id="tree-artifact",
                    expected_sequence_ids=("a", "b", "c"),
                )

    def test_official_cli_shape_and_partition_are_preserved(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            tree, tree_manifest = self._coi_tree(root)
            executable = root / "bPTP.py"
            executable.write_text(
                "import pathlib, sys\n"
                "if '--version' in sys.argv:\n"
                "    print('bPTP test 0.51')\n"
                "    raise SystemExit(0)\n"
                "prefix = pathlib.Path(sys.argv[sys.argv.index('-o') + 1])\n"
                "pathlib.Path(str(prefix) + '.PTPhSupportPartition.txt').write_text(\n"
                "    '# Most supported partition\\n'\n"
                "    'Species 1 (support = 0.900)\\n'\n"
                "    ' a,b\\n'\n"
                "    'Species 2 (support = 0.800)\\n'\n"
                "    ' c\\n'\n"
                ")\n"
                "pathlib.Path(str(prefix) + '.PTPPartitions.txt').write_text(\n"
                "    '#taxaorder:a,b,c\\n1,1,2\\n'\n"
                ")\n",
                encoding="utf-8",
            )
            result, manifest = run_bptp(
                tree,
                tree_manifest,
                root / "bptp",
                analysis_id="analysis-1",
                dataset_id="dataset-1",
                tree_artifact_id="tree-artifact",
                expected_sequence_ids=("a", "b", "c"),
                executable=str(executable),
                mcmc_generations=2000,
                thinning=20,
                burnin=0.2,
                seed=7,
            )
            self.assertEqual("COMPLETED", result.state)
            self.assertIn("-t", result.command)
            self.assertIn("-o", result.command)
            self.assertIn("-i", result.command)
            manifest_document = json.loads(
                manifest.read_text(encoding="utf-8")
            )
            self.assertEqual(
                "NOT_ASSESSED",
                manifest_document["convergence_status"],
            )
            partition = json.loads(
                Path(result.partition_json_path).read_text(encoding="utf-8")
            )
            self.assertEqual(2, partition["species_count"])
            self.assertEqual("NOT_ASSESSED", partition["convergence_status"])
            self.assertFalse(partition["taxonomic_conclusion"])


class PartialBarcodeReportTests(unittest.TestCase):
    def test_failed_sibling_does_not_prevent_report(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            store = ProjectStore(Path(temporary) / "project")
            store.create("COI")
            run = store.create_run("analysis-coi")
            k2p = run.run_dir / "coi_exploration" / "k2p"
            k2p.mkdir(parents=True)
            (k2p / "k2p_summary.json").write_text(
                json.dumps(
                    {
                        "sequence_count": 3,
                        "finite_pair_count": 3,
                        "pair_count": 3,
                        "undefined_pair_count": 0,
                    }
                ),
                encoding="utf-8",
            )
            asap = run.run_dir / "coi_exploration" / "asap"
            asap.mkdir(parents=True)
            (asap / "asap_result.json").write_text(
                json.dumps({"state": "FAILED", "message": "test failure"}),
                encoding="utf-8",
            )
            _artifact_id, report = write_barcode_report(
                store,
                run.run_dir,
                selected_nodes=("k2p_distance", "asap"),
            )
            self.assertTrue(report.is_file())
            document = json.loads(
                (run.run_dir / "coi_exploration" / "barcode_report.json").read_text(
                    encoding="utf-8"
                )
            )
            self.assertEqual("COMPLETED", document["node_states"]["k2p_distance"])
            self.assertEqual("FAILED", document["node_states"]["asap"])
            self.assertEqual("NOT_SELECTED", document["node_states"]["bptp"])
            self.assertTrue(document["partial"])


class AnalysisFirstHandlerContractTests(unittest.TestCase):
    @staticmethod
    def _workflow(project_id: str, run_id: str, executable: str = ""):
        source = WorkflowSource.create(
            project_id,
            AnalysisTarget.COI_BARCODE,
            genes=("COI",),
            workflow_semantics_version=2,
        )
        return ResolvedWorkflow(
            source=source,
            run_id=run_id,
            steps=("marker_qc",),
            auto_added_steps=(),
            reusable_artifact_ids=(),
            parallel_groups=(),
            resolved_parameters={
                "coi": {"reading_frame": 1, "genetic_code": 9},
                "marker_qc": {"require_unique_frame": False},
                "asap": {"distance_model": "K2P", "executable": executable},
            },
            warnings=(),
            selected_nodes=("marker_qc",),
        )

    def test_v2_marker_qc_reads_analysis_inputs_not_project_genes(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            store = ProjectStore(Path(temporary) / "project")
            project = store.create("COI")
            run = store.create_run("analysis-coi")
            source = run.run_dir / "inputs" / "COI.fasta"
            source.parent.mkdir(parents=True)
            source.write_text(
                ">a\nATGGCTGCT\n>b\nATGGCCGCC\n",
                encoding="utf-8",
            )
            status, _artifact_ids, paths = run_marker_qc_step(
                store,
                run.run_dir,
                self._workflow(project.project_id, run.run_id),
            )
            self.assertIn(status, {QCStatus.PASS, QCStatus.WARN})
            self.assertTrue(
                any(path.name == "COI_validated.fasta" for path in paths)
            )

    def test_explicit_alignment_artifact_is_preserved_for_sibling_nodes(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            store = ProjectStore(root / "project")
            project = store.create("COI")
            run = store.create_run("analysis-coi")
            alignment = (
                run.run_dir
                / "coi_exploration"
                / "alignment"
                / "COI_codon_aligned.fasta"
            )
            alignment.parent.mkdir(parents=True)
            alignment.write_text(
                ">a\nATGGCTGCT\n>b\nATGGCCGCC\n",
                encoding="utf-8",
            )
            registry = ArtifactRegistry.load(
                store.project_root,
                run.run_id,
                run.run_dir / "artifact_registry.json",
                project_identifier(project),
            )
            source = registry.register_file(
                alignment,
                "codon_alignment",
                ArtifactClass.PRIMARY,
                "coi_aware_alignment",
                gene="COI",
                taxon_scope=TaxonScope.ALL,
            )
            registry.save()
            run_k2p_step(
                store,
                run.run_dir,
                alignment_path=alignment,
                alignment_artifact_id=source.artifact_id,
            )
            workflow = self._workflow(
                project.project_id,
                run.run_id,
                str(root / "missing-asap"),
            )
            result, _ids, _paths = run_asap_step(
                store,
                run.run_dir,
                workflow,
                alignment_path=alignment,
                alignment_artifact_id=source.artifact_id,
            )
            self.assertEqual("BLOCKED_TOOL_MISSING", result.state)
            refreshed = ArtifactRegistry.load(
                store.project_root,
                run.run_id,
                run.run_dir / "artifact_registry.json",
                project_identifier(project),
            )
            siblings = [
                artifact
                for artifact in refreshed.artifacts
                if artifact.producer_step in {"k2p_distance", "asap"}
            ]
            self.assertTrue(siblings)
            self.assertTrue(
                all(
                    source.artifact_id in artifact.source_artifact_ids
                    for artifact in siblings
                )
            )

    def test_v2_same_output_retry_restores_stale_distance_artifact(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            store = ProjectStore(root / "project")
            project = store.create("COI")
            run = store.create_run("analysis-coi")
            alignment = (
                run.run_dir
                / "coi_exploration"
                / "alignment"
                / "COI_codon_aligned.fasta"
            )
            alignment.parent.mkdir(parents=True)
            alignment.write_text(
                ">a\nATGGCTGCT\n>b\nATGGCCGCC\n",
                encoding="utf-8",
            )
            registry = ArtifactRegistry.load(
                store.project_root,
                run.run_id,
                run.run_dir / "artifact_registry.json",
                project_identifier(project),
            )
            source = registry.register_file(
                alignment,
                "codon_alignment",
                ArtifactClass.PRIMARY,
                "coi_aware_alignment",
                gene="COI",
                taxon_scope=TaxonScope.ALL,
            )
            registry.save()

            first_ids, _paths = run_p_distance_step(
                store,
                run.run_dir,
                alignment_path=alignment,
                alignment_artifact_id=source.artifact_id,
            )
            registry = ArtifactRegistry.load(
                store.project_root,
                run.run_id,
                run.run_dir / "artifact_registry.json",
                project_identifier(project),
            )
            matrix = next(
                artifact
                for artifact in registry.artifacts
                if artifact.artifact_type == "p_distance_matrix"
            )
            self.assertIn(matrix.artifact_id, first_ids)
            self.assertTrue(matrix.parameters["provenance_verified"])
            self.assertTrue(matrix.parameters["producer_succeeded_at"])
            registry.mark_stale(
                (matrix.artifact_id,),
                "invalidated by explicit retry regression",
                cascade=False,
            )
            stale = registry.get(matrix.artifact_id)
            registry.save()

            second_ids, _paths = run_p_distance_step(
                store,
                run.run_dir,
                alignment_path=alignment,
                alignment_artifact_id=source.artifact_id,
            )
            refreshed = ArtifactRegistry.load(
                store.project_root,
                run.run_id,
                run.run_dir / "artifact_registry.json",
                project_identifier(project),
            ).get(matrix.artifact_id)
            self.assertIn(matrix.artifact_id, second_ids)
            self.assertEqual(ArtifactStatus.VALID, refreshed.status)
            self.assertGreater(
                refreshed.parameters["producer_succeeded_at"],
                stale.updated_at,
            )

    def test_v1_distance_parameters_remain_legacy_shaped(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            store = ProjectStore(Path(temporary) / "project")
            project = store.create("COI")
            run = store.create_run("legacy-run")
            alignment = run.run_dir / "02_mafft" / "COI_mafft.fasta"
            alignment.parent.mkdir(parents=True)
            alignment.write_text(
                ">a\nATGGCTGCT\n>b\nATGGCCGCC\n",
                encoding="utf-8",
            )
            run_k2p_step(store, run.run_dir)
            registry = ArtifactRegistry.load(
                store.project_root,
                run.run_id,
                run.run_dir / "artifact_registry.json",
                project_identifier(project),
            )
            artifacts = [
                artifact
                for artifact in registry.artifacts
                if artifact.producer_step == "k2p_distance"
            ]
            self.assertTrue(artifacts)
            self.assertTrue(
                all(
                    "producer_succeeded_at" not in artifact.parameters
                    and "provenance_verified" not in artifact.parameters
                    for artifact in artifacts
                )
            )


if __name__ == "__main__":
    unittest.main()
