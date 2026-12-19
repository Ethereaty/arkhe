from __future__ import annotations

import json
import math
import os
import tempfile
import unittest
from pathlib import Path

from arkhe.asap import run_asap
from arkhe.artifact_registry import ArtifactRegistry, project_identifier
from arkhe.coi_exploration import (
    run_asap_step,
    run_k2p_step,
    run_marker_qc_step,
    write_barcode_report,
)
from arkhe.genetic_distance import calculate_k2p, write_k2p_outputs
from arkhe.marker_qc import (
    MarkerQCPolicy,
    MarkerSequence,
    QCStatus,
    assess_marker,
    write_qc_outputs,
)
from arkhe.project import ProjectStore
from arkhe.workflow_builder import (
    ASAP,
    BARCODE_REPORT,
    K2P_DISTANCE,
    MARKER_QC,
    ProjectCapabilities,
    resolve_workflow,
)
from arkhe.workflow_schema import AnalysisTarget, WorkflowSource


class MarkerQCTests(unittest.TestCase):
    def test_internal_stops_fail_without_silent_filtering(self) -> None:
        result = assess_marker(
            (MarkerSequence("bad", "ATGTAGGCT"),),
            MarkerQCPolicy(
                "COI",
                protein_coding=True,
                genetic_code=1,
                preferred_frame=1,
                require_unique_frame=True,
            ),
        )
        self.assertEqual(QCStatus.FAIL, result.status)
        self.assertEqual(1, len(result.records))
        self.assertIn(
            "AMBIGUOUS_ORF",
            {issue.code for issue in result.records[0].issues},
        )

    def test_invertebrate_mitochondrial_code_changes_stop_interpretation(self) -> None:
        records = (MarkerSequence("taxon", "ATGTGAGCT"),)
        standard = assess_marker(
            records,
            MarkerQCPolicy(
                "COI", True, 1, preferred_frame=1, require_unique_frame=False
            ),
        )
        invertebrate = assess_marker(
            records,
            MarkerQCPolicy(
                "COI", True, 9, preferred_frame=1, require_unique_frame=False
            ),
        )
        self.assertNotEqual(
            standard.records[0].translation,
            invertebrate.records[0].translation,
        )
        self.assertEqual("MWA", invertebrate.records[0].translation)

    def test_reports_preserve_pass_warn_fail_evidence(self) -> None:
        result = assess_marker(
            (
                MarkerSequence("a", "ATGGCTGCT"),
                MarkerSequence("b", "ATGGCNGCT"),
            ),
            MarkerQCPolicy(
                "COI", True, 9, preferred_frame=1, require_unique_frame=False
            ),
        )
        with tempfile.TemporaryDirectory() as temporary:
            json_path, tsv_path = write_qc_outputs(result, temporary)
            document = json.loads(json_path.read_text())
            self.assertEqual(2, document["counts"]["records"])
            self.assertIn("WARN", tsv_path.read_text())


class K2PTests(unittest.TestCase):
    def test_formula_uses_transitions_and_transversions(self) -> None:
        result = calculate_k2p(
            (
                MarkerSequence("a", "ACGT"),
                MarkerSequence("b", "ATGA"),
            )
        )
        pair = result.pairs[0]
        expected = -0.5 * math.log(1 - 2 * 0.25 - 0.25) - 0.25 * math.log(
            1 - 2 * 0.25
        )
        self.assertAlmostEqual(expected, pair.distance)
        self.assertEqual((1, 1), (pair.transitions, pair.transversions))

    def test_pairwise_deletion_and_undefined_domain_are_explicit(self) -> None:
        deletion = calculate_k2p(
            (MarkerSequence("a", "ACGN"), MarkerSequence("b", "ATGA"))
        ).pairs[0]
        self.assertEqual(3, deletion.comparable_sites)
        saturated = calculate_k2p(
            (MarkerSequence("a", "AAAA"), MarkerSequence("b", "GGGG"))
        ).pairs[0]
        self.assertIsNone(saturated.distance)
        self.assertEqual("SATURATED_OR_OUTSIDE_K2P_DOMAIN", saturated.status)

    def test_outputs_are_machine_readable(self) -> None:
        result = calculate_k2p(
            (MarkerSequence("a", "AAAA"), MarkerSequence("b", "AAAG"))
        )
        with tempfile.TemporaryDirectory() as temporary:
            matrix, pairs, summary = write_k2p_outputs(result, temporary)
            self.assertIn("taxon_id", matrix.read_text())
            self.assertIn("comparable_sites", pairs.read_text())
            self.assertEqual("Kimura two-parameter (K80/K2P)", json.loads(summary.read_text())["method"])


class AsapAdapterTests(unittest.TestCase):
    def test_missing_executable_is_blocked_and_recorded(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            fasta = root / "coi.fasta"
            fasta.write_text(">a\nAAA\n>b\nAAG\n")
            result, manifest = run_asap(
                fasta,
                root / "asap",
                executable=str(root / "missing-asap"),
            )
            self.assertEqual("BLOCKED_TOOL_MISSING", result.state)
            self.assertEqual(result.state, json.loads(manifest.read_text())["state"])

    def test_official_cli_shape_is_recorded(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            fasta = root / "coi.fasta"
            fasta.write_text(">a\nAAA\n>b\nAAG\n")
            executable = root / "asap"
            executable.write_text(
                "#!/bin/sh\n"
                "if [ \"$1\" = \"--version\" ] || [ \"$1\" = \"-h\" ]; then echo 'ASAP test'; exit 0; fi\n"
                "printf 'a , 1\\nb , 2\\n' > \"$5/coi.fasta.Partition_1.csv\"\n",
                encoding="utf-8",
            )
            executable.chmod(0o755)
            result, _manifest = run_asap(
                fasta,
                root / "output",
                executable=str(executable),
                distance_model="K2P",
            )
            self.assertEqual("COMPLETED", result.state)
            self.assertEqual("-d", result.command[1])
            self.assertEqual("0", result.command[2])
            self.assertEqual("-a", result.command[3])


class CoiWorkflowProfileTests(unittest.TestCase):
    def test_profile_is_separate_from_tree_inference(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            store = ProjectStore(Path(temporary) / "project")
            project = store.create("COI")
            source = WorkflowSource.create(
                project.project_id,
                AnalysisTarget.COI_EXPLORATION,
                presets={"mafft": "AUTO"},
                genes=("COI",),
            )
            resolved = resolve_workflow(
                source,
                store,
                "run-coi",
                ProjectCapabilities(True, (), (), (), True),
            )
            self.assertIn(MARKER_QC, resolved.steps)
            self.assertIn(K2P_DISTANCE, resolved.steps)
            self.assertIn(ASAP, resolved.steps)
            self.assertEqual(BARCODE_REPORT, resolved.steps[-1])
            self.assertNotIn("iqtree", resolved.steps)
            self.assertNotIn("mrbayes", resolved.steps)

    def test_profile_handlers_produce_isolated_registered_artifacts(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            store = ProjectStore(root / "project")
            project = store.create("COI")
            coi_input = store.project_root / "input" / "COI.fasta"
            coi_input.parent.mkdir(parents=True, exist_ok=True)
            coi_input.write_text(">a\nATGGCTGCT\n>b\nATGGCCGCC\n", encoding="utf-8")
            run = store.create_run("run-coi")
            cleaned = run.run_dir / "01_cleaned" / "COI_clean.fasta"
            cleaned.parent.mkdir(parents=True, exist_ok=True)
            cleaned.write_text(coi_input.read_text(), encoding="utf-8")
            executable = root / "asap"
            executable.write_text(
                "#!/bin/sh\n"
                "if [ \"$1\" = \"--version\" ] || [ \"$1\" = \"-h\" ]; then echo 'ASAP test'; exit 0; fi\n"
                "printf 'a , 1\\nb , 2\\n' > \"$5/$(basename \"$6\").Partition_1.csv\"\n",
                encoding="utf-8",
            )
            executable.chmod(0o755)
            source = WorkflowSource.create(
                project.project_id,
                AnalysisTarget.COI_EXPLORATION,
                presets={"mafft": "AUTO"},
                genes=("COI",),
                custom_parameters={
                    "coi": {"reading_frame": 1, "genetic_code": 9},
                    "marker_qc": {"require_unique_frame": False},
                    "asap": {
                        "distance_model": "K2P",
                        "executable": str(executable),
                    },
                },
            )
            workflow = resolve_workflow(
                source,
                store,
                run.run_id,
                ProjectCapabilities(True, (), (), (), True),
            )
            qc_status, _qc_ids, _qc_paths = run_marker_qc_step(
                store, run.run_dir, workflow
            )
            self.assertIn(qc_status, {QCStatus.PASS, QCStatus.WARN})
            alignment = run.run_dir / "02_mafft" / "COI_codon_aligned.fasta"
            alignment.parent.mkdir(parents=True, exist_ok=True)
            alignment.write_text(coi_input.read_text(), encoding="utf-8")
            run_k2p_step(store, run.run_dir)
            asap_result, _asap_ids, _asap_paths = run_asap_step(
                store, run.run_dir, workflow
            )
            self.assertEqual("COMPLETED", asap_result.state)
            _report_id, report = write_barcode_report(store, run.run_dir)
            self.assertIn("not a taxonomic conclusion", report.read_text())
            registry = ArtifactRegistry.load(
                store.project_root,
                run.run_id,
                run.run_dir / "artifact_registry.json",
                project_identifier(project),
            )
            artifact_types = {artifact.artifact_type for artifact in registry.artifacts}
            self.assertTrue(
                {
                    "marker_qc_report",
                    "validated_marker_fasta",
                    "distance_matrix",
                    "asap_result",
                    "delimitation_result",
                    "barcode_report",
                }.issubset(artifact_types)
            )


if __name__ == "__main__":
    unittest.main()
