"""Interrupted-run and pre-consumer integrity regression tests (fake MAFFT)."""
from __future__ import annotations

import json
import tempfile
import unittest
from pathlib import Path
from unittest import mock

from arkhe import application
from arkhe.analysis_service import create_coi_analysis
from arkhe.artifact_registry import ArtifactRegistry, ArtifactStatus, sha256_file
from arkhe.project import ProjectGeneConfig, ProjectStore


class Adapter:
    def __init__(self):
        self.messages = []

    def write(self, message):
        self.messages.append(str(message))


class ResumeIntegrityTests(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.root = Path(self.temporary.name)
        self.store = ProjectStore(self.root / "project")
        self.store.create("resume", genes=(
            ProjectGeneConfig("COI", "input/COI.fasta", "protein-coding"),
        ))
        source = self.store.project_root / "input/COI.fasta"
        source.parent.mkdir(parents=True, exist_ok=True)
        source.write_text(
            ">Taxon_a\nGCTAAGTTTGCAGTAATTAACCGACATCTT\n"
            ">Taxon_b\nGCTAAGTTTGCAGTAATTAACCGACATCTA\n"
        )
        self.created = create_coi_analysis(self.store, parameters={"coi": {"genetic_code": 9}}, analysis_id="resume-check", modules={
            "coi_aware_alignment": True, "p_distance": False, "k2p": False,
            "asap": False, "coi_ml_tree": False, "bptp": False,
        })
        self.run = self.created.project_run.run_dir
        self.previous = application.get_project_context()
        application.activate_project_context(application.context_from_saved_run(
            self.store.load(), self.created.project_run,
        ))
        application.initialize_active_run_session()
        self.fake_mafft = self.root / "mafft"
        self.fake_mafft.write_text(
            '#!/bin/sh\nif [ "$1" = "--version" ]; then echo "FAKE MAFFT"; exit 0; fi\n'
            'for value in "$@"; do last="$value"; done\ncat "$last"\n'
        )
        self.fake_mafft.chmod(0o755)
        self.command_patch = mock.patch.object(
            application, "get_configured_tool_command", return_value=str(self.fake_mafft),
        )
        self.command_patch.start()
        self.adapter = Adapter()

    def tearDown(self):
        application.finalize_manifest()
        self.command_patch.stop()
        application.activate_project_context(self.previous)
        self.temporary.cleanup()

    def execute(self, *, retry=False):
        return application.execute_resolved_workflow(
            self.store, self.created.project_run, self.created.resolved_workflow,
            self.adapter, non_interactive=True, retry_failed=retry,
        )

    def interrupt_then_change_qc(self):
        with mock.patch.object(application, "build_codon_preserving_alignment",
                               side_effect=KeyboardInterrupt("controlled test interruption")):
            status = self.execute()
        self.assertEqual("INTERRUPTED", status["overall_state"])
        source = self.run / "marker_qc/COI/COI_validated.fasta"
        original = source.read_bytes()
        source.write_bytes(original.replace(b"GCTAAG", b"GCCAAG"))
        return source, original

    def test_retry_rebuilds_changed_completed_prerequisite(self):
        source, original = self.interrupt_then_change_qc()
        status = self.execute(retry=True)
        self.assertEqual("COMPLETED", status["overall_state"])
        self.assertEqual(original, source.read_bytes())
        self.assertTrue(status["invalidation_history"])
        self.assertIn("marker_qc", status["invalidation_history"][-1]["requested_steps"])
        registry = ArtifactRegistry.load(
            self.store.project_root, self.created.analysis_id,
            self.run / "artifact_registry.json", self.store.load().project_id,
        )
        alignment = next(a for a in registry.artifacts if a.artifact_type == "codon_alignment")
        self.assertEqual(ArtifactStatus.VALID, alignment.status)
        self.assertEqual("coi_aware_alignment", alignment.producer_step)
        self.assertEqual({sha256_file(source)}, set(alignment.input_hashes.values()))
        self.assertEqual(sha256_file(source), alignment.parameters["source_fasta_sha256"])
        report = json.loads((self.run / "coi_exploration/barcode_report.json").read_text())
        self.assertEqual("COMPLETED", report["node_states"]["coi_aware_alignment"])

    def test_no_retry_preserves_interruption_and_does_not_consume_changed_qc(self):
        source, _original = self.interrupt_then_change_qc()
        altered = source.read_bytes()
        with mock.patch.object(application, "build_codon_preserving_alignment") as consumer:
            status = self.execute()
        consumer.assert_not_called()
        self.assertEqual("INTERRUPTED", status["overall_state"])
        self.assertEqual(altered, source.read_bytes())
        self.assertTrue(any("ARKHE-INTEGRITY" in message for message in self.adapter.messages))

    def test_direct_consumer_rejects_changed_registered_source_before_running_tool(self):
        self.interrupt_then_change_qc()
        with mock.patch.object(application, "build_codon_preserving_alignment") as consumer:
            result = application._phase5_run_coi_aware_alignment(
                self.created.resolved_workflow, self.store,
            )
        consumer.assert_not_called()
        self.assertEqual("FAILED", result.state.value)
        self.assertIn("intact registered", result.message)

    def test_source_change_during_tool_execution_is_not_registered(self):
        self.interrupt_then_change_qc()
        real_builder = application.build_codon_preserving_alignment

        def change_after_read(source, *args, **kwargs):
            result = real_builder(source, *args, **kwargs)
            source.write_bytes(source.read_bytes().replace(b"GCTAAG", b"GCCAAG"))
            return result

        with mock.patch.object(application, "build_codon_preserving_alignment",
                               side_effect=change_after_read):
            status = self.execute(retry=True)
        self.assertNotEqual("COMPLETED", status["steps"]["coi_aware_alignment"]["state"])
        registry = ArtifactRegistry.load(
            self.store.project_root, self.created.analysis_id,
            self.run / "artifact_registry.json", self.store.load().project_id,
        )
        self.assertFalse(any(a.artifact_type == "codon_alignment" and a.status is ArtifactStatus.VALID
                             for a in registry.artifacts))


if __name__ == "__main__":
    unittest.main()
