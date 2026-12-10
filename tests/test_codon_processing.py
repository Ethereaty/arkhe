from __future__ import annotations

import importlib.util
import shutil
import subprocess
import sys
import tempfile
import unittest
from unittest import mock
from pathlib import Path


REPO_ROOT = Path(__file__).resolve().parents[1]
ARKHE_APPLICATION = REPO_ROOT / "arkhe" / "application.py"
INPUT_DIR = REPO_ROOT / "tests" / "fixtures" / "inputs"
REFERENCE_DIR = REPO_ROOT / "tests" / "fixtures" / "reference"


def load_treeweaver():
    module_name = "treeweaver_stage2_test"
    spec = importlib.util.spec_from_file_location(module_name, ARKHE_APPLICATION)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"Cannot load {ARKHE_APPLICATION}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[module_name] = module
    spec.loader.exec_module(module)
    return module


class CodonProcessingTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.treeweaver = load_treeweaver()

    def test_validated_partitions_match_manual_reference(self) -> None:
        records = self.treeweaver.parse_fasta(REFERENCE_DIR / "COI123_manual.fasta")
        validation = self.treeweaver.validate_codon_alignment(
            records,
            reading_frame=1,
            genetic_code=9,
        )
        coi123, coi12, coi3 = self.treeweaver.make_codon_partition_records(records, validation)

        self.assertEqual(records, coi123)
        self.assertEqual(
            self.treeweaver.parse_fasta(REFERENCE_DIR / "COI12_manual.fasta"),
            coi12,
        )
        self.assertEqual(
            self.treeweaver.parse_fasta(REFERENCE_DIR / "COI3_manual.fasta"),
            coi3,
        )
        self.assertEqual(0, len(coi123[0].sequence) % 3)
        self.assertEqual(len(coi123[0].sequence) * 2 // 3, len(coi12[0].sequence))

    def test_non_codon_trimmed_alignment_is_rejected(self) -> None:
        records = self.treeweaver.parse_fasta(INPUT_DIR / "COI_non_codon_trimmed.fasta")
        with self.assertRaisesRegex(ValueError, "complete codons"):
            self.treeweaver.validate_codon_alignment(records, reading_frame=1, genetic_code=9)

    def test_mixed_gap_inside_codon_is_rejected(self) -> None:
        records = [self.treeweaver.FastaRecord("Taxon_A", "ATGGC-GCT")]
        with self.assertRaisesRegex(ValueError, "partial-codon gap"):
            self.treeweaver.validate_codon_alignment(records, reading_frame=1, genetic_code=1)

    def test_genetic_code_controls_internal_stop_detection(self) -> None:
        records = [self.treeweaver.FastaRecord("Taxon_A", "ATGTGAGCT")]
        with self.assertRaisesRegex(ValueError, "internal stop"):
            self.treeweaver.validate_codon_alignment(records, reading_frame=1, genetic_code=1)
        validation = self.treeweaver.validate_codon_alignment(records, reading_frame=1, genetic_code=9)
        self.assertEqual("MWA", validation.translations["Taxon_A"])

    def test_clipkit_codon_command_is_explicit(self) -> None:
        command = self.treeweaver.build_clipkit_command(
            Path("input.fasta"),
            Path("output.fasta"),
            codon_aware=True,
        )
        self.assertIn("--codon", command)
        self.assertIn("--log", command)

        ordinary = self.treeweaver.build_clipkit_command(Path("input.fasta"), Path("output.fasta"))
        self.assertNotIn("--codon", ordinary)
        self.assertNotIn("--log", ordinary)

    def test_clipkit_log_mapping_matches_manual_positions(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            log_path = Path(temporary_directory) / "coi.clipkit.log"
            log_path.write_text(
                "# position\taction\ttype\tgappiness\n"
                + "\n".join(
                    f"{position}\t{'keep' if position <= 9 else 'trim'}\tPI\t0.0"
                    for position in range(1, 13)
                )
                + "\n",
                encoding="utf-8",
            )
            actions = self.treeweaver.parse_clipkit_site_log(log_path, expected_length=12)
            rows = self.treeweaver.make_codon_coordinate_rows(actions, source_offset=0)

        kept = [row["source_alignment_column"] for row in rows if row["clipkit_action"] == "keep"]
        coi12_source = [row["source_alignment_column"] for row in rows if row["coi12_column"] != ""]
        coi3_source = [row["source_alignment_column"] for row in rows if row["coi3_column"] != ""]
        self.assertEqual(list(range(1, 10)), kept)
        self.assertEqual([1, 2, 4, 5, 7, 8], coi12_source)
        self.assertEqual([3, 6, 9], coi3_source)

    def test_clipkit_site_log_discovery_accepts_current_output_name(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            directory = Path(temporary_directory)
            runner_log = directory / "COI_trimmed.runner.log"
            runner_log.write_text("return code: 0\n", encoding="utf-8")
            site_log = directory / "COI_trimmed.fasta.log"
            site_log.write_text(
                "\n".join(
                    f"{position} {'keep' if position <= 3 else 'trim'} other 0.0"
                    for position in range(1, 7)
                )
                + "\n",
                encoding="utf-8",
            )

            selected = self.treeweaver.find_clipkit_site_log(
                directory,
                before_mtimes={},
                expected_length=6,
            )

        self.assertEqual(site_log, selected)

    def test_partial_codon_clipkit_trim_is_rejected(self) -> None:
        actions = ["keep", "keep", "trim", "keep", "keep", "keep"]
        with self.assertRaisesRegex(ValueError, "whole codons"):
            self.treeweaver.make_codon_coordinate_rows(actions)

    def test_incremental_clipkit_summary_preserves_other_genes(self) -> None:
        existing = [
            {"gene": "16S", "alignment_length": "421"},
            {"gene": "18S", "alignment_length": "1662"},
        ]
        new = [
            {"gene": "COI", "alignment_length": "717"},
            {"gene": "16S", "alignment_length": "420"},
        ]
        merged = self.treeweaver.merge_clipkit_summary_rows(existing, new)
        by_gene = {row["gene"]: row for row in merged}
        self.assertEqual({"16S", "18S", "COI"}, set(by_gene))
        self.assertEqual("420", by_gene["16S"]["alignment_length"])

    def test_clipkit_completion_requires_every_expected_alignment(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            base = Path(temporary_directory)
            coi = base / "COI.fasta"
            rrna = base / "16S.fasta"
            coi.write_text(">A\nATG\n>B\nATG\n", encoding="utf-8")
            rrna.write_text(">A\nACT\n>B\nACT\n", encoding="utf-8")
            missing = base / "18S.fasta"

            self.assertTrue(self.treeweaver.clipkit_outputs_complete([coi, rrna]))
            self.assertFalse(self.treeweaver.clipkit_outputs_complete([coi, missing]))

            rrna.write_text(">A\nACT\n>B\nAC\n", encoding="utf-8")
            self.assertFalse(self.treeweaver.clipkit_outputs_complete([coi, rrna]))

    def test_direct_nucleotide_mafft_excludes_protein_coding_markers(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            base = Path(temporary_directory)
            coi = base / "COI.fasta"
            rrna = base / "16S.fasta"
            coi.write_text(">A\nATG\n", encoding="utf-8")
            rrna.write_text(">A\nACT\n", encoding="utf-8")
            state = self.treeweaver.make_project_state_from_genes(
                [
                    self.treeweaver.ProjectGene(
                        gene_name="COI",
                        marker_type="protein-coding",
                        original_fasta=str(coi),
                    ),
                    self.treeweaver.ProjectGene(
                        gene_name="16S",
                        marker_type="rDNA",
                        original_fasta=str(rrna),
                    ),
                ]
            )
            selected = self.treeweaver.select_nucleotide_mafft_inputs(
                [
                    self.treeweaver.GeneFastaInput("COI", coi),
                    self.treeweaver.GeneFastaInput("16S", rrna),
                ],
                state,
                base,
            )

        self.assertEqual(["16S"], [item.gene_name for item in selected])

    def test_full_auto_concatenation_rejects_untrimmed_fallback(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            base = Path(temporary_directory)
            aligned = base / "16S_mafft.fasta"
            aligned.write_text(">A\nACT\n>B\nACT\n", encoding="utf-8")
            state = self.treeweaver.make_project_state_from_genes(
                [
                    self.treeweaver.ProjectGene(
                        gene_name="16S",
                        marker_type="rDNA",
                        original_fasta=str(aligned),
                        mafft_fasta=str(aligned),
                    )
                ]
            )
            previous = self.treeweaver.ACTIVE_WORKFLOW_DEFAULTS
            self.treeweaver.ACTIVE_WORKFLOW_DEFAULTS = {"clipkit": {}}
            try:
                with self.assertRaisesRegex(RuntimeError, "ARKHE-CONCAT-001"):
                    self.treeweaver.collect_concatenation_inputs_from_state(
                        state,
                        base,
                    )
            finally:
                self.treeweaver.ACTIVE_WORKFLOW_DEFAULTS = previous

    def test_legacy_concatenation_keeps_explicit_untrimmed_fallback(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            base = Path(temporary_directory)
            aligned = base / "16S_mafft.fasta"
            aligned.write_text(">A\nACT\n>B\nACT\n", encoding="utf-8")
            state = self.treeweaver.make_project_state_from_genes(
                [
                    self.treeweaver.ProjectGene(
                        gene_name="16S",
                        marker_type="rDNA",
                        original_fasta=str(aligned),
                        mafft_fasta=str(aligned),
                    )
                ]
            )
            previous = self.treeweaver.ACTIVE_WORKFLOW_DEFAULTS
            self.treeweaver.ACTIVE_WORKFLOW_DEFAULTS = None
            try:
                selected = self.treeweaver.collect_concatenation_inputs_from_state(
                    state,
                    base,
                )
            finally:
                self.treeweaver.ACTIVE_WORKFLOW_DEFAULTS = previous

        self.assertEqual(aligned.resolve(), selected[0].input_path)

    def test_project_gene_roundtrip_preserves_coding_configuration(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            base_dir = Path(temporary_directory)
            gene = self.treeweaver.ProjectGene(
                gene_name="COI",
                marker_type="protein-coding",
                original_fasta=str(REFERENCE_DIR / "COI123_manual.fasta"),
                reading_frame=2,
                genetic_code=9,
                codon_phase_guaranteed=True,
                clipkit_log="03_clipkit/COI.clipkit.log",
            )
            raw = self.treeweaver.project_gene_to_dict(gene, base_dir)
            restored = self.treeweaver.project_gene_from_dict(raw, base_dir)

        self.assertEqual(2, restored.reading_frame)
        self.assertEqual(9, restored.genetic_code)
        self.assertTrue(restored.codon_phase_guaranteed)
        self.assertEqual("03_clipkit/COI.clipkit.log", restored.clipkit_log)

    def test_ordinary_mafft_output_is_not_used_as_codon_alignment(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            base_dir = Path(temporary_directory)
            mafft_path = base_dir / "02_mafft" / "COI_mafft.fasta"
            mafft_path.parent.mkdir()
            mafft_path.write_text(">Taxon_A\nATGGCTGCT\n", encoding="utf-8")
            gene = self.treeweaver.ProjectGene(
                gene_name="COI",
                marker_type="protein-coding",
                mafft_fasta=str(mafft_path),
                reading_frame=1,
                genetic_code=9,
            )
            selected, source_field = self.treeweaver.select_clipkit_input_for_gene(
                gene,
                base_dir,
                prompt_if_missing=False,
            )
        self.assertIsNone(selected)
        self.assertIsNone(source_field)

    def test_auto_frame_detection_supports_frames_one_two_and_three(self) -> None:
        sequences = {
            1: "GCTAAGTTTGCAGTAATTAACCGACATCTT",
            2: "TGATAGATGGTGACTAGCATGTACAAGTAACCTTGT",
            3: "CGGGTAGTTCCGAAATTTTAACATTGAACCT",
        }
        for expected_frame, sequence in sequences.items():
            with self.subTest(frame=expected_frame):
                prepared = self.treeweaver.detect_coding_sequence_frame(
                    self.treeweaver.FastaRecord(f"Taxon_frame_{expected_frame}", sequence),
                    genetic_code=9,
                )
                self.assertEqual(expected_frame, prepared.reading_frame)
                self.assertEqual(0, len(prepared.coding_sequence) % 3)

    def test_internal_stop_failure_names_the_taxon(self) -> None:
        record = self.treeweaver.FastaRecord(
            "Taxon_with_internal_stop",
            "ACATTAGGGTAAGGATGCCATCGTAGTATCCACACT",
        )
        with self.assertRaisesRegex(
            ValueError,
            "Taxon_with_internal_stop.*internal stop",
        ):
            self.treeweaver.detect_coding_sequence_frame(record, genetic_code=9)

    @unittest.skipUnless(shutil.which("mafft"), "MAFFT is not installed")
    def test_thirty_seven_coi_records_translate_align_and_back_translate(self) -> None:
        mafft = shutil.which("mafft")
        assert mafft is not None
        source_sequences = (
            "GCTAAGTTTGCAGTAATTAACCGACATCTT",
            "TGATAGATGGTGACTAGCATGTACAAGTAACCTTGT",
            "CGGGTAGTTCCGAAATTTTAACATTGAACCT",
        )
        with tempfile.TemporaryDirectory() as temporary_directory:
            root = Path(temporary_directory)
            source = root / "COI_clean.fasta"
            records = [
                self.treeweaver.FastaRecord(
                    f"Taxon_{index:02d}",
                    source_sequences[index % len(source_sequences)],
                )
                for index in range(37)
            ]
            self.treeweaver.write_fasta(
                records,
                [record.header for record in records],
                source,
            )
            result = self.treeweaver.build_codon_preserving_alignment(
                source,
                root / "02_mafft",
                "COI",
                mafft,
                ["--auto"],
                9,
                record_provenance=False,
            )

            aligned = self.treeweaver.parse_fasta(result.codon_alignment_fasta)
            validation = self.treeweaver.validate_codon_alignment(aligned, 1, 9)

        self.assertEqual(37, len(result.preparations))
        self.assertEqual({1, 2, 3}, {item.reading_frame for item in result.preparations})
        self.assertEqual(0, validation.coding_length % 3)
        self.assertTrue(result.protein_alignment_fasta.is_absolute())
        self.assertFalse(result.protein_alignment_fasta.name.endswith("_mafft.fasta"))

    @unittest.skipUnless(
        shutil.which("mafft") and shutil.which("clipkit"),
        "MAFFT and ClipKIT are required for the executable integration test",
    )
    def test_clipkit_executable_is_actually_invoked_on_codon_alignment(self) -> None:
        mafft = shutil.which("mafft")
        clipkit = shutil.which("clipkit")
        assert mafft is not None and clipkit is not None
        source_sequences = (
            "GCTAAGTTTGCAGTAATTAACCGACATCTT",
            "TGATAGATGGTGACTAGCATGTACAAGTAACCTTGT",
            "CGGGTAGTTCCGAAATTTTAACATTGAACCT",
        )
        with tempfile.TemporaryDirectory() as temporary_directory:
            root = Path(temporary_directory)
            source = root / "COI_clean.fasta"
            records = [
                self.treeweaver.FastaRecord(f"Taxon_{index}", source_sequences[index % 3])
                for index in range(9)
            ]
            self.treeweaver.write_fasta(records, [record.header for record in records], source)
            result = self.treeweaver.build_codon_preserving_alignment(
                source,
                root,
                "COI",
                mafft,
                ["--auto"],
                9,
                record_provenance=False,
            )
            output = root / "COI_trimmed.fasta"
            command = self.treeweaver.build_clipkit_command(
                result.codon_alignment_fasta,
                output,
                tool_command=clipkit,
                codon_aware=True,
            )
            completed = subprocess.run(
                command,
                cwd=root,
                text=True,
                capture_output=True,
                check=False,
            )

            self.assertEqual(0, completed.returncode, completed.stderr)
            self.assertEqual(Path(clipkit).resolve(), Path(command[0]).resolve())
            self.assertTrue(output.is_file())
            self.treeweaver.validate_codon_alignment(
                self.treeweaver.parse_fasta(output),
                reading_frame=1,
                genetic_code=9,
            )

    def test_resume_preparation_builds_and_registers_only_missing_codon_alignment(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            project_root = Path(temporary_directory) / "project"
            store = self.treeweaver.project_storage.ProjectStore(project_root)
            project = store.create("Codon resume")
            run = store.create_run("resume-run")
            context = self.treeweaver.ProjectContext.open_existing(
                project_root,
                project_root / "00_raw",
                run.run_id,
            )
            old_context = self.treeweaver.get_project_context()
            try:
                self.treeweaver.activate_project_context(context)
                clean_dir = run.run_dir / "01_cleaned"
                clean_dir.mkdir()
                source = clean_dir / "COI_clean.fasta"
                records = [
                    self.treeweaver.FastaRecord(
                        "Taxon_A",
                        "GCTAAGTTTGCAGTAATTAACCGACATCTT",
                    )
                ]
                self.treeweaver.write_fasta(records, ["Taxon_A"], source)
                state = self.treeweaver.make_project_state_from_genes(
                    [
                        self.treeweaver.ProjectGene(
                            gene_name="COI",
                            marker_type="protein-coding",
                            cleaned_fasta=str(source),
                            mafft_fasta=str(run.run_dir / "02_mafft" / "COI_mafft.fasta"),
                            reading_frame=1,
                            genetic_code=9,
                            current_status="aligned",
                        )
                    ]
                )
                self.treeweaver.write_project_state(state)
                fake_mafft = Path(temporary_directory) / "fake-mafft"
                invocation_log = Path(temporary_directory) / "fake-mafft.calls"
                fake_mafft.write_text(
                    "#!/bin/sh\nif [ \"$1\" = \"--version\" ]; then echo 'vtest'; exit 0; fi\n"
                    "printf 'protein-mafft\\n' >> '"
                    + str(invocation_log)
                    + "'\ncat \"$2\"\n",
                    encoding="utf-8",
                )
                fake_mafft.chmod(0o755)

                with mock.patch.object(
                    self.treeweaver,
                    "get_configured_tool_command",
                    return_value=str(fake_mafft),
                ):
                    updated = self.treeweaver.ensure_codon_alignments_for_clipkit(state)

                gene = self.treeweaver.project_state_genes(updated)[0]
                codon_path = self.treeweaver.state_value_to_path(gene.codon_aligned_fasta)
                registry = self.treeweaver.workflow_artifacts.ArtifactRegistry.load(
                    project_root,
                    run.run_id,
                    run.run_dir / "artifact_registry.json",
                    self.treeweaver.workflow_artifacts.project_identifier(project),
                )
                artifacts = [
                    artifact
                    for artifact in registry.artifacts
                    if artifact.artifact_type == "codon_alignment" and artifact.gene == "COI"
                ]

                self.assertIsNotNone(codon_path)
                assert codon_path is not None
                self.assertTrue(codon_path.is_file())
                self.assertTrue(gene.codon_phase_guaranteed)
                self.assertEqual(1, gene.reading_frame)
                self.assertEqual(1, len(invocation_log.read_text().splitlines()))
                self.assertEqual(1, len(artifacts))
                self.assertEqual(self.treeweaver.sha256_file(source), artifacts[0].parameters["source_fasta_sha256"])
                self.assertTrue(artifacts[0].validation["passed"])
            finally:
                self.treeweaver.activate_project_context(old_context)

    def test_unhandled_step_error_writes_full_traceback_file(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            project_root = Path(temporary_directory) / "project"
            store = self.treeweaver.project_storage.ProjectStore(project_root)
            store.create("Traceback project")
            run = store.create_run("trace-run")
            context = self.treeweaver.ProjectContext.open_existing(
                project_root,
                project_root / "00_raw",
                run.run_id,
            )
            old_context = self.treeweaver.get_project_context()

            def fail() -> None:
                raise RuntimeError("traceback sentinel")

            try:
                self.treeweaver.activate_project_context(context)
                with mock.patch.object(
                    self.treeweaver,
                    "get_menu_actions",
                    return_value={"99": fail},
                ), mock.patch.object(
                    self.treeweaver,
                    "get_menu_action_names",
                    return_value={"99": "Traceback test"},
                ):
                    self.assertTrue(self.treeweaver.execute_pipeline_menu_action("99"))

                trace_files = list((run.run_dir / "logs").glob("traceback_*_option_99.log"))
                self.assertEqual(1, len(trace_files))
                trace_text = trace_files[0].read_text(encoding="utf-8")
                self.assertIn("RuntimeError: traceback sentinel", trace_text)
                self.assertIn("fail", trace_text)
            finally:
                self.treeweaver.activate_project_context(old_context)


if __name__ == "__main__":
    unittest.main()
