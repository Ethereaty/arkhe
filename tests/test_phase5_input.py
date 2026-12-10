from __future__ import annotations

import csv
import hashlib
import tempfile
import unittest
import zipfile
from dataclasses import replace
from pathlib import Path

from arkhe.accession_input import (
    AccessionInputError,
    AccessionRequest,
    AccessionStatus,
    assess_accessions,
    confirm_accession_candidates,
    parse_accession_text,
    read_accession_file,
    read_accession_tsv,
    write_accession_audit,
)
from arkhe.gene_identification import identify_record_targets
from arkhe.application import collect_accession_payload
from arkhe.cli_adapter import ConsoleAdapter
from arkhe.input_standardization import (
    InputStandardizationError,
    add_local_focal_sequences,
    parse_fasta_text,
    sha256_file,
    standardize_local_fastas,
)
from arkhe.ncbi_records import parse_genbank_text
from arkhe.project import ProjectStore
from arkhe.taxa import TaxonRecord, read_taxa_tsv, write_taxa_tsv


FIXTURE = Path(__file__).parent / "fixtures" / "phase5_genbank" / "annotated_records.gb"


class Phase5AccessionInputTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.records = parse_genbank_text(FIXTURE.read_text(encoding="utf-8"))
        cls.by_accession = {record.accession: record for record in cls.records}

    def test_mixed_accession_text_accepts_commas_spaces_and_lines(self) -> None:
        values = parse_accession_text("TEST0001.2, TEST0002\nTEST0003;TEST0004")
        self.assertEqual(4, len(values))
        self.assertEqual("TEST0002", values[1].accession)

    def test_accession_tsv_minimum_column_and_optional_values(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            path = Path(temporary_directory) / "accession.tsv"
            path.write_text(
                "accession\texpected_gene\trole\ttaxon_id\tdisplay_name\tnotes\n"
                "TEST0001.2\tCO1\tingroup\tTaxon_A\tTaxon A\tcurated\n",
                encoding="utf-8",
            )
            value = read_accession_tsv(path)[0]
        self.assertEqual("COI", value.expected_gene)
        self.assertEqual("ingroup", value.role)
        self.assertEqual("Taxon_A", value.taxon_id)

    def test_headerless_accession_file_accepts_one_number_per_line(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            path = Path(temporary_directory) / "accessions.txt"
            path.write_text(
                "# copied from NCBI\nTEST0001.2\nTEST0002\nTEST0003; TEST0004\n",
                encoding="utf-8",
            )
            values = read_accession_file(path)
        self.assertEqual(
            ("TEST0001.2", "TEST0002", "TEST0003", "TEST0004"),
            tuple(value.accession for value in values),
        )
        self.assertTrue(all(value.expected_gene == "auto" for value in values))

    def test_accession_column_may_appear_after_other_csv_columns(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            path = Path(temporary_directory) / "accessions.csv"
            path.write_text(
                "display_name,accession,expected_gene\nTaxon A,TEST0001.2,CO1\n",
                encoding="utf-8",
            )
            request = read_accession_file(path)[0]
            self.assertEqual("TEST0001.2", request.accession)
            self.assertEqual("COI", request.expected_gene)
            self.assertEqual("Taxon A", request.display_name)

    def test_accession_file_accepts_single_column_header(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            path = Path(temporary_directory) / "accessions.tsv"
            path.write_text("accession\nTEST0001.2\nTEST0002\n", encoding="utf-8")
            values = read_accession_file(path)
        self.assertEqual(("TEST0001.2", "TEST0002"), tuple(v.accession for v in values))

    def test_accession_file_keeps_legacy_csv_metadata_compatible(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            path = Path(temporary_directory) / "accessions.csv"
            path.write_text(
                "accession,expected_gene,role,display_name\n"
                "TEST0001.2,CO1,outgroup,Reference taxon\n",
                encoding="utf-8",
            )
            value = read_accession_file(path)[0]
        self.assertEqual("COI", value.expected_gene)
        self.assertEqual("outgroup", value.role)
        self.assertEqual("Reference taxon", value.display_name)

    def test_interactive_excel_payload_is_parsed_without_reading_binary_as_text(self) -> None:
        worksheet = """<?xml version="1.0" encoding="UTF-8"?>
<worksheet xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main">
  <sheetData>
    <row r="1">
      <c r="A1" t="inlineStr"><is><t>accession</t></is></c>
      <c r="B1" t="inlineStr"><is><t>expected_gene</t></is></c>
      <c r="C1" t="inlineStr"><is><t>taxon_id</t></is></c>
    </row>
    <row r="2">
      <c r="A2" t="inlineStr"><is><t>TEST0001.2</t></is></c>
      <c r="B2" t="inlineStr"><is><t>CO1</t></is></c>
      <c r="C2" t="inlineStr"><is><t>Taxon_A</t></is></c>
    </row>
  </sheetData>
</worksheet>
"""
        with tempfile.TemporaryDirectory() as temporary_directory:
            path = Path(temporary_directory) / "accessions.xlsx"
            with zipfile.ZipFile(path, "w") as archive:
                archive.writestr("xl/worksheets/sheet1.xml", worksheet)
            adapter = ConsoleAdapter(input_fn=lambda _prompt: str(path))
            payload = collect_accession_payload(adapter, "3")
        self.assertIsNotNone(payload)
        assert payload is not None
        original_text, requests = payload
        self.assertEqual("TEST0001.2", original_text)
        self.assertEqual("COI", requests[0].expected_gene)
        self.assertEqual("Taxon_A", requests[0].taxon_id)

    def test_accession_tsv_rejects_illegal_gene_and_role(self) -> None:
        with self.assertRaises(AccessionInputError):
            AccessionRequest("TEST0001", expected_gene="12S")
        with self.assertRaises(AccessionInputError):
            AccessionRequest("TEST0001", role="automatic_outgroup")

    def test_complete_mitogenome_extracts_coi_feature_not_whole_record(self) -> None:
        record = self.by_accession["TEST0001"]
        candidates = assess_accessions(
            (AccessionRequest("TEST0001.2", expected_gene="COI"),),
            self.records,
        )
        self.assertEqual(AccessionStatus.CONFIRMED, candidates[0].status)
        self.assertEqual("COI", candidates[0].gene)
        self.assertLess(len(candidates[0].sequence), len(record.sequence))
        self.assertEqual("feature_extract", candidates[0].extraction_method)

    def test_reverse_rrnl_feature_is_extracted_with_strand_recorded(self) -> None:
        candidate = assess_accessions(
            (AccessionRequest("TEST0001.2", expected_gene="16S"),),
            self.records,
        )[0]
        self.assertEqual("16S", candidate.gene)
        self.assertEqual(-1, candidate.strand)
        self.assertEqual("feature_extract_reverse_complement", candidate.extraction_method)
        self.assertEqual(15, len(candidate.sequence))

    def test_auto_mode_can_extract_multiple_distinct_target_genes(self) -> None:
        candidates = assess_accessions(
            (AccessionRequest("TEST0002.1"),),
            self.records,
        )
        self.assertEqual({"18S", "28S"}, {candidate.gene for candidate in candidates})
        self.assertTrue(all(candidate.status is AccessionStatus.CONFIRMED for candidate in candidates))

    def test_expected_gene_conflict_requires_review(self) -> None:
        candidate = assess_accessions(
            (AccessionRequest("TEST0002.1", expected_gene="COI"),),
            self.records,
        )[0]
        self.assertEqual(AccessionStatus.NEEDS_REVIEW, candidate.status)
        self.assertIn("conflicts", candidate.review_reason)
        self.assertFalse(candidate.sequence)

    def test_unannotated_record_requires_review_and_is_not_guessed_from_title(self) -> None:
        candidate = assess_accessions(
            (AccessionRequest("TEST0003.1"),),
            self.records,
        )[0]
        self.assertEqual(AccessionStatus.NEEDS_REVIEW, candidate.status)
        self.assertEqual("", candidate.gene)
        self.assertFalse(candidate.sequence)

    def test_duplicate_and_version_update_are_explicit(self) -> None:
        candidates = assess_accessions(
            (
                AccessionRequest("TEST0001.1"),
                AccessionRequest("TEST0001.2"),
                AccessionRequest("TEST0001.2"),
            ),
            self.records,
        )
        statuses = [candidate.status for candidate in candidates]
        self.assertIn(AccessionStatus.VERSION_UPDATE, statuses)
        self.assertIn(AccessionStatus.DUPLICATE, statuses)

    def test_fetch_failure_is_reported_not_silently_dropped(self) -> None:
        candidate = assess_accessions(
            (AccessionRequest("FAIL0001"),),
            self.records,
            failures={"FAIL0001": "HTTP 404"},
        )[0]
        self.assertEqual(AccessionStatus.FAILED, candidate.status)
        self.assertIn("HTTP 404", candidate.review_reason)

    def test_taxonomy_only_suggests_and_does_not_assign_final_role(self) -> None:
        candidate = assess_accessions(
            (AccessionRequest("TEST0001.2", expected_gene="COI"),),
            self.records,
            target_clade="Polycladida",
        )[0]
        self.assertEqual("ingroup_candidate", candidate.suggested_role)
        self.assertEqual("unassigned", candidate.request.role)

    def test_accession_audit_writes_all_required_tables(self) -> None:
        candidates = assess_accessions(
            (
                AccessionRequest("TEST0001.2", expected_gene="COI"),
                AccessionRequest("TEST0003.1"),
                AccessionRequest("FAIL0001"),
            ),
            self.records,
            failures={"FAIL0001": "network failure"},
        )
        with tempfile.TemporaryDirectory() as temporary_directory:
            paths = write_accession_audit(
                temporary_directory,
                "TEST0001.2\nTEST0003.1\nFAIL0001",
                candidates,
            )
            self.assertEqual(
                {"original", "lookup", "metadata", "extraction", "failed", "review"},
                set(paths),
            )
            self.assertTrue(all(path.is_file() for path in paths.values()))
            failed_text = paths["failed"].read_text(encoding="utf-8")
            review_text = paths["review"].read_text(encoding="utf-8")
            self.assertIn("FAIL0001", failed_text)
            self.assertIn("TEST0003.1", review_text)
            metadata_text = paths["metadata"].read_text(encoding="utf-8")
            self.assertIn("definition", metadata_text.splitlines()[0])
            self.assertIn("molecule_type", metadata_text.splitlines()[0])

    def test_only_explicitly_approved_confirmed_candidates_enter_fasta(self) -> None:
        candidates = assess_accessions(
            (
                AccessionRequest(
                    "TEST0001.2",
                    expected_gene="COI",
                    role="ingroup",
                    taxon_id="Reference_A",
                ),
                AccessionRequest("TEST0003.1"),
            ),
            self.records,
        )
        with tempfile.TemporaryDirectory() as temporary_directory:
            store = ProjectStore(Path(temporary_directory) / "project")
            store.create("Project")
            outputs = confirm_accession_candidates(
                store,
                candidates,
                (candidate.extraction_id for candidate in candidates),
            )
            self.assertEqual({"COI"}, set(outputs))
            self.assertIn(">Reference_A", outputs["COI"].read_text(encoding="utf-8"))
            metadata = read_taxa_tsv(store.taxon_metadata_path())
            self.assertEqual("ingroup", metadata.records_by_id["Reference_A"].role)
            self.assertNotIn("TEST0003", outputs["COI"].read_text(encoding="utf-8"))

    def test_conflicting_approved_taxon_id_is_rejected(self) -> None:
        candidates = assess_accessions(
            (
                AccessionRequest("TEST0001.2", expected_gene="COI", taxon_id="Same_tip"),
                AccessionRequest("TEST0002.1", expected_gene="18S", taxon_id="Same_tip", role="ingroup"),
            ),
            self.records,
        )
        with tempfile.TemporaryDirectory() as temporary_directory:
            store = ProjectStore(Path(temporary_directory) / "project")
            store.create("Project")
            with self.assertRaises(AccessionInputError):
                confirm_accession_candidates(
                    store,
                    candidates,
                    (candidate.extraction_id for candidate in candidates),
                )

    def test_repeated_accession_additions_merge_idempotently_and_preserve_taxa(self) -> None:
        first = assess_accessions(
            (AccessionRequest("TEST0001.2", expected_gene="COI", taxon_id="Taxon_A"),),
            self.records,
        )
        second = assess_accessions(
            (AccessionRequest("TEST0001.2", expected_gene="COI", taxon_id="Taxon_B"),),
            self.records,
        )
        with tempfile.TemporaryDirectory() as temporary_directory:
            store = ProjectStore(Path(temporary_directory) / "project")
            store.create("Project")
            confirm_accession_candidates(
                store, first, (candidate.extraction_id for candidate in first)
            )
            write_taxa_tsv(
                store.taxon_metadata_path(),
                (TaxonRecord("Taxon_A", "Curated name", "ingroup", "yes", "curated"),),
            )
            output = confirm_accession_candidates(
                store, second, (candidate.extraction_id for candidate in second)
            )["COI"]
            confirm_accession_candidates(
                store, second, (candidate.extraction_id for candidate in second)
            )
            headers = [
                line for line in output.read_text(encoding="utf-8").splitlines()
                if line.startswith(">")
            ]
            self.assertEqual([">Taxon_A", ">Taxon_B"], headers)
            taxa = read_taxa_tsv(store.taxon_metadata_path()).records_by_id
            self.assertEqual("Curated name", taxa["Taxon_A"].display_name)
            self.assertEqual("ingroup", taxa["Taxon_A"].role)
            self.assertEqual("yes", taxa["Taxon_A"].focal)
            self.assertIn("accession", store.load().input_sources)

    def test_accession_sequence_conflict_is_rejected_before_any_formal_write(self) -> None:
        candidates = assess_accessions(
            (AccessionRequest("TEST0001.2", expected_gene="COI", taxon_id="Taxon_A"),),
            self.records,
        )
        with tempfile.TemporaryDirectory() as temporary_directory:
            store = ProjectStore(Path(temporary_directory) / "project")
            store.create("Project")
            output = confirm_accession_candidates(
                store, candidates, (candidate.extraction_id for candidate in candidates)
            )["COI"]
            before_fasta = output.read_bytes()
            before_taxa = store.taxon_metadata_path().read_bytes()
            before_project = store.project_file.read_bytes()
            conflicting = (replace(candidates[0], sequence="ACGTACGT"),)
            with self.assertRaises(AccessionInputError):
                confirm_accession_candidates(
                    store,
                    conflicting,
                    (conflicting[0].extraction_id,),
                )
            self.assertEqual(before_fasta, output.read_bytes())
            self.assertEqual(before_taxa, store.taxon_metadata_path().read_bytes())
            self.assertEqual(before_project, store.project_file.read_bytes())


class Phase5LocalInputTests(unittest.TestCase):
    def make_store(self, root: Path) -> ProjectStore:
        store = ProjectStore(root / "project")
        store.create("Project")
        return store

    def test_local_files_are_copied_not_moved_or_modified(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            root = Path(temporary_directory)
            source = root / "28s最终序列.fas"
            source.write_text(">Sample one\nacgu\n", encoding="utf-8")
            before = hashlib.sha256(source.read_bytes()).hexdigest()
            store = self.make_store(root)
            result = standardize_local_fastas(store, {"28S": source})
            gene = result.genes[0]
            self.assertTrue(source.is_file())
            self.assertEqual(before, hashlib.sha256(source.read_bytes()).hexdigest())
            self.assertTrue(gene.original_copy.is_file())
            self.assertEqual(before, hashlib.sha256(gene.original_copy.read_bytes()).hexdigest())
            self.assertEqual("input/raw/28S.fasta", store.load().genes[3].input_file)
            self.assertEqual(">Sample\nACGT\n", gene.raw_fasta.read_text(encoding="utf-8"))

    def test_partial_gene_input_is_allowed_and_reported(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            root = Path(temporary_directory)
            source = root / "co1.fa"
            source.write_text(">Taxon_A\nATGATG\n", encoding="utf-8")
            result = standardize_local_fastas(self.make_store(root), {"COI": source})
            self.assertEqual(("16S", "18S", "28S"), result.missing_genes)

    def test_multi_fasta_batch_is_fully_validated_before_writing(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            root = Path(temporary_directory)
            good = root / "coi.fa"
            bad = root / "16s.fa"
            good.write_text(">Taxon_A\nATGATG\n", encoding="utf-8")
            bad.write_text(">Taxon_A\nACGTX\n", encoding="utf-8")
            store = self.make_store(root)
            before_project = store.project_file.read_bytes()
            before_taxa = store.taxon_metadata_path().read_bytes()
            with self.assertRaises(InputStandardizationError):
                standardize_local_fastas(store, {"COI": good, "16S": bad})
            self.assertEqual(before_project, store.project_file.read_bytes())
            self.assertEqual(before_taxa, store.taxon_metadata_path().read_bytes())
            self.assertEqual([], list((store.project_root / "input" / "raw").iterdir()))
            self.assertFalse((store.project_root / "input" / "original").exists())
            self.assertFalse(
                (store.project_root / "input" / "metadata" / "local_fasta_name_mapping.tsv").exists()
            )

    def test_repeated_local_import_merges_and_conflict_does_not_overwrite(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            root = Path(temporary_directory)
            first = root / "first.fa"
            second = root / "second.fa"
            conflict = root / "conflict.fa"
            first.write_text(">Taxon_A\nATGATG\n", encoding="utf-8")
            second.write_text(">Taxon_B\nACGTAC\n", encoding="utf-8")
            conflict.write_text(">Taxon_A\nCCCCCC\n", encoding="utf-8")
            store = self.make_store(root)
            standardize_local_fastas(store, {"COI": first})
            output = standardize_local_fastas(store, {"COI": second}).genes[0].raw_fasta
            self.assertEqual(2, output.read_text(encoding="utf-8").count(">"))
            before = output.read_bytes()
            with self.assertRaises(InputStandardizationError):
                standardize_local_fastas(store, {"COI": conflict})
            self.assertEqual(before, output.read_bytes())

    def test_name_mapping_records_original_header_hash_and_standard_names(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            root = Path(temporary_directory)
            source = root / "newco1.fa"
            source.write_text(">Voucher-1 descriptive name\nATGATG\n", encoding="utf-8")
            result = standardize_local_fastas(self.make_store(root), {"COI": source})
            with result.name_mapping.open(encoding="utf-8") as handle:
                row = next(csv.DictReader(handle, delimiter="\t"))
            self.assertEqual("Voucher_1", row["taxon_id"])
            self.assertEqual("Voucher-1 descriptive name", row["original_header"])
            self.assertEqual(sha256_file(source), row["source_sha256"])
            self.assertEqual("input/raw/COI.fasta", row["standard_raw"])

    def test_illegal_characters_and_duplicate_normalized_ids_are_rejected(self) -> None:
        with self.assertRaises(InputStandardizationError):
            parse_fasta_text(">Taxon_A\nACGTX\n")
        with self.assertRaises(InputStandardizationError):
            parse_fasta_text(">Taxon-A\nACGT\n>Taxon_A\nACGT\n")

    def test_multiple_local_focal_individuals_remain_independent_and_first(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            root = Path(temporary_directory)
            reference = root / "coi.fa"
            reference.write_text(">Reference_A\nATGATG\n", encoding="utf-8")
            store = self.make_store(root)
            standardize_local_fastas(store, {"COI": reference})
            outputs = add_local_focal_sequences(
                store,
                {"COI": ">Focal_1\nATGCCC\n>Focal_2\nATGAAA\n"},
            )
            headers = [
                line[1:]
                for line in outputs["COI"].read_text(encoding="utf-8").splitlines()
                if line.startswith(">")
            ]
            self.assertEqual(["Focal_1", "Focal_2", "Reference_A"], headers)
            metadata = read_taxa_tsv(store.taxon_metadata_path())
            self.assertEqual("yes", metadata.records_by_id["Focal_1"].focal)
            self.assertEqual("yes", metadata.records_by_id["Focal_2"].focal)
            self.assertEqual("unassigned", metadata.records_by_id["Focal_1"].role)
            provenance = store.project_root / "input" / "metadata" / "local_focal_input.tsv"
            self.assertTrue(provenance.is_file())
            self.assertIn("Focal_2", provenance.read_text(encoding="utf-8"))

    def test_local_focal_may_have_missing_genes(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            root = Path(temporary_directory)
            store = self.make_store(root)
            outputs = add_local_focal_sequences(
                store,
                {"18S": ">Focal_only_18S\nACGTACGT\n"},
            )
            self.assertEqual({"18S"}, set(outputs))
            self.assertFalse((store.project_root / "input" / "raw" / "COI.fasta").exists())

    def test_cross_gene_name_mismatch_is_reported_without_merging_taxa(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            root = Path(temporary_directory)
            coi = root / "coi.fa"
            rrna = root / "16s.fa"
            coi.write_text(">Individual_A\nATGATG\n", encoding="utf-8")
            rrna.write_text(">Individual_B\nACGTAC\n", encoding="utf-8")
            result = standardize_local_fastas(
                self.make_store(root),
                {"COI": coi, "16S": rrna},
            )
            self.assertTrue(any("Individual_A" in warning for warning in result.cross_gene_warnings))
            metadata = read_taxa_tsv(result.genes[0].raw_fasta.parents[2] / "taxa.tsv")
            self.assertEqual({"Individual_A", "Individual_B"}, set(metadata.records_by_id))


if __name__ == "__main__":
    unittest.main()
