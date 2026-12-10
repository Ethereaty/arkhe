from __future__ import annotations

import csv
import tempfile
import unittest
from pathlib import Path

from arkhe.taxa import (
    GeneTaxonFile,
    TaxaMetadata,
    TaxaValidationError,
    TaxonRecord,
    audit_taxa_files,
    read_taxa_tsv,
    select_mrbayes_outgroup,
    write_taxa_tsv,
    write_taxon_audit_outputs,
)


GENES = ("COI", "16S", "18S", "28S")


def write_fasta(path: Path, taxa: list[tuple[str, str]]) -> None:
    path.write_text(
        "".join(f">{taxon_id}\n{sequence}\n" for taxon_id, sequence in taxa),
        encoding="utf-8",
    )


class TaxaMetadataTests(unittest.TestCase):
    def make_gene_files(
        self,
        root: Path,
        taxa_by_gene: dict[str, list[tuple[str, str]]],
    ) -> list[GeneTaxonFile]:
        files = []
        for gene_name in GENES:
            path = root / f"{gene_name}.fasta"
            write_fasta(path, taxa_by_gene.get(gene_name, []))
            files.append(GeneTaxonFile(gene_name, path))
        return files

    def base_records(self) -> tuple[TaxonRecord, ...]:
        return (
            TaxonRecord("Focal_taxon", "Focal taxon", "ingroup", "yes"),
            TaxonRecord("Ingroup_taxon", "Ingroup taxon", "ingroup", "no"),
            TaxonRecord("Outgroup_taxon", "Outgroup taxon", "outgroup", "no"),
        )

    def test_single_outgroup_is_a_legal_mrbayes_command_taxon(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            root = Path(temporary_directory)
            gene_files = self.make_gene_files(
                root,
                {gene: [(record.taxon_id, "ACGT") for record in self.base_records()] for gene in GENES},
            )
            result = audit_taxa_files(TaxaMetadata(self.base_records()), gene_files)
            self.assertTrue(result.passed, result.issues)
            decision = select_mrbayes_outgroup(
                result.metadata.biological_outgroups,
                result.rooting_reference,
                {taxon for values in result.usable_taxa_by_gene.values() for taxon in values},
            )
            self.assertEqual("Outgroup_taxon", decision.command_taxon)

    def test_multiple_outgroups_are_metadata_not_a_joined_command(self) -> None:
        records = (
            *self.base_records(),
            TaxonRecord("Outgroup_two", "Outgroup two", "outgroup", "no"),
        )
        decision = select_mrbayes_outgroup(
            TaxaMetadata(records).biological_outgroups,
            None,
            [record.taxon_id for record in records],
        )
        self.assertEqual(("Outgroup_taxon", "Outgroup_two"), decision.biological_outgroups)
        self.assertIsNone(decision.command_taxon)
        self.assertIn("post-inference rooting", decision.reason)

        selected_single = select_mrbayes_outgroup(
            TaxaMetadata(records).biological_outgroups,
            "Outgroup_two",
            [record.taxon_id for record in records],
        )
        self.assertEqual("Outgroup_two", selected_single.command_taxon)
        self.assertEqual(("Outgroup_two",), selected_single.rooting_reference)

    def test_unassigned_taxon_is_reported_without_role_inference(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            root = Path(temporary_directory)
            records = (
                *self.base_records(),
                TaxonRecord("OUTGROUP_named_but_unassigned", "Review me", "unassigned", "no"),
            )
            gene_files = self.make_gene_files(
                root,
                {gene: [(record.taxon_id, "ACGT") for record in records] for gene in GENES},
            )
            result = audit_taxa_files(TaxaMetadata(records), gene_files)
            paths = write_taxon_audit_outputs(result, root / "reports")
            self.assertEqual(
                "OUTGROUP_named_but_unassigned\n",
                paths.unassigned_taxa.read_text(encoding="utf-8"),
            )
            self.assertNotIn(
                "OUTGROUP_named_but_unassigned",
                paths.outgroup_taxa.read_text(encoding="utf-8"),
            )

    def test_focal_taxon_missing_is_an_error(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            root = Path(temporary_directory)
            gene_files = self.make_gene_files(
                root,
                {gene: [("Ingroup_taxon", "ACGT"), ("Outgroup_taxon", "ACGT")] for gene in GENES},
            )
            result = audit_taxa_files(TaxaMetadata(self.base_records()), gene_files)
            self.assertFalse(result.passed)
            self.assertIn("focal_taxon_missing", {issue.code for issue in result.issues})

    def test_metadata_taxon_absent_from_all_fastas_is_reported(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            root = Path(temporary_directory)
            records = (
                *self.base_records(),
                TaxonRecord("Absent_taxon", "Absent taxon", "ingroup", "no"),
            )
            observed = [(record.taxon_id, "ACGT") for record in self.base_records()]
            result = audit_taxa_files(
                TaxaMetadata(records),
                self.make_gene_files(
                    root,
                    {gene: list(observed) for gene in GENES},
                ),
            )
            absent_issues = [
                issue
                for issue in result.issues
                if issue.code == "metadata_taxon_absent_from_all_genes"
            ]
            self.assertEqual(["Absent_taxon"], [issue.taxon_id for issue in absent_issues])

    def test_fasta_metadata_mismatch_and_name_variant_are_not_merged(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            root = Path(temporary_directory)
            taxa = [(record.taxon_id, "ACGT") for record in self.base_records()]
            gene_taxa = {gene: list(taxa) for gene in GENES}
            gene_taxa["16S"] = [
                ("FocalTaxon", "ACGT"),
                ("Ingroup_taxon", "ACGT"),
                ("Unknown_taxon", "ACGT"),
                ("Outgroup_taxon", "ACGT"),
            ]
            result = audit_taxa_files(
                TaxaMetadata(self.base_records()),
                self.make_gene_files(root, gene_taxa),
            )
            codes = {issue.code for issue in result.issues}
            self.assertIn("inconsistent_taxon_id", codes)
            self.assertIn("fasta_taxon_not_registered", codes)
            self.assertIn("FocalTaxon", result.taxa_by_gene["16S"])
            self.assertNotIn("Focal_taxon", result.taxa_by_gene["16S"])

    def test_outgroup_with_partial_gene_coverage_is_still_available(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            root = Path(temporary_directory)
            taxa = [(record.taxon_id, "ACGT") for record in self.base_records()]
            gene_taxa = {gene: list(taxa) for gene in GENES}
            gene_taxa["16S"] = [item for item in taxa if item[0] != "Outgroup_taxon"]
            result = audit_taxa_files(
                TaxaMetadata(self.base_records()),
                self.make_gene_files(root, gene_taxa),
            )
            codes = {issue.code for issue in result.issues}
            self.assertTrue(result.passed, result.issues)
            self.assertIn("outgroup_partial_gene_coverage", codes)
            self.assertNotIn("biological_outgroup_missing", codes)

    def test_outgroup_with_only_missing_symbols_is_not_usable(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            root = Path(temporary_directory)
            gene_taxa = {
                gene: [
                    ("Focal_taxon", "ACGT"),
                    ("Ingroup_taxon", "ACGT"),
                    ("Outgroup_taxon", "NNN---???"),
                ]
                for gene in GENES
            }
            result = audit_taxa_files(
                TaxaMetadata(self.base_records()),
                self.make_gene_files(root, gene_taxa),
            )
            codes = {issue.code for issue in result.issues}
            self.assertFalse(result.passed)
            self.assertIn("missing_only_fasta_sequence", codes)
            self.assertIn("biological_outgroup_missing", codes)

    def test_rooting_reference_must_be_an_available_biological_outgroup(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            root = Path(temporary_directory)
            taxa = [(record.taxon_id, "ACGT") for record in self.base_records()]
            result = audit_taxa_files(
                TaxaMetadata(self.base_records()),
                self.make_gene_files(root, {gene: list(taxa) for gene in GENES}),
                rooting_reference="Ingroup_taxon",
            )
            self.assertFalse(result.passed)
            self.assertIn(
                "rooting_reference_not_outgroup",
                {issue.code for issue in result.issues},
            )

    def test_illegal_role_and_focal_values_are_rejected(self) -> None:
        with self.assertRaises(TaxaValidationError):
            TaxonRecord("Taxon_A", "Taxon A", "external", "no")
        with self.assertRaises(TaxaValidationError):
            TaxonRecord("Taxon_A", "Taxon A", "ingroup", "maybe")

    def test_taxa_tsv_rejects_noncanonical_role_and_focal_spelling(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            path = Path(temporary_directory) / "taxa.tsv"
            path.write_text(
                "schema_version\ttaxon_id\tdisplay_name\trole\tfocal\tnotes\n"
                "1\tTaxon_A\tTaxon A\tIngroup\tYES\t\n",
                encoding="utf-8",
            )
            with self.assertRaises(TaxaValidationError):
                read_taxa_tsv(path)

    def test_duplicate_and_conflicting_taxon_ids_are_audit_errors(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            path = Path(temporary_directory) / "taxa.tsv"
            path.write_text(
                "schema_version\ttaxon_id\tdisplay_name\trole\tfocal\tnotes\n"
                "1\tTaxon_A\tTaxon A\tingroup\tyes\t\n"
                "1\tTaxon_A\tTaxon A\tingroup\tyes\t\n"
                "1\tTaxon_A\tChanged\toutgroup\tno\tconflict\n",
                encoding="utf-8",
            )
            metadata = read_taxa_tsv(path)
            self.assertEqual(
                ["duplicate_taxon_id", "conflicting_taxon_id"],
                [issue.code for issue in metadata.definition_issues],
            )

    def test_outputs_use_taxon_id_for_lists_and_display_name_only_in_matrix(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            root = Path(temporary_directory)
            records = self.base_records()
            taxa = [(record.taxon_id, "ACGT") for record in records]
            result = audit_taxa_files(
                TaxaMetadata(records),
                self.make_gene_files(root, {gene: list(taxa) for gene in GENES}),
            )
            paths = write_taxon_audit_outputs(result, root / "reports")
            with paths.taxon_gene_matrix.open(encoding="utf-8", newline="") as handle:
                rows = list(csv.DictReader(handle, delimiter="\t"))
            self.assertEqual("1", rows[0]["schema_version"])
            self.assertEqual("Focal_taxon", rows[0]["taxon_id"])
            self.assertEqual("Focal taxon", rows[0]["display_name"])
            self.assertEqual(
                "Focal_taxon\nIngroup_taxon\n",
                paths.ingroup_taxa.read_text(encoding="utf-8"),
            )

    def test_taxa_tsv_round_trip_has_explicit_schema_version(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            path = Path(temporary_directory) / "taxa.tsv"
            write_taxa_tsv(path, self.base_records())
            loaded = read_taxa_tsv(path)
            self.assertEqual(self.base_records(), loaded.records)
            self.assertTrue(path.read_text(encoding="utf-8").startswith("schema_version\t"))


if __name__ == "__main__":
    unittest.main()
