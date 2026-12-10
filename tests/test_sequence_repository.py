from __future__ import annotations

import hashlib
import json
import tempfile
import unittest
from pathlib import Path

from arkhe.analysis import SpecimenRecord
from arkhe.project import ProjectGeneConfig, ProjectStore
from arkhe.repository import (
    RepositoryError,
    RepositoryIntegrityError,
    RepositoryNotInitializedError,
    SequenceRepository,
)


class SequenceRepositoryTests(unittest.TestCase):
    def setUp(self) -> None:
        self.temporary = tempfile.TemporaryDirectory()
        self.root = Path(self.temporary.name) / "project"
        self.store = ProjectStore(self.root)
        self.project = self.store.create("Repository test")
        self.repository = SequenceRepository(self.root)

    def tearDown(self) -> None:
        self.temporary.cleanup()

    def add_specimen(
        self,
        specimen_id: str,
        taxon_id: str,
    ) -> SpecimenRecord:
        record = SpecimenRecord(
            specimen_id=specimen_id,
            taxon_id=taxon_id,
            display_name=f"{taxon_id} {specimen_id}",
            voucher=f"V-{specimen_id}",
            identity_status="verified",
        )
        self.repository.add_specimen(record)
        return record

    def test_constructor_and_read_do_not_bootstrap_old_project(self) -> None:
        self.assertFalse((self.root / "repository").exists())
        with self.assertRaises(RepositoryNotInitializedError):
            self.repository.load_reference()
        self.assertFalse((self.root / "repository").exists())

    def test_identical_sequence_from_distinct_specimens_shares_only_payload(self) -> None:
        first_specimen = self.add_specimen("specimen_a", "Taxon_a")
        second_specimen = self.add_specimen("specimen_b", "Taxon_a")
        first = self.repository.add_sequence(
            marker="COI",
            sequence="ATGAAATTT",
            specimen_id=first_specimen.specimen_id,
            taxon_id="Taxon_a",
        )
        second = self.repository.add_sequence(
            marker="COI",
            sequence="ATGAAATTT",
            specimen_id=second_specimen.specimen_id,
            taxon_id="Taxon_a",
        )

        self.assertNotEqual(first.sequence_id, second.sequence_id)
        self.assertEqual(first.sequence_hash, second.sequence_hash)
        self.assertEqual(first.payload_path, second.payload_path)
        object_files = tuple(
            (self.root / "repository" / "objects").rglob("*.seq")
        )
        self.assertEqual(1, len(object_files))
        self.assertEqual(b"ATGAAATTT", object_files[0].read_bytes())

    def test_explicit_legacy_bootstrap_does_not_guess_cross_marker_specimens(self) -> None:
        coi = self.root / "input" / "COI.fasta"
        rrna = self.root / "input" / "16S.fasta"
        coi.write_text(">Same_taxon voucher-like-text\nATGAAATTT\n", encoding="utf-8")
        rrna.write_text(">Same_taxon voucher-like-text\nACGTACGT\n", encoding="utf-8")
        project = self.store.update(
            genes=(
                ProjectGeneConfig("COI", "input/COI.fasta", "protein-coding"),
                ProjectGeneConfig("16S", "input/16S.fasta", "rDNA"),
            )
        )

        reference = self.repository.bootstrap_project(project)
        specimens, sequences = self.repository.load_records(reference.revision)

        self.assertEqual(2, len(specimens))
        self.assertEqual(2, len({record.specimen_id for record in specimens}))
        self.assertEqual({"Same_taxon"}, {record.taxon_id for record in specimens})
        self.assertTrue(all(not record.voucher for record in specimens))
        self.assertTrue(
            all(
                record.identity_status == "legacy_unresolved"
                for record in specimens
            )
        )
        self.assertEqual(
            {"COI", "16S"},
            {record.marker for record in sequences},
        )
        self.assertEqual(
            {
                "header_taxon_only_no_voucher_inference",
            },
            {
                record.provenance["identity_interpretation"]
                for record in sequences
            },
        )

    def test_coi_snapshot_filters_other_markers_and_records_reason(self) -> None:
        specimen = self.add_specimen("specimen_a", "Taxon_a")
        coi = self.repository.add_sequence(
            marker="COI",
            sequence="ATGAAATTT",
            specimen_id=specimen.specimen_id,
            taxon_id="Taxon_a",
        )
        rrna = self.repository.add_sequence(
            marker="16S",
            sequence="ACGTACGT",
            specimen_id=specimen.specimen_id,
            taxon_id="Taxon_a",
        )

        snapshot = self.repository.create_snapshot(
            analysis_id="coi-analysis",
            markers=("coi",),
        )

        self.assertEqual((coi.sequence_id,), snapshot.included_sequence_ids)
        self.assertEqual((rrna.sequence_id,), snapshot.excluded_sequence_ids)
        self.assertEqual(
            "marker_not_selected",
            snapshot.exclusion_reasons[rrna.sequence_id],
        )
        self.assertEqual(("COI",), snapshot.markers)
        self.assertEqual(
            self.repository.load_reference().revision,
            snapshot.repository_revision,
        )

    def test_taxon_sequence_and_explicit_exclusion_reasons_are_frozen(self) -> None:
        specimen_a = self.add_specimen("specimen_a", "Taxon_a")
        specimen_b = self.add_specimen("specimen_b", "Taxon_b")
        keep = self.repository.add_sequence(
            marker="COI",
            sequence="ATGAAATTT",
            specimen_id=specimen_a.specimen_id,
            taxon_id="Taxon_a",
        )
        taxon_excluded = self.repository.add_sequence(
            marker="COI",
            sequence="ATGAAATTC",
            specimen_id=specimen_b.specimen_id,
            taxon_id="Taxon_b",
        )
        explicit = self.repository.add_sequence(
            marker="16S",
            sequence="ACGTACGT",
            specimen_id=specimen_a.specimen_id,
            taxon_id="Taxon_a",
        )

        snapshot = self.repository.create_snapshot(
            analysis_id="selected-analysis",
            taxon_ids=("Taxon_a",),
            sequence_ids=(keep.sequence_id, explicit.sequence_id),
            excluded_sequence_ids={
                explicit.sequence_id: "failed_marker_qc",
            },
            selection_rules={"role_assignments": {keep.sequence_id: "ingroup"}},
        )

        self.assertEqual((keep.sequence_id,), snapshot.included_sequence_ids)
        self.assertEqual(
            "taxon_not_selected;sequence_not_selected",
            snapshot.exclusion_reasons[taxon_excluded.sequence_id],
        )
        self.assertEqual(
            "failed_marker_qc",
            snapshot.exclusion_reasons[explicit.sequence_id],
        )
        self.assertEqual(
            "failed_marker_qc",
            snapshot.selection_rules["explicit_exclusions"][
                explicit.sequence_id
            ],
        )
        self.assertEqual(
            "taxon_not_selected;sequence_not_selected",
            snapshot.excluded_taxon_ids["Taxon_b"],
        )

    def test_payload_tampering_blocks_materialization_without_partial_output(self) -> None:
        specimen = self.add_specimen("specimen_a", "Taxon_a")
        sequence = self.repository.add_sequence(
            marker="COI",
            sequence="ATGAAATTT",
            specimen_id=specimen.specimen_id,
            taxon_id="Taxon_a",
        )
        snapshot = self.repository.create_snapshot(
            analysis_id="tamper-analysis",
            markers=("COI",),
        )
        payload = self.root / sequence.payload_path
        payload.write_text("ATGAAATTC", encoding="ascii")
        destination = self.root / "runs" / "tamper-analysis" / "inputs"

        with self.assertRaisesRegex(
            RepositoryIntegrityError,
            "payload hash mismatch",
        ):
            self.repository.materialize_snapshot(snapshot, destination)

        self.assertFalse(destination.exists())

    def test_materialization_is_marker_scoped_hashed_and_idempotent(self) -> None:
        specimen_a = self.add_specimen("specimen_a", "Taxon_a")
        specimen_b = self.add_specimen("specimen_b", "Taxon_b")
        coi_a = self.repository.add_sequence(
            marker="COI",
            sequence="ATGAAATTT",
            specimen_id=specimen_a.specimen_id,
            taxon_id="Taxon_a",
        )
        coi_b = self.repository.add_sequence(
            marker="COI",
            sequence="ATGAAATTC",
            specimen_id=specimen_b.specimen_id,
            taxon_id="Taxon_b",
        )
        rrna = self.repository.add_sequence(
            marker="16S",
            sequence="ACGTACGT",
            specimen_id=specimen_a.specimen_id,
            taxon_id="Taxon_a",
        )
        snapshot = self.repository.create_snapshot(
            analysis_id="materialize-analysis",
        )
        destination = (
            self.root / "runs" / "materialize-analysis" / "inputs"
        )
        destination.mkdir(parents=True)

        result = self.repository.materialize_snapshot(snapshot, destination)
        second = self.repository.materialize_snapshot(snapshot, destination)

        self.assertEqual({"COI", "16S"}, set(result.marker_files))
        self.assertEqual(result, second)
        coi_text = result.marker_files["COI"].read_text(encoding="ascii")
        expected_coi = "".join(
            f">{record.sequence_id}\n{sequence}\n"
            for record, sequence in sorted(
                (
                    (coi_a, "ATGAAATTT"),
                    (coi_b, "ATGAAATTC"),
                ),
                key=lambda item: item[0].sequence_id,
            )
        )
        self.assertEqual(
            expected_coi,
            coi_text,
        )
        self.assertEqual(
            f">{rrna.sequence_id}\nACGTACGT\n",
            result.marker_files["16S"].read_text(encoding="ascii"),
        )
        for marker, path in result.marker_files.items():
            self.assertEqual(
                hashlib.sha256(path.read_bytes()).hexdigest(),
                result.file_hashes[marker],
            )
        manifest = json.loads(
            result.manifest_path.read_text(encoding="utf-8")
        )
        self.assertEqual(snapshot.dataset_id, manifest["dataset_id"])
        self.assertEqual(snapshot.dataset_hash, manifest["dataset_hash"])
        self.assertEqual(
            snapshot.repository_revision,
            manifest["repository_revision"],
        )

    def test_nonempty_input_directory_is_never_overwritten(self) -> None:
        specimen = self.add_specimen("specimen_a", "Taxon_a")
        self.repository.add_sequence(
            marker="COI",
            sequence="ATGAAATTT",
            specimen_id=specimen.specimen_id,
            taxon_id="Taxon_a",
        )
        snapshot = self.repository.create_snapshot(
            analysis_id="protected-analysis",
        )
        destination = self.root / "runs" / "protected-analysis" / "inputs"
        destination.mkdir(parents=True)
        existing = destination / "user_data.fasta"
        existing.write_text(">user\nACGT\n", encoding="utf-8")

        with self.assertRaisesRegex(
            RepositoryError,
            "Refusing to overwrite",
        ):
            self.repository.materialize_snapshot(snapshot, destination)

        self.assertEqual(">user\nACGT\n", existing.read_text(encoding="utf-8"))


if __name__ == "__main__":
    unittest.main()
