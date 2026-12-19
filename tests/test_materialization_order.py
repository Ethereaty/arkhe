"""Frozen row-order policies preserve old runs and stabilize new ML inputs."""
from __future__ import annotations

import json
import tempfile
import unittest
from pathlib import Path

from arkhe.analysis import DatasetSnapshot, SpecimenRecord
from arkhe.analysis_service import create_coi_analysis, create_multilocus_analysis
from arkhe.project import ProjectGeneConfig, ProjectStore
from arkhe.repository import RepositorySelectionError, SequenceRepository


class MaterializationOrderTests(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.root = Path(self.temporary.name)

    def tearDown(self):
        self.temporary.cleanup()

    def project(self, name, *, reverse_ids):
        store = ProjectStore(self.root / name)
        store.create(name, genes=tuple(
            ProjectGeneConfig(marker, f"input/{marker}.fasta", "rDNA")
            for marker in ("16S", "28S")
        ))
        repository = SequenceRepository(store.project_root)
        for taxon in ("Taxon_z", "Taxon_a"):
            repository.add_specimen(SpecimenRecord(taxon, taxon, taxon))
        for marker in ("16S", "28S"):
            (store.project_root / "input" / f"{marker}.fasta").write_text(
                ">Taxon_z\nACGTACGT\n>Taxon_a\nACGTTCGT\n"
            )
            for taxon, sequence in (("Taxon_z", "ACGTACGT"), ("Taxon_a", "ACGTTCGT")):
                # Force opposite observation-ID order across projects, rather
                # than relying on UUID randomness for a regression assertion.
                suffix = "a" if (taxon == "Taxon_z") == reverse_ids else "z"
                repository.add_sequence(
                    marker=marker, sequence=sequence,
                    specimen_id=taxon, taxon_id=taxon,
                    sequence_id=f"{name}_{marker}_{suffix}",
                )
        return store, repository

    @staticmethod
    def files(path):
        return {
            str(item.relative_to(path)): (item.read_bytes(), item.stat().st_mtime_ns)
            for item in path.rglob("*") if item.is_file()
        }

    def test_new_multilocus_fasta_bytes_match_across_independent_projects(self):
        observed = []
        snapshot_ids = []
        for name, reverse in (("first", True), ("second", False)):
            store, _repository = self.project(name, reverse_ids=reverse)
            created = create_multilocus_analysis(store, analysis_id="case", analysis_goal="prepared_matrix")
            snapshot = created.dataset_snapshot
            self.assertEqual("header_then_sequence_id", snapshot.selection_rules["materialized_record_order"])
            self.assertEqual(4, len(snapshot.included_sequence_ids))
            self.assertEqual((), snapshot.excluded_sequence_ids)
            snapshot_ids.append(set(snapshot.included_sequence_ids))
            observed.append({
                marker: (created.project_run.run_dir / "inputs" / f"{marker}.fasta").read_bytes()
                for marker in snapshot.markers
            })
        self.assertTrue(snapshot_ids[0].isdisjoint(snapshot_ids[1]))
        self.assertEqual(observed[0], observed[1])
        self.assertEqual(b">Taxon_a\nACGTTCGT\n>Taxon_z\nACGTACGT\n", observed[0]["16S"])

    def test_coi_order_independent_of_project_ids_but_retains_identity(self):
        for name, reverse in (("first", True), ("second", False)):
            store, repo = self.project(name, reverse_ids=reverse)
            for taxon, seq in (("Taxon_z", "ATGAAAATG"), ("Taxon_a", "ATGAAGATG")):
                suffix = "a" if (taxon == "Taxon_z") == reverse else "z"
                repo.add_sequence(marker="COI", sequence=seq, specimen_id=taxon,
                                  taxon_id=taxon, sequence_id=f"{name}_{suffix}")
            created = create_coi_analysis(store, analysis_id="coi",
                                          parameters={"coi": {"genetic_code": 9}})
            rows = (created.project_run.run_dir / "inputs/COI.fasta").read_text().splitlines()
            self.assertEqual(rows[1::2], ["ATGAAGATG", "ATGAAAATG"])
            self.assertEqual({row[1:] for row in rows[::2]},
                             set(created.dataset_snapshot.included_sequence_ids))

    def test_snapshot_without_policy_keeps_original_sequence_id_order_on_reopen(self):
        store, repository = self.project("historical", reverse_ids=True)
        snapshot = repository.create_snapshot(
            analysis_id="old-run", selection_rules={"materialized_header_mode": "taxon_id"},
        )
        self.assertNotIn("materialized_record_order", snapshot.selection_rules)
        inputs = store.project_root / "runs/old-run/inputs"
        materialized = repository.materialize_snapshot(snapshot, inputs)
        expected = b">Taxon_z\nACGTACGT\n>Taxon_a\nACGTTCGT\n"
        self.assertEqual(expected, materialized.marker_files["16S"].read_bytes())
        before = self.files(store.project_root)
        loaded = DatasetSnapshot.from_dict(json.loads(json.dumps(snapshot.to_dict())))
        reopened = repository.materialize_snapshot(loaded, inputs)
        self.assertEqual(materialized, reopened)
        self.assertEqual(expected, reopened.marker_files["16S"].read_bytes())
        self.assertNotIn("materialized_record_order", loaded.selection_rules)
        self.assertEqual(before, self.files(store.project_root))

    def test_unknown_order_is_rejected_before_materialization_writes(self):
        store, repository = self.project("unknown", reverse_ids=True)
        snapshot = repository.create_snapshot(
            analysis_id="unknown-order", selection_rules={
                "materialized_header_mode": "taxon_id",
                "materialized_record_order": "future-unspecified-order",
            },
        )
        inputs = store.project_root / "runs/unknown-order/inputs"
        before = self.files(store.project_root)
        with self.assertRaisesRegex(RepositorySelectionError, "Unsupported materialized_record_order"):
            repository.materialize_snapshot(snapshot, inputs)
        self.assertFalse(inputs.exists())
        self.assertEqual(before, self.files(store.project_root))


if __name__ == "__main__":
    unittest.main()
