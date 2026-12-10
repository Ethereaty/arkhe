from __future__ import annotations

import hashlib
import json
import tempfile
import unittest
from pathlib import Path

from arkhe.analysis import (
    AnalysisInstanceConfig,
    DatasetSnapshot,
    LegacyAnalysisConfigAdapter,
    SequenceRecord,
    SpecimenRecord,
)
from arkhe.project import ProjectSchemaError, ProjectStore


def tree_state(root: Path) -> dict[str, tuple[bytes, int]]:
    return {
        path.relative_to(root).as_posix(): (path.read_bytes(), path.stat().st_mtime_ns)
        for path in sorted(root.rglob("*"))
        if path.is_file()
    }


class AnalysisFirstModelTests(unittest.TestCase):
    def setUp(self) -> None:
        self.temporary = tempfile.TemporaryDirectory()
        self.root = Path(self.temporary.name) / "project"
        self.store = ProjectStore(self.root)
        self.project = self.store.create("Compatibility project")

    def tearDown(self) -> None:
        self.temporary.cleanup()

    def snapshot(
        self,
        analysis_id: str,
        *,
        role: str = "ingroup",
    ) -> DatasetSnapshot:
        digest = hashlib.sha256(b"ACGT").hexdigest()
        return DatasetSnapshot.create(
            analysis_id=analysis_id,
            project_id=self.project.project_id,
            included_sequence_ids=("seq_a",),
            excluded_sequence_ids=("seq_rejected",),
            exclusion_reasons={"seq_rejected": "marker_not_selected"},
            selection_rules={
                "marker": ["COI"],
                "role_assignments": {"seq_a": role},
            },
            input_hashes={"seq_a": digest},
            payload_references={
                "seq_a": f"repository/objects/{digest}.fasta",
            },
            markers=("COI",),
            specimen_ids=("specimen_a",),
            taxon_ids=("Taxon_a",),
            repository_revision="repo_revision_1",
            metadata_fingerprints={"specimens": "b" * 64},
        )

    def test_schema1_create_run_document_is_unchanged(self) -> None:
        run = self.store.create_run(
            "legacy-run",
            overrides={"workflow_source": {"analysis_target": "iqtree_only"}},
        )
        document = json.loads(
            (run.run_dir / "run_config.json").read_text(encoding="utf-8")
        )
        self.assertEqual(
            {
                "schema_version",
                "run_id",
                "project_schema_version",
                "project_name",
                "project_snapshot",
                "project_fingerprint",
                "input_dir",
                "overrides",
                "created_at",
                "source",
            },
            set(document),
        )
        self.assertEqual(1, document["schema_version"])
        self.assertNotIn("analysis_id", document)
        self.assertNotIn("dataset_id", document)

    def test_schema1_run_gets_in_memory_analysis_view_without_writes(self) -> None:
        run = self.store.create_run(
            "legacy-coi",
            overrides={
                "workflow_source": {"analysis_target": "coi_exploration"}
            },
        )
        before = tree_state(self.root)

        opened = self.store.open_analysis(run.run_id)
        summaries = self.store.list_analyses()

        self.assertEqual(before, tree_state(self.root))
        self.assertIsInstance(
            opened.analysis_config,
            LegacyAnalysisConfigAdapter,
        )
        self.assertEqual("legacy-coi", opened.analysis_id)
        self.assertEqual("coi_barcode", opened.analysis_type)
        self.assertEqual("full", opened.analysis_goal)
        self.assertTrue(opened.dataset_id.startswith("legacyds_"))
        self.assertFalse(
            (opened.run_dir / "dataset_snapshot.json").exists()
        )
        summary = next(item for item in summaries if item.run_id == "legacy-coi")
        self.assertEqual("legacy-coi", summary.analysis_id)
        self.assertEqual("coi_barcode", summary.analysis_type)

    def test_create_and_open_schema2_analysis_instance(self) -> None:
        snapshot = self.snapshot("coi-analysis")
        analysis = self.store.create_analysis(
            snapshot,
            analysis_type="coi_barcode",
            analysis_goal="integrated_barcode",
            workflow_id="workflow_coi_v2",
            parameters={
                "coi": {
                    "modules": {
                        "genetic_distance": ["p_distance", "k2p"],
                        "species_delimitation": ["asap"],
                    }
                }
            },
            overrides={"run_mode": "full_auto"},
        )
        run_document = json.loads(
            (analysis.run_dir / "run_config.json").read_text(encoding="utf-8")
        )
        dataset_document = json.loads(
            (analysis.run_dir / "dataset_snapshot.json").read_text(encoding="utf-8")
        )
        self.assertEqual(2, run_document["schema_version"])
        self.assertEqual("coi-analysis", run_document["analysis_id"])
        self.assertEqual("coi-analysis", run_document["run_id"])
        self.assertEqual(snapshot.dataset_id, run_document["dataset_id"])
        self.assertEqual(snapshot.dataset_hash, run_document["dataset_hash"])
        self.assertEqual(snapshot.dataset_id, dataset_document["dataset_id"])
        self.assertTrue((analysis.run_dir / "inputs").is_dir())

        before = tree_state(self.root)
        opened = self.store.open_analysis("coi-analysis")
        self.assertEqual(before, tree_state(self.root))
        self.assertIsInstance(opened.config, AnalysisInstanceConfig)
        self.assertEqual(snapshot, opened.dataset_snapshot)
        self.assertEqual("coi_barcode", opened.analysis_type)
        self.assertEqual("integrated_barcode", opened.analysis_goal)
        self.assertEqual("READY", opened.status)
        self.assertEqual(
            analysis.run_dir / "artifact_registry.json",
            opened.artifacts["registry"],
        )
        self.assertEqual(analysis.run_dir / "logs", opened.logs["directory"])

    def test_dataset_tampering_is_rejected_on_open(self) -> None:
        analysis = self.store.create_analysis(
            self.snapshot("tampered-analysis"),
            analysis_type="coi_barcode",
            analysis_goal="qc",
            workflow_id="workflow_qc_v2",
            parameters={"coi": {"modules": {"marker_qc": True}}},
        )
        dataset_path = analysis.run_dir / "dataset_snapshot.json"
        document = json.loads(dataset_path.read_text(encoding="utf-8"))
        document["selection_rules"]["marker"] = ["28S"]
        dataset_path.write_text(
            json.dumps(document, indent=2, sort_keys=True) + "\n",
            encoding="utf-8",
        )

        with self.assertRaisesRegex(
            ProjectSchemaError,
            "snapshot_integrity_hash mismatch",
        ):
            self.store.open_analysis("tampered-analysis")

    def test_dataset_and_analysis_identity_must_match(self) -> None:
        with self.assertRaisesRegex(
            ProjectSchemaError,
            "does not match the requested analysis_id",
        ):
            self.store.create_analysis(
                self.snapshot("snapshot-id"),
                analysis_id="different-id",
                analysis_type="coi_barcode",
                analysis_goal="qc",
                workflow_id="workflow_qc_v2",
                parameters={},
            )
        self.assertFalse((self.root / "runs" / "different-id").exists())

    def test_excluded_sequence_requires_reason(self) -> None:
        with self.assertRaisesRegex(ValueError, "requires an exclusion reason"):
            DatasetSnapshot.create(
                analysis_id="missing-reason",
                project_id=self.project.project_id,
                included_sequence_ids=("seq_a",),
                excluded_sequence_ids=("seq_b",),
                input_hashes={"seq_a": "a" * 64},
                payload_references={"seq_a": "repository/objects/a.fasta"},
                markers=("COI",),
            )

    def test_roles_change_dataset_hash_but_not_dataset_identity_rules(self) -> None:
        ingroup = self.snapshot("role-a", role="ingroup")
        outgroup = self.snapshot("role-b", role="outgroup")
        self.assertNotEqual(ingroup.dataset_id, outgroup.dataset_id)
        self.assertNotEqual(ingroup.dataset_hash, outgroup.dataset_hash)

    def test_distinct_specimens_can_share_identical_sequence_payload(self) -> None:
        digest = hashlib.sha256(b"ACGT").hexdigest()
        first_specimen = SpecimenRecord(
            specimen_id="specimen_1",
            taxon_id="Taxon_a",
            display_name="Taxon a voucher 1",
            voucher="V1",
            identity_status="verified",
        )
        second_specimen = SpecimenRecord(
            specimen_id="specimen_2",
            taxon_id="Taxon_a",
            display_name="Taxon a voucher 2",
            voucher="V2",
            identity_status="verified",
        )
        first = SequenceRecord(
            sequence_id="sequence_1",
            specimen_id=first_specimen.specimen_id,
            taxon_id="Taxon_a",
            marker="COI",
            sequence_hash=digest,
            payload_path=f"repository/objects/{digest}.fasta",
            length=4,
        )
        second = SequenceRecord(
            sequence_id="sequence_2",
            specimen_id=second_specimen.specimen_id,
            taxon_id="Taxon_a",
            marker="COI",
            sequence_hash=digest,
            payload_path=f"repository/objects/{digest}.fasta",
            length=4,
        )
        self.assertNotEqual(first.sequence_id, second.sequence_id)
        self.assertEqual(first.sequence_hash, second.sequence_hash)
        self.assertEqual(first.payload_path, second.payload_path)


if __name__ == "__main__":
    unittest.main()
