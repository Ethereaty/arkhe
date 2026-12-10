from __future__ import annotations

import csv
import hashlib
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


REPO_ROOT = Path(__file__).resolve().parents[1]
BACKUP = REPO_ROOT / "backups" / "pre-audit" / "TreeWeaver.py"
GOLDEN = REPO_ROOT / "tests" / "fixtures" / "golden" / "pre_audit"
GENERATOR = REPO_ROOT / "tests" / "generate_pre_audit_fixtures.py"
EXPECTED_BASELINE_SHA256 = "2712ded3edcdcf598b9abecc5735ed788f0f12aa620ffa649b9510bdd04aa11a"


def sha256_bytes(value: bytes) -> str:
    return hashlib.sha256(value).hexdigest()


def file_map(root: Path) -> dict[str, bytes]:
    return {
        path.relative_to(root).as_posix(): path.read_bytes()
        for path in sorted(root.rglob("*"))
        if path.is_file()
    }


def fasta_content(path: Path) -> list[str]:
    return [
        line.strip()
        for line in path.read_text(encoding="utf-8").splitlines()
        if line.strip()
    ]


class PreAuditProtectionTests(unittest.TestCase):
    def test_backup_matches_pre_audit_tag(self) -> None:
        backup = BACKUP.read_bytes()
        self.assertEqual(EXPECTED_BASELINE_SHA256, sha256_bytes(backup))

    def test_golden_fixtures_regenerate_byte_for_byte(self) -> None:
        expected = file_map(GOLDEN)
        self.assertTrue(expected, "Golden fixture directory is empty")
        with tempfile.TemporaryDirectory() as temporary_directory:
            regenerated = Path(temporary_directory) / "pre_audit"
            subprocess.run(
                [sys.executable, str(GENERATOR), "--output", str(regenerated)],
                cwd=REPO_ROOT,
                check=True,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                text=True,
            )
            self.assertEqual(expected, file_map(regenerated))

    def test_generator_refuses_to_overwrite_golden_directory(self) -> None:
        before = file_map(GOLDEN)
        completed = subprocess.run(
            [sys.executable, str(GENERATOR), "--output", str(GOLDEN)],
            cwd=REPO_ROOT,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
        )
        self.assertNotEqual(0, completed.returncode)
        self.assertIn("Refusing to overwrite", completed.stderr)
        self.assertEqual(before, file_map(GOLDEN))

    def test_manual_codon_references_match_current_untrimmed_output(self) -> None:
        codon_dir = GOLDEN / "05_codon_processing"
        reference_dir = REPO_ROOT / "tests" / "fixtures" / "reference"
        self.assertEqual(
            fasta_content(reference_dir / "COI123_manual.fasta"),
            fasta_content(codon_dir / "COI123_current.fasta"),
        )
        self.assertEqual(
            fasta_content(reference_dir / "COI12_manual.fasta"),
            fasta_content(codon_dir / "COI12_current.fasta"),
        )
        self.assertEqual(
            fasta_content(reference_dir / "COI3_manual.fasta"),
            fasta_content(codon_dir / "COI3_reference_only.fasta"),
        )

    def test_known_pre_audit_mrbayes_model_loss_is_captured(self) -> None:
        without_outgroup = (
            GOLDEN / "08_mrbayes_no_outgroup" / "combined_multigene_mrbayes_block.nex"
        ).read_text(encoding="utf-8")
        with_outgroup = (
            GOLDEN / "08_mrbayes_with_outgroup" / "combined_multigene_mrbayes_block.nex"
        ).read_text(encoding="utf-8")
        self.assertIn("nst=2 rates=gamma", without_outgroup)
        self.assertIn("nst=1 rates=equal", without_outgroup)
        self.assertNotIn("nst=2 rates=gamma", with_outgroup)
        self.assertNotIn("nst=1 rates=equal", with_outgroup)

    def test_known_pre_audit_support_collision_is_captured(self) -> None:
        table_path = (
            GOLDEN
            / "09_final_tree_mismatched_taxa"
            / "ML_BI_support_matching_table.tsv"
        )
        with table_path.open("r", encoding="utf-8", newline="") as handle:
            rows = list(csv.DictReader(handle, delimiter="\t"))
        matched_099 = [
            row for row in rows
            if row["bi_posterior"] == "0.99" and row["matched"] == "yes"
        ]
        self.assertEqual(2, len(matched_099))

    def test_known_pre_audit_reroot_shape_is_captured(self) -> None:
        rooted = (
            GOLDEN / "09_final_tree_reroot" / "rerooted_current.treefile"
        ).read_text(encoding="utf-8")
        self.assertEqual(
            "(Outgroup_taxon:2,(Taxon_A:1,((Taxon_B:4,Taxon_C:5):6)):3);\n",
            rooted,
        )


if __name__ == "__main__":
    unittest.main()
