from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


REPO_ROOT = Path(__file__).resolve().parents[1]
FIXTURE_ROOT = REPO_ROOT / "tests" / "fixtures" / "workflow_baseline_4gene"
GOLDEN = FIXTURE_ROOT / "golden"
GENERATOR = REPO_ROOT / "tests" / "generate_workflow_baseline_4gene.py"


def file_map(root: Path) -> dict[str, bytes]:
    return {
        path.relative_to(root).as_posix(): path.read_bytes()
        for path in sorted(root.rglob("*"))
        if path.is_file()
    }


class FourGeneWorkflowBaselineTests(unittest.TestCase):
    def test_golden_outputs_regenerate_byte_for_byte(self) -> None:
        expected = file_map(GOLDEN)
        self.assertTrue(expected, "Four-gene golden fixture directory is empty")
        with tempfile.TemporaryDirectory() as temporary_directory:
            regenerated = Path(temporary_directory) / "golden"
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

    def test_allow_missing_and_four_partitions_are_captured(self) -> None:
        info = (GOLDEN / "06_concat" / "combined_multigene_info.txt").read_text(encoding="utf-8")
        self.assertIn("number of partitions: 4", info)
        self.assertIn("total length: 48", info)
        self.assertIn("mode: allow-missing", info)
        with (GOLDEN / "06_concat" / "missing_data.tsv").open(
            encoding="utf-8", newline=""
        ) as handle:
            rows = list(csv.DictReader(handle, delimiter="\t"))
        missing = [row for row in rows if row["status"] == "missing"]
        self.assertEqual(1, len(missing))
        self.assertEqual("Ingroup_taxon", missing[0]["taxon"])
        self.assertEqual("16S", missing[0]["gene"])

    def test_baseline_commands_preserve_current_scientific_settings(self) -> None:
        iqtree = (GOLDEN / "07_iqtree" / "iqtree_command.txt").read_text(encoding="utf-8")
        self.assertIn("-m MFP+MERGE", iqtree)
        self.assertIn("-B 1000", iqtree)
        self.assertIn("-bnni", iqtree)
        self.assertNotIn("-redo", iqtree)
        mrbayes = (
            GOLDEN / "08_mrbayes" / "combined_multigene_mrbayes_block.nex"
        ).read_text(encoding="utf-8")
        self.assertIn("outgroup Outgroup_taxon;", mrbayes)
        self.assertEqual(4, mrbayes.count("lset applyto="))


if __name__ == "__main__":
    unittest.main()
