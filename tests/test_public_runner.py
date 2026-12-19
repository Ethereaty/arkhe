"""Exercise the example's real create command without any external inference."""
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest


class PublicRunnerTests(unittest.TestCase):
    def test_four_gene_create_uses_supported_cli(self):
        runner = Path(__file__).resolve().parents[1] / "examples/public_4gene/run_validation.py"
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            tool = root / "version-only"
            tool.write_text('#!/bin/sh\n[ "$1" = --version ] || exit 1\necho v1.0\n')
            tool.chmod(0o700)
            subprocess.run([sys.executable, str(runner), "--output-root", tmp,
                            "--mafft", str(tool), "--clipkit", str(tool), "--iqtree", str(tool)],
                           capture_output=True, timeout=60)
            summary = json.loads(next(root.glob("attempt-*/validation_summary.json")).read_text())
            create = next(item for item in summary["commands"] if item["label"] == "analysis-create")
            self.assertEqual(0, create["exit_code"], Path(create["stderr"]).read_text())
            self.assertEqual(20, summary["dataset_snapshot"]["included_sequence_count"])
