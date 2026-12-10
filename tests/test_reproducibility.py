from __future__ import annotations

import hashlib
import importlib.util
import json
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


REPO_ROOT = Path(__file__).resolve().parents[1]
ARKHE_APPLICATION = REPO_ROOT / "arkhe" / "application.py"


def load_treeweaver():
    module_name = "treeweaver_stage6_test"
    spec = importlib.util.spec_from_file_location(module_name, ARKHE_APPLICATION)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"Cannot load {ARKHE_APPLICATION}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[module_name] = module
    spec.loader.exec_module(module)
    return module


class ReproducibilityTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.treeweaver = load_treeweaver()

    def make_context(self, root: Path, run_id: str):
        input_dir = root / "input"
        input_dir.mkdir(parents=True)
        context = self.treeweaver.ProjectContext.create(
            root / "project",
            input_dir,
            run_id=run_id,
        )
        context.ensure_run_directories()
        self.treeweaver.activate_project_context(context)
        return context

    def make_config(self, context):
        return {
            "raw_fasta_dir": str(context.input_dir),
            "output_dir": str(context.project_root),
            "mafft_command": sys.executable,
            "trim_command": sys.executable,
            "iqtree_command": sys.executable,
            "mrbayes_command": sys.executable,
        }

    def test_manifest_records_hashes_commands_versions_seed_times_and_exit(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            root = Path(temporary_directory)
            context = self.make_context(root, "manifest-test")
            input_file = context.input_dir / "input.fasta"
            input_file.write_text(">A\nACGT\n", encoding="utf-8")
            input_hash = hashlib.sha256(input_file.read_bytes()).hexdigest()
            config = self.make_config(context)
            self.treeweaver.initialize_manifest(config)

            output_file = context.run_dir / "result.tree"
            output_file.write_text("(A:1,B:1);\n", encoding="utf-8")
            output_hash = hashlib.sha256(output_file.read_bytes()).hexdigest()
            command = [sys.executable, "analysis.py", "-seed", "12345"]
            self.treeweaver.record_manifest_command(
                "test-tool",
                command,
                "2026-01-01T00:00:00+00:00",
                "2026-01-01T00:00:01+00:00",
                0,
                [output_file],
                "test-tool 1.0",
            )
            self.treeweaver.finalize_manifest()
            manifest = json.loads(self.treeweaver.MANIFEST_FILE.read_text(encoding="utf-8"))

        input_entry = manifest["input_files"][str(input_file.resolve())]
        self.assertEqual(input_hash, input_entry["sha256"])
        self.assertEqual(self.treeweaver.ARKHE_SOFTWARE_VERSION, manifest["arkhe"]["version"])
        self.assertNotIn("treeweaver", manifest)
        self.assertEqual(command, manifest["commands"][0]["argv"])
        self.assertEqual(["12345"], manifest["commands"][0]["random_seed"])
        self.assertEqual(0, manifest["commands"][0]["exit_code"])
        self.assertEqual("test-tool 1.0", manifest["software_versions"]["test-tool"])
        self.assertIsNotNone(manifest["start_time"])
        self.assertIsNotNone(manifest["end_time"])
        self.assertEqual(
            output_hash,
            manifest["output_files"][str(output_file.resolve())]["sha256"],
        )

    def test_preflight_checks_tools_permissions_and_config_without_mutation(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            root = Path(temporary_directory)
            context = self.make_context(root, "preflight-test")
            config = self.make_config(context)
            self.treeweaver.initialize_manifest(config)
            manifest_before = hashlib.sha256(self.treeweaver.MANIFEST_FILE.read_bytes()).hexdigest()
            result = self.treeweaver.run_preflight(config)

            self.assertFalse(result["environment_modified"])
            self.assertTrue(result["python"]["compatible"])
            self.assertTrue(all(item["available"] for item in result["external_tools"].values()))
            self.assertTrue(all(item["writable"] for item in result["directories"].values()))
            self.assertFalse(self.treeweaver.PREFLIGHT_JSON_FILE.exists())
            self.assertFalse(self.treeweaver.PREFLIGHT_REPORT_FILE.exists())
            self.assertEqual(
                manifest_before,
                hashlib.sha256(self.treeweaver.MANIFEST_FILE.read_bytes()).hexdigest(),
            )

    def test_preflight_cli_is_noninteractive_and_creates_no_run(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            root = Path(temporary_directory)
            project_root = root / "project"
            input_dir = root / "input"
            launch_dir = root / "launch"
            input_dir.mkdir()
            launch_dir.mkdir()
            environment = os.environ.copy()
            environment["TREEWEAVER_CONFIG_HOME"] = str(root / "config-home")
            completed = subprocess.run(
                [
                    sys.executable,
                    str(ARKHE_APPLICATION),
                    "--project-root",
                    str(project_root),
                    "--input-dir",
                    str(input_dir),
                    "--run-id",
                    "preflight-cli",
                    "--preflight",
                ],
                cwd=launch_dir,
                env=environment,
                text=True,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                timeout=30,
            )
            self.assertIn(completed.returncode, {0, 1}, completed.stderr)
            self.assertIn("ARKHE environment check", completed.stdout)
            self.assertFalse(project_root.exists())
            self.assertEqual([], list(launch_dir.iterdir()))


if __name__ == "__main__":
    unittest.main()
