from __future__ import annotations

import hashlib
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

from arkhe.brand import ARKHE_VERSION

from arkhe.project import ProjectConfig, ProjectStore
from arkhe.provenance_reports import generate_publication_reports
from arkhe.workflow_schema import AnalysisTarget, ResolvedWorkflow, WorkflowSource


ROOT = Path(__file__).resolve().parents[1]


class ArkheBrandTests(unittest.TestCase):
    def run_command(self, *arguments: str, stdin: str = "") -> subprocess.CompletedProcess[str]:
        return subprocess.run(
            [*arguments],
            cwd=ROOT,
            input=stdin,
            text=True,
            capture_output=True,
            check=False,
        )

    def test_new_arkhe_entry_and_version_are_available(self) -> None:
        result = self.run_command(sys.executable, str(ROOT / "arkhe_cli.py"), "--version")
        self.assertEqual(0, result.returncode, result.stderr)
        self.assertIn(f"ARKHE {ARKHE_VERSION}", result.stdout)
        self.assertNotIn("Formerly", result.stdout)

    def test_new_startup_screen_displays_arkhe(self) -> None:
        result = self.run_command(sys.executable, str(ROOT / "arkhe_cli.py"), stdin="0\n")
        self.assertEqual(0, result.returncode, result.stderr)
        self.assertIn("ARKHE phylogenetic workflow", result.stdout)
        self.assertNotIn("old entry point remains", result.stdout)

    def test_legacy_python_package_is_not_available(self) -> None:
        result = self.run_command(
            sys.executable,
            "-c",
            (
                "import importlib.util; "
                "raise SystemExit(importlib.util.find_spec('tree' + 'weaver') is not None)"
            ),
        )
        self.assertEqual(0, result.returncode, result.stderr)

    def test_new_project_uses_arkhe_marker_and_metadata(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            store = ProjectStore(Path(temporary_directory) / "project")
            project = store.create("New")
            self.assertTrue(store.project_marker_file.is_file())
            self.assertFalse(store.legacy_project_marker_file.exists())
            self.assertEqual("ARKHE", project.application_name)
            self.assertEqual(2, project.project_format_version)
            self.assertEqual("ARKHE", json.loads(store.project_marker_file.read_text())["application_name"])

    def test_legacy_project_opens_without_identity_or_file_rewrite(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            root = Path(temporary_directory) / "legacy"
            store = ProjectStore(root)
            project = store.create("Temporary")
            document = project.to_dict()
            for key in ("application_name", "project_format_version", "created_with", "legacy_compatible"):
                document.pop(key)
            store.project_marker_file.unlink()
            store.project_file.write_text(json.dumps(document), encoding="utf-8")
            store.project_yaml_file.write_text(json.dumps(document), encoding="utf-8")
            store.legacy_project_marker_file.write_text(
                json.dumps({"schema_version": 1, "project_id": project.project_id}),
                encoding="utf-8",
            )
            before = hashlib.sha256(store.project_file.read_bytes()).hexdigest()
            opened = store.load()
            self.assertEqual(project.project_id, opened.project_id)
            self.assertEqual("TreeWeaver", opened.application_name)
            self.assertEqual(before, hashlib.sha256(store.project_file.read_bytes()).hexdigest())
            self.assertEqual("ARKHE legacy-compatible project", store.project_format_label)

    def test_explicit_legacy_registration_preserves_project_id_and_runs(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            root = Path(temporary_directory) / "legacy"
            store = ProjectStore(root)
            project = store.create("Legacy")
            run = store.create_run("old-run")
            store.project_marker_file.replace(store.legacy_project_marker_file)
            legacy = project.to_dict()
            legacy.update({"application_name": "TreeWeaver", "project_format_version": 1, "created_with": "TreeWeaver"})
            store.project_file.write_text(json.dumps(legacy), encoding="utf-8")
            migrated = store.migrate_legacy_marker()
            self.assertEqual(project.project_id, migrated.project_id)
            self.assertTrue(store.project_marker_file.is_file())
            self.assertTrue(store.legacy_project_marker_file.is_file())
            self.assertTrue(run.run_dir.is_dir())

    def test_new_workflow_records_arkhe_creator(self) -> None:
        source = WorkflowSource.create("twproj_test", AnalysisTarget.PREPARED_DATA)
        self.assertEqual("ARKHE", source.to_dict()["created_by"])

    def test_new_report_title_displays_arkhe(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            store = ProjectStore(Path(temporary_directory) / "project")
            project = store.create("Report")
            run = store.create_run("run-a")
            source = WorkflowSource.create(project.project_id, AnalysisTarget.PREPARED_DATA)
            workflow = ResolvedWorkflow(source, run.run_id, (), (), (), (), {}, ())
            outputs = generate_publication_reports(store, run.run_dir, workflow)
            self.assertIn("# ARKHE methods draft", outputs["methods_en"].read_text())

    def test_legacy_config_defaults_are_compatible(self) -> None:
        value = ProjectConfig.create("Legacy").to_dict()
        for key in ("application_name", "project_format_version", "created_with", "legacy_compatible"):
            value.pop(key)
        loaded = ProjectConfig.from_dict(value)
        self.assertEqual("TreeWeaver", loaded.application_name)
        self.assertTrue(loaded.legacy_compatible)


if __name__ == "__main__":
    unittest.main()
