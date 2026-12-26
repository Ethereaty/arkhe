from __future__ import annotations

import hashlib
import importlib
import json
import os
import re
import stat
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from arkhe import application as arkhe_core
from arkhe.project import ProjectStore
from arkhe.provenance_reports import generate_publication_reports
from arkhe.workflow_schema import AnalysisTarget, ResolvedWorkflow, WorkflowSource
from arkhe.artifact_registry import ArtifactRegistry
from arkhe.artifacts import ArtifactClass
from arkhe.project import default_registry_path


ROOT = Path(__file__).resolve().parents[1]
HISTORICAL_HASH_FIXTURE = (
    ROOT / "tests" / "fixtures" / "phase5_7_historical_validation_hashes.json"
)


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def historical_content_manifest(directory: Path) -> tuple[int, str]:
    records: list[tuple[str, str]] = []
    for path in directory.rglob("*"):
        if path.name == ".DS_Store":
            continue
        if stat.S_ISREG(path.lstat().st_mode):
            records.append((path.relative_to(directory).as_posix(), sha256(path)))
    payload = "".join(
        f"{relative_path}\0{digest}\n"
        for relative_path, digest in sorted(records)
    ).encode("utf-8")
    return len(records), hashlib.sha256(payload).hexdigest()


class Phase57NamingMigrationTests(unittest.TestCase):
    def test_completed_report_is_refreshed_after_executor_finalizes_status(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            store = ProjectStore(Path(temporary_directory) / "project")
            project = store.create("Report finalization")
            run = store.create_run("run-a")
            source = WorkflowSource.create(
                project.project_id,
                AnalysisTarget.PREPARED_DATA,
            )
            workflow = ResolvedWorkflow(
                source,
                run.run_id,
                (arkhe_core.REPORT,),
                (),
                (),
                (),
                {},
                (),
            )

            class Adapter:
                def write(self, _message: str) -> None:
                    pass

            with patch.object(
                arkhe_core,
                "generate_publication_reports",
            ) as generate:
                arkhe_core._refresh_finalized_publication_report(
                    store,
                    run,
                    workflow,
                    {
                        "steps": {
                            arkhe_core.REPORT: {
                                "state": arkhe_core.ExecutionState.COMPLETED.value
                            }
                        }
                    },
                    Adapter(),
                )

            generate.assert_called_once_with(store, run.run_dir, workflow)

    def test_matching_final_report_snapshot_is_not_rewritten(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            store = ProjectStore(Path(temporary_directory) / "project")
            project = store.create("Stable report")
            run = store.create_run("run-a")
            source = WorkflowSource.create(
                project.project_id,
                AnalysisTarget.PREPARED_DATA,
            )
            workflow = ResolvedWorkflow(
                source,
                run.run_id,
                (arkhe_core.REPORT,),
                (),
                (),
                (),
                {},
                (),
            )
            report_record = {
                "state": arkhe_core.ExecutionState.COMPLETED.value,
                "started_at": "2026-01-01T00:00:00.000+00:00",
                "ended_at": "2026-01-01T00:00:00.250+00:00",
                "duration_seconds": 0.25,
            }
            reports = run.run_dir / "reports"
            reports.mkdir()
            (reports / "reproducibility_report.json").write_text(
                json.dumps(
                    {
                        "timing": {
                            "per_step": [
                                {
                                    "step": arkhe_core.REPORT,
                                    **report_record,
                                    "attempts": 1,
                                }
                            ]
                        }
                    }
                ),
                encoding="utf-8",
            )

            class Adapter:
                def write(self, _message: str) -> None:
                    pass

            with patch.object(
                arkhe_core,
                "generate_publication_reports",
            ) as generate:
                arkhe_core._refresh_finalized_publication_report(
                    store,
                    run,
                    workflow,
                    {"steps": {arkhe_core.REPORT: report_record}},
                    Adapter(),
                )

            generate.assert_not_called()

    def test_new_project_machine_files_do_not_use_legacy_brand(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            store = ProjectStore(Path(temporary_directory) / "project")
            store.create("New project")
            generated = (
                store.project_file,
                store.project_marker_file,
            )
            self.assertTrue(all(path.is_file() for path in generated))
            self.assertFalse(store.project_yaml_file.exists())
            self.assertFalse(store.legacy_project_marker_file.exists())
            for path in generated:
                self.assertNotIn("TreeWeaver", path.read_text(encoding="utf-8"))
                self.assertNotIn("treeweaver", path.read_text(encoding="utf-8"))

    def test_new_report_title_is_arkhe(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            store = ProjectStore(Path(temporary_directory) / "project")
            project = store.create("Report")
            run = store.create_run("run-a")
            source = WorkflowSource.create(project.project_id, AnalysisTarget.PREPARED_DATA)
            workflow = ResolvedWorkflow(source, run.run_id, (), (), (), (), {}, ())
            outputs = generate_publication_reports(store, run.run_dir, workflow)
            report = outputs["methods_en"].read_text(encoding="utf-8")
            self.assertTrue(report.startswith("# ARKHE methods draft"))

    def test_legacy_marker_project_opens_without_rewrite(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            store = ProjectStore(Path(temporary_directory) / "legacy")
            project = store.create("Legacy")
            document = project.to_dict()
            for key in (
                "application_name",
                "project_format_version",
                "created_with",
                "legacy_compatible",
            ):
                document.pop(key)
            store.project_file.write_text(json.dumps(document), encoding="utf-8")
            store.project_yaml_file.write_text(json.dumps(document), encoding="utf-8")
            store.project_marker_file.unlink()
            store.legacy_project_marker_file.write_text(
                json.dumps({"schema_version": 1, "project_id": project.project_id}),
                encoding="utf-8",
            )
            before = sha256(store.project_file)
            opened = store.load()
            self.assertEqual(project.project_id, opened.project_id)
            self.assertEqual("TreeWeaver", opened.application_name)
            self.assertEqual(before, sha256(store.project_file))

    def test_explicit_migration_preserves_project_id_and_records_schema(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            store = ProjectStore(Path(temporary_directory) / "legacy")
            project = store.create("Legacy")
            run = store.create_run("old-run")
            store.project_marker_file.replace(store.legacy_project_marker_file)
            legacy = project.to_dict()
            legacy.update(
                {
                    "application_name": "TreeWeaver",
                    "project_format_version": 1,
                    "created_with": "TreeWeaver",
                }
            )
            store.project_file.write_text(json.dumps(legacy), encoding="utf-8")
            migrated = store.migrate_legacy_marker()
            self.assertEqual(project.project_id, migrated.project_id)
            self.assertTrue(run.run_dir.is_dir())
            self.assertEqual(
                {"from": "treeweaver", "to": "arkhe"},
                {
                    "from": migrated.schema_migration["from"],
                    "to": migrated.schema_migration["to"],
                },
            )
            backups = list(
                (store.project_root / "backups" / "migrations").glob(
                    "*/backup_manifest.json"
                )
            )
            self.assertEqual(1, len(backups))
            backup = json.loads(backups[0].read_text(encoding="utf-8"))
            self.assertTrue(
                any(item["source"] == "project.json" for item in backup["files"])
            )

    def test_legacy_artifact_id_and_output_hash_survive_load_save(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            store = ProjectStore(Path(temporary_directory) / "project")
            project = store.create("Artifacts")
            run = store.create_run("legacy-run")
            output = run.run_dir / "legacy-result.txt"
            output.write_text("immutable historical result\n", encoding="utf-8")
            registry = ArtifactRegistry(
                store.project_root,
                run.run_id,
                project_id=project.project_id,
            )
            artifact = registry.register_file(
                output,
                "report",
                ArtifactClass.AUDIT,
                "legacy-step",
                source="treeweaver",
            )
            registry.save()
            artifact_id = artifact.artifact_id
            output_hash = artifact.output_hash
            loaded = ArtifactRegistry.load(
                store.project_root,
                run.run_id,
                project_id=project.project_id,
            )
            loaded.save()
            reloaded = ArtifactRegistry.load(
                store.project_root,
                run.run_id,
                project_id=project.project_id,
            ).artifacts[0]
            self.assertEqual(artifact_id, reloaded.artifact_id)
            self.assertEqual(output_hash, reloaded.output_hash)
            self.assertEqual("treeweaver", reloaded.source)
            self.assertEqual(output_hash, sha256(output))

    def test_new_artifact_source_is_arkhe(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            store = ProjectStore(Path(temporary_directory) / "project")
            project = store.create("Artifacts")
            run = store.create_run("run-a")
            output = run.run_dir / "report.txt"
            output.write_text("new result\n", encoding="utf-8")
            registry = ArtifactRegistry(
                store.project_root,
                run.run_id,
                project_id=project.project_id,
            )
            artifact = registry.register_file(
                output,
                "report",
                ArtifactClass.AUDIT,
                "new-step",
            )
            self.assertEqual("arkhe", artifact.source)

    def test_arkhe_entry_point_runs_without_legacy_notice(self) -> None:
        completed = subprocess.run(
            [sys.executable, str(ROOT / "arkhe_cli.py")],
            cwd=ROOT,
            input="0\n",
            text=True,
            capture_output=True,
            check=False,
            timeout=30,
        )
        self.assertEqual(0, completed.returncode, completed.stderr)
        self.assertNotIn("This entry point is kept for compatibility.", completed.stdout)
        self.assertIn("ARKHE phylogenetic workflow", completed.stdout)

    def test_legacy_manifest_field_is_read(self) -> None:
        record = arkhe_core.manifest_application_record(
            {"treeweaver": {"version": "TreeWeaver-legacy", "git_revision": "abc"}}
        )
        self.assertEqual("TreeWeaver-legacy", record["version"])
        self.assertEqual("abc", record["git_revision"])

    def test_new_manifest_uses_only_arkhe_field(self) -> None:
        manifest = arkhe_core.make_manifest_document({})
        self.assertIn("arkhe", manifest)
        self.assertNotIn("treeweaver", manifest)
        self.assertTrue(str(manifest["arkhe"]["version"]).startswith("ARKHE-"))

    def test_arkhe_package_is_native_and_legacy_package_is_absent(self) -> None:
        arkhe_project = importlib.import_module("arkhe.project")
        arkhe_schema = importlib.import_module("arkhe.workflow_schema")
        self.assertIs(ProjectStore, arkhe_project.ProjectStore)
        self.assertIs(WorkflowSource, arkhe_schema.WorkflowSource)
        with self.assertRaises(ModuleNotFoundError):
            __import__("tree" + "weaver")

    def test_new_config_home_precedes_legacy_fallback(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            root = Path(temporary_directory)
            with patch.dict(
                os.environ,
                {
                    "ARKHE_CONFIG_HOME": str(root / "arkhe"),
                    "TREEWEAVER_CONFIG_HOME": str(root / "legacy"),
                },
                clear=False,
            ):
                self.assertEqual(
                    (root / "arkhe" / "recent_projects.json").resolve(),
                    default_registry_path(),
                )
            with patch.dict(
                os.environ,
                {"TREEWEAVER_CONFIG_HOME": str(root / "legacy")},
                clear=False,
            ):
                os.environ.pop("ARKHE_CONFIG_HOME", None)
                self.assertEqual(
                    (root / "legacy" / "recent_projects.json").resolve(),
                    default_registry_path(),
                )

    def test_readmes_reserve_legacy_name_for_the_prototype_link(self) -> None:
        prototype = (
            "[TreeWeaver](https://github.com/Ethereaty/arkhe/tree/"
            "66b22ffacaec662f47d80502ccd8e7cd106a7db0)"
        )
        for filename in ("README.md", "README.zh-CN.md"):
            with self.subTest(filename=filename):
                readme = (ROOT / filename).read_text(encoding="utf-8")
                self.assertIn("ARKHE", readme.lstrip().splitlines()[0])
                self.assertEqual(["# ARKHE"], re.findall(r"^# .*", readme, re.MULTILINE))
                intro = readme.partition("\n# ARKHE\n")[2].partition("\n## ")[0]
                self.assertIn(prototype, intro)
                self.assertNotIn("treeweaver", readme.replace(prototype, "", 1).casefold())

    def test_tutorial_uses_arkhe_commands_and_marker(self) -> None:
        tutorial = (ROOT / "ARKHE_中文使用教程.txt").read_text(encoding="utf-8")
        self.assertIn("arkhe --help", tutorial)
        self.assertIn("arkhe preflight", tutorial)
        self.assertNotIn("python3 arkhe_cli.py", tutorial)
        self.assertNotIn("TreeWeaver.py", tutorial)
        self.assertNotIn(".treeweaver_project", tutorial)
        self.assertNotIn("TreeWeaver", tutorial)

    def test_markdown_tutorial_stays_local_and_readme_stays_english(self) -> None:
        tutorial_path = ROOT / "ARKHE_中文使用教程.md"
        tutorial = tutorial_path.read_text(encoding="utf-8")
        readme = (ROOT / "README.md").read_text(encoding="utf-8")
        self.assertTrue(tutorial.startswith("# ARKHE 中文使用教程"))
        self.assertNotIn("ARKHE_中文使用教程", readme)
        self.assertIsNone(re.search(r"[\u4e00-\u9fff]", readme))
        self.assertIn("```bash", tutorial)
        self.assertIn("| `taxon_id` |", tutorial)
        self.assertNotIn("TreeWeaver", tutorial)
        self.assertNotIn(".treeweaver_project", tutorial)

    def test_phylo_config_contains_no_stale_legacy_path(self) -> None:
        config_path = ROOT / "phylo_config.json"
        text = config_path.read_text(encoding="utf-8")
        config = json.loads(text)
        self.assertNotIn("TreeWeaver", text)
        self.assertNotIn("treeweaver", text)
        self.assertNotIn("\\", text)
        self.assertEqual("input", config["raw_fasta_dir"])
        self.assertEqual(".", config["output_dir"])

    def test_historical_validation_regular_files_match_phase_start(self) -> None:
        expected = json.loads(HISTORICAL_HASH_FIXTURE.read_text(encoding="utf-8"))
        validation_parent = ROOT.parents[1] / "脚本开发"
        if not validation_parent.is_dir():
            self.skipTest("historical acceptance directories are not present")
        for directory_name, baseline in expected.items():
            with self.subTest(directory=directory_name):
                directory = validation_parent / directory_name
                self.assertTrue(directory.is_dir(), directory)
                count, digest = historical_content_manifest(directory)
                self.assertEqual(baseline["regular_file_count"], count)
                self.assertEqual(baseline["content_manifest_sha256"], digest)


if __name__ == "__main__":
    unittest.main()
