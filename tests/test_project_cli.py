from __future__ import annotations

import hashlib
import json
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from arkhe import application as arkhe_application
from arkhe.cli_adapter import ApplicationExitRequested, ConsoleAdapter
from arkhe.project import ProjectStore
from arkhe.taxa import TaxonRecord, write_taxa_tsv


REPO_ROOT = Path(__file__).resolve().parents[1]
ARKHE_CLI = REPO_ROOT / "arkhe_cli.py"


def file_hashes(root: Path) -> dict[str, str]:
    return {
        path.relative_to(root).as_posix(): hashlib.sha256(path.read_bytes()).hexdigest()
        for path in sorted(root.rglob("*"))
        if path.is_file()
    }


class ProjectMenuErrorBoundaryTests(unittest.TestCase):
    def test_global_exit_bypasses_legacy_step_error_handler(self) -> None:
        def request_exit() -> None:
            raise ApplicationExitRequested("exit")

        with patch.object(
            arkhe_application,
            "get_menu_actions",
            return_value={"1": request_exit},
        ), patch.object(
            arkhe_application,
            "get_menu_action_names",
            return_value={"1": "test step"},
        ), patch.object(arkhe_application, "log_event"):
            with self.assertRaises(ApplicationExitRequested):
                arkhe_application.execute_pipeline_menu_action("1")

    def test_unexpected_operation_error_reopens_same_project_dashboard(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            store = ProjectStore(Path(temporary_directory) / "project")
            store.create("Recovery")
            output: list[str] = []
            adapter = ConsoleAdapter(input_fn=lambda _prompt: "0", output_fn=output.append, language="zh-CN")

            with patch.object(
                arkhe_application,
                "run_project_menu",
                side_effect=(RuntimeError("step exploded"), None),
            ) as project_menu:
                arkhe_application.run_project_menu_resilient(store, adapter)

            self.assertEqual(2, project_menu.call_count)
            self.assertTrue(any("当前操作失败" in line for line in output))
            self.assertTrue(any("不返回启动第一步" in line for line in output))

    def test_global_exit_is_not_treated_as_a_project_operation_error(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            store = ProjectStore(Path(temporary_directory) / "project")
            store.create("Exit")
            adapter = ConsoleAdapter(input_fn=lambda _prompt: "q")
            with patch.object(
                arkhe_application,
                "run_project_menu",
                side_effect=ApplicationExitRequested("q"),
            ), self.assertRaises(ApplicationExitRequested):
                arkhe_application.run_project_menu_resilient(store, adapter)


class ProjectCommandLineTests(unittest.TestCase):
    def run_arkhe(
        self,
        root: Path,
        arguments: list[str],
        user_input: str = "",
    ) -> subprocess.CompletedProcess[str]:
        launch_dir = root / "launch"
        launch_dir.mkdir(exist_ok=True)
        environment = os.environ.copy()
        environment["TREEWEAVER_CONFIG_HOME"] = str(root / "config-home")
        environment["ARKHE_LEGACY_UI"] = "1"
        environment["ARKHE_PROJECT_HOME"] = str(root)
        environment["ARKHE_LANGUAGE"] = "zh-CN"
        environment["PYTHONDONTWRITEBYTECODE"] = "1"
        return subprocess.run(
            [sys.executable, str(ARKHE_CLI), *arguments],
            cwd=launch_dir,
            env=environment,
            input=user_input,
            text=True,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            timeout=20,
        )

    def create_run(
        self,
        root: Path,
        project_root: Path,
        run_id: str,
    ) -> subprocess.CompletedProcess[str]:
        input_dir = project_root / "input"
        input_dir.mkdir(parents=True, exist_ok=True)
        return self.run_arkhe(
            root,
            [
                "--project-root",
                str(project_root),
                "--input-dir",
                str(input_dir),
                "--run-id",
                run_id,
                "--project-name",
                "FourGeneProject",
            ],
            "14\n",
        )

    def test_new_launch_writes_project_and_immutable_run_snapshot(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            root = Path(temporary_directory)
            project_root = root / "project"
            completed = self.create_run(root, project_root, "run-a")
            self.assertEqual(0, completed.returncode, completed.stderr)

            project = json.loads((project_root / "project.json").read_text(encoding="utf-8"))
            run_config = json.loads(
                (project_root / "runs" / "run-a" / "run_config.json").read_text(
                    encoding="utf-8"
                )
            )
            self.assertEqual("FourGeneProject", project["project_name"])
            self.assertEqual("run-a", project["last_run_id"])
            self.assertEqual(["COI", "16S", "18S", "28S"], [
                gene["gene_name"] for gene in project["genes"]
            ])
            self.assertEqual("input", run_config["input_dir"])
            self.assertEqual("FourGeneProject", run_config["project_snapshot"]["project_name"])
            self.assertTrue((project_root / "runs" / "run-a" / "status.json").is_file())
            self.assertTrue((project_root / "runs" / "run-a" / "manifest.json").is_file())

    def test_no_argument_launcher_exits_without_creating_project_or_run(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            root = Path(temporary_directory)
            completed = self.run_arkhe(root, [], "0\n")
            self.assertEqual(0, completed.returncode, completed.stderr)
            self.assertIn("请选择运行方式", completed.stdout)
            self.assertIn("1. 半自动模式", completed.stdout)
            self.assertNotIn("新建 TreeWeaver 项目", completed.stdout)
            self.assertFalse((root / "config-home").exists())
            self.assertFalse((root / "launch" / "runs").exists())

    def test_q_exits_launcher_cleanly_without_traceback(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            root = Path(temporary_directory)
            for command in ("q", "exit"):
                with self.subTest(command=command):
                    completed = self.run_arkhe(root, [], f"{command}\n")
                    self.assertEqual(0, completed.returncode, completed.stderr)
                    self.assertIn("已退出 ARKHE", completed.stdout)
                    self.assertNotIn("Traceback", completed.stdout + completed.stderr)
            self.assertFalse((root / "launch" / "runs").exists())

    def test_launcher_creates_project_without_unconditional_run(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            root = Path(temporary_directory)
            project_root = root / "MenuProject"
            source = root / "coi.fasta"
            source.write_text(">Taxon_A\nATGATG\n", encoding="utf-8")
            completed = self.run_arkhe(
                root,
                [],
                f"1\n1\nMenuProject\n2\n{source}\n\n\n\n0\n0\n0\n",
            )
            self.assertEqual(0, completed.returncode, completed.stderr)
            project = json.loads(
                (project_root / "project.json").read_text(encoding="utf-8")
            )
            self.assertEqual("MenuProject", project["project_name"])
            self.assertIsNone(project["last_run_id"])
            self.assertEqual([], list((project_root / "runs").iterdir()))
            self.assertTrue(project["project_id"].startswith("arkheproj_"))
            self.assertTrue((project_root / ".arkhe_project").is_file())
            self.assertFalse((project_root / "project.yaml").exists())

    def test_launcher_standardizes_selected_local_fasta_during_project_creation(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            root = Path(temporary_directory)
            source = root / "newco1.fa"
            source.write_text(">Focal-1 local specimen\natgatg\n", encoding="utf-8")
            source_hash = hashlib.sha256(source.read_bytes()).hexdigest()
            project_root = root / "LocalMenu"
            completed = self.run_arkhe(
                root,
                [],
                (
                    f"1\n1\nLocalMenu\n2\n{source}\n"
                    "\n\n\n\n0\n0\n0\n"
                ),
            )
            self.assertEqual(0, completed.returncode, completed.stderr)
            standardized = project_root / "input" / "raw" / "COI.fasta"
            self.assertEqual(">Focal_1\nATGATG\n", standardized.read_text(encoding="utf-8"))
            self.assertEqual(source_hash, hashlib.sha256(source.read_bytes()).hexdigest())
            self.assertTrue(any((project_root / "input" / "original").iterdir()))
            self.assertEqual([], list((project_root / "runs").iterdir()))

    def test_full_auto_persists_one_confirmed_resolved_task_without_reprompting(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            root = Path(temporary_directory)
            project_root = root / "project"
            store = ProjectStore(project_root)
            store.create("FullAuto")
            for gene in ("COI", "16S", "18S", "28S"):
                (project_root / "input" / f"{gene}.fasta").write_text(
                    ">Taxon_A\nATGATG\n",
                    encoding="utf-8",
                )
            completed = self.run_arkhe(
                root,
                [],
                "2\n2\n../project\n2\n3\n1\n1\n9\n1\n1\n\ny\n0\n0\n0\n",
            )
            self.assertEqual(0, completed.returncode, completed.stderr)
            runs = list((project_root / "runs").iterdir())
            self.assertEqual(1, len(runs))
            run_config = json.loads((runs[0] / "run_config.json").read_text(encoding="utf-8"))
            self.assertEqual(
                "iqtree_only",
                run_config["overrides"]["workflow_source"]["analysis_target"],
            )
            self.assertTrue((runs[0] / "resolved_workflow.json").is_file())
            self.assertTrue((runs[0] / "workflow.original.yaml").is_file())
            self.assertTrue((runs[0] / "workflow.resolved.json").is_file())
            self.assertTrue(any((project_root / "workflows").iterdir()))
            self.assertIn("不会再次询问已确定参数", completed.stdout)

    def test_launcher_open_is_read_only_until_run_is_explicitly_selected(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            root = Path(temporary_directory)
            project_root = root / "project"
            store = ProjectStore(project_root)
            store.create("ExistingProject")
            store.create_run("existing-run")
            before = file_hashes(project_root)

            opened = self.run_arkhe(
                root,
                [],
                "1\n2\n../project\n0\n0\n0\n",
            )
            self.assertEqual(0, opened.returncode, opened.stderr)
            self.assertIn("项目: ExistingProject", opened.stdout)
            self.assertIn("当前分析: existing-run", opened.stdout)
            self.assertEqual(before, file_hashes(project_root))
            self.assertFalse((project_root / "runs" / "existing-run" / "status.json").exists())

    def test_launcher_continue_last_run_does_not_create_another_run(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            root = Path(temporary_directory)
            project_root = root / "project"
            first = self.create_run(root, project_root, "run-a")
            self.assertEqual(0, first.returncode, first.stderr)
            run_config_path = project_root / "runs" / "run-a" / "run_config.json"
            before = hashlib.sha256(run_config_path.read_bytes()).hexdigest()

            resumed = self.run_arkhe(root, [], "1\n3\n1\n0\n0\n0\n")
            self.assertEqual(0, resumed.returncode, resumed.stderr)
            self.assertIn("当前分析: run-a", resumed.stdout)
            self.assertEqual(
                ["run-a"],
                [path.name for path in (project_root / "runs").iterdir()],
            )
            self.assertEqual(before, hashlib.sha256(run_config_path.read_bytes()).hexdigest())

    def test_launcher_project_rename_preserves_historical_run_snapshot(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            root = Path(temporary_directory)
            project_root = root / "project"
            first = self.create_run(root, project_root, "run-a")
            self.assertEqual(0, first.returncode, first.stderr)
            run_config_path = project_root / "runs" / "run-a" / "run_config.json"
            before = hashlib.sha256(run_config_path.read_bytes()).hexdigest()

            managed = self.run_arkhe(
                root,
                [],
                "1\n3\n1\n8\n1\nRenamedProject\n0\n0\n0\n0\n",
            )
            self.assertEqual(0, managed.returncode, managed.stderr)
            project = json.loads((project_root / "project.json").read_text(encoding="utf-8"))
            self.assertEqual("RenamedProject", project["project_name"])
            self.assertEqual(before, hashlib.sha256(run_config_path.read_bytes()).hexdigest())

    def test_launcher_views_historical_run_without_creating_one(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            root = Path(temporary_directory)
            project_root = root / "project"
            first = self.create_run(root, project_root, "run-one")
            second = self.create_run(root, project_root, "run-two")
            self.assertEqual(0, first.returncode, first.stderr)
            self.assertEqual(0, second.returncode, second.stderr)
            run_config_path = project_root / "runs" / "run-one" / "run_config.json"
            before = hashlib.sha256(run_config_path.read_bytes()).hexdigest()

            switched = self.run_arkhe(
                root,
                [],
                "1\n3\n1\n6\n2\n0\n0\n0\n",
            )
            self.assertEqual(0, switched.returncode, switched.stderr)
            self.assertIn("Run ID: run-one", switched.stdout)
            project = json.loads((project_root / "project.json").read_text(encoding="utf-8"))
            self.assertEqual("run-two", project["last_run_id"])
            self.assertEqual(
                {"run-one", "run-two"},
                {path.name for path in (project_root / "runs").iterdir()},
            )
            self.assertEqual(before, hashlib.sha256(run_config_path.read_bytes()).hexdigest())

    def test_resume_specific_run_preserves_status_and_run_config(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            root = Path(temporary_directory)
            project_root = root / "project"
            first = self.create_run(root, project_root, "run-a")
            self.assertEqual(0, first.returncode, first.stderr)
            run_dir = project_root / "runs" / "run-a"
            status_path = run_dir / "status.json"
            status = json.loads(status_path.read_text(encoding="utf-8"))
            status["resume_test_marker"] = "keep-me"
            status_path.write_text(
                json.dumps(status, indent=2, sort_keys=True) + "\n",
                encoding="utf-8",
            )
            status_hash = hashlib.sha256(status_path.read_bytes()).hexdigest()
            run_config_hash = hashlib.sha256(
                (run_dir / "run_config.json").read_bytes()
            ).hexdigest()

            resumed = self.run_arkhe(
                root,
                ["--project-root", str(project_root), "--resume", "run-a"],
                "14\n",
            )
            self.assertEqual(0, resumed.returncode, resumed.stderr)
            self.assertEqual(status_hash, hashlib.sha256(status_path.read_bytes()).hexdigest())
            self.assertEqual(
                run_config_hash,
                hashlib.sha256((run_dir / "run_config.json").read_bytes()).hexdigest(),
            )
            self.assertEqual(["run-a"], [path.name for path in (project_root / "runs").iterdir()])
            self.assertIn("Session mode: resumed", (run_dir / "logs" / "pipeline.log").read_text(encoding="utf-8"))

    def test_resume_without_project_root_uses_current_directory(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            root = Path(temporary_directory)
            project_root = root / "launch"
            first = self.create_run(root, project_root, "run-a")
            self.assertEqual(0, first.returncode, first.stderr)

            resumed = self.run_arkhe(root, ["--resume"], "14\n")
            self.assertEqual(0, resumed.returncode, resumed.stderr)
            self.assertEqual(["run-a"], [path.name for path in (project_root / "runs").iterdir()])
            registry = json.loads(
                (root / "config-home" / "recent_projects.json").read_text(encoding="utf-8")
            )
            self.assertEqual(str(project_root.resolve()), registry["last_project"])

    def test_project_info_and_run_list_are_read_only(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            root = Path(temporary_directory)
            project_root = root / "project"
            first = self.create_run(root, project_root, "run-a")
            self.assertEqual(0, first.returncode, first.stderr)
            before = file_hashes(project_root)

            info = self.run_arkhe(
                root,
                ["--project-root", str(project_root), "--project-info"],
            )
            listing = self.run_arkhe(
                root,
                ["--project-root", str(project_root), "--list-runs"],
            )
            run_info = self.run_arkhe(
                root,
                ["--project-root", str(project_root), "--run-info", "run-a"],
            )
            self.assertEqual(0, info.returncode, info.stderr)
            self.assertEqual(0, listing.returncode, listing.stderr)
            self.assertEqual(0, run_info.returncode, run_info.stderr)
            self.assertIn("Name: FourGeneProject", info.stdout)
            self.assertIn("- run-a |", listing.stdout)
            self.assertIn("Run ID: run-a", run_info.stdout)
            self.assertIn("Project snapshot: FourGeneProject", run_info.stdout)
            self.assertEqual(before, file_hashes(project_root))

    def test_historical_run_can_be_selected_without_new_run(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            root = Path(temporary_directory)
            project_root = root / "project"
            first = self.create_run(root, project_root, "run-one")
            second = self.create_run(root, project_root, "run-two")
            self.assertEqual(0, first.returncode, first.stderr)
            self.assertEqual(0, second.returncode, second.stderr)
            first_config = project_root / "runs" / "run-one" / "run_config.json"
            before = hashlib.sha256(first_config.read_bytes()).hexdigest()

            resumed = self.run_arkhe(
                root,
                ["--project-root", str(project_root), "--resume", "run-one"],
                "14\n",
            )
            self.assertEqual(0, resumed.returncode, resumed.stderr)
            project = json.loads((project_root / "project.json").read_text(encoding="utf-8"))
            self.assertEqual("run-one", project["last_run_id"])
            self.assertEqual(before, hashlib.sha256(first_config.read_bytes()).hexdigest())
            self.assertEqual(
                {"run-one", "run-two"},
                {path.name for path in (project_root / "runs").iterdir()},
            )

    def test_taxa_audit_writes_project_reports_without_creating_run(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            root = Path(temporary_directory)
            project_root = root / "project"
            store = ProjectStore(project_root)
            store.create("FourGeneProject")
            records = (
                TaxonRecord("Focal_taxon", "Focal taxon", "ingroup", "yes"),
                TaxonRecord("Ingroup_taxon", "Ingroup taxon", "ingroup", "no"),
                TaxonRecord("Outgroup_taxon", "Outgroup taxon", "outgroup", "no"),
                TaxonRecord("Review_taxon", "Review taxon", "unassigned", "no"),
            )
            write_taxa_tsv(project_root / "taxa.tsv", records)
            fasta_text = "".join(
                f">{record.taxon_id}\nACGT\n" for record in records
            )
            for gene_name in ("COI", "16S", "18S", "28S"):
                (project_root / "input" / f"{gene_name}.fasta").write_text(
                    fasta_text,
                    encoding="utf-8",
                )

            completed = self.run_arkhe(
                root,
                ["--project-root", str(project_root), "--audit-taxa"],
            )
            self.assertEqual(0, completed.returncode, completed.stderr)
            self.assertIn("Status: PASS", completed.stdout)
            self.assertEqual([], list((project_root / "runs").iterdir()))
            for filename in (
                "taxon_gene_matrix.tsv",
                "ingroup_taxa.txt",
                "outgroup_taxa.txt",
                "focal_taxa.txt",
                "unassigned_taxa.txt",
                "taxon_metadata_validation_report.tsv",
            ):
                self.assertTrue((project_root / "reports" / filename).is_file(), filename)
            project = store.load()
            self.assertEqual(("Focal_taxon",), project.focal_taxa)
            self.assertEqual(("Outgroup_taxon",), project.biological_outgroups)
            self.assertIsNone(project.last_run_id)


if __name__ == "__main__":
    unittest.main()
