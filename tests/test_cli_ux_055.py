from __future__ import annotations

import importlib
import io
import json
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from arkhe.brand import ARKHE_VERSION

from arkhe import configuration, project as project_module
from arkhe import application as arkhe_application
from arkhe.accession_input import AccessionInputError
from arkhe.cli_adapter import ConsoleAdapter
from arkhe.configuration import ConfigurationError
from arkhe.mpi_tools import MpiToolError, write_install_manifest
from arkhe.ncbi_records import FetchResult, parse_genbank_text
from arkhe.project import ProjectError, ProjectStore
from arkhe.project_scope import ProjectScopeError
from arkhe.taxa import TaxonRecord, read_taxa_tsv, write_taxa_tsv


ROOT = Path(__file__).resolve().parents[1]
CLI = ROOT / "arkhe_cli.py"
PUBLIC_MAIN = importlib.import_module("arkhe.main")


class CliUx055Tests(unittest.TestCase):
    def run_cli(
        self,
        cwd: Path,
        arguments: list[str],
        user_input: str = "",
        *,
        language: str = "zh-CN",
    ) -> subprocess.CompletedProcess[str]:
        environment = os.environ.copy()
        environment.pop("TREEWEAVER_CONFIG_HOME", None)
        environment.pop("ARKHE_LEGACY_UI", None)
        environment["ARKHE_CONFIG_HOME"] = str(cwd.parent / "config-home")
        environment["ARKHE_TOOL_HOME"] = str(cwd.parent / "tool-home")
        environment["ARKHE_LANGUAGE"] = language
        environment["PYTHONDONTWRITEBYTECODE"] = "1"
        return subprocess.run(
            [sys.executable, str(CLI), *arguments],
            cwd=cwd,
            env=environment,
            input=user_input,
            text=True,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            timeout=15,
        )

    def test_public_help_and_version_describe_the_modern_cli(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            root = Path(temporary_directory) / "empty"
            root.mkdir()

            help_result = self.run_cli(root, ["--help"])
            self.assertEqual(0, help_result.returncode, help_result.stderr)
            self.assertIn(
                "ARKHE — project-oriented reproducible integrative taxonomy analysis",
                help_result.stdout,
            )
            for command in (
                "arkhe init",
                "arkhe open PATH",
                "arkhe add-accessions",
                "arkhe download",
                "arkhe run",
                "arkhe resume",
                "arkhe status",
                "arkhe preflight",
                "arkhe config",
                "arkhe tools install",
            ):
                with self.subTest(command=command):
                    self.assertIn(command, self.run_cli(root, ["help", "legacy"]).stdout)
            self.assertEqual("", help_result.stderr)

            version_result = self.run_cli(root, ["--version"])
            self.assertEqual(0, version_result.returncode, version_result.stderr)
            self.assertEqual(f"ARKHE {ARKHE_VERSION}\n", version_result.stdout)
            self.assertNotIn("MPI status", version_result.stdout)
            self.assertEqual([], list(root.iterdir()))

    def test_default_english_and_explicit_chinese_home_screen(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            root = Path(temporary_directory) / "empty"
            root.mkdir()

            english = self.run_cli(root, [], "5\n", language="en")
            chinese = self.run_cli(root, [], "5\n", language="zh-CN")

            self.assertIn("No ARKHE project detected.", english.stdout)
            self.assertIn("1. New analysis", english.stdout)
            self.assertIn("未检测到 ARKHE 项目", chinese.stdout)
            self.assertIn("1. 新建分析", chinese.stdout)

    def test_every_modern_subcommand_has_side_effect_free_help(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            root = Path(temporary_directory) / "empty"
            root.mkdir()
            for command in (
                "init",
                "open",
                "add-accessions",
                "download",
                "run",
                "resume",
                "status",
                "preflight",
                "config",
                "tools",
            ):
                with self.subTest(command=command):
                    result = self.run_cli(root, [command, "--help"])
                    self.assertEqual(0, result.returncode, result.stderr)
                    self.assertIn("Usage:", result.stdout)
                    self.assertEqual([], list(root.iterdir()))

    def test_run_and_resume_reject_nonprojects_without_creating_files(self) -> None:
        for command in (["run"], ["resume"], ["--resume"]):
            with self.subTest(command=command), tempfile.TemporaryDirectory() as temporary_directory:
                root = Path(temporary_directory) / "empty"
                root.mkdir()
                result = self.run_cli(root, command)
                self.assertEqual(2, result.returncode)
                self.assertIn("ARKHE project error", result.stderr)
                self.assertEqual([], list(root.iterdir()))

    def test_run_and_resume_route_noninteractive_mode_to_shared_executor(self) -> None:
        cases = (
            (["run", "--non-interactive"], False),
            (["resume", "run-a", "--non-interactive"], True),
        )
        for arguments, resume_only in cases:
            with self.subTest(command=arguments[0]), patch.object(
                arkhe_application,
                "run_noninteractive_command",
                return_value=0,
            ) as batch, self.assertRaises(SystemExit) as raised:
                PUBLIC_MAIN.main(arguments)
            self.assertEqual(0, raised.exception.code)
            batch.assert_called_once_with(
                arguments[1:],
                **({"resume_only": True} if resume_only else {}),
            )

    def test_noninteractive_adapter_never_reads_stdin(self) -> None:
        adapter = arkhe_application.NonInteractiveConsoleAdapter()
        with self.assertRaisesRegex(RuntimeError, "ARKHE-BATCH-PROMPT"):
            adapter.prompt("unexpected")

    def test_cancelling_run_setup_does_not_create_an_empty_run(self) -> None:
        for user_input in ("2\n0\n0\n", "a\n0\n0\n"):
            with self.subTest(user_input=user_input), tempfile.TemporaryDirectory() as temporary_directory:
                root = Path(temporary_directory) / "project"
                store = ProjectStore(root)
                store.create("No Empty Run")
                before_project = store.project_file.read_bytes()
                result = self.run_cli(root, ["run"], user_input)
                self.assertEqual(0, result.returncode, result.stderr)
                self.assertEqual([], list((root / "runs").iterdir()))
                self.assertEqual(before_project, store.project_file.read_bytes())

    def test_direct_init_accepts_q_and_ctrl_d_as_clean_exits(self) -> None:
        for label, user_input in (("q", "q\n"), ("ctrl-d", "")):
            with self.subTest(exit=label), tempfile.TemporaryDirectory() as temporary_directory:
                root = Path(temporary_directory) / "empty"
                root.mkdir()
                result = self.run_cli(root, ["init"], user_input)
                self.assertEqual(0, result.returncode, result.stderr)
                self.assertIn("已退出 ARKHE", result.stdout)
                self.assertNotIn("Traceback", result.stderr)
                self.assertEqual([], list(root.iterdir()))

    def test_q_cleanly_exits_open_and_add_accessions_commands(self) -> None:
        for command in ("open", "add-accessions"):
            with self.subTest(command=command), tempfile.TemporaryDirectory() as temporary_directory:
                root = Path(temporary_directory) / "project"
                store = ProjectStore(root)
                store.create("Exit Project")
                before_project = (root / "project.json").read_bytes()
                arguments = [command, str(root)] if command == "open" else [command]
                result = self.run_cli(root, arguments, "q\n")
                self.assertEqual(0, result.returncode, result.stderr)
                self.assertIn("已退出 ARKHE", result.stdout)
                self.assertNotIn("Traceback", result.stderr)
                self.assertEqual(before_project, (root / "project.json").read_bytes())
                self.assertEqual([], list((root / "runs").iterdir()))

    def test_legacy_advanced_mode_ctrl_c_exits_without_traceback(self) -> None:
        output = io.StringIO()
        with patch.object(
            PUBLIC_MAIN,
            "_application_main",
            side_effect=KeyboardInterrupt,
        ), patch("sys.stdout", output), patch.dict(os.environ, ARKHE_LANGUAGE="zh-CN"):
            PUBLIC_MAIN.main(["--project-root", "/unused/project"])

        rendered = output.getvalue()
        self.assertIn("已中断，已退出 ARKHE", rendered)
        self.assertNotIn("Traceback", rendered)

    def test_modern_commands_render_known_domain_errors_without_traceback(self) -> None:
        cases = (
            (
                ["run"],
                "run_current_project_command",
                ProjectScopeError("path escaped the selected project"),
            ),
            (
                ["init", "--name", "Example"],
                "run_init_command",
                ConfigurationError("unsafe configuration path"),
            ),
            (
                ["add-accessions"],
                "run_accession_command",
                AccessionInputError("invalid accession"),
            ),
        )
        for arguments, function_name, error in cases:
            with self.subTest(command=arguments[0]):
                stderr = io.StringIO()
                with patch.object(
                    arkhe_application,
                    function_name,
                    side_effect=error,
                ), patch("sys.stderr", stderr), self.assertRaises(SystemExit) as raised:
                    PUBLIC_MAIN.main(arguments)
                self.assertEqual(2, raised.exception.code)
                self.assertIn("ARKHE project error:", stderr.getvalue())
                self.assertIn(str(error), stderr.getvalue())
                self.assertNotIn("Traceback", stderr.getvalue())

    def test_relative_advanced_project_root_is_anchored_to_cwd(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            working_directory = Path(temporary_directory) / "working"
            project_root = working_directory / "relative-project"
            working_directory.mkdir()
            ProjectStore(project_root).create("Relative Project")

            result = self.run_cli(
                working_directory,
                ["--project-root", "relative-project", "--project-info"],
            )
            self.assertEqual(0, result.returncode, result.stderr)
            self.assertIn("Name: Relative Project", result.stdout)
            self.assertIn(f"Root: {project_root.resolve()}", result.stdout)

    def test_empty_directory_launcher_creates_named_project_directory(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            root = Path(temporary_directory) / "project"
            root.mkdir()
            source = Path(temporary_directory) / "coi.fasta"
            source.write_text(">Taxon_A\nATGATG\n", encoding="utf-8")
            result = self.run_cli(
                root,
                [],
                f"p\nExample\n4\n{source}\n\n\n\n2\n0\n6\n",
            )
            self.assertEqual(0, result.returncode, result.stderr)
            self.assertIn("未检测到 ARKHE 项目", result.stdout)
            project_root = root / "Example"
            self.assertTrue((project_root / "project.json").is_file())
            self.assertTrue((project_root / "input" / "raw").is_dir())
            self.assertTrue((project_root / "input" / "cleaned").is_dir())
            self.assertTrue((project_root / "results").is_dir())
            self.assertEqual([], list((project_root / "runs").iterdir()))

    def test_pasted_accession_can_create_a_project_without_prebuilt_fasta(self) -> None:
        fixture = ROOT / "tests" / "fixtures" / "phase5_genbank" / "annotated_records.gb"
        records = parse_genbank_text(fixture.read_text(encoding="utf-8"))
        with tempfile.TemporaryDirectory() as temporary_directory:
            root = Path(temporary_directory) / "project"
            root.mkdir()
            answers = iter(
                ("p", "Accession Project", "1", "TEST0001.2", "", "y", "n", "2", "0", "5")
            )
            output: list[str] = []
            adapter = ConsoleAdapter(lambda _prompt: next(answers), output.append)
            previous_cwd = Path.cwd()
            try:
                os.chdir(root)
                with patch.dict(
                    os.environ,
                    {
                        "ARKHE_CONFIG_HOME": str(Path(temporary_directory) / "config-home"),
                        "ARKHE_NCBI_EMAIL": "researcher@example.org",
                        "ARKHE_LEGACY_UI": "",
                    },
                    clear=False,
                ), patch.object(
                    arkhe_application,
                    "fetch_genbank_records",
                    return_value=FetchResult(records, {}),
                ):
                    arkhe_application.run_project_launcher(adapter)
            finally:
                os.chdir(previous_cwd)
            project_root = root / "Accession_Project"
            project = ProjectStore(project_root).load()
            self.assertIn("accession", project.input_sources)
            self.assertTrue((project_root / "input" / "raw" / "COI.fasta").is_file())
            self.assertTrue((project_root / "input" / "cleaned" / "COI.fasta").is_file())
            self.assertEqual([], list((project_root / "runs").iterdir()))

    def test_cross_gene_accessions_can_share_one_confirmed_taxon_id(self) -> None:
        fixture = ROOT / "tests" / "fixtures" / "phase5_genbank" / "annotated_records.gb"
        records = parse_genbank_text(fixture.read_text(encoding="utf-8"))
        selected_records = tuple(
            record for record in records
            if record.accession in {"TEST0001", "TEST0002"}
        )
        with tempfile.TemporaryDirectory() as temporary_directory:
            root = Path(temporary_directory) / "project"
            root.mkdir()
            answers = iter(
                (
                    "p", "Merged Taxon", "1", "TEST0001.2, TEST0002.1", "",
                    "1", "", "n", "1", "", "1", "0", "5",
                )
            )
            adapter = ConsoleAdapter(lambda _prompt: next(answers), lambda _line: None)
            previous_cwd = Path.cwd()
            try:
                os.chdir(root)
                with patch.dict(
                    os.environ,
                    {
                        "ARKHE_CONFIG_HOME": str(Path(temporary_directory) / "config-home"),
                        "ARKHE_NCBI_EMAIL": "researcher@example.org",
                        "ARKHE_LEGACY_UI": "",
                    },
                    clear=False,
                ), patch.object(
                    arkhe_application,
                    "fetch_genbank_records",
                    return_value=FetchResult(selected_records, {}),
                ):
                    arkhe_application.run_project_launcher(adapter)
            finally:
                os.chdir(previous_cwd)
            project_root = root / "Merged_Taxon"
            for gene in ("COI", "16S", "18S", "28S"):
                fasta = project_root / "input" / "raw" / f"{gene}.fasta"
                self.assertTrue(fasta.is_file(), gene)
                self.assertEqual(">Testus_marinus", fasta.read_text().splitlines()[0])
            metadata = read_taxa_tsv(project_root / "taxa.tsv")
            self.assertEqual(("Testus_marinus",), tuple(metadata.records_by_id))
            self.assertEqual(("Testus_marinus",), metadata.focal_taxa)

    def test_failed_first_input_does_not_create_a_project_shell(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            root = Path(temporary_directory) / "project"
            root.mkdir()
            invalid = Path(temporary_directory) / "invalid.fasta"
            invalid.write_text("not fasta\n", encoding="utf-8")
            result = self.run_cli(
                root,
                [],
                f"p\nInvalid Input\n4\n{invalid}\n\n\n\n5\n",
            )
            self.assertEqual(0, result.returncode, result.stderr)
            self.assertIn("Sequence text appears before the first FASTA header", result.stdout)
            self.assertFalse((root / "project.json").exists())
            self.assertEqual([], list(root.iterdir()))

    def test_failed_first_ncbi_fetch_does_not_create_a_project_shell(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            root = Path(temporary_directory) / "project"
            root.mkdir()
            answers = iter(("p", "Offline Project", "1", "TEST0001.2", "", "5"))
            output: list[str] = []
            adapter = ConsoleAdapter(lambda _prompt: next(answers), output.append, language="zh-CN")
            previous_cwd = Path.cwd()
            try:
                os.chdir(root)
                with patch.dict(
                    os.environ,
                    {
                        "ARKHE_CONFIG_HOME": str(Path(temporary_directory) / "config-home"),
                        "ARKHE_NCBI_EMAIL": "researcher@example.org",
                        "ARKHE_LEGACY_UI": "",
                    },
                    clear=False,
                ), patch.object(
                    arkhe_application,
                    "fetch_genbank_records",
                    return_value=FetchResult((), {"TEST0001.2": "offline"}),
                ):
                    arkhe_application.run_project_launcher(adapter)
            finally:
                os.chdir(previous_cwd)
            self.assertTrue(any("项目尚未创建" in line for line in output))
            self.assertFalse((root / "project.json").exists())
            self.assertEqual([], list(root.iterdir()))

    def test_first_accession_without_confirmed_candidates_does_not_create_project(self) -> None:
        fixture = ROOT / "tests" / "fixtures" / "phase5_genbank" / "annotated_records.gb"
        records = parse_genbank_text(fixture.read_text(encoding="utf-8"))
        review_only = tuple(record for record in records if record.accession == "TEST0003")
        with tempfile.TemporaryDirectory() as temporary_directory:
            root = Path(temporary_directory) / "project"
            root.mkdir()
            answers = iter(("p", "Review Only", "1", "TEST0003.1", "", "5"))
            output: list[str] = []
            adapter = ConsoleAdapter(lambda _prompt: next(answers), output.append, language="zh-CN")
            previous_cwd = Path.cwd()
            try:
                os.chdir(root)
                with patch.dict(
                    os.environ,
                    {
                        "ARKHE_CONFIG_HOME": str(Path(temporary_directory) / "config-home"),
                        "ARKHE_NCBI_EMAIL": "researcher@example.org",
                        "ARKHE_LEGACY_UI": "",
                    },
                    clear=False,
                ), patch.object(
                    arkhe_application,
                    "fetch_genbank_records",
                    return_value=FetchResult(review_only, {}),
                ):
                    arkhe_application.run_project_launcher(adapter)
            finally:
                os.chdir(previous_cwd)
            self.assertTrue(any("没有可确认的目标片段" in line for line in output))
            self.assertFalse((root / "project.json").exists())
            self.assertEqual([], list(root.iterdir()))

    def test_declining_first_accession_review_does_not_create_project(self) -> None:
        fixture = ROOT / "tests" / "fixtures" / "phase5_genbank" / "annotated_records.gb"
        records = parse_genbank_text(fixture.read_text(encoding="utf-8"))
        with tempfile.TemporaryDirectory() as temporary_directory:
            root = Path(temporary_directory) / "project"
            root.mkdir()
            answers = iter(("p", "Declined", "1", "TEST0001.2", "", "n", "5"))
            output: list[str] = []
            adapter = ConsoleAdapter(lambda _prompt: next(answers), output.append, language="zh-CN")
            previous_cwd = Path.cwd()
            try:
                os.chdir(root)
                with patch.dict(
                    os.environ,
                    {
                        "ARKHE_CONFIG_HOME": str(Path(temporary_directory) / "config-home"),
                        "ARKHE_NCBI_EMAIL": "researcher@example.org",
                        "ARKHE_LEGACY_UI": "",
                    },
                    clear=False,
                ), patch.object(
                    arkhe_application,
                    "fetch_genbank_records",
                    return_value=FetchResult(records, {}),
                ):
                    arkhe_application.run_project_launcher(adapter)
            finally:
                os.chdir(previous_cwd)
            self.assertTrue(any("未生成正式 FASTA" in line for line in output))
            self.assertFalse((root / "project.json").exists())
            self.assertEqual([], list(root.iterdir()))

    def test_taxa_roles_can_be_configured_without_editing_tsv(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            root = Path(temporary_directory) / "project"
            store = ProjectStore(root)
            store.create("Role Wizard")
            write_taxa_tsv(
                root / "taxa.tsv",
                (
                    TaxonRecord("Focal_A", "Focal A", "unassigned", "no"),
                    TaxonRecord("Ingroup_B", "Ingroup B", "unassigned", "no"),
                    TaxonRecord("Outgroup_C", "Outgroup C", "unassigned", "no"),
                ),
            )
            answers = iter(("1", "3", "1"))
            adapter = ConsoleAdapter(lambda _prompt: next(answers), lambda _line: None)
            self.assertTrue(arkhe_application.run_taxa_role_wizard(store, adapter))
            metadata = read_taxa_tsv(root / "taxa.tsv")
            self.assertEqual(("Outgroup_C",), metadata.biological_outgroups)
            self.assertEqual(("Focal_A",), metadata.focal_taxa)
            self.assertEqual("ingroup", metadata.records_by_id["Ingroup_B"].role)

    def test_taxa_role_wizard_rejects_all_outgroup_selection(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            root = Path(temporary_directory) / "project"
            store = ProjectStore(root)
            store.create("Role Guard")
            write_taxa_tsv(
                root / "taxa.tsv",
                (
                    TaxonRecord("Ingroup_A", "Ingroup A", "unassigned", "no"),
                    TaxonRecord("Outgroup_B", "Outgroup B", "unassigned", "no"),
                ),
            )
            answers = iter(("1", "1,2", "2", "1"))
            output: list[str] = []
            adapter = ConsoleAdapter(
                lambda _prompt: next(answers),
                output.append,
                language="zh-CN",
            )
            self.assertTrue(
                arkhe_application.run_taxa_role_wizard(store, adapter)
            )
            self.assertTrue(any("不能将所有样本都设为 outgroup" in line for line in output))
            metadata = read_taxa_tsv(root / "taxa.tsv")
            self.assertEqual(("Outgroup_B",), metadata.biological_outgroups)
            self.assertEqual(("Ingroup_A",), metadata.focal_taxa)
            self.assertEqual("ingroup", metadata.records_by_id["Ingroup_A"].role)

    def test_cancelling_at_data_source_does_not_leave_a_half_project(self) -> None:
        for source_input in ("0", "1\n0", "4\n0"):
            with self.subTest(source_input=source_input), tempfile.TemporaryDirectory() as temporary_directory:
                root = Path(temporary_directory) / "empty"
                root.mkdir()
                result = self.run_cli(
                    root,
                    [],
                    f"p\nCancelled Project\n{source_input}\n5\n",
                )
                self.assertEqual(0, result.returncode, result.stderr)
                self.assertIn("没有写入任何项目文件", result.stdout)
                self.assertEqual([], list(root.iterdir()))

    def test_preflight_is_side_effect_free_in_an_empty_directory(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            root = Path(temporary_directory) / "empty"
            root.mkdir()
            before = list(root.iterdir())
            result = self.run_cli(root, ["preflight"])
            self.assertIn(result.returncode, {0, 1})
            self.assertIn("ARKHE environment check", result.stdout)
            self.assertEqual(before, list(root.iterdir()))
            self.assertFalse((root / "runs").exists())
            self.assertFalse((root / "project_state.json").exists())

    def test_preflight_reports_invalid_configured_tool_as_configuration_error(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            root = Path(temporary_directory) / "empty"
            root.mkdir()
            config = Path(temporary_directory) / "config-home" / "config.json"
            config.parent.mkdir()
            config.write_text(
                json.dumps({"schema_version": 1, "tools": {"mafft": "/missing/mafft"}}),
                encoding="utf-8",
            )
            result = self.run_cli(root, ["preflight"])
            self.assertEqual(2, result.returncode)
            self.assertIn("Configuration:", result.stdout)
            self.assertIn("Configured mafft executable is unavailable", result.stdout)
            self.assertEqual([], list(root.iterdir()))

    def test_legacy_preflight_flag_is_also_side_effect_free(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            root = Path(temporary_directory) / "empty"
            root.mkdir()
            result = self.run_cli(root, ["--preflight"])
            self.assertIn(result.returncode, {0, 1})
            self.assertEqual([], list(root.iterdir()))

    def test_site_packages_and_install_directory_are_never_project_roots(self) -> None:
        self.assertNotEqual(ROOT.resolve(), arkhe_application.ACTIVE_CONTEXT.project_root)
        self.assertIsNone(
            project_module.unsafe_project_root_reason(
                arkhe_application.ACTIVE_CONTEXT.project_root
            )
        )
        with tempfile.TemporaryDirectory() as temporary_directory:
            unsafe = Path(temporary_directory) / "lib" / "python3.12" / "site-packages"
            unsafe.mkdir(parents=True)
            with self.assertRaises(ProjectError):
                ProjectStore(unsafe)
            with self.assertRaises(ProjectError):
                ProjectStore(unsafe / "nested" / "project")
            framework = (
                Path(temporary_directory)
                / "Python.framework"
                / "Versions"
                / "3.12"
                / "Resources"
            )
            with self.assertRaises(ProjectError):
                ProjectStore(framework)
        with self.assertRaises(ProjectError):
            ProjectStore(ROOT)
        with self.assertRaises(ProjectError):
            ProjectStore("/usr/local/share/arkhe-project")
        with self.assertRaises(ProjectError):
            ProjectStore("/opt/homebrew/bin/arkhe-project")
        with self.assertRaises(ProjectError):
            arkhe_application.ProjectContext.create("/opt/arkhe-project")

    def test_config_and_managed_tools_also_refuse_site_packages_writes(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            unsafe = Path(temporary_directory) / "python" / "site-packages" / "arkhe-data"
            with patch.dict(os.environ, {"ARKHE_CONFIG_HOME": str(unsafe)}, clear=False):
                with self.assertRaises(configuration.ConfigurationError):
                    configuration.save_ncbi_email("researcher@example.org")
            with self.assertRaises(MpiToolError):
                write_install_manifest(unsafe, {"schema_version": 1})
            self.assertFalse((unsafe / "config.json").exists())
            self.assertFalse((unsafe / "manifests").exists())

    def test_recent_project_registry_refuses_site_packages_writes(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            root = Path(temporary_directory)
            project_root = root / "project"
            ProjectStore(project_root).create("Safe Project")
            unsafe = root / "python" / "site-packages" / "arkhe-data"
            registry = project_module.ProjectRegistry(unsafe / "recent_projects.json")
            with self.assertRaises(ProjectError):
                registry.remember(project_root)
            with self.assertRaises(ProjectError):
                registry.replace_moved_path(project_root, root / "moved")
            self.assertFalse(unsafe.exists())

    def test_recent_project_registry_ignores_legacy_site_packages_entries(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            root = Path(temporary_directory)
            safe = root / "project"
            ProjectStore(safe).create("Safe Project")
            unsafe = root / "python" / "site-packages"
            unsafe.mkdir(parents=True)
            (unsafe / "project.json").write_text("{}\n", encoding="utf-8")
            registry_path = root / "config" / "recent_projects.json"
            registry_path.parent.mkdir(parents=True)
            registry_path.write_text(
                json.dumps(
                    {
                        "schema_version": 1,
                        "last_project": str(unsafe),
                        "projects": [
                            {"path": str(unsafe), "last_opened": "old"},
                            {"path": str(safe), "last_opened": "new"},
                        ],
                    }
                ),
                encoding="utf-8",
            )
            registry = project_module.ProjectRegistry(registry_path)

            self.assertIsNone(registry.last_project())
            self.assertEqual([safe.resolve()], registry.recent_projects())

    def test_taxa_path_cannot_escape_the_project(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            root = Path(temporary_directory)
            project_root = root / "project"
            store = ProjectStore(project_root)
            store.create("Safe Project")
            for unsafe_value in ("../escaped-taxa.tsv", str(root / "site-packages" / "taxa.tsv")):
                with self.subTest(unsafe_value=unsafe_value):
                    document = json.loads(store.project_file.read_text(encoding="utf-8"))
                    document["taxon_metadata_file"] = unsafe_value
                    store.project_file.write_text(json.dumps(document), encoding="utf-8")
                    with self.assertRaises(project_module.ProjectSchemaError):
                        store.load()
                    self.assertFalse((root / "escaped-taxa.tsv").exists())
                    self.assertFalse((root / "site-packages" / "taxa.tsv").exists())
                    document["taxon_metadata_file"] = "taxa.tsv"
                    store.project_file.write_text(json.dumps(document), encoding="utf-8")

    def test_modern_open_adopts_a_numbered_legacy_project(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            root = Path(temporary_directory)
            legacy = root / "legacy"
            run_dir = legacy / "runs" / "old-run"
            raw_dir = run_dir / "00_raw"
            raw_dir.mkdir(parents=True)
            (raw_dir / "28S.fasta").write_text(">Taxon_A\nACGT\n", encoding="utf-8")
            (run_dir / "project_state.json").write_text(
                json.dumps(
                    {
                        "genes": [
                            {
                                "gene_name": "28S",
                                "marker_type": "rDNA",
                                "original_fasta": "00_raw/28S.fasta",
                            }
                        ]
                    }
                ),
                encoding="utf-8",
            )
            result = self.run_cli(root, ["open", str(legacy)], "0\n")
            self.assertEqual(0, result.returncode, result.stderr)
            self.assertIn("已识别并登记旧格式项目", result.stdout)
            self.assertTrue((legacy / "project.json").is_file())
            self.assertTrue((run_dir / "project_state.json").is_file())

    def test_no_argument_launch_recognizes_a_legacy_project_in_the_current_directory(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            legacy = Path(temporary_directory) / "legacy"
            run_dir = legacy / "runs" / "old-run"
            (run_dir / "00_raw").mkdir(parents=True)
            (run_dir / "project_state.json").write_text(
                json.dumps({"genes": []}),
                encoding="utf-8",
            )

            result = self.run_cli(legacy, [], "p\n0\n6\n")

            self.assertEqual(0, result.returncode, result.stderr)
            self.assertIn("已检测到 ARKHE 项目", result.stdout)
            self.assertIn("已识别并登记旧格式项目", result.stdout)
            self.assertTrue((legacy / "project.json").is_file())

    def test_open_does_not_adopt_an_unrelated_directory_named_runs(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            ordinary = Path(temporary_directory) / "ordinary"
            cache = ordinary / "runs" / "cache"
            cache.mkdir(parents=True)
            note = cache / "note.txt"
            note.write_text("not an ARKHE run\n", encoding="utf-8")

            result = self.run_cli(ordinary, ["open", str(ordinary)])

            self.assertEqual(2, result.returncode)
            self.assertIn("Project file not found", result.stderr)
            self.assertFalse((ordinary / "project.json").exists())
            self.assertFalse((ordinary / "taxa.tsv").exists())
            self.assertEqual("not an ARKHE run\n", note.read_text(encoding="utf-8"))

    def test_modern_project_creation_ignores_the_legacy_project_home_override(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            current = Path(temporary_directory) / "current"
            old_default = Path(temporary_directory) / "old-default"
            current.mkdir()
            old_default.mkdir()
            with patch.dict(
                os.environ,
                {"ARKHE_PROJECT_HOME": str(old_default)},
                clear=False,
            ):
                result = self.run_cli(
                    current,
                    [],
                    "p\nCurrent Directory Project\n0\n5\n",
                )

            self.assertEqual(0, result.returncode, result.stderr)
            expected = current.resolve() / "Current_Directory_Project"
            self.assertIn(f"项目位置: {expected}", result.stdout)
            self.assertNotIn(f"项目位置: {old_default.resolve()}", result.stdout)
            self.assertEqual([], list(current.iterdir()))
            self.assertEqual([], list(old_default.iterdir()))

    def test_home_menu_changes_when_the_current_directory_is_a_project(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            empty = Path(temporary_directory) / "empty"
            empty.mkdir()
            empty_result = self.run_cli(empty, [], "5\n")
            self.assertEqual(0, empty_result.returncode, empty_result.stderr)
            self.assertIn("未检测到 ARKHE 项目", empty_result.stdout)
            self.assertIn("1. 新建分析", empty_result.stdout)
            self.assertIn("3. 继续最近一次分析", empty_result.stdout)

            project_root = Path(temporary_directory) / "project"
            ProjectStore(project_root).create("Existing Project")
            project_result = self.run_cli(project_root, [], "6\n")
            self.assertEqual(0, project_result.returncode, project_result.stderr)
            self.assertIn("已检测到 ARKHE 项目", project_result.stdout)
            self.assertIn("p. 打开当前项目", project_result.stdout)
            self.assertIn("2. 添加或导入序列", project_result.stdout)
            self.assertIn("5. 打开其他项目", project_result.stdout)
            self.assertNotIn("1. 创建新项目", project_result.stdout)

    def test_config_email_can_be_saved_shown_removed_and_rejects_invalid_values(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            root = Path(temporary_directory) / "work"
            root.mkdir()
            config_path = Path(temporary_directory) / "config-home" / "config.json"

            invalid = self.run_cli(root, ["config", "set-email", "not-an-email"])
            self.assertEqual(2, invalid.returncode)
            self.assertIn("not valid", invalid.stderr)
            self.assertFalse(config_path.exists())

            saved = self.run_cli(
                root,
                ["config", "set-email", "researcher@example.org"],
            )
            self.assertEqual(0, saved.returncode, saved.stderr)
            self.assertEqual(
                "researcher@example.org",
                json.loads(config_path.read_text(encoding="utf-8"))["ncbi_email"],
            )
            shown = self.run_cli(root, ["config", "show"])
            self.assertEqual(0, shown.returncode, shown.stderr)
            self.assertIn("ncbi_email: researcher@example.org", shown.stdout)

            removed = self.run_cli(root, ["config", "unset-email"])
            self.assertEqual(0, removed.returncode, removed.stderr)
            self.assertNotIn(
                "ncbi_email",
                json.loads(config_path.read_text(encoding="utf-8")),
            )
            self.assertEqual([], list(root.iterdir()))

    def test_init_command_creates_new_readable_layout_without_a_run(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            root = Path(temporary_directory) / "project"
            root.mkdir()
            result = self.run_cli(root, ["init", "--name", "Init Project"])
            self.assertEqual(0, result.returncode, result.stderr)
            self.assertTrue((root / "taxa.tsv").is_file())
            self.assertTrue((root / "input" / "accessions").is_dir())
            self.assertEqual([], list((root / "runs").iterdir()))

    def test_status_subcommand_uses_current_directory(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            root = Path(temporary_directory) / "project"
            ProjectStore(root).create("Status Project")
            result = self.run_cli(root, ["status"])
            self.assertEqual(0, result.returncode, result.stderr)
            self.assertIn("项目: Status Project", result.stdout)
            self.assertEqual([], list((root / "runs").iterdir()))

    def test_macos_arm_homebrew_directory_is_last_discovery_fallback(self) -> None:
        expected = Path("/opt/homebrew/bin/mafft")

        def fake_executable(path: Path) -> Path | None:
            return expected if path == expected else None

        with patch.dict(os.environ, {"PATH": ""}, clear=False), patch.object(
            configuration, "_executable", side_effect=fake_executable
        ), patch.object(configuration.shutil, "which", return_value=None):
            self.assertEqual(expected, configuration.resolve_tool("mafft", {"tools": {}}))

    def test_configured_tool_path_precedes_all_automatic_locations(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            executable = Path(temporary_directory) / "custom-mafft"
            executable.write_text("#!/bin/sh\n", encoding="utf-8")
            executable.chmod(0o755)
            resolved = configuration.resolve_tool(
                "mafft", {"tools": {"mafft": str(executable)}}
            )
            self.assertEqual(executable.resolve(), resolved)

    def test_macos_application_support_migration_reads_previous_config_and_registry(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            home = Path(temporary_directory) / "home"
            project_root = Path(temporary_directory) / "project"
            ProjectStore(project_root).create("Previous Project")
            old_config = home / ".config" / "arkhe" / "config.json"
            old_config.parent.mkdir(parents=True)
            old_config.write_text(
                json.dumps({"schema_version": 1, "tools": {}, "ncbi_email": "old@example.org"}),
                encoding="utf-8",
            )
            old_registry = home / ".config" / "arkhe" / project_module.REGISTRY_FILE_NAME
            project_module.ProjectRegistry(old_registry).remember(project_root)
            with patch.dict(
                os.environ,
                {"ARKHE_CONFIG_HOME": "", "TREEWEAVER_CONFIG_HOME": ""},
                clear=False,
            ), patch.object(configuration.sys, "platform", "darwin"), patch.object(
                configuration.Path, "home", return_value=home
            ):
                self.assertEqual("old@example.org", configuration.configured_ncbi_email())
                registry = project_module.ProjectRegistry()
                self.assertEqual(
                    (
                        home
                        / "Library"
                        / "Application Support"
                        / "ARKHE"
                        / project_module.REGISTRY_FILE_NAME
                    ).resolve(),
                    registry.path,
                )
                self.assertEqual(project_root.resolve(), registry.last_project())


if __name__ == "__main__":
    unittest.main()
