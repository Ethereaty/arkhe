from __future__ import annotations

import importlib.util
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


REPO_ROOT = Path(__file__).resolve().parents[1]
ARKHE_APPLICATION = REPO_ROOT / "arkhe" / "application.py"


def load_treeweaver():
    module_name = "treeweaver_stage1_test"
    spec = importlib.util.spec_from_file_location(module_name, ARKHE_APPLICATION)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"Cannot load {ARKHE_APPLICATION}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[module_name] = module
    spec.loader.exec_module(module)
    return module


class ProjectContextTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.treeweaver = load_treeweaver()

    def test_relative_paths_resolve_from_explicit_anchor(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            anchor = Path(temporary_directory) / "configuration"
            context = self.treeweaver.ProjectContext.create(
                project_root="project",
                input_dir="inputs",
                run_id="relative-run",
                anchor=anchor,
            )
            project_root = (anchor / "project").resolve()
            self.assertEqual(project_root, context.project_root)
            self.assertEqual(project_root / "inputs", context.input_dir)
            self.assertEqual(project_root / "runs" / "relative-run", context.run_dir)
            self.assertEqual(context.run_dir, context.output_dir)
            self.assertEqual(context.run_dir / "tmp", context.temp_dir)
            self.assertEqual(context.run_dir / "logs", context.log_dir)

    def test_absolute_paths_are_preserved(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            root = Path(temporary_directory).resolve()
            project_root = root / "absolute-project"
            input_dir = root / "absolute-input"
            context = self.treeweaver.ProjectContext.create(
                project_root=project_root,
                input_dir=input_dir,
                run_id="absolute-run",
            )
            self.assertEqual(project_root, context.project_root)
            self.assertEqual(input_dir, context.input_dir)

    def test_automatic_run_ids_are_unique(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            project_root = Path(temporary_directory).resolve()
            first = self.treeweaver.ProjectContext.create(project_root)
            second = self.treeweaver.ProjectContext.create(project_root)
            self.assertNotEqual(first.run_id, second.run_id)
            self.assertNotEqual(first.run_dir, second.run_dir)

    def test_unicode_project_label_run_id_is_accepted_by_executor_context(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            project_root = Path(temporary_directory).resolve()
            run_id = "中文_项目_20260717T160000_abcdef12"
            context = self.treeweaver.ProjectContext.create(
                project_root,
                run_id=run_id,
            )
            self.assertEqual(run_id, context.run_id)
            self.assertEqual(project_root / "runs" / run_id, context.run_dir)

    def test_workflow_selected_historical_iqtree_inputs_override_current_defaults(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            root = Path(temporary_directory)
            matrix = root / "historical_matrix.fasta"
            partition = root / "historical_partitions.txt"
            matrix.write_text(">Taxon_a\nACGT\n", encoding="utf-8")
            partition.write_text("DNA, COI = 1-4\n", encoding="utf-8")
            self.treeweaver.ACTIVE_WORKFLOW_ARTIFACT_PATHS = {
                "concatenated_matrix": matrix,
                "partition_file": partition,
            }
            try:
                self.assertEqual(
                    matrix,
                    self.treeweaver.ask_iqtree_alignment_path(root),
                )
                self.assertEqual(
                    partition,
                    self.treeweaver.ask_iqtree_partition_path(root),
                )
            finally:
                self.treeweaver.ACTIVE_WORKFLOW_ARTIFACT_PATHS = {}

    def test_mrbayes_result_discovery_can_prefer_newest_successful_prefix(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            root = Path(temporary_directory)
            output = root / "08_mrbayes"
            output.mkdir()
            default = output / "combined_multigene_for_BI.con.tre"
            final = output / "VALIDATION_FINAL.con.tre"
            default.write_text("(A:1,B:1);\n", encoding="utf-8")
            final.write_text("(A:2,B:2);\n", encoding="utf-8")
            os.utime(default, ns=(1_000_000_000, 1_000_000_000))
            os.utime(final, ns=(2_000_000_000, 2_000_000_000))

            selected = self.treeweaver.find_mrbayes_output_file(
                root,
                [default.name],
                ["*.con.tre"],
                prefer_newest=True,
            )

        self.assertEqual(final, selected)

    def test_full_auto_support_merge_discovers_checked_mrbayes_prefix_without_prompt(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            root = Path(temporary_directory).resolve()
            context = self.treeweaver.ProjectContext.create(
                project_root=root / "project",
                input_dir=root / "input",
                run_id="checked-prefix",
            )
            self.treeweaver.activate_project_context(context)
            self.treeweaver.IQTREE_DIR.mkdir(parents=True)
            self.treeweaver.MRBAYES_DIR.mkdir(parents=True)
            ml_tree = self.treeweaver.IQTREE_DIR / "actual.treefile"
            bi_tree = (
                self.treeweaver.MRBAYES_DIR
                / "combined_multigene_for_BI_checked.nex.con.tre"
            )
            ml_tree.write_text("(A:1,B:1);\n", encoding="utf-8")
            bi_tree.write_text("(A:1,B:1);\n", encoding="utf-8")
            self.treeweaver.write_project_state(
                {
                    "project_dir": str(context.run_dir),
                    "genes": [],
                    "outgroup": "B",
                    "last_completed_step": "mrbayes",
                }
            )
            previous = self.treeweaver.ACTIVE_WORKFLOW_DEFAULTS
            self.treeweaver.ACTIVE_WORKFLOW_DEFAULTS = {"mrbayes": {}}
            try:
                selected_ml, selected_bi, outgroup = (
                    self.treeweaver.collect_support_merge_inputs()
                )
                focus_taxa, helper_outgroup = (
                    self.treeweaver.collect_itol_helper_inputs("B")
                )
            finally:
                self.treeweaver.ACTIVE_WORKFLOW_DEFAULTS = previous

        self.assertEqual(ml_tree, selected_ml)
        self.assertEqual(bi_tree, selected_bi)
        self.assertEqual(("B",), outgroup)
        self.assertEqual([], focus_taxa)
        self.assertEqual(["B"], helper_outgroup)

    def test_launcher_submenus_preserve_every_legacy_analysis_action(self) -> None:
        required_keys = {
            entry.key for entry in self.treeweaver.PROJECT_STEP_MENU_ENTRIES
        }
        optional_keys = {
            entry.key for entry in self.treeweaver.OPTIONAL_ANALYSIS_MENU_ENTRIES
        }
        self.assertEqual({"6", "7"}, optional_keys)
        self.assertEqual(
            set(self.treeweaver.get_menu_actions()),
            required_keys | optional_keys,
        )
        self.assertFalse(required_keys & optional_keys)

    def test_platform_path_normalization_is_explicit(self) -> None:
        normalize = self.treeweaver.normalize_platform_path_text
        self.assertEqual(
            "/mnt/c/data/project",
            normalize(r"C:\data\project", platform_kind="wsl"),
        )
        self.assertEqual(
            r"D:\data\project",
            normalize("/mnt/d/data/project", platform_kind="windows"),
        )
        self.assertEqual(
            "/Users/research/project",
            normalize("/Users/research/project", platform_kind="posix"),
        )
        self.assertEqual(
            "/srv/research/project",
            normalize("/srv/research/project", platform_kind="posix"),
        )
        with self.assertRaises(ValueError):
            normalize(r"D:\data\project", platform_kind="posix")

    def test_active_context_drives_all_analysis_paths(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            root = Path(temporary_directory).resolve()
            context = self.treeweaver.ProjectContext.create(
                project_root=root / "project",
                input_dir=root / "input",
                run_id="path-audit",
            )
            self.treeweaver.activate_project_context(context)
            analysis_paths = [
                self.treeweaver.BASE_DIR,
                self.treeweaver.LOG_DIR,
                self.treeweaver.PROJECT_STATE_FILE,
                self.treeweaver.CLEANED_DIR,
                self.treeweaver.MAFFT_DIR,
                self.treeweaver.CLIPKIT_DIR,
                self.treeweaver.SATURATION_DIR,
                self.treeweaver.CODON_PROCESSING_DIR,
                self.treeweaver.CONCAT_DIR,
                self.treeweaver.IQTREE_DIR,
                self.treeweaver.MRBAYES_DIR,
                self.treeweaver.FINAL_TREE_DIR,
            ]
            for path in analysis_paths:
                Path(path).resolve().relative_to(context.run_dir)
            self.assertEqual(
                context.run_dir / "project_state.json",
                self.treeweaver.get_project_state_path(),
            )
            gene_paths = self.treeweaver.default_gene_path_values("18S")
            self.assertEqual("01_cleaned/18S_clean.fasta", gene_paths["cleaned_fasta"])

    def test_context_creation_does_not_depend_on_process_cwd(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            root = Path(temporary_directory).resolve()
            anchor = root / "anchor"
            unrelated = root / "unrelated"
            unrelated.mkdir()
            previous = Path.cwd()
            try:
                os.chdir(unrelated)
                context = self.treeweaver.ProjectContext.create(
                    "project",
                    "inputs",
                    "cwd-independent",
                    anchor=anchor,
                )
            finally:
                os.chdir(previous)
            self.assertEqual((anchor / "project").resolve(), context.project_root)

    def test_input_discovery_uses_context_input_directory(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            root = Path(temporary_directory).resolve()
            input_dir = root / "external-input"
            input_dir.mkdir()
            fasta = input_dir / "18S.fasta"
            fasta.write_text(">Taxon_A\nACGT\n", encoding="utf-8")
            context = self.treeweaver.ProjectContext.create(
                root / "project",
                input_dir,
                "input-discovery",
            )
            self.treeweaver.activate_project_context(context)
            self.assertEqual([fasta], self.treeweaver.collect_fasta_candidates())

    def test_launch_from_arbitrary_cwd_writes_only_to_run_dir(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            root = Path(temporary_directory).resolve()
            project_root = root / "project"
            input_dir = root / "input"
            launch_cwd = root / "launch-cwd"
            input_dir.mkdir()
            launch_cwd.mkdir()
            command = [
                sys.executable,
                str(ARKHE_APPLICATION),
                "--project-root",
                str(project_root),
                "--input-dir",
                str(input_dir),
                "--run-id",
                "arbitrary-cwd",
            ]
            environment = os.environ.copy()
            environment["TREEWEAVER_CONFIG_HOME"] = str(root / "config-home")
            completed = subprocess.run(
                command,
                cwd=launch_cwd,
                env=environment,
                input="14\n",
                text=True,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                timeout=10,
            )
            self.assertEqual(0, completed.returncode, completed.stderr)
            run_dir = project_root / "runs" / "arbitrary-cwd"
            self.assertTrue((run_dir / "logs" / "pipeline.log").is_file())
            self.assertEqual([], list(launch_cwd.iterdir()))

    def test_project_initialization_writes_analysis_files_under_run_dir(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            root = Path(temporary_directory).resolve()
            project_root = root / "project"
            input_dir = root / "input"
            launch_cwd = root / "launch-cwd"
            input_dir.mkdir()
            launch_cwd.mkdir()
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
                    "initialize-run",
                ],
                cwd=launch_cwd,
                env=environment,
                input="1\ny\n14\n",
                text=True,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                timeout=10,
            )
            self.assertEqual(0, completed.returncode, completed.stderr)
            run_dir = project_root / "runs" / "initialize-run"
            self.assertTrue((run_dir / "project_state.json").is_file())
            self.assertTrue((run_dir / "01_cleaned").is_dir())
            self.assertTrue((run_dir / "09_final_tree" / "final_keep").is_dir())
            self.assertTrue((run_dir / "logs" / "last_action.txt").is_file())
            self.assertEqual([], list(launch_cwd.iterdir()))


if __name__ == "__main__":
    unittest.main()
