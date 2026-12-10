from __future__ import annotations

import json
import socket
import tempfile
import unittest
from pathlib import Path

from arkhe.cli_adapter import (
    ApplicationExitRequested,
    ConsoleAdapter,
    ProjectMenuSummary,
    WorkflowDisplayRow,
)
from arkhe.artifact_registry import ArtifactRegistry, ArtifactRegistryError, register_external_file
from arkhe.artifacts import ArtifactClass
from arkhe.project import ProjectStore
from arkhe.i18n import SIMPLIFIED_CHINESE
from arkhe.project_scope import (
    ProjectLockError,
    ProjectScope,
    ProjectScopeError,
    ProjectWorkflowLock,
)


class Phase5StartupAndScopeTests(unittest.TestCase):
    def make_adapter(self, answers: list[str]) -> tuple[ConsoleAdapter, list[str]]:
        values = iter(answers)
        output: list[str] = []
        return ConsoleAdapter(
            lambda _prompt: next(values),
            output.append,
            language=SIMPLIFIED_CHINESE,
        ), output

    def test_new_project_uses_default_parent_without_path_prompt(self) -> None:
        adapter, output = self.make_adapter(["My Project"])
        request = adapter.new_project_request(Path("/tmp/projects"))
        self.assertIsNotNone(request)
        self.assertEqual("My Project", request.project_name)
        self.assertEqual(Path("/tmp/projects").resolve() / "My_Project", request.project_root)
        self.assertEqual("\n新建项目", output[0])
        self.assertTrue(any("项目位置" in line for line in output))

    def test_new_project_never_discards_the_name_when_parent_is_current_directory(self) -> None:
        adapter, _output = self.make_adapter(["Named Project"])
        current = Path("/tmp/current")
        request = adapter.new_project_request(current)
        self.assertIsNotNone(request)
        self.assertEqual(current.resolve() / "Named_Project", request.project_root)

    def test_new_project_name_cannot_escape_default_parent(self) -> None:
        adapter, _output = self.make_adapter(["../A/B:C"])
        request = adapter.new_project_request(Path("/tmp/projects"))
        self.assertIsNotNone(request)
        self.assertEqual(Path("/tmp/projects").resolve() / "_A_B_C", request.project_root)
        self.assertEqual(Path("/tmp/projects").resolve(), request.project_root.parent)

    def test_q_quit_and_exit_are_global_console_exit_commands(self) -> None:
        for command in ("q", "QUIT", " exit "):
            adapter, _output = self.make_adapter([command])
            with self.subTest(command=command), self.assertRaises(ApplicationExitRequested):
                adapter.run_mode_menu()

    def test_project_identity_is_unique_and_survives_move(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            base = Path(temporary_directory)
            first = ProjectStore(base / "first")
            second = ProjectStore(base / "second")
            first_config = first.create("Same name")
            second_config = second.create("Same name")
            self.assertNotEqual(first_config.project_id, second_config.project_id)
            moved = (base / "first").rename(base / "moved")
            self.assertEqual(
                first_config.project_id,
                ProjectStore(moved).load().project_id,
            )
            marker = json.loads((moved / ".arkhe_project").read_text(encoding="utf-8"))
            self.assertEqual(first_config.project_id, marker["project_id"])

    def test_project_scope_rejects_parent_sibling_and_escape_symlink(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            base = Path(temporary_directory)
            project = base / "project"
            sibling = base / "sibling"
            project.mkdir()
            sibling.mkdir()
            (sibling / "data.fasta").write_text(">x\nACGT\n", encoding="utf-8")
            scope = ProjectScope(project)
            self.assertTrue(scope.contains(project / "inside.txt"))
            self.assertFalse(scope.contains(base))
            self.assertFalse(scope.contains(sibling / "data.fasta"))
            with self.assertRaises(ProjectScopeError):
                scope.require(sibling / "data.fasta")
            link = project / "escape"
            try:
                link.symlink_to(sibling, target_is_directory=True)
            except (OSError, NotImplementedError):
                return
            self.assertFalse(scope.contains(link / "data.fasta"))

    def test_same_project_lock_conflicts_but_other_project_does_not(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            base = Path(temporary_directory)
            first = ProjectStore(base / "one")
            second = ProjectStore(base / "two")
            first.create("One")
            second.create("Two")
            lock_one = ProjectWorkflowLock(first.project_root, "run-a", "full_auto").acquire()
            try:
                with self.assertRaises(ProjectLockError):
                    ProjectWorkflowLock(first.project_root, "run-b", "semi_auto").acquire()
                lock_two = ProjectWorkflowLock(second.project_root, "run-c", "full_auto").acquire()
                lock_two.release()
            finally:
                lock_one.release()
            self.assertFalse((first.project_root / "logs" / "workflow.lock").exists())

    def test_same_host_lock_with_dead_pid_is_recovered(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            store = ProjectStore(Path(temporary_directory) / "project")
            store.create("Stale lock")
            lock_path = store.project_root / "logs" / "workflow.lock"
            lock_path.parent.mkdir(parents=True, exist_ok=True)
            lock_path.write_text(
                json.dumps(
                    {
                        "schema_version": 1,
                        "owner_token": "dead-owner",
                        "project_root": ".",
                        "run_id": "old-run",
                        "mode": "full_auto",
                        "pid": 999_999_999,
                        "hostname": socket.gethostname(),
                        "started_at": "2026-01-01T00:00:00+00:00",
                    }
                )
                + "\n",
                encoding="utf-8",
            )

            recovered = ProjectWorkflowLock(
                store.project_root,
                "new-run",
                "full_auto",
            ).acquire()
            try:
                current = json.loads(lock_path.read_text(encoding="utf-8"))
                self.assertTrue(recovered.owned)
                self.assertEqual("new-run", current["run_id"])
                self.assertNotEqual("dead-owner", current["owner_token"])
            finally:
                recovered.release()

            self.assertFalse(lock_path.exists())

    def test_registry_refuses_cross_project_or_uncopied_external_file(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            base = Path(temporary_directory)
            first = ProjectStore(base / "one")
            second = ProjectStore(base / "two")
            first_project = first.create("One")
            second.create("Two")
            outside = second.project_root / "input" / "standardized" / "COI.raw.fasta"
            outside.parent.mkdir(parents=True)
            outside.write_text(">Taxon_a\nACGT\n", encoding="utf-8")
            registry = ArtifactRegistry(
                first.project_root,
                "run-a",
                project_id=first_project.project_id,
            )
            with self.assertRaises(ArtifactRegistryError):
                registry.register_file(
                    outside,
                    "raw_fasta",
                    ArtifactClass.PRIMARY,
                    "input_standardization",
                    gene="COI",
                )
            with self.assertRaises(ArtifactRegistryError):
                register_external_file(
                    registry,
                    outside,
                    "raw_fasta",
                    ArtifactClass.PRIMARY,
                    gene="COI",
                )
            imported = register_external_file(
                registry,
                outside,
                "raw_fasta",
                ArtifactClass.PRIMARY,
                gene="COI",
                copy_into=first.project_root / "input" / "original",
            )
            self.assertTrue(registry.resolve_path(imported).is_relative_to(first.project_root))

    def test_continue_menu_is_only_visible_for_unfinished_work(self) -> None:
        base = dict(
            project_name="Project",
            project_root=Path("/project"),
            gene_names=("COI", "16S", "18S", "28S"),
            taxa_count=0,
            ingroup_count=0,
            outgroup_count=0,
            focal_count=0,
            current_run_id=None,
            current_run_state="not created",
            current_run_dir=None,
            workflow=(WorkflowDisplayRow("Input configured", "pending"),),
            recommendation="configure input",
        )
        adapter, output = self.make_adapter(["0"])
        self.assertEqual("0", adapter.project_menu(ProjectMenuSummary(**base)))
        self.assertNotIn("继续未完成任务", "\n".join(output))

        adapter, output = self.make_adapter(["1"])
        summary = ProjectMenuSummary(**base, unfinished_run_ids=("run-a",))
        self.assertEqual("1", adapter.project_menu(summary))
        self.assertIn("1. 继续未完成任务", "\n".join(output))


if __name__ == "__main__":
    unittest.main()
