from __future__ import annotations

import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from arkhe.application import (
    import_optional_local_focal_sequences,
    run_project_input_flow,
)
from arkhe.cli_adapter import ConsoleAdapter
from arkhe.project import ProjectStore


class StubFocalAdapter(ConsoleAdapter):
    def __init__(
        self,
        selections: list[dict[str, str] | None],
        retry_answers: list[bool] | None = None,
    ) -> None:
        super().__init__(language="zh-CN")
        self.selections = iter(selections)
        self.retry_answers = iter(retry_answers or [])
        self.messages: list[str] = []
        self.selection_calls = 0
        self.confirmation_flags: list[bool] = []

    def local_focal_input(
        self,
        *,
        ask_confirmation: bool = True,
    ) -> dict[str, str] | None:
        self.selection_calls += 1
        self.confirmation_flags.append(ask_confirmation)
        return next(self.selections)

    def write(self, message: str = "") -> None:
        self.messages.append(message)

    def yes_no(self, _prompt: str, *, default: bool = False) -> bool:
        return next(self.retry_answers, default)


class LocalFocalRetryTests(unittest.TestCase):
    def test_existing_project_input_menu_exposes_direct_local_focal_entry(self) -> None:
        messages: list[str] = []
        adapter = ConsoleAdapter(
            lambda _prompt: "5",
            messages.append,
            language="zh-CN",
        )
        selected = adapter.input_source_menu(include_local_focal=True)

        self.assertEqual("5", selected)
        self.assertTrue(any("本地目标物种 FASTA" in message for message in messages))

    def test_invalid_fasta_retries_inside_the_same_input_workflow(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            store = ProjectStore(Path(temporary_directory) / "project")
            store.create("Focal retry")
            adapter = StubFocalAdapter(
                [
                    {"COI": ">New_species\n"},
                    {"COI": ">New_species\nACGT\n"},
                ],
                [True],
            )

            outputs = import_optional_local_focal_sequences(store, adapter)  # type: ignore[arg-type]

            self.assertEqual(2, adapter.selection_calls)
            self.assertEqual(store.project_root / "input" / "raw" / "COI.fasta", outputs["COI"])
            self.assertIn(">New_species\nACGT\n", outputs["COI"].read_text(encoding="utf-8"))
            self.assertTrue(any("不会返回启动第一步" in message for message in adapter.messages))

    def test_declining_retry_keeps_the_project_and_returns_no_local_output(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            store = ProjectStore(Path(temporary_directory) / "project")
            store.create("Focal cancel")
            adapter = StubFocalAdapter(
                [{"16S": ">New_species\n"}],
                [False],
            )

            outputs = import_optional_local_focal_sequences(store, adapter)  # type: ignore[arg-type]

            self.assertEqual({}, outputs)
            self.assertTrue(store.project_file.is_file())
            self.assertFalse((store.project_root / "input" / "raw" / "16S.fasta").exists())

    def test_direct_local_focal_source_does_not_repeat_the_confirmation_question(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            store = ProjectStore(Path(temporary_directory) / "project")
            store.create("Direct focal input")
            adapter = StubFocalAdapter(
                [{"28S": ">New_species\nACGT\n"}],
            )

            with patch(
                "arkhe.application.run_taxa_role_wizard",
                return_value=True,
            ), patch("arkhe.application.show_project_taxa_table"):
                imported = run_project_input_flow(  # type: ignore[arg-type]
                    store,
                    adapter,
                    source_kind="local_focal",
                )

            self.assertTrue(imported)
            self.assertEqual([False], adapter.confirmation_flags)
            self.assertTrue((store.project_root / "input" / "raw" / "28S.fasta").is_file())


if __name__ == "__main__":
    unittest.main()
