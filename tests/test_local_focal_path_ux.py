from __future__ import annotations

import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from arkhe.cli_adapter import ConsoleAdapter


class LocalFocalPathUxTests(unittest.TestCase):
    @staticmethod
    def make_adapter(*answers: str) -> tuple[ConsoleAdapter, list[str]]:
        pending = iter(answers)
        messages: list[str] = []
        return ConsoleAdapter(lambda _prompt: next(pending), messages.append, language="zh-CN"), messages

    @staticmethod
    def write_fasta(path: Path, header: str, sequence: str = "ACGT") -> None:
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(f">{header}\n{sequence}\n", encoding="utf-8")

    def test_folder_imports_multiple_genes_without_confirmation_prompt(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            folder = Path(temporary_directory) / "focal fastas"
            folder.mkdir()
            self.write_fasta(folder / "new_species_CO1.fasta", "new_COI")
            self.write_fasta(folder / "new_species_16S.fna", "new_16S")
            (folder / "notes.txt").write_text("not FASTA", encoding="utf-8")
            adapter, messages = self.make_adapter("2", str(folder), "")

            values = adapter.local_focal_input(ask_confirmation=False)

            self.assertEqual({"COI", "16S"}, set(values or {}))
            self.assertIn(">new_COI\nACGT", (values or {})["COI"])
            self.assertIn(">new_16S\nACGT", (values or {})["16S"])
            self.assertIn("- COI: 1 个文件", messages)
            self.assertIn("- 16S: 1 个文件", messages)

    def test_multiple_shell_dragged_files_for_same_gene_are_concatenated(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            folder = Path(temporary_directory)
            first = folder / "sample one COI.fa"
            second = folder / "sample two COX1.fasta"
            self.write_fasta(first, "sample_one", "AAAA")
            self.write_fasta(second, "sample_two", "CCCC")
            dragged_paths = f'"{first}" "{second}"'
            adapter, messages = self.make_adapter("y", "2", dragged_paths, "")

            values = adapter.local_focal_input()

            self.assertEqual(
                ">sample_one\nAAAA\n>sample_two\nCCCC\n",
                (values or {})["COI"],
            )
            self.assertIn("- COI: 2 个文件", messages)

    def test_invalid_path_and_empty_folder_stay_on_screen_then_recover(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            folder = Path(temporary_directory)
            missing = folder / "does not exist"
            empty = folder / "empty"
            empty.mkdir()
            valid = folder / "target_COX1.fna"
            self.write_fasta(valid, "target", "TTTT")
            adapter, messages = self.make_adapter(
                "y",
                "2",
                str(missing),
                str(empty),
                str(valid),
                "",
            )

            values = adapter.local_focal_input()

            self.assertEqual(">target\nTTTT\n", (values or {})["COI"])
            output = "\n".join(messages)
            self.assertIn("路径不存在，请重新粘贴", output)
            self.assertIn("这个文件夹中没有找到 FASTA", output)
            self.assertIn("已添加 COI", output)

    def test_parent_folder_scans_exactly_one_nested_level(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            parent = Path(temporary_directory) / "parent"
            nested = parent / "one level"
            included = nested / "new_species_18S.fasta"
            excluded = nested / "too deep" / "new_species_28S.fasta"
            self.write_fasta(included, "new_18S")
            self.write_fasta(excluded, "new_28S")
            adapter, _messages = self.make_adapter("y", "2", str(parent), "")

            values = adapter.local_focal_input()

            self.assertEqual({"18S"}, set(values or {}))
            self.assertIn(">new_18S", (values or {})["18S"])

    def test_unrecognized_filename_can_be_assigned_manually(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            fasta = Path(temporary_directory) / "new_species_marker.fasta"
            self.write_fasta(fasta, "new_species", "GGGG")
            adapter, messages = self.make_adapter("y", "2", str(fasta), "3", "")

            values = adapter.local_focal_input()

            self.assertEqual({"18S"}, set(values or {}))
            self.assertEqual(">new_species\nGGGG\n", (values or {})["18S"])
            self.assertTrue(
                any("无法从文件名识别基因" in message for message in messages)
            )

    def test_read_error_is_reported_and_next_path_can_be_added(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            folder = Path(temporary_directory)
            unreadable = folder / "unreadable_COI.fasta"
            valid = folder / "target_16S.fasta"
            self.write_fasta(unreadable, "unreadable")
            self.write_fasta(valid, "target_16S")
            adapter, messages = self.make_adapter(
                "y", "2", str(unreadable), str(valid), ""
            )
            original_read_text = Path.read_text

            def read_text(path: Path, *args: object, **kwargs: object) -> str:
                if path == unreadable:
                    raise OSError("permission denied")
                return original_read_text(path, *args, **kwargs)

            with patch.object(Path, "read_text", autospec=True, side_effect=read_text):
                values = adapter.local_focal_input()

            self.assertEqual({"16S"}, set(values or {}))
            self.assertTrue(any("无法读取 FASTA" in message for message in messages))


if __name__ == "__main__":
    unittest.main()
