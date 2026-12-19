from __future__ import annotations

import json
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace

from arkhe.cli_adapter import (
    ConsoleAdapter,
    MenuEntry,
    ProjectMenuSummary,
    WorkflowDisplayRow,
    build_project_menu_summary,
)
from arkhe.project import ProjectStore
from arkhe.i18n import SIMPLIFIED_CHINESE
from arkhe.workflow_schema import AnalysisTarget
from arkhe.taxa import TaxonRecord, write_taxa_tsv


class ConsoleAdapterTests(unittest.TestCase):
    def make_adapter(
        self,
        answers: list[str],
    ) -> tuple[ConsoleAdapter, list[str]]:
        iterator = iter(answers)
        output: list[str] = []
        return ConsoleAdapter(
            lambda _prompt: next(iterator),
            output.append,
            language=SIMPLIFIED_CHINESE,
        ), output

    def test_console_adapter_defaults_to_english(self) -> None:
        output: list[str] = []
        adapter = ConsoleAdapter(lambda _prompt: "0", output.append)
        self.assertEqual("0", adapter.startup_menu())
        rendered = "\n".join(output)
        self.assertIn("Choose a run mode", rendered)
        self.assertNotIn("请选择运行方式", rendered)

    def test_startup_menu_asks_run_mode_before_project(self) -> None:
        adapter, output = self.make_adapter(["0"])
        self.assertEqual("0", adapter.startup_menu())
        rendered = "\n".join(output)
        self.assertIn("请选择运行方式", rendered)
        self.assertIn("1. 半自动模式", rendered)
        self.assertIn("2. 全自动模式", rendered)
        self.assertNotIn("新建", rendered)
        self.assertNotIn("FASTA", rendered)

    def test_project_menu_and_semi_auto_steps_match_phase5_contract(self) -> None:
        summary = ProjectMenuSummary(
            project_name="FourGene",
            project_root=Path("/project"),
            gene_names=("COI", "16S", "18S", "28S"),
            taxa_count=4,
            ingroup_count=2,
            outgroup_count=1,
            focal_count=1,
            current_run_id="run-a",
            current_run_state="not_run",
            current_run_dir=Path("/project/runs/run-a"),
            workflow=(WorkflowDisplayRow("Input configured", "complete"),),
            recommendation="Phase 4",
        )
        adapter, output = self.make_adapter(["5", "6"])
        self.assertEqual("7", adapter.project_menu(summary))
        rendered_main = "\n".join(output)
        self.assertIn("5. 添加或导入序列", rendered_main)
        self.assertNotIn("1. 继续未完成任务", rendered_main)

        selected = adapter.semi_auto_step_menu()
        self.assertEqual("6", selected)
        rendered = "\n".join(output)
        self.assertIn("1. 输入或下载序列", rendered)
        self.assertIn("6. COI 饱和度记录", rendered)
        self.assertIn("11. 报告和归档", rendered)

    def test_dashboard_reads_taxa_and_recorded_run_status_without_planning(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            root = Path(temporary_directory) / "project"
            store = ProjectStore(root)
            store.create("FourGene")
            write_taxa_tsv(
                root / "taxa.tsv",
                (
                    TaxonRecord("Focal_taxon", "Focal taxon", "ingroup", "yes"),
                    TaxonRecord("Ingroup_taxon", "Ingroup taxon", "ingroup", "no"),
                    TaxonRecord("Outgroup_taxon", "Outgroup taxon", "outgroup", "no"),
                    TaxonRecord("Review_taxon", "Review taxon", "unassigned", "no"),
                ),
            )
            for gene_name in ("COI", "16S", "18S", "28S"):
                (root / "input" / f"{gene_name}.fasta").write_text(
                    ">Focal_taxon\nACGT\n",
                    encoding="utf-8",
                )
            run = store.create_run("run-a")
            status = {
                "schema_version": 1,
                "run_id": "run-a",
                "updated_at": "2026-07-11T10:00:00+08:00",
                "execution": {
                    "state": "warning",
                    "steps": {
                        "FASTA QC and header cleaning": {"state": "succeeded"},
                        "Taxon overlap check": {"state": "succeeded"},
                        "MAFFT alignment": {"state": "succeeded"},
                        "ClipKIT trimming": {"state": "succeeded"},
                        "Concatenate gene matrices": {"state": "warning"},
                    },
                },
            }
            (run.run_dir / "status.json").write_text(
                json.dumps(status),
                encoding="utf-8",
            )

            summary = build_project_menu_summary(store, "run-a", language=SIMPLIFIED_CHINESE)

        self.assertEqual(4, summary.taxa_count)
        self.assertEqual(2, summary.ingroup_count)
        self.assertEqual(1, summary.outgroup_count)
        self.assertEqual(1, summary.focal_count)
        states = {row.label: row.state for row in summary.workflow}
        self.assertEqual("complete", states["Input configured"])
        self.assertEqual("complete", states["Alignment"])
        self.assertEqual("attention", states["Concatenation"])
        self.assertIn("新建自动执行任务", summary.recommendation)

    def test_full_auto_asks_analysis_before_any_preset(self) -> None:
        adapter, output = self.make_adapter(["5"])
        self.assertEqual(AnalysisTarget.BOTH_PARALLEL, adapter.analysis_target_menu())
        rendered = "\n".join(output)
        self.assertIn("请选择本次要完成的分析", rendered)
        self.assertIn("IQ-TREE 与 MrBayes 同时运行", rendered)
        self.assertNotIn("UFBoot", rendered)
        self.assertNotIn("ngen", rendered)

    def test_preset_menus_show_exact_parameters_not_only_names(self) -> None:
        adapter, output = self.make_adapter(["1", "1", "1"])
        self.assertEqual("AUTO", adapter.mafft_preset())
        self.assertEqual("TEST", adapter.iqtree_preset())
        self.assertEqual("TEST", adapter.mrbayes_preset())
        rendered = "\n".join(output)
        self.assertIn("--auto", rendered)
        self.assertIn("-B 1000", rendered)
        self.assertIn("ngen=100000", rendered)
        self.assertIn("nruns=2", rendered)

    def test_artifact_number_selection_accepts_zero_to_cancel(self) -> None:
        first = SimpleNamespace(
            artifact_id="artifact-a",
            gene="COI",
            artifact_type="aligned_fasta",
            path="runs/run-a/aligned.fasta",
            run_id="run-a",
        )
        second = SimpleNamespace(
            artifact_id="artifact-b",
            gene="COI",
            artifact_type="aligned_fasta",
            path="runs/run-b/aligned.fasta",
            run_id="run-b",
        )
        selection = SimpleNamespace(
            recommended=first,
            candidates=(first, second),
        )
        adapter, _output = self.make_adapter(["2", "0"])

        choice = adapter.choose_artifact_candidate(selection)

        self.assertEqual("cancel", choice.action)
        self.assertEqual("", choice.artifact_id)
        self.assertIsNone(choice.external_path)


if __name__ == "__main__":
    unittest.main()
