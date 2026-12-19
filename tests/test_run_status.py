from __future__ import annotations

import importlib.util
import json
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch


REPO_ROOT = Path(__file__).resolve().parents[1]
ARKHE_APPLICATION = REPO_ROOT / "arkhe" / "application.py"


def load_treeweaver():
    module_name = "treeweaver_stage5_test"
    spec = importlib.util.spec_from_file_location(module_name, ARKHE_APPLICATION)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"Cannot load {ARKHE_APPLICATION}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[module_name] = module
    spec.loader.exec_module(module)
    return module


class RunStatusTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.treeweaver = load_treeweaver()

    def test_external_success_requires_exit_output_and_completion_marker(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            root = Path(temporary_directory)
            output = root / "result.tree"
            log = root / "tool.log"
            output.write_text("(A,B);\n", encoding="utf-8")
            log.write_text("Analysis completed normally\n", encoding="utf-8")
            passing = self.treeweaver.assess_external_run(
                "tool",
                0,
                [output],
                [log],
                ["completed normally"],
            )
            self.assertTrue(passing.success)

            output.write_text("", encoding="utf-8")
            empty_output = self.treeweaver.assess_external_run(
                "tool", 0, [output], [log], ["completed normally"]
            )
            self.assertFalse(empty_output.success)
            self.assertTrue(any("empty" in message for message in empty_output.messages))

            output.write_text("(A,B);\n", encoding="utf-8")
            log.write_text("process ended\n", encoding="utf-8")
            no_marker = self.treeweaver.assess_external_run(
                "tool", 0, [output], [log], ["completed normally"]
            )
            self.assertFalse(no_marker.success)
            self.assertTrue(any("normal-completion marker" in message for message in no_marker.messages))

    def test_fasta_qc_severity_is_explicit(self) -> None:
        duplicate = [
            self.treeweaver.FastaRecord("A", "ACGT"),
            self.treeweaver.FastaRecord("A", "ACGT"),
        ]
        self.assertEqual("fatal", self.treeweaver.assess_fasta_data_quality(duplicate).state)

        empty_and_illegal = [
            self.treeweaver.FastaRecord("A", ""),
            self.treeweaver.FastaRecord("B", "ACGZ"),
        ]
        assessment = self.treeweaver.assess_fasta_data_quality(empty_and_illegal)
        self.assertEqual("fatal", assessment.state)
        self.assertEqual(
            {"empty_sequence", "illegal_characters"},
            {issue.code for issue in assessment.issues},
        )

        unequal = [
            self.treeweaver.FastaRecord("A", "ACGT"),
            self.treeweaver.FastaRecord("B", "ACGTAC"),
        ]
        self.assertEqual("pass", self.treeweaver.assess_fasta_data_quality(unequal).state)
        self.assertEqual("fatal", self.treeweaver.assess_fasta_data_quality(unequal, expect_alignment=True).state)

        outlier = [
            self.treeweaver.FastaRecord("A", "A" * 10),
            self.treeweaver.FastaRecord("B", "A" * 100),
            self.treeweaver.FastaRecord("C", "A" * 100),
        ]
        self.assertIn(
            "length_outlier",
            {issue.code for issue in self.treeweaver.assess_fasta_data_quality(outlier).issues},
        )

    def test_mrbayes_convergence_parses_asdsf_psrf_and_ess(self) -> None:
        stats = self.treeweaver.parse_mrbayes_stats_text(
            "Average standard deviation of split frequencies = 0.005\n"
            "Average PSRF = 1.001\n"
            "Maximum PSRF = 1.010\n"
            "Minimum ESS = 250\n"
            "Average ESS = 400\n"
        )
        self.assertEqual(0.005, stats.asdsf)
        self.assertEqual(1.01, stats.maximum_psrf)
        self.assertEqual(250, stats.minimum_ess)
        self.assertEqual("converged", self.treeweaver.assess_mcmc_convergence(stats).state)

        bad = self.treeweaver.parse_mrbayes_stats_text(
            "ASDSF = 0.03\nMaximum PSRF = 1.2\nMinimum ESS = 50\n"
        )
        self.assertEqual("not_converged", self.treeweaver.assess_mcmc_convergence(bad).state)

        missing_ess = self.treeweaver.parse_mrbayes_stats_text(
            "ASDSF = 0.005\nMaximum PSRF = 1.0\n"
        )
        self.assertEqual("indeterminate", self.treeweaver.assess_mcmc_convergence(missing_ess).state)

    def test_iqtree_quick_preset_uses_legal_ufboot_minimum(self) -> None:
        with patch.dict("os.environ", ARKHE_LANGUAGE="zh-CN"), patch("builtins.input", side_effect=["1", ""]):
            name, args, bootstrap_type, count, use_bnni = (
                self.treeweaver.ask_iqtree_preset_settings()
            )

        self.assertEqual("快速测试档", name)
        self.assertEqual(["-B", "1000"], args)
        self.assertEqual("ultrafast bootstrap (-B)", bootstrap_type)
        self.assertEqual("1000", count)
        self.assertFalse(use_bnni)

    def test_status_json_keeps_four_dimensions_separate(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            context = self.treeweaver.ProjectContext.create(
                Path(temporary_directory) / "project",
                run_id="status-test",
            )
            self.treeweaver.activate_project_context(context)
            self.treeweaver.record_execution_status("MrBayes", "success", ["exit code 0"])
            self.treeweaver.update_run_status_section(
                "data_qc",
                "warning",
                {"issues": [{"severity": "warning", "message": "length outlier"}]},
            )
            self.treeweaver.update_run_status_section(
                "analysis_reliability",
                "unreliable",
                {"reasons": ["topology conflict"]},
            )
            self.treeweaver.update_run_status_section(
                "mcmc_convergence",
                "not_converged",
                {"metrics": {"ASDSF": 0.03}, "reasons": ["ASDSF too high"]},
            )

            document = json.loads(self.treeweaver.STATUS_JSON_FILE.read_text(encoding="utf-8"))
            report = self.treeweaver.STATUS_REPORT_FILE.read_text(encoding="utf-8")
        self.assertEqual("succeeded", document["execution"]["state"])
        self.assertEqual("warning", document["data_qc"]["state"])
        self.assertEqual("unreliable", document["analysis_reliability"]["state"])
        self.assertEqual("not_converged", document["mcmc_convergence"]["state"])
        self.assertIn("program execution: succeeded", report)
        self.assertIn("MCMC convergence: not_converged", report)


if __name__ == "__main__":
    unittest.main()
