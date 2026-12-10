from __future__ import annotations

import json
import tempfile
import unittest
from pathlib import Path

from arkhe.project import ProjectStore
from arkhe.model_preparation import mrbayes_model_selection_command
from arkhe.provenance_reports import generate_publication_reports, parse_actual_results
from arkhe.resource_settings import (
    ResourceSettingError,
    make_iqtree_resource_setting,
    parse_iqtree_actual_threads,
)
from arkhe.workflow_schema import AnalysisTarget, ResolvedWorkflow, WorkflowSource
from arkhe.workflow_builder import ProjectCapabilities, resolve_workflow


class IqtreeResourceSettingTests(unittest.TestCase):
    def test_automatic_uses_official_auto_syntax_without_cap(self) -> None:
        setting = make_iqtree_resource_setting("AUTO", logical_cores=10)
        self.assertEqual(("-T", "AUTO"), setting.arguments)
        self.assertIsNone(setting.max_threads)
        self.assertIsNone(setting.to_dict()["actual_threads"])

    def test_standard_caps_use_auto_benchmark_and_ntmax(self) -> None:
        expected = {
            "MAX_8": ("-T", "AUTO", "-ntmax", "8"),
            "MAX_12": ("-T", "AUTO", "-ntmax", "12"),
            "MAX_16": ("-T", "AUTO", "-ntmax", "16"),
        }
        for preset, command in expected.items():
            with self.subTest(preset=preset):
                self.assertEqual(
                    command,
                    make_iqtree_resource_setting(preset, logical_cores=32).arguments,
                )

    def test_custom_positive_integer_has_no_arkhe_cap(self) -> None:
        setting = make_iqtree_resource_setting("CUSTOM_4096", logical_cores=8192)
        self.assertEqual(4096, setting.max_threads)
        self.assertEqual(("-T", "AUTO", "-ntmax", "4096"), setting.arguments)

    def test_custom_above_reported_cores_warns_but_is_kept(self) -> None:
        setting = make_iqtree_resource_setting("CUSTOM_24", logical_cores=10)
        self.assertEqual(24, setting.max_threads)
        self.assertIn("exceeds", setting.warning)

    def test_invalid_custom_values_are_rejected(self) -> None:
        for value in ("CUSTOM_0", "CUSTOM_-1", "CUSTOM_nope"):
            with self.subTest(value=value), self.assertRaises(ResourceSettingError):
                make_iqtree_resource_setting(value, logical_cores=10)

    def test_legacy_resource_ids_remain_readable(self) -> None:
        self.assertEqual(4, make_iqtree_resource_setting("LOCAL_4", logical_cores=10).max_threads)
        self.assertEqual(16, make_iqtree_resource_setting("SERVER_16", logical_cores=10).max_threads)

    def test_actual_thread_parser_uses_only_explicit_report(self) -> None:
        self.assertEqual(6, parse_iqtree_actual_threads("BEST NUMBER OF THREADS: 6\n"))
        self.assertEqual(7, parse_iqtree_actual_threads("Optimal number of threads: 7\n"))
        self.assertEqual(8, parse_iqtree_actual_threads("Using 8 threads for the analysis\n"))

    def test_actual_thread_parser_does_not_guess(self) -> None:
        self.assertIsNone(parse_iqtree_actual_threads("-T AUTO -ntmax 12\n10 logical cores\n"))

    def test_model_preparation_uses_the_same_auto_and_cap_contract(self) -> None:
        command = mrbayes_model_selection_command(
            "parts.nex", alignment_file="matrix.fasta", threads="AUTO", max_threads=12,
            seed=9, prefix="models",
        )
        self.assertIn(("-T", "AUTO", "--seed"), tuple(zip(command, command[1:], command[2:])))
        self.assertIn(("-ntmax", "12"), tuple(zip(command, command[1:])))

    def test_new_workflow_default_is_recommended_maximum_twelve(self) -> None:
        source = WorkflowSource.create("project", AnalysisTarget.IQTREE_ONLY)
        self.assertEqual("MAX_12", source.resource_preset)

    def test_resolved_workflow_keeps_mrbayes_execution_record(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            store = ProjectStore(Path(temporary) / "project")
            project = store.create("MPI resource")
            source = WorkflowSource.create(
                project.project_id,
                AnalysisTarget.MRBAYES_ONLY,
                presets={"mafft": "AUTO", "mrbayes": "TEST"},
                custom_parameters={
                    "mrbayes_resource": {
                        "status": "SERIAL_MRBAYES",
                        "build": "serial",
                        "nruns": 2,
                        "nchains": 4,
                        "total_chains": 8,
                        "effective_processes": 1,
                    }
                },
            )
            resolved = resolve_workflow(
                source, store, "run-a", ProjectCapabilities(True, (), (), ())
            )
            self.assertEqual(
                "SERIAL_MRBAYES", resolved.resolved_parameters["mrbayes_resource"]["status"]
            )


class IqtreeResourceReportTests(unittest.TestCase):
    def test_resolved_workflow_and_reports_keep_requested_and_actual_values(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            store = ProjectStore(root / "project")
            project = store.create("Resources")
            run = store.create_run("resource-report")
            source = WorkflowSource.create(
                project.project_id,
                AnalysisTarget.IQTREE_ONLY,
                resource_preset="MAX_12",
                result_label="TEST",
            )
            resource = make_iqtree_resource_setting("MAX_12", logical_cores=10).to_dict()
            workflow = ResolvedWorkflow(
                source=source,
                run_id=run.run_id,
                steps=("iqtree",),
                auto_added_steps=(),
                reusable_artifact_ids=(),
                parallel_groups=(),
                resolved_parameters={
                    "resource": resource,
                    "iqtree": {"model": "MFP+MERGE", "ufboot": 1000, "sh_alrt": 1000},
                    "random_seed": 7,
                },
                warnings=(),
            )
            iqtree_dir = run.run_dir / "07_iqtree"
            iqtree_dir.mkdir(parents=True)
            (iqtree_dir / "run.log").write_text(
                "BEST NUMBER OF THREADS: 6\n", encoding="utf-8"
            )
            (run.run_dir / "manifest.json").write_text(
                json.dumps({"software_versions": {"iqtree": "3.0"}, "commands": []}),
                encoding="utf-8",
            )
            outputs = generate_publication_reports(store, run.run_dir, workflow)
            parameter_text = outputs["parameters"].read_text(encoding="utf-8")
            methods_text = outputs["methods_en"].read_text(encoding="utf-8")
            self.assertIn("max_threads\t12", parameter_text)
            self.assertIn("system_logical_cores\t10", parameter_text)
            self.assertIn("IQ-TREE actual threads\t6", parameter_text)
            self.assertIn("actual threads=6", methods_text)
            summary = json.loads(outputs["summary_json"].read_text(encoding="utf-8"))
            self.assertEqual(
                6,
                summary["actual_execution_parameters"]["iqtree"]["actual_threads"],
            )
            self.assertEqual(6, parse_actual_results(run.run_dir)["iqtree_actual_threads"])


if __name__ == "__main__":
    unittest.main()
