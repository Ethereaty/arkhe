from __future__ import annotations

import json
import tempfile
import unittest
from unittest.mock import patch
from pathlib import Path

from arkhe.analysis_service import (
    AnalysisCreationError,
    create_coi_analysis,
    create_multilocus_analysis,
)
from arkhe.project import ProjectGeneConfig, ProjectStore
from arkhe.workflow_builder import (
    ASAP,
    BARCODE_REPORT,
    BPTP,
    COI_AWARE_ALIGNMENT,
    COI_ML_TREE,
    K2P_DISTANCE,
)
from arkhe.workflow_schema import load_run_workflow


class AnalysisServiceTests(unittest.TestCase):
    def setUp(self) -> None:
        self.temporary = tempfile.TemporaryDirectory()
        self.root = Path(self.temporary.name) / "project"
        self.store = ProjectStore(self.root)

    def tearDown(self) -> None:
        self.temporary.cleanup()

    def create_project(self, markers: tuple[str, ...]) -> None:
        genes = tuple(
            ProjectGeneConfig(
                marker,
                f"input/{marker}.fasta",
                "protein-coding" if marker in {"COI", "COX1"} else "rDNA",
            )
            for marker in markers
        )
        self.store.create("Analysis project", genes=genes)
        sequences = {
            "COI": (
                ">Taxon_a\nATGAAAATG\n"
                ">Taxon_b\nATGAAGATG\n"
            ),
            "16S": (
                ">Taxon_a\nACGTACGT\n"
                ">Taxon_b\nACGTTCGT\n"
            ),
        }
        for marker in markers:
            path = self.root / "input" / f"{marker}.fasta"
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(sequences[marker], encoding="utf-8")

    def test_coi_creation_persists_one_analysis_instance_and_snapshot(self) -> None:
        self.create_project(("COI", "16S"))
        self.store.update(
            focal_taxa=("Taxon_a",),
            biological_outgroups=("Taxon_b",),
            rooting_reference="Taxon_b",
        )
        created = create_coi_analysis(
            self.store, parameters={"coi": {"genetic_code": 9}},
            analysis_id="coi-analysis",
            modules={
                "p_distance": True,
                "k2p": True,
                "asap": True,
                "bptp": True,
            },
        )
        run = created.project_run.run_dir
        config = json.loads((run / "run_config.json").read_text())
        snapshot = json.loads((run / "dataset_snapshot.json").read_text())
        self.assertEqual(2, config["schema_version"])
        self.assertEqual("coi-analysis", config["analysis_id"])
        self.assertEqual("coi_barcode", config["analysis_type"])
        self.assertEqual(["COI"], snapshot["markers"])
        roles = snapshot["selection_rules"]["role_assignments"]
        self.assertEqual(
            {"focal", "outgroup"},
            set(roles.values()),
        )
        self.assertEqual(
            ["Taxon_b"],
            snapshot["selection_rules"]["rooting_reference"],
        )
        self.assertTrue((run / "inputs" / "COI.fasta").is_file())
        self.assertTrue((run / "workflow.original.yaml").is_file())

        workflow = load_run_workflow(run)
        self.assertEqual(2, workflow.workflow_semantics_version)
        self.assertIn((COI_AWARE_ALIGNMENT, K2P_DISTANCE), workflow.dependency_edges)
        self.assertIn((COI_AWARE_ALIGNMENT, ASAP), workflow.dependency_edges)
        self.assertNotIn((K2P_DISTANCE, ASAP), workflow.dependency_edges)
        self.assertIn((COI_ML_TREE, BPTP), workflow.dependency_edges)
        self.assertIn(BARCODE_REPORT, workflow.finalizer_waits_for)

    def test_multilocus_creation_uses_snapshot_materialized_inputs(self) -> None:
        self.create_project(("COI", "16S"))
        created = create_multilocus_analysis(
            self.store, parameters={"coi": {"genetic_code": 9}},
            analysis_id="phylogeny-analysis",
            analysis_goal="maximum_likelihood",
        )
        run = created.project_run.run_dir
        self.assertTrue((run / "inputs" / "COI.fasta").is_file())
        self.assertTrue((run / "inputs" / "16S.fasta").is_file())
        self.assertIn(
            ">Taxon_a",
            (run / "inputs" / "COI.fasta").read_text(),
        )
        self.assertIn(
            ">Taxon_a",
            (run / "inputs" / "16S.fasta").read_text(),
        )
        workflow = load_run_workflow(run)
        self.assertEqual(
            created.dataset_snapshot.dataset_hash,
            workflow.resolved_parameters["dataset"]["dataset_hash"],
        )
        self.assertEqual(
            "multilocus_phylogeny",
            workflow.resolved_parameters["analysis_context"]["analysis_type"],
        )

    def test_explicit_parameters_reach_runtime_defaults_and_preserve_requested_values(self) -> None:
        from arkhe.application import _phase5_runtime_defaults

        self.create_project(("COI", "16S"))
        requested = {"coi": {"genetic_code": 9}, "iqtree": {"model": "GTR+G", "ufboot": 5000}, "mrbayes": {"ngen": 20_000_000}, "random_seed": 24680}
        created = create_multilocus_analysis(
            self.store, analysis_id="custom-analysis", parameters=requested,
        )
        with patch("arkhe.application.find_iqtree_executable", return_value=None):
            runtime = _phase5_runtime_defaults(created.resolved_workflow, self.store)
        self.assertEqual(5000, runtime["iqtree"]["bootstrap_replicates"])
        self.assertEqual("GTR+G", runtime["iqtree"]["model"])
        self.assertEqual(20_000_000, runtime["mrbayes"]["ngen"])
        self.assertEqual(100, runtime["mrbayes"]["samplefreq"])
        self.assertEqual(["--seed", "24680"], runtime["iqtree"]["extra_args"])
        config = json.loads((created.project_run.run_dir / "run_config.json").read_text())
        self.assertEqual(requested, config["parameters"]["parameters"])
        self.assertEqual({"ngen": 20_000_000}, requested["mrbayes"])

    def test_named_presets_are_effective_and_defaults_remain_test(self) -> None:
        self.create_project(("COI", "16S"))
        baseline = create_multilocus_analysis(self.store, parameters={"coi": {"genetic_code": 9}}, analysis_id="default-analysis")
        self.assertEqual(100_000, baseline.resolved_workflow.resolved_parameters["mrbayes"]["ngen"])
        self.assertEqual("TEST", baseline.workflow_source.result_label)
        formal = create_multilocus_analysis(
            self.store, parameters={"coi": {"genetic_code": 9}}, analysis_id="formal-analysis",
            presets={"iqtree": "FORMAL", "mrbayes": "EXTENDED"},
        )
        self.assertEqual(5000, formal.resolved_workflow.resolved_parameters["iqtree"]["ufboot"])
        self.assertEqual(20_000_000, formal.resolved_workflow.resolved_parameters["mrbayes"]["ngen"])
        self.assertEqual("FORMAL_CANDIDATE", formal.workflow_source.result_label)

    def test_invalid_parameters_are_rejected_before_repository_bootstrap(self) -> None:
        self.create_project(("COI", "16S"))
        for parameters, goal, presets in (
            ({"iqtree": {"ufboot": 1}}, "ml_bi", None),
            ({"mrbayes": {"ngen": 20_000_000}}, "maximum_likelihood", None),
            ({"iqtree": {"ufboot": 5000}}, "ml_bi", {"iqtree": "TEST"}),
            ({"coi": {"genetic_code": 999}}, "ml_bi", None),
            ({"mrbayes": {"ngen": True}}, "ml_bi", None),
        ):
            with self.subTest(parameters=parameters), self.assertRaises(AnalysisCreationError):
                create_multilocus_analysis(
                    self.store, parameters=parameters, analysis_goal=goal, presets=presets,
                )
            self.assertFalse((self.root / "repository" / "current.json").exists())


if __name__ == "__main__":
    unittest.main()
