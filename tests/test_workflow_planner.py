from __future__ import annotations

import json
import tempfile
import unittest
from copy import deepcopy
from dataclasses import replace
from pathlib import Path

from arkhe.artifact_registry import ArtifactRegistry, project_identifier
from arkhe.artifacts import ArtifactClass, ArtifactStatus, TaxonScope
from arkhe.cli_adapter import ConsoleAdapter
from arkhe.dependency_graph import DEFAULT_STEP_ORDER
from arkhe.project import ProjectStore
from arkhe.workflow import (
    StepState,
    WorkflowPlanner,
    compute_step_fingerprint,
    effective_analysis_defaults,
    attempted_step_requires_stop,
    write_workflow_outputs,
)


GENES = ("COI", "16S", "18S", "28S")


class WorkflowPlannerTests(unittest.TestCase):
    def setUp(self) -> None:
        self.temporary = tempfile.TemporaryDirectory()
        self.root = Path(self.temporary.name) / "project"
        self.store = ProjectStore(self.root)
        self.project = self.store.create("FourGene")
        self.run = self.store.create_run("run-a")
        self.registry = ArtifactRegistry(
            self.root,
            self.run.run_id,
            project_id=project_identifier(self.project),
        )
        self.tool_versions = {"mafft": "7", "clipkit": "2", "iqtree": "3", "mrbayes": "3.2"}

    def tearDown(self) -> None:
        self.temporary.cleanup()

    def file(self, name: str, text: str = "test\n") -> Path:
        path = self.run.run_dir / "planner-fixtures" / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(text, encoding="utf-8")
        return path

    def planner(self, *, project=None, flags=None) -> WorkflowPlanner:
        return WorkflowPlanner(
            project or self.project,
            self.run.config,
            self.registry,
            self.tool_versions,
            "test-version",
            runtime_flags=flags,
        )

    def add_artifact(
        self,
        artifact_type: str,
        name: str,
        producer: str,
        *,
        gene: str = "",
        sources=(),
        fingerprint: str = "",
        scope: TaxonScope = TaxonScope.NOT_APPLICABLE,
        parameters=None,
    ):
        values = dict(parameters or {})
        if fingerprint:
            values["step_fingerprint"] = fingerprint
        return self.registry.register_file(
            self.file(name, ">Taxon_a\nACGT\n" if artifact_type.endswith("fasta") or artifact_type in {"raw_fasta", "clean_fasta", "aligned_fasta", "codon_alignment", "trimmed_alignment", "concatenated_matrix"} else "record\n"),
            artifact_type,
            ArtifactClass.PRIMARY,
            producer,
            gene=gene,
            taxon_scope=scope,
            source_artifact_ids=tuple(item.artifact_id for item in sources),
            input_hashes={item.artifact_id: item.output_hash for item in sources},
            parameters=values,
        )

    def seed_inputs(self) -> None:
        metadata = self.add_artifact(
            "taxon_metadata", "taxa.tsv", "input_validation", scope=TaxonScope.ALL
        )
        raws = []
        for gene in GENES:
            raws.append(
                self.add_artifact(
                    "raw_fasta", f"{gene}.raw.fasta", "input_validation", gene=gene, scope=TaxonScope.ALL
                )
            )
        inputs = [*raws, metadata]
        fingerprint = compute_step_fingerprint(
            "input_validation", self.project, self.run.config, inputs, self.tool_versions, "test-version"
        )
        for artifact in inputs:
            self.registry._artifacts[artifact.artifact_id] = replace(
                artifact, parameters={"step_fingerprint": fingerprint}
            )

    def complete(self, step_id: str) -> None:
        planner = self.planner()
        inputs = planner._inputs_for_step(step_id)[0]
        fingerprint = compute_step_fingerprint(
            step_id, self.project, self.run.config, inputs, self.tool_versions, "test-version"
        )
        if step_id in {"fasta_qc", "mafft", "clipkit"}:
            artifact_type = {
                "fasta_qc": "clean_fasta",
                "mafft": "aligned_fasta",
                "clipkit": "trimmed_alignment",
            }[step_id]
            for gene in GENES:
                sources = [item for item in inputs if item.gene == gene]
                self.add_artifact(
                    artifact_type,
                    f"{gene}.{step_id}.fasta",
                    step_id,
                    gene=gene,
                    sources=sources,
                    fingerprint=fingerprint,
                    scope=TaxonScope.ALL,
                )
                if step_id == "mafft" and gene == "COI":
                    self.add_artifact(
                        "codon_alignment",
                        f"{gene}.codon_aligned.fasta",
                        step_id,
                        gene=gene,
                        sources=sources,
                        fingerprint=fingerprint,
                        scope=TaxonScope.ALL,
                    )
            return
        outputs = {
            "taxon_overlap": (("taxon_gene_matrix", "taxon_gene_matrix.tsv"), ("validation_report", "taxon_validation.tsv")),
            "concatenation": (
                ("concatenated_matrix", "combined.fasta"),
                ("partition_file", "partitions.txt"),
                ("concatenation_info", "combined_info.txt"),
            ),
            "iqtree": (("iqtree_tree", "iq.treefile"), ("iqtree_model", "iq.iqtree"), ("iqtree_log", "iq.log")),
            "mrbayes": (("mrbayes_tree", "bi.con.tre"), ("mrbayes_convergence_report", "bi.mcmc")),
            "ml_rooting": (("rooted_tree", "ml.rooted.treefile"),),
            "bi_rooting": (("rooted_tree", "bi.rooted.treefile"),),
            "rooting_comparison": (("tree_comparison_report", "comparison.tsv"),),
            "final_report": (("report", "final.md"),),
        }[step_id]
        for artifact_type, name in outputs:
            parameters = {}
            if step_id == "ml_rooting":
                parameters["tree_source"] = "iqtree"
            elif step_id == "bi_rooting":
                parameters["tree_source"] = "mrbayes"
            self.add_artifact(
                artifact_type,
                name,
                step_id,
                sources=inputs,
                fingerprint=fingerprint,
                parameters=parameters,
            )

    def complete_through(self, last_step: str) -> None:
        self.seed_inputs()
        for step in ("fasta_qc", "taxon_overlap", "mafft", "clipkit", "concatenation", "iqtree", "mrbayes"):
            self.complete(step)
            if step == last_step:
                break

    # 1
    def test_new_project_recommends_input_validation(self) -> None:
        plan = self.planner().plan()
        self.assertEqual("input_validation", plan.recommended_next_step)
        self.assertEqual(StepState.READY, plan.state_of("input_validation"))

    # 2
    def test_after_qc_recommends_taxon_overlap(self) -> None:
        self.seed_inputs()
        self.complete("fasta_qc")
        self.assertEqual("taxon_overlap", self.planner().plan().recommended_next_step)

    # 3
    def test_after_alignment_recommends_clipkit(self) -> None:
        self.seed_inputs()
        for step in ("fasta_qc", "taxon_overlap", "mafft"):
            self.complete(step)
        self.assertEqual("clipkit", self.planner().plan().recommended_next_step)

    def test_clipkit_uses_codon_alignment_for_coi_and_aligned_fasta_for_rdna(self) -> None:
        self.seed_inputs()
        for step in ("fasta_qc", "taxon_overlap", "mafft"):
            self.complete(step)

        selected = self.planner()._inputs_for_step("clipkit")[0]
        by_gene = {artifact.gene: artifact.artifact_type for artifact in selected}

        self.assertEqual("codon_alignment", by_gene["COI"])
        self.assertEqual("aligned_fasta", by_gene["16S"])
        self.assertEqual("aligned_fasta", by_gene["18S"])
        self.assertEqual("aligned_fasta", by_gene["28S"])

    # 4
    def test_completed_steps_are_reused(self) -> None:
        self.seed_inputs()
        self.complete("fasta_qc")
        plan = self.planner().plan()
        self.assertIn("fasta_qc", plan.reusable_steps)
        self.assertNotIn("fasta_qc", plan.planned_steps)

    # 5
    def test_changed_input_stales_corresponding_downstream(self) -> None:
        self.complete_through("concatenation")
        raw = next(item for item in self.registry.artifacts if item.artifact_type == "raw_fasta" and item.gene == "COI")
        self.registry.resolve_path(raw).write_text(">Taxon_a\nACGTA\n", encoding="utf-8")
        self.registry.refresh_file_statuses()
        plan = self.planner().plan()
        self.assertEqual(StepState.STALE, plan.state_of("fasta_qc"))
        self.assertEqual(StepState.STALE, plan.state_of("mafft"))
        self.assertEqual(StepState.STALE, plan.state_of("concatenation"))

    # 6
    def test_iqtree_parameter_change_does_not_stale_mrbayes(self) -> None:
        self.complete_through("mrbayes")
        defaults = deepcopy(self.project.analysis_defaults)
        defaults["iqtree"]["bootstrap_replicates"] = 2000
        changed = self.project.updated(analysis_defaults=defaults)
        plan = self.planner(project=changed).plan()
        self.assertEqual(StepState.STALE, plan.state_of("iqtree"))
        self.assertIn(plan.state_of("mrbayes"), {StepState.COMPLETED, StepState.COMPLETED_WITH_WARNINGS})

    # 7
    def test_mrbayes_parameter_change_does_not_stale_iqtree(self) -> None:
        self.complete_through("mrbayes")
        defaults = deepcopy(self.project.analysis_defaults)
        defaults["mrbayes"]["ngen"] = 9000000
        changed = self.project.updated(analysis_defaults=defaults)
        plan = self.planner(project=changed).plan()
        self.assertEqual(StepState.STALE, plan.state_of("mrbayes"))
        self.assertIn(plan.state_of("iqtree"), {StepState.COMPLETED, StepState.COMPLETED_WITH_WARNINGS})

    # 8
    def test_strict_taxon_mismatch_blocks_concatenation(self) -> None:
        self.seed_inputs()
        for step in ("fasta_qc", "taxon_overlap", "mafft", "clipkit"):
            self.complete(step)
        defaults = deepcopy(self.project.analysis_defaults)
        defaults["concatenation"]["mode"] = "strict"
        changed = self.project.updated(analysis_defaults=defaults)
        plan = self.planner(project=changed, flags={"strict_taxon_mismatch": True, "strict_difference_taxa": ("Taxon_x",)}).plan()
        self.assertEqual(StepState.BLOCKED, plan.state_of("concatenation"))
        self.assertIn("strict_taxon_mismatch", [reason.code for reason in plan.blocking_reasons])

    # 9
    def test_allow_missing_can_continue_with_taxon_mismatch(self) -> None:
        self.seed_inputs()
        for step in ("fasta_qc", "taxon_overlap", "mafft", "clipkit"):
            self.complete(step)
        plan = self.planner(flags={"strict_taxon_mismatch": True}).plan()
        self.assertEqual(StepState.READY, plan.state_of("concatenation"))

    # 10
    def test_qc_fatal_blocks_downstream(self) -> None:
        self.seed_inputs()
        self.complete("fasta_qc")
        plan = self.planner(flags={"qc_fatal": True, "qc_fatal_taxa": ("Taxon_bad",)}).plan()
        self.assertEqual(StepState.BLOCKED, plan.state_of("taxon_overlap"))
        self.assertIn("qc_fatal", [reason.code for reason in plan.blocking_reasons])

    # 11
    def test_iqtree_and_mrbayes_are_both_ready_after_concatenation(self) -> None:
        self.complete_through("concatenation")
        plan = self.planner().plan()
        self.assertEqual(StepState.READY, plan.state_of("iqtree"))
        self.assertEqual(StepState.READY, plan.state_of("mrbayes"))

    # 12
    def test_ml_only_does_not_complete_ml_bi_comparison(self) -> None:
        self.complete_through("iqtree")
        plan = self.planner().plan()
        self.assertNotIn(plan.state_of("rooting_comparison"), {StepState.COMPLETED, StepState.COMPLETED_WITH_WARNINGS})
        self.assertEqual(StepState.READY, plan.state_of("ml_rooting"))

    # 13
    def test_advanced_optional_analyses_are_absent_from_default_workflow(self) -> None:
        self.assertEqual(tuple(DEFAULT_STEP_ORDER), tuple(step.step_id for step in self.planner().plan().steps))
        self.assertNotIn("dambe", DEFAULT_STEP_ORDER)
        self.assertNotIn("coi12", DEFAULT_STEP_ORDER)

    # 14
    def test_recommended_workflow_has_one_overall_confirmation(self) -> None:
        prompts = []
        adapter = ConsoleAdapter(lambda prompt: prompts.append(prompt) or "1", lambda _message: None)
        choice = adapter.confirm_workflow_plan(self.planner().plan())
        self.assertEqual("start", choice.action)
        self.assertEqual(1, len(prompts))

    # 15
    def test_workflow_plan_json_has_schema_and_required_fields(self) -> None:
        plan = self.planner().plan()
        plan_path, status_path = write_workflow_outputs(plan, self.run.run_dir)
        value = json.loads(plan_path.read_text(encoding="utf-8"))
        status = json.loads(status_path.read_text(encoding="utf-8"))
        self.assertEqual(1, value["schema_version"])
        self.assertEqual("run-a", value["run_id"])
        self.assertIn("step_fingerprints", value)
        self.assertIn("selected_artifacts", value)
        self.assertEqual(1, status["schema_version"])

    def test_run_overrides_supply_validation_models_without_mutating_project(self) -> None:
        run = self.store.create_run(
            "validation-overrides",
            overrides={
                "mrbayes": {
                    "ngen": 2000,
                    "partition_models": {gene: "nst=6 rates=gamma" for gene in GENES},
                }
            },
        )
        effective = effective_analysis_defaults(self.project, run.config)
        self.assertEqual(2000, effective["mrbayes"]["ngen"])
        self.assertEqual(set(GENES), set(effective["mrbayes"]["partition_models"]))
        self.assertEqual({}, self.project.analysis_defaults["mrbayes"]["partition_models"])

    def test_failed_attempt_stops_confirmed_batch_before_retry(self) -> None:
        plan = WorkflowPlanner(
            self.project,
            self.run.config,
            self.registry,
            prior_states={"input_validation": StepState.FAILED},
        ).plan()
        self.assertTrue(attempted_step_requires_stop(plan, "input_validation"))
        self.assertFalse(attempted_step_requires_stop(plan, "final_report"))

    def test_historical_mafft_reuses_when_only_unrelated_run_settings_change(self) -> None:
        self.seed_inputs()
        for step in ("fasta_qc", "taxon_overlap", "mafft"):
            self.complete(step)
        new_run = self.store.create_run(
            "new-validation-run",
            overrides={"iqtree": {"bootstrap_replicates": 100}},
        )
        self.registry.run_id = new_run.run_id
        plan = WorkflowPlanner(
            self.project,
            new_run.config,
            self.registry,
            tool_versions={},
            treeweaver_version="test-version",
        ).plan()
        self.assertEqual(StepState.COMPLETED_WITH_WARNINGS, plan.state_of("mafft"))
        self.assertNotIn("mafft", plan.stale_steps)


if __name__ == "__main__":
    unittest.main()
