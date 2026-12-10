from __future__ import annotations

import json
import tempfile
import unittest
from pathlib import Path

from arkhe.model_preparation import (
    ModelPreparationError,
    map_model_to_mrbayes,
    mrbayes_model_selection_command,
    prepare_partition_models,
    parse_mrbayes_scheme_nexus,
)
from arkhe.presets import (
    CLIPKIT_PRESETS,
    IQTREE_PRESETS,
    MAFFT_PRESETS,
    MRBAYES_PRESETS,
    PresetError,
    validate_iqtree_custom,
    validate_mrbayes_custom,
)
from arkhe.project import ProjectStore
from arkhe.saturation import (
    DatasetDecision,
    SaturationError,
    SaturationMeasurement,
    SaturationRecommendation,
    SaturationState,
    classify_measurement,
    interpret_saturation,
    make_saturation_record,
    prepared_dataset_labels,
    write_saturation_outputs,
)
from arkhe.workflow_builder import (
    CLIPKIT,
    COI_PARTITIONS,
    CONCATENATION,
    IQTREE,
    MRBAYES,
    SATURATION,
    ProjectCapabilities,
    WorkflowBuildError,
    resolve_workflow,
)
from arkhe.workflow_schema import (
    AnalysisTarget,
    WorkflowSchemaError,
    WorkflowSource,
    write_workflow_documents,
)


class Phase5PresetTests(unittest.TestCase):
    def test_mafft_auto_is_only_ordinary_preset(self) -> None:
        self.assertEqual(("--auto",), MAFFT_PRESETS["AUTO"].arguments)
        self.assertEqual(["AUTO"], [key for key, value in MAFFT_PRESETS.items() if value.ordinary])

    def test_mafft_advanced_commands_match_official_forms(self) -> None:
        self.assertEqual(("--globalpair", "--maxiterate", "1000"), MAFFT_PRESETS["G_INS_I"].arguments)
        self.assertEqual(("--localpair", "--maxiterate", "1000"), MAFFT_PRESETS["L_INS_I"].arguments)
        self.assertEqual(
            ("--genafpair", "--maxiterate", "1000", "--ep", "0"),
            MAFFT_PRESETS["E_INS_I"].arguments,
        )

    def test_clipkit_preserves_codon_and_site_log_contract(self) -> None:
        self.assertIn("--codon", CLIPKIT_PRESETS["protein_coding"].arguments)
        self.assertIn("--log", CLIPKIT_PRESETS["protein_coding"].arguments)
        self.assertNotIn("--codon", CLIPKIT_PRESETS["rDNA"].arguments)

    def test_iqtree_test_exploratory_and_formal_are_exact(self) -> None:
        self.assertEqual(("-m", "MFP+MERGE", "-B", "1000"), IQTREE_PRESETS["TEST"].arguments())
        self.assertEqual(1000, IQTREE_PRESETS["EXPLORATORY"].sh_alrt)
        self.assertTrue(IQTREE_PRESETS["EXPLORATORY"].bnni)
        self.assertEqual(5000, IQTREE_PRESETS["FORMAL"].ufboot)
        self.assertEqual("FORMAL_CANDIDATE", IQTREE_PRESETS["FORMAL"].result_label)

    def test_iqtree_custom_rejects_illegal_support_counts(self) -> None:
        with self.assertRaises(PresetError):
            validate_iqtree_custom(ufboot=100)
        with self.assertRaises(PresetError):
            validate_iqtree_custom(ufboot=1000, sh_alrt=999)

    def test_mrbayes_presets_have_exact_requested_parameters(self) -> None:
        self.assertEqual(100_000, MRBAYES_PRESETS["TEST"].ngen)
        self.assertEqual(2_000_000, MRBAYES_PRESETS["EXPLORATORY"].ngen)
        self.assertEqual(10_000_000, MRBAYES_PRESETS["FORMAL"].ngen)
        self.assertEqual(20_000_000, MRBAYES_PRESETS["EXTENDED"].ngen)
        for preset in MRBAYES_PRESETS.values():
            self.assertEqual(2, preset.nruns)
            self.assertEqual(4, preset.nchains)
            self.assertEqual(0.25, preset.burninfrac)

    def test_mrbayes_custom_validation_is_fail_closed(self) -> None:
        with self.assertRaises(PresetError):
            validate_mrbayes_custom(ngen=0)
        with self.assertRaises(PresetError):
            validate_mrbayes_custom(ngen=1000, nruns=1)
        custom = validate_mrbayes_custom(ngen=500_000, samplefreq=100)
        self.assertEqual("CUSTOM", custom.result_label)


class Phase5ModelPreparationTests(unittest.TestCase):
    def test_iqtree_mrbayes_scheme_parser_preserves_explicit_lset_arguments(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            path = Path(temporary_directory) / "models.best_scheme.nex"
            path.write_text(
                "#NEXUS\nbegin mrbayes;\n"
                "lset applyto=(1) nst=2 rates=gamma;\n"
                "lset applyto=(2) nst=6 rates=invgamma;\nend;\n",
                encoding="utf-8",
            )
            self.assertEqual(
                {"COI": "nst=2 rates=gamma", "16S": "nst=6 rates=invgamma"},
                parse_mrbayes_scheme_nexus(path, ("COI", "16S")),
            )

    def test_official_mrbayes_model_restriction_command_is_explicit(self) -> None:
        command = mrbayes_model_selection_command(
            "four_gene.partitions.nex", threads=4, seed=7, prefix="mb_models"
        )
        self.assertIn("-mset", command)
        self.assertEqual("mrbayes", command[command.index("-mset") + 1])
        self.assertEqual("MF", command[command.index("-m") + 1])

    def test_gtr_invgamma_mapping_records_commands(self) -> None:
        mapping = map_model_to_mrbayes("1", "GTR+I+G4")
        self.assertEqual(6, mapping.nst)
        self.assertEqual("invgamma", mapping.rates)
        self.assertIn("nst=6 rates=invgamma", mapping.lset_command)
        self.assertIn("statefreqpr=dirichlet", mapping.prset_command)

    def test_equal_frequency_models_remain_explicit(self) -> None:
        mapping = map_model_to_mrbayes("2", "K2P+G4")
        self.assertEqual(2, mapping.nst)
        self.assertEqual("fixed(equal)", mapping.statefreq)
        self.assertTrue(mapping.exactly_equivalent)

    def test_frequency_modifier_is_warned_not_silently_approximated(self) -> None:
        mapping = map_model_to_mrbayes("3", "HKY+F+I")
        self.assertFalse(mapping.exactly_equivalent)
        self.assertIn("not copied", mapping.approximation_warning)

    def test_unsupported_model_or_rate_is_rejected(self) -> None:
        with self.assertRaises(ModelPreparationError):
            map_model_to_mrbayes("1", "TIM2+G4")
        with self.assertRaises(ModelPreparationError):
            map_model_to_mrbayes("1", "GTR+R4")

    def test_missing_partition_models_are_explicit_error(self) -> None:
        with self.assertRaises(ModelPreparationError):
            prepare_partition_models({})


class Phase5WorkflowBuilderTests(unittest.TestCase):
    def setUp(self) -> None:
        self.temporary = tempfile.TemporaryDirectory()
        self.store = ProjectStore(Path(self.temporary.name) / "project")
        self.project = self.store.create("Project")

    def tearDown(self) -> None:
        self.temporary.cleanup()

    def source(self, target: AnalysisTarget, **changes: object) -> WorkflowSource:
        values = {
            "execution_order": (),
            "saturation_enabled": False,
            "custom_steps": (),
            "presets": {"mafft": "AUTO", "iqtree": "TEST", "mrbayes": "TEST"},
            "resource_preset": "LOCAL_4",
        }
        values.update(changes)
        return WorkflowSource.create(self.project.project_id, target, **values)

    def raw_capability(self) -> ProjectCapabilities:
        return ProjectCapabilities(True, (), (), ())

    def prepared_capability(self) -> ProjectCapabilities:
        return ProjectCapabilities(False, ("matrix-a",), ("partition-a",), ())

    def test_analysis_target_is_required_before_presets(self) -> None:
        source = self.source(AnalysisTarget.IQTREE_ONLY)
        self.assertEqual(AnalysisTarget.IQTREE_ONLY, source.analysis_target)
        self.assertEqual("TEST", source.presets["iqtree"])

    def test_sequential_order_is_validated(self) -> None:
        with self.assertRaises(WorkflowSchemaError):
            self.source(AnalysisTarget.BOTH_SEQUENTIAL, execution_order=("iqtree", "iqtree"))
        source = self.source(
            AnalysisTarget.BOTH_SEQUENTIAL,
            execution_order=("mrbayes", "iqtree"),
        )
        self.assertEqual(("mrbayes", "iqtree"), source.execution_order)

    def test_custom_analysis_requires_steps(self) -> None:
        with self.assertRaises(WorkflowSchemaError):
            self.source(AnalysisTarget.CUSTOM)

    def test_iqtree_only_from_raw_adds_all_prerequisites(self) -> None:
        resolved = resolve_workflow(
            self.source(AnalysisTarget.IQTREE_ONLY), self.store, "run-a", self.raw_capability()
        )
        self.assertEqual("input_validation", resolved.steps[0])
        self.assertIn(CONCATENATION, resolved.auto_added_steps)
        self.assertIn(IQTREE, resolved.steps)
        self.assertNotIn(MRBAYES, resolved.steps)

    def test_mrbayes_only_reuses_valid_prepared_matrix(self) -> None:
        resolved = resolve_workflow(
            self.source(AnalysisTarget.MRBAYES_ONLY),
            self.store,
            "run-a",
            self.prepared_capability(),
        )
        self.assertEqual(("matrix-a", "partition-a"), resolved.reusable_artifact_ids)
        self.assertNotIn(CLIPKIT, resolved.steps)
        self.assertIn(MRBAYES, resolved.steps)

    def test_parallel_analysis_has_one_internal_parallel_group(self) -> None:
        resolved = resolve_workflow(
            self.source(AnalysisTarget.BOTH_PARALLEL),
            self.store,
            "run-a",
            self.prepared_capability(),
        )
        self.assertEqual(((IQTREE, MRBAYES),), resolved.parallel_groups)

    def test_sequential_analysis_has_no_parallel_group(self) -> None:
        resolved = resolve_workflow(
            self.source(
                AnalysisTarget.BOTH_SEQUENTIAL,
                execution_order=("iqtree", "mrbayes"),
            ),
            self.store,
            "run-a",
            self.prepared_capability(),
        )
        self.assertEqual((), resolved.parallel_groups)

    def test_saturation_is_inserted_before_concatenation(self) -> None:
        resolved = resolve_workflow(
            self.source(AnalysisTarget.IQTREE_ONLY, saturation_enabled=True),
            self.store,
            "run-a",
            self.raw_capability(),
        )
        self.assertLess(resolved.steps.index(COI_PARTITIONS), resolved.steps.index(SATURATION))
        self.assertLess(resolved.steps.index(SATURATION), resolved.steps.index(CONCATENATION))

    def test_saturation_terminal_stops_without_concatenation(self) -> None:
        resolved = resolve_workflow(
            self.source(AnalysisTarget.SATURATION),
            self.store,
            "run-a",
            self.raw_capability(),
        )
        self.assertEqual(SATURATION, resolved.steps[-1])
        self.assertNotIn(CONCATENATION, resolved.steps)

    def test_impossible_task_is_rejected_before_run(self) -> None:
        empty = ProjectCapabilities(False, (), (), ())
        with self.assertRaises(WorkflowBuildError):
            resolve_workflow(
                self.source(AnalysisTarget.IQTREE_ONLY), self.store, "run-a", empty
            )

    def test_workflow_cannot_cross_project_identity(self) -> None:
        other = WorkflowSource.create("twproj_other", AnalysisTarget.PREPARED_DATA)
        with self.assertRaises(WorkflowBuildError):
            resolve_workflow(other, self.store, "run-a", self.raw_capability())

    def test_resource_preset_does_not_change_scientific_preset(self) -> None:
        local = resolve_workflow(
            self.source(AnalysisTarget.IQTREE_ONLY, resource_preset="LOCAL_4"),
            self.store, "run-a", self.prepared_capability(),
        )
        server = resolve_workflow(
            self.source(AnalysisTarget.IQTREE_ONLY, resource_preset="SERVER_16"),
            self.store, "run-b", self.prepared_capability(),
        )
        self.assertEqual(local.resolved_parameters["iqtree"], server.resolved_parameters["iqtree"])
        self.assertNotEqual(local.resolved_parameters["resource"], server.resolved_parameters["resource"])

    def test_workflow_source_and_resolved_files_are_immutable(self) -> None:
        source = self.source(AnalysisTarget.IQTREE_ONLY)
        run = self.store.create_run("run-a", overrides={"workflow": source.to_dict()})
        resolved = resolve_workflow(source, self.store, run.run_id, self.prepared_capability())
        paths = write_workflow_documents(source, resolved, self.store.project_root, run.run_dir)
        self.assertTrue(all(path.is_file() for path in paths))
        self.assertEqual(source.workflow_id, json.loads(paths[0].read_text())["workflow_id"])
        with self.assertRaises(WorkflowSchemaError):
            write_workflow_documents(source, resolved, self.store.project_root, run.run_dir)

    def test_custom_preset_requires_validated_run_local_parameters(self) -> None:
        source = self.source(
            AnalysisTarget.IQTREE_ONLY,
            presets={"mafft": "AUTO", "iqtree": "CUSTOM"},
        )
        with self.assertRaises(WorkflowBuildError):
            resolve_workflow(source, self.store, "run-a", self.prepared_capability())
        custom = validate_iqtree_custom(ufboot=1000, sh_alrt=1000, bnni=True)
        source = self.source(
            AnalysisTarget.IQTREE_ONLY,
            presets={"mafft": "AUTO", "iqtree": "CUSTOM"},
            custom_parameters={"iqtree": custom.__dict__},
        )
        resolved = resolve_workflow(source, self.store, "run-a", self.prepared_capability())
        self.assertEqual("CUSTOM", resolved.resolved_parameters["iqtree"]["preset_id"])
        self.assertNotIn("CUSTOM", self.store.load().analysis_defaults)


class Phase5SaturationTests(unittest.TestCase):
    @staticmethod
    def measurement(
        dataset: str,
        *,
        iss: float = 0.2,
        sym: float = 0.7,
        psym: float = 0.001,
        asym: float = 0.6,
        pasym: float = 0.001,
        count: int = 20,
    ) -> SaturationMeasurement:
        return SaturationMeasurement(dataset, count, iss, sym, psym, asym, pasym)

    def test_clear_coi3_recommends_coi123(self) -> None:
        values = tuple(self.measurement(name) for name in ("COI123", "COI12", "COI3"))
        result = interpret_saturation(values)
        self.assertEqual(SaturationRecommendation.USE_COI123, result.recommendation)

    def test_coi3_risk_and_clear_coi12_recommends_coi12(self) -> None:
        values = (
            self.measurement("COI123", iss=0.8),
            self.measurement("COI12"),
            self.measurement("COI3", iss=0.8),
        )
        result = interpret_saturation(values)
        self.assertEqual(SaturationRecommendation.CONSIDER_COI12, result.recommendation)
        self.assertEqual(SaturationState.SATURATION_RISK, result.states["COI3"])

    def test_conflicting_tree_shapes_are_uncertain(self) -> None:
        value = self.measurement("COI3", iss=0.65, sym=0.7, asym=0.6)
        self.assertEqual(SaturationState.UNCERTAIN, classify_measurement(value))

    def test_small_sample_is_uncertain(self) -> None:
        self.assertEqual(
            SaturationState.UNCERTAIN,
            classify_measurement(self.measurement("COI3", count=3)),
        )

    def test_missing_dataset_is_rejected(self) -> None:
        with self.assertRaises(SaturationError):
            interpret_saturation((self.measurement("COI3"),))

    def test_treeweaver_never_selects_dataset_automatically(self) -> None:
        self.assertEqual(("COI123",), prepared_dataset_labels(DatasetDecision.COI123))
        self.assertEqual(("COI12",), prepared_dataset_labels(DatasetDecision.COI12))
        self.assertEqual(("COI123", "COI12"), prepared_dataset_labels(DatasetDecision.BOTH))
        self.assertEqual((), prepared_dataset_labels(DatasetDecision.STOP))

    def test_saturation_outputs_are_machine_and_human_readable(self) -> None:
        values = tuple(self.measurement(name) for name in ("COI123", "COI12", "COI3"))
        record = make_saturation_record(values, DatasetDecision.BOTH, dambe_version="7")
        with tempfile.TemporaryDirectory() as temporary_directory:
            paths = write_saturation_outputs(record, temporary_directory)
            document = json.loads(paths[0].read_text(encoding="utf-8"))
            self.assertFalse(document["automatic_third_position_deletion"])
            self.assertEqual(["COI123", "COI12"], document["prepared_dataset_labels"])
            self.assertIn("never removes", paths[2].read_text(encoding="utf-8"))


if __name__ == "__main__":
    unittest.main()
