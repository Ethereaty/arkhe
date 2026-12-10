from __future__ import annotations

import importlib.util
import sys
import tempfile
import unittest
from dataclasses import asdict
from pathlib import Path

from arkhe.project import ProjectStore
from arkhe.taxa import TaxonRecord, write_taxa_tsv


REPO_ROOT = Path(__file__).resolve().parents[1]
ARKHE_APPLICATION = REPO_ROOT / "arkhe" / "application.py"
REFERENCE_DIR = REPO_ROOT / "tests" / "fixtures" / "stage3_golden"


def load_treeweaver():
    module_name = "treeweaver_stage3_test"
    spec = importlib.util.spec_from_file_location(module_name, ARKHE_APPLICATION)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"Cannot load {ARKHE_APPLICATION}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[module_name] = module
    spec.loader.exec_module(module)
    return module


class MrBayesAnalysisConfigTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.treeweaver = load_treeweaver()
        cls.partitions = [
            cls.treeweaver.Partition("18S", Path("18S.fasta"), 4, 1, 4),
            cls.treeweaver.Partition("COI", Path("COI.fasta"), 6, 5, 10),
        ]

    def make_config(self, outgroup: tuple[str, ...] = ()):
        return self.treeweaver.AnalysisConfig(
            outgroup=outgroup,
            partition_models=("nst=2 rates=gamma", "nst=6 rates=invgamma"),
            ngen=10000,
            samplefreq=100,
            nchains=4,
            nruns=2,
            burnin=25,
            burnin_mode="fixture",
            log_filename="BI_log.txt",
            prset="statefreqpr=dirichlet(1,1,1,1)",
            unlink=("statefreq", "revmat", "shape", "pinvar"),
            ratepr="variable",
        )

    def test_no_outgroup_block_matches_golden_file(self) -> None:
        actual = self.treeweaver.format_mrbayes_block(self.partitions, self.make_config())
        expected = (REFERENCE_DIR / "mrbayes_config_no_outgroup.nex").read_text(encoding="utf-8")
        self.assertEqual(expected, actual)

    def test_with_outgroup_block_matches_golden_file(self) -> None:
        actual = self.treeweaver.format_mrbayes_block(
            self.partitions,
            self.make_config(("Outgroup taxon",)),
        )
        expected = (REFERENCE_DIR / "mrbayes_config_with_outgroup.nex").read_text(encoding="utf-8")
        self.assertEqual(expected, actual)

    def test_setting_outgroup_changes_only_outgroup_field_and_command(self) -> None:
        before = self.make_config()
        after = before.with_outgroup(("Outgroup taxon",))
        before_values = asdict(before)
        after_values = asdict(after)
        self.assertEqual((), before_values.pop("outgroup"))
        self.assertEqual(("Outgroup taxon",), after_values.pop("outgroup"))
        self.assertEqual(before_values, after_values)

        before_block = self.treeweaver.format_mrbayes_block(self.partitions, before)
        after_block = self.treeweaver.format_mrbayes_block(self.partitions, after)
        without_outgroup_command = "\n".join(
            line for line in after_block.splitlines() if not line.strip().lower().startswith("outgroup ")
        ) + "\n"
        self.assertEqual(before_block, without_outgroup_command)

    def test_multiple_biological_outgroups_do_not_form_invalid_command(self) -> None:
        settings = self.make_config(("Outgroup_A", "Outgroup_B"))
        block = self.treeweaver.format_mrbayes_block(self.partitions, settings)
        self.assertNotIn("outgroup Outgroup_A Outgroup_B;", block)
        self.assertFalse(
            any(line.strip().lower().startswith("outgroup ") for line in block.splitlines())
        )

    def test_taxa_metadata_changes_no_partition_or_mcmc_setting(self) -> None:
        before = self.make_config()
        after = before.with_taxa_metadata(
            biological_outgroups=("Outgroup_A", "Outgroup_B"),
            rooting_reference=("Outgroup_A", "Outgroup_B"),
            command_outgroup=(),
            policy="post-inference rooting",
        )
        before_values = asdict(before)
        after_values = asdict(after)
        for field in (
            "outgroup",
            "biological_outgroups",
            "rooting_reference",
            "mrbayes_outgroup_policy",
        ):
            before_values.pop(field)
            after_values.pop(field)
        self.assertEqual(before_values, after_values)
        self.assertEqual(before.partition_models, after.partition_models)
        self.assertEqual(
            self.treeweaver.format_mrbayes_block(self.partitions, before),
            self.treeweaver.format_mrbayes_block(self.partitions, after),
        )

    def test_safety_check_rejects_joined_multiple_outgroup_command(self) -> None:
        block = self.treeweaver.format_mrbayes_block(self.partitions, self.make_config())
        invalid = block.replace(
            "begin mrbayes;",
            "begin mrbayes;\n    outgroup Outgroup_A Outgroup_B;",
        )
        _warnings, errors = self.treeweaver.check_mrbayes_block(invalid)
        self.assertTrue(any("exactly one taxon" in error for error in errors))

    def test_mrbayes_decision_is_loaded_from_project_taxa_metadata(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            root = Path(temporary_directory) / "project"
            store = ProjectStore(root)
            store.create("MetadataProject")
            store.update(rooting_reference=("Outgroup_A", "Outgroup_B"))
            records = (
                TaxonRecord("Focal_taxon", "Focal taxon", "ingroup", "yes"),
                TaxonRecord("Outgroup_A", "Outgroup A", "outgroup", "no"),
                TaxonRecord("Outgroup_B", "Outgroup B", "outgroup", "no"),
            )
            write_taxa_tsv(root / "taxa.tsv", records)
            matrix = root / "combined.fasta"
            matrix.write_text(
                ">Focal_taxon\nACGT\n>Outgroup_A\nACGT\n>Outgroup_B\nACGT\n",
                encoding="utf-8",
            )
            context = self.treeweaver.ProjectContext.create(
                root,
                root / "input",
                "metadata-test",
            )
            context.ensure_run_directories()
            self.treeweaver.activate_project_context(context)

            decision, metadata, taxa_path = self.treeweaver.load_mrbayes_taxa_decision(matrix)
            self.assertEqual((root / "taxa.tsv").resolve(), taxa_path)
            self.assertEqual(("Outgroup_A", "Outgroup_B"), metadata.biological_outgroups)
            self.assertEqual(("Outgroup_A", "Outgroup_B"), decision.rooting_reference)
            self.assertEqual((), decision.command_outgroup)
            self.assertIn("outgroup_clade", decision.reason)

    def test_missing_partition_model_is_an_explicit_error(self) -> None:
        config = self.treeweaver.AnalysisConfig(
            outgroup=(),
            partition_models=("nst=2 rates=gamma",),
            ngen=10000,
            samplefreq=100,
            nchains=4,
            nruns=2,
            burnin=25,
            burnin_mode="fixture",
            log_filename="BI_log.txt",
        )
        with self.assertRaisesRegex(ValueError, "required for every MrBayes partition"):
            self.treeweaver.format_mrbayes_block(self.partitions, config)


if __name__ == "__main__":
    unittest.main()
