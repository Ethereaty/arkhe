from __future__ import annotations

import hashlib
import importlib
import io
import json
import tempfile
import unittest
from contextlib import redirect_stdout
from pathlib import Path
from unittest.mock import patch

from arkhe.analysis_cli import (
    AnalysisCliError,
    _new_parser,
    _canonical_marker,
    _request_from_options,
    analysis_cli,
)
from arkhe.project import ProjectGeneConfig, ProjectStore
from arkhe.repository import SequenceRepository
from arkhe.workflow_builder import COI_AWARE_ALIGNMENT
from arkhe.workflow_schema import load_run_workflow


PUBLIC_MAIN = importlib.import_module("arkhe.main")


def file_hashes(root: Path) -> dict[str, str]:
    return {
        path.relative_to(root).as_posix(): hashlib.sha256(
            path.read_bytes()
        ).hexdigest()
        for path in sorted(root.rglob("*"))
        if path.is_file()
    }


class AnalysisFirstCliTests(unittest.TestCase):
    def test_public_four_marker_cli_keeps_canonical_names_and_effective_settings(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            base = Path(temporary_directory)
            source = base / "source.fasta"
            source.write_text(">Taxon_a\nATGAAAATG\n>Taxon_b\nATGAAGATG\n", encoding="utf-8")
            root = base / "project"
            settings = base / "parameters.json"
            settings.write_text(json.dumps({
                "iqtree": {"model": "GTR+G", "ufboot": 5000},
                "mrbayes": {"ngen": 20_000_000},
                "random_seed": 24680,
            }), encoding="utf-8")
            arguments = [
                "analysis", "new", "--type", "multilocus", "--goal", "ml_bi",
                "--create-project", "--project-root", str(root),
                "--parameters", str(settings), "--genetic-code", "5",
                "--mafft-preset", "L_INS_I", "--resource-preset", "CUSTOM_2",
                "--analysis-id", "public-four-markers",
            ]
            for marker in ("coi", "16s", "18S", "28s"):
                arguments.extend(("--input", f"{marker}={source}"))
            output = io.StringIO()
            with redirect_stdout(output):
                PUBLIC_MAIN.main(arguments)
            workflow = load_run_workflow(root / "runs" / "public-four-markers")
            effective = workflow.resolved_parameters
            self.assertEqual({"COI", "16S", "18S", "28S"}, set(workflow.source.genes))
            self.assertEqual("CUSTOM", workflow.source.presets["iqtree"])
            self.assertEqual("CUSTOM", workflow.source.presets["mrbayes"])
            self.assertEqual(5000, effective["iqtree"]["ufboot"])
            self.assertEqual("GTR+G", effective["iqtree"]["model"])
            self.assertEqual(20_000_000, effective["mrbayes"]["ngen"])
            self.assertEqual(5, effective["coi"]["genetic_code"])
            self.assertEqual(24680, effective["random_seed"])
            self.assertEqual(2, effective["resource"]["max_threads"])
            self.assertEqual("L_INS_I", effective["mafft"]["preset_id"])
            self.assertIn('"ngen": 20000000', output.getvalue())
            self.assertIn('"ufboot": 5000', output.getvalue())
            for marker in ("COI", "16S", "18S", "28S"):
                self.assertTrue((root / "input" / "raw" / f"{marker}.fasta").is_file())

    def test_marker_names_allow_rrna_but_reject_path_components_and_alias_duplicates(self) -> None:
        for value in ("../COI", "COI/other", ".", "..", "/16S", "16S\\other", "-COI"):
            with self.subTest(marker=value), self.assertRaises(AnalysisCliError):
                _canonical_marker(value)
        self.assertEqual("16S", _canonical_marker("16s"))
        self.assertEqual("COI", _canonical_marker("CoX1"))
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory) / "uncreated"
            with self.assertRaisesRegex(AnalysisCliError, "Duplicate --input"):
                analysis_cli([
                    "new", "--type", "multilocus", "--create-project",
                    "--project-root", str(root), "--input", "coi=missing.fa",
                    "--input", "COX1=other.fa",
                ])
            self.assertFalse(root.exists())

    def test_invalid_or_conflicting_parameters_do_not_create_project(self) -> None:
        cases = (
            ({"iqtree": {"ufboot": 999}}, (), "at least 1000"),
            ({"iqtree": {"ufboot": 5000}}, ("--iqtree-preset", "FORMAL"), "Conflicting"),
            ({"coi": {"genetic_code": 9}}, ("--genetic-code", "5"), "conflicts"),
            ({"mrbayes": {"ngen": 20_000_000.5}}, (), "must be an integer"),
            ({"iqtree": {"ufboot": 5000, "unknown": True}}, (), "Unknown iqtree"),
            ({}, ("--iqtree-preset", "CUSTOM"), "requires custom"),
            ({"random_seed": True}, (), "must be an integer"),
            ({"random_seed": 2_147_483_648}, (), "between 1 and"),
        )
        for index, (values, flags, message) in enumerate(cases):
            with self.subTest(index=index), tempfile.TemporaryDirectory() as directory:
                base = Path(directory)
                root = base / "uncreated"
                parameters = base / "settings.json"
                parameters.write_text(json.dumps(values), encoding="utf-8")
                with self.assertRaisesRegex(AnalysisCliError, message):
                    analysis_cli([
                        "new", "--type", "multilocus", "--create-project",
                        "--project-root", str(root), "--parameters", str(parameters),
                        "--input", "16S=not-read.fasta", *flags,
                    ])
                self.assertFalse(root.exists())

    def test_parameter_json_rejects_duplicate_keys_and_nonobjects(self) -> None:
        for document in ('{"iqtree":{"ufboot":1000,"ufboot":5000}}', '[]', '{"coi":{"genetic_code":NaN}}'):
            with self.subTest(document=document), tempfile.TemporaryDirectory() as directory:
                path = Path(directory) / "settings.json"
                path.write_text(document, encoding="utf-8")
                with self.assertRaises(AnalysisCliError):
                    _request_from_options(_new_parser().parse_args([
                        "--type", "multilocus", "--parameters", str(path),
                    ]))

    def test_noninteractive_coi_creation_builds_project_then_dataset(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            base = Path(temporary_directory)
            source = base / "source.fa"
            source.write_text(
                ">Taxon-a specimen\natgaaaatg\n"
                ">Taxon-b specimen\natgaagatg\n",
                encoding="utf-8",
            )
            source_before = source.read_bytes()
            root = base / "project"
            output = io.StringIO()

            with redirect_stdout(output):
                code = analysis_cli(
                    [
                        "new",
                        "--type",
                        "coi_barcode",
                        "--goal",
                        "barcode",
                        "--project-root",
                        str(root),
                        "--create-project",
                        "--project-name",
                        "Barcode study",
                        "--input",
                        f"COI={source}",
                        "--genetic-code", "9",
                        "--modules",
                        "p_distance,k2p",
                        "--analysis-id",
                        "coi-a",
                    ]
                )

            self.assertEqual(0, code)
            self.assertEqual(source_before, source.read_bytes())
            self.assertEqual(
                ">Taxon_a\nATGAAAATG\n>Taxon_b\nATGAAGATG\n",
                (root / "input" / "raw" / "COI.fasta").read_text(
                    encoding="utf-8"
                ),
            )
            self.assertTrue(SequenceRepository(root).initialized)
            config = json.loads(
                (root / "runs" / "coi-a" / "run_config.json").read_text(
                    encoding="utf-8"
                )
            )
            snapshot = json.loads(
                (root / "runs" / "coi-a" / "dataset_snapshot.json").read_text(
                    encoding="utf-8"
                )
            )
            self.assertEqual(2, config["schema_version"])
            self.assertEqual("coi_barcode", config["analysis_type"])
            self.assertEqual(["COI"], snapshot["markers"])
            self.assertIn("Execution: NOT_STARTED", output.getvalue())
            self.assertIn("arkhe analysis resume coi-a", output.getvalue())

    def test_existing_v06_project_requires_explicit_repository_bootstrap(
        self,
    ) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            root = Path(temporary_directory) / "project"
            store = ProjectStore(root)
            store.create(
                "Legacy data",
                genes=(
                    ProjectGeneConfig(
                        "COI",
                        "input/COI.fasta",
                        "protein-coding",
                    ),
                ),
            )
            (root / "input" / "COI.fasta").write_text(
                ">Taxon_a\nATGAAAATG\n>Taxon_b\nATGAAGATG\n",
                encoding="utf-8",
            )

            with self.assertRaisesRegex(
                AnalysisCliError,
                "--bootstrap-repository",
            ):
                analysis_cli(
                    [
                        "new",
                        "--type",
                        "coi",
                        "--project-root",
                        str(root),
                        "--analysis-id",
                        "coi-a",
                    ]
                )
            self.assertFalse(SequenceRepository(root).initialized)

            with redirect_stdout(io.StringIO()):
                self.assertEqual(
                    0,
                    analysis_cli(
                        [
                            "new",
                            "--type",
                            "coi",
                            "--project-root",
                            str(root),
                            "--bootstrap-repository",
                            "--genetic-code", "9",
                            "--modules",
                            "p_distance",
                            "--analysis-id",
                            "coi-a",
                        ]
                    ),
                )
            self.assertTrue(SequenceRepository(root).initialized)

    def test_initialized_repository_rejects_input_without_mutation(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            base = Path(temporary_directory)
            root = base / "project"
            store = ProjectStore(root)
            store.create(
                "Existing",
                genes=(
                    ProjectGeneConfig(
                        "COI",
                        "input/COI.fasta",
                        "protein-coding",
                    ),
                ),
            )
            (root / "input" / "COI.fasta").write_text(
                ">Taxon_a\nATGAAAATG\n>Taxon_b\nATGAAGATG\n",
                encoding="utf-8",
            )
            repository = SequenceRepository(root)
            repository.bootstrap_project(store.load())
            replacement = base / "replacement.fasta"
            replacement.write_text(
                ">Other_a\nATGAAAATG\n>Other_b\nATGAAGATG\n",
                encoding="utf-8",
            )
            before = file_hashes(root)

            with self.assertRaisesRegex(
                AnalysisCliError,
                "Refusing --input",
            ):
                analysis_cli(
                    [
                        "new",
                        "--type",
                        "coi_barcode",
                        "--project-root",
                        str(root),
                        "--input",
                        f"COI={replacement}",
                    ]
                )
            self.assertEqual(before, file_hashes(root))

    def test_list_and_show_use_v1_adapter_without_writes(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            root = Path(temporary_directory) / "project"
            store = ProjectStore(root)
            store.create("Compatibility")
            store.create_run("legacy-a")
            before = file_hashes(root)
            output = io.StringIO()

            with redirect_stdout(output):
                self.assertEqual(
                    0,
                    analysis_cli(["list", "--project-root", str(root)]),
                )
                self.assertEqual(
                    0,
                    analysis_cli(
                        [
                            "show",
                            "legacy-a",
                            "--project-root",
                            str(root),
                        ]
                    ),
                )

            rendered = output.getvalue()
            self.assertIn("legacy-a", rendered)
            self.assertIn("v1-adapter", rendered)
            self.assertIn(
                "Dataset provenance: unresolved (v1 read-only adapter)",
                rendered,
            )
            self.assertEqual(before, file_hashes(root))

    def test_interactive_order_is_goal_then_project_then_dataset(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            base = Path(temporary_directory)
            source = base / "coi.fasta"
            source.write_text(
                ">Taxon_a\nATGAAAATG\n>Taxon_b\nATGAAGATG\n",
                encoding="utf-8",
            )
            root = base / "project"
            answers = iter(
                (
                    "2",  # COI type
                    "1",  # barcode goal
                    "2",  # new project
                    str(root),
                    "Interactive",
                    f"COI={source}",
                    "",  # input complete
                    "",  # markers
                    "",  # taxa
                    "",  # sequence IDs
                    "",  # exclusions
                    "",  # default modules
                    "",  # generated analysis ID
                )
            )
            output = io.StringIO()

            with patch("builtins.input", side_effect=lambda _prompt: next(answers)):
                with patch(
                    "arkhe.analysis_cli._create_analysis",
                    return_value=object(),
                ) as create:
                    with patch("arkhe.analysis_cli._print_created"):
                        with redirect_stdout(output):
                            self.assertEqual(0, analysis_cli(["new"]))

            rendered = output.getvalue()
            self.assertLess(
                rendered.index("Analysis goal"),
                rendered.index("COI analysis goal"),
            )
            self.assertLess(
                rendered.index("COI analysis goal"),
                rendered.index("Project/data container"),
            )
            request = create.call_args.args[0]
            self.assertEqual("coi_barcode", request.analysis_type)
            self.assertEqual((f"COI={source}",), request.inputs)

    def test_resume_delegates_to_existing_resume_path(self) -> None:
        with patch("arkhe.application.run_noninteractive_command", return_value=0) as resume:
            self.assertEqual(
                0,
                analysis_cli(
                    [
                        "resume",
                        "analysis-a",
                        "--project-root",
                        "/tmp/example",
                    ]
                ),
            )
        resume.assert_called_once_with(
            ["analysis-a", "--project-root", "/tmp/example", "--non-interactive"], resume_only=True, check_tools=True
        )

    def test_coi_goal_sets_nodes_without_making_k2p_an_asap_dependency(
        self,
    ) -> None:
        qc = _request_from_options(
            _new_parser().parse_args(
                [
                    "--type",
                    "coi_barcode",
                    "--goal",
                    "qc_only",
                    "--project-root",
                    "/tmp/project",
                ]
            )
        )
        distance = _request_from_options(
            _new_parser().parse_args(
                [
                    "--type",
                    "coi_barcode",
                    "--goal",
                    "genetic_distance",
                    "--project-root",
                    "/tmp/project",
                ]
            )
        )
        delimitation = _request_from_options(
            _new_parser().parse_args(
                [
                    "--type",
                    "coi_barcode",
                    "--goal",
                    "species_delimitation",
                    "--project-root",
                    "/tmp/project",
                ]
            )
        )
        self.assertTrue(all(value is False for value in qc.modules.values()))
        self.assertTrue(distance.modules["p_distance"])
        self.assertTrue(distance.modules["k2p"])
        self.assertFalse(distance.modules["asap"])
        self.assertTrue(distance.modules["coi_aware_alignment"])
        self.assertTrue(delimitation.modules["asap"])
        self.assertFalse(delimitation.modules["bptp"])

    def test_qc_only_resolved_workflow_omits_codon_aware_alignment(
        self,
    ) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            base = Path(temporary_directory)
            root = base / "project"
            source = base / "coi.fasta"
            source.write_text(
                ">Taxon_a\nATGAAAATG\n>Taxon_b\nATGAAGATG\n",
                encoding="utf-8",
            )
            with redirect_stdout(io.StringIO()):
                self.assertEqual(
                    0,
                    analysis_cli(
                        [
                            "new",
                            "--type",
                            "coi_barcode",
                            "--goal",
                            "qc_only",
                            "--project-root",
                            str(root),
                            "--create-project",
                            "--input",
                            f"COI={source}",
                            "--genetic-code", "9",
                            "--analysis-id",
                            "qc-a",
                        ]
                    ),
                )
            workflow = load_run_workflow(root / "runs" / "qc-a")
            self.assertNotIn(COI_AWARE_ALIGNMENT, workflow.steps)
            self.assertFalse(
                workflow.resolved_parameters["modules"][
                    "coi_aware_alignment"
                ]
            )

    def test_public_router_preserves_analysis_exit_code(self) -> None:
        with patch(
            "arkhe.analysis_cli.analysis_cli",
            return_value=0,
        ) as routed:
            PUBLIC_MAIN.main(["analysis", "list", "--project-root", "/tmp/p"])
        routed.assert_called_once_with(
            ["list", "--project-root", "/tmp/p"]
        )


if __name__ == "__main__":
    unittest.main()
