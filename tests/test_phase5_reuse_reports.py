from __future__ import annotations

import hashlib
import json
import shutil
import tempfile
import unittest
from pathlib import Path

from arkhe.mrbayes_continue import (
    MrBayesContinueError,
    discover_continue_candidate,
    write_continue_nexus,
)
from arkhe.prepared_data import (
    PreparedDataError,
    create_run_from_prepared_dataset,
    export_prepared_dataset,
    register_independent_project_clone,
    validate_prepared_dataset,
)
from arkhe.project import ProjectStore
from arkhe.provenance_reports import generate_publication_reports
from arkhe.workflow_schema import AnalysisTarget, ResolvedWorkflow, WorkflowSource


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


class PreparedDataReuseTests(unittest.TestCase):
    def setUp(self) -> None:
        self.temporary = tempfile.TemporaryDirectory()
        self.root = Path(self.temporary.name)
        self.store = ProjectStore(self.root / "project")
        self.project = self.store.create("Reuse")
        source = self.store.project_root / "runs" / "source-run"
        source.mkdir(parents=True)
        self.files = {}
        for role, name, content in (
            ("concatenated_matrix", "matrix.fasta", ">A\nAAAA\n"),
            ("partition_file", "partition.txt", "DNA, COI = 1-4\n"),
            ("taxa", "taxa.tsv", "taxon_id\tdisplay_name\trole\tfocal\tnotes\nA\tA\tingroup\tyes\t\n"),
            ("rooting_metadata", "rooting.json", '{"rooting_reference": null}\n'),
            ("gene_coverage", "coverage.tsv", "gene\tcount\nCOI\t1\n"),
            ("missingness", "missing.tsv", "taxon\tmissing\nA\t0\n"),
        ):
            path = source / name
            path.write_text(content, encoding="utf-8")
            self.files[role] = path

    def tearDown(self) -> None:
        self.temporary.cleanup()

    def test_export_validate_and_create_formal_run_without_copying_test_trees(self) -> None:
        manifest = export_prepared_dataset(
            self.store,
            self.store.project_root / "prepared_data" / "COI123",
            self.files,
            source_run_id="source-run",
            dataset_label="COI123",
        )
        document = validate_prepared_dataset(manifest)
        self.assertFalse(document["contains_tree_results"])
        run = create_run_from_prepared_dataset(
            self.store, manifest, result_label="FORMAL_CANDIDATE"
        )
        self.assertTrue((run.run_dir / "prepared_data_selection.json").is_file())
        self.assertEqual([], list(run.run_dir.rglob("*.treefile")))
        self.assertEqual([], list(run.run_dir.rglob("*.con.tre")))

    def test_changed_hash_refuses_reuse(self) -> None:
        manifest = export_prepared_dataset(
            self.store,
            self.store.project_root / "prepared_data" / "changed",
            self.files,
            source_run_id="source-run",
            dataset_label="COI123",
        )
        package = manifest.parent
        (package / "matrix.fasta").write_text(">A\nTTTT\n", encoding="utf-8")
        with self.assertRaises(PreparedDataError):
            validate_prepared_dataset(manifest)

    def test_identical_reexport_is_idempotent(self) -> None:
        destination = self.store.project_root / "prepared_data" / "stable"
        first = export_prepared_dataset(
            self.store,
            destination,
            self.files,
            source_run_id="source-run",
            dataset_label="COI123",
        )
        first_mtime = first.stat().st_mtime_ns

        second = export_prepared_dataset(
            self.store,
            destination,
            self.files,
            source_run_id="source-run",
            dataset_label="COI123",
        )

        self.assertEqual(first, second)
        self.assertEqual(first_mtime, second.stat().st_mtime_ns)

    def test_changed_reexport_creates_hashed_revision_without_overwrite(self) -> None:
        destination = self.store.project_root / "prepared_data" / "revised"
        first = export_prepared_dataset(
            self.store,
            destination,
            self.files,
            source_run_id="source-run",
            dataset_label="COI123",
        )
        old_hash = sha256(first.parent / "matrix.fasta")
        self.files["concatenated_matrix"].write_text(
            ">A\nTTTT\n",
            encoding="utf-8",
        )

        second = export_prepared_dataset(
            self.store,
            destination,
            self.files,
            source_run_id="source-run",
            dataset_label="COI123",
        )

        self.assertNotEqual(first, second)
        self.assertIn("_revision_", second.parent.name)
        self.assertEqual(old_hash, sha256(first.parent / "matrix.fasta"))
        self.assertNotEqual(old_hash, sha256(second.parent / "matrix.fasta"))
        self.assertEqual(
            second,
            export_prepared_dataset(
                self.store,
                destination,
                self.files,
                source_run_id="source-run",
                dataset_label="COI123",
            ),
        )

    def test_arbitrary_folder_without_manifest_is_rejected(self) -> None:
        folder = self.store.project_root / "prepared_data" / "loose"
        folder.mkdir(parents=True)
        with self.assertRaises(PreparedDataError):
            validate_prepared_dataset(folder)

    def test_independent_clone_gets_new_identity_and_archives_old_runs(self) -> None:
        self.store.create_run("historical")
        clone_root = self.root / "clone"
        shutil.copytree(self.store.project_root, clone_root)
        new_id = register_independent_project_clone(
            clone_root,
            expected_original_project_id=self.project.project_id,
            source_path=self.store.project_root,
        )
        clone = ProjectStore(clone_root)
        self.assertNotEqual(self.project.project_id, new_id)
        self.assertEqual(new_id, clone.load().project_id)
        self.assertEqual([], clone.list_runs())
        self.assertTrue((clone_root / "logs" / "clone_source_runs" / "historical").is_dir())


class MrBayesContinueTests(unittest.TestCase):
    def make_candidate(self, root: Path) -> Path:
        run = root / "run-a"
        run.mkdir()
        matrix = run / "matrix.fasta"
        partition = run / "partition.txt"
        nexus = run / "analysis_checked.nex"
        checkpoint = run / "analysis_checked.nex.ckp"
        matrix.write_text(">A\nAAAA\n", encoding="utf-8")
        partition.write_text("DNA, COI = 1-4\n", encoding="utf-8")
        nexus.write_text(
            "#NEXUS\nbegin mrbayes;\n"
            "mcmcp ngen=2000000 nruns=2 nchains=4;\n"
            "mcmc;\nsumt burnin=1000;\nend;\n",
            encoding="utf-8",
        )
        checkpoint.write_text("checkpoint", encoding="utf-8")
        (run / "mrbayes_continue_manifest.json").write_text(
            json.dumps(
                {
                    "schema_version": 1,
                    "nexus_path": nexus.name,
                    "checkpoint_path": checkpoint.name,
                    "matrix_path": matrix.name,
                    "partition_path": partition.name,
                    "hashes": {
                        "matrix": sha256(matrix),
                        "partition": sha256(partition),
                        "nexus": sha256(nexus),
                        "checkpoint": sha256(checkpoint),
                    },
                    "random_run_identity": "seed-123",
                    "current_generation": 2_000_000,
                    "last_saved_generation": 2_000_000,
                    "asdsf": 0.02,
                    "average_psrf": 1.01,
                    "minimum_ess": 180.0,
                    "nruns": 2,
                    "nchains": 4,
                    "model_fingerprint": "models-abc",
                }
            ),
            encoding="utf-8",
        )
        return run

    def test_no_manifest_or_checkpoint_means_no_continue_option(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            self.assertIsNone(discover_continue_candidate(Path(temporary_directory)))

    def test_valid_candidate_builds_explicit_append_nexus(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            run = self.make_candidate(Path(temporary_directory))
            candidate = discover_continue_candidate(run)
            self.assertIsNotNone(candidate)
            assert candidate is not None
            output = write_continue_nexus(
                candidate,
                5_000_000,
                expected_nruns=2,
                expected_nchains=4,
                expected_model_fingerprint="models-abc",
            )
            text = output.read_text(encoding="utf-8")
            self.assertIn("ngen=5000000", text)
            self.assertIn("filename=analysis_checked.nex", text)
            self.assertIn("mcmc append=yes;", text)
            record = json.loads(output.with_suffix(".continue.json").read_text())
            self.assertEqual("mcmc append=yes", record["official_mechanism"])

    def test_hash_or_model_change_refuses_continue(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            run = self.make_candidate(Path(temporary_directory))
            candidate = discover_continue_candidate(run)
            assert candidate is not None
            with self.assertRaises(MrBayesContinueError):
                write_continue_nexus(
                    candidate,
                    1_000_000,
                    expected_nruns=2,
                    expected_nchains=4,
                    expected_model_fingerprint="changed",
                )
            (run / "matrix.fasta").write_text(">A\nTTTT\n", encoding="utf-8")
            self.assertIsNone(discover_continue_candidate(run))


class PublicationReportTests(unittest.TestCase):
    def test_reports_use_actual_values_and_test_is_not_formal(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            store = ProjectStore(Path(temporary_directory) / "project")
            project = store.create("Reports")
            run = store.create_run("run-a")
            (run.run_dir / "07_iqtree").mkdir()
            (run.run_dir / "07_iqtree" / "x.iqtree").write_text(
                "Best-fit model according to BIC: GTR+F+I+G4\n"
                "Best-fit partitioning scheme according to BIC: COI,16S / 18S,28S\n",
                encoding="utf-8",
            )
            (run.run_dir / "manifest.json").write_text(
                json.dumps(
                    {
                        "software_versions": {"IQ-TREE": "3.0.1"},
                        "commands": [
                            {
                                "tool": "IQ-TREE", "command": "iqtree3 --seed 9", "random_seed": ["9"],
                                "started_at": "a", "ended_at": "b", "exit_code": 0,
                            }
                        ],
                        "input_files": {"matrix": {"sha256": "abc", "size": 4}},
                    }
                ),
                encoding="utf-8",
            )
            (run.run_dir / "workflow_execution_status.json").write_text(
                '{"overall_state":"COMPLETED"}\n', encoding="utf-8"
            )
            (run.run_dir / "logs").mkdir(exist_ok=True)
            (run.run_dir / "logs" / "pipeline.log").write_text(
                "session started\n",
                encoding="utf-8",
            )
            accessions = store.project_root / "input" / "accessions"
            metadata = store.project_root / "input" / "metadata"
            accessions.mkdir(parents=True, exist_ok=True)
            metadata.mkdir(parents=True, exist_ok=True)
            (accessions / "accessions.original.txt").write_text(
                "accession\texpected_gene\trole\ttaxon_id\tdisplay_name\tnotes\n"
                "AB123.1\tCOI\tingroup\tTaxon_A\tTaxon A\tpaper input\n",
                encoding="utf-8",
            )
            (metadata / "accession_metadata.tsv").write_text(
                "accession\taccession_version\tspecies\trecognized_gene\t"
                "extracted_length\trequested_role\tfinal_status\twarning\n"
                "AB123.1\tAB123.1\tTaxon A\tCOI\t658\tingroup\tCONFIRMED\t\n",
                encoding="utf-8",
            )
            source = WorkflowSource.create(
                project.project_id,
                AnalysisTarget.IQTREE_ONLY,
                result_label="TEST",
            )
            workflow = ResolvedWorkflow(
                source,
                run.run_id,
                ("iqtree",),
                (), (), (),
                {
                    "mafft": {"preset_id": "AUTO"},
                    "clipkit": {"COI": ["--codon"]},
                    "iqtree": {"model": "MFP+MERGE", "sh_alrt": None, "ufboot": 1000, "bnni": False},
                    "resource": {"threads": 4},
                    "random_seed": 9,
                },
                (),
            )
            outputs = generate_publication_reports(store, run.run_dir, workflow)
            self.assertEqual(13, len(outputs))
            self.assertIn("GTR+F+I+G4", outputs["methods_en"].read_text())
            warning = outputs["warnings"].read_text()
            self.assertIn("Recommended as formal result: no", warning)
            self.assertTrue((run.run_dir / "reports" / "software_versions.tsv").is_file())
            summary = json.loads(outputs["summary_json"].read_text())
            self.assertEqual("COMPLETED", summary["status"]["technical_execution"])
            self.assertEqual("NOT_RUN", summary["status"]["species_delimitation"])
            compact_status = json.loads(
                (run.run_dir / "reports" / "report_status.json").read_text()
            )
            self.assertEqual(
                "COMPLETED",
                compact_status["technical_execution"],
            )
            self.assertEqual(
                "NOT_ASSESSED",
                compact_status["scientific_qc"],
            )
            self.assertEqual(
                "NOT_RUN",
                compact_status["species_delimitation"],
            )
            self.assertEqual(9, summary["parameters"]["random_seed"])
            self.assertIsNone(
                summary["timing"]["total_external_command_seconds"]
            )
            self.assertEqual(
                1,
                summary["timing"]["unmeasured_command_count"],
            )
            indexed_paths = {
                item["path"] for item in summary["output_index"]
            }
            excluded_paths = {
                item["path"] for item in summary["output_index_exclusions"]
            }
            self.assertNotIn("manifest.json", indexed_paths)
            self.assertNotIn("logs/pipeline.log", indexed_paths)
            self.assertNotIn("workflow_execution_status.json", indexed_paths)
            self.assertIn("manifest.json", excluded_paths)
            self.assertIn("logs/pipeline.log", excluded_paths)
            self.assertIn("workflow_execution_status.json", excluded_paths)
            accession_map = summary["inputs"]["accession_sample_gene_map"]
            self.assertEqual("AB123.1", accession_map[0]["accession_version"])
            self.assertEqual("Taxon_A", accession_map[0]["taxon_id"])
            self.assertEqual("COI", accession_map[0]["expected_gene"])
            self.assertEqual("CONFIRMED", accession_map[0]["final_status"])
            self.assertTrue(outputs["accession_map"].is_file())
            self.assertIn(
                "AB123.1",
                outputs["summary_md"].read_text(encoding="utf-8"),
            )
            self.assertTrue(outputs["summary_md"].is_file())
            self.assertIn(
                "<!doctype html>",
                outputs["summary_html"].read_text(encoding="utf-8"),
            )

    def test_unconverged_formal_mrbayes_is_not_formal_complete(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            store = ProjectStore(Path(temporary_directory) / "project")
            project = store.create("BI")
            run = store.create_run("run-a")
            (run.run_dir / "status.json").write_text(
                '{"mcmc_convergence":{"state":"not_converged","metrics":{"ASDSF":0.03}}}\n',
                encoding="utf-8",
            )
            mrbayes_dir = run.run_dir / "08_mrbayes"
            mrbayes_dir.mkdir()
            (mrbayes_dir / "combined_multigene_for_BI_checked.nex").write_text(
                "begin mrbayes;\n"
                "mcmcp ngen=2000 samplefreq=20 nchains=4 nruns=2 diagnfreq=200;\n"
                "sump burnin=25;\n"
                "sumt burnin=25;\n"
                "end;\n",
                encoding="utf-8",
            )
            (run.run_dir / "manifest.json").write_text(
                json.dumps(
                    {
                        "commands": [
                            {
                                "tool": "MrBayes",
                                "argv": ["mpirun", "-np", "8", "mb", "input.nex"],
                                "command": "mpirun -np 8 mb input.nex",
                            }
                        ]
                    }
                ),
                encoding="utf-8",
            )
            (run.run_dir / "workflow_execution_status.json").write_text(
                '{"overall_state":"COMPLETED"}\n', encoding="utf-8"
            )
            source = WorkflowSource.create(
                project.project_id,
                AnalysisTarget.MRBAYES_ONLY,
                result_label="FORMAL_CANDIDATE",
            )
            workflow = ResolvedWorkflow(source, run.run_id, ("mrbayes",), (), (), (), {"mrbayes": {}}, ())
            generate_publication_reports(store, run.run_dir, workflow)
            status = json.loads((run.run_dir / "reports" / "report_status.json").read_text())
            self.assertEqual(
                "FORMAL_EXECUTION_COMPLETED_BUT_MCMC_NOT_CONVERGED",
                status["result_status"],
            )
            self.assertFalse(status["formal_recommended"])
            summary = json.loads(
                (
                    run.run_dir / "reports" / "reproducibility_report.json"
                ).read_text(encoding="utf-8")
            )
            actual = summary["actual_execution_parameters"]["mrbayes"]
            self.assertEqual(8, actual["mpi_processes"])
            self.assertEqual(25, actual["burnin_samples"])
            self.assertEqual(0.25, actual["burnin_fraction"])


if __name__ == "__main__":
    unittest.main()
