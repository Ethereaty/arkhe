import contextlib
import io
import json
import os
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from arkhe.main import main


class ReleaseCliTests(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.base = Path(temporary.name)
        self.root = self.base / "analysis project"
        environment = patch.dict(os.environ, {"ARKHE_LANGUAGE": "en", "HOME": str(self.base), "PATH": str(self.base), "ARKHE_CONFIG_HOME": str(self.base)})
        environment.start()
        self.addCleanup(environment.stop)

    def invoke(self, *args):
        output = io.StringIO()
        with contextlib.redirect_stdout(output), contextlib.redirect_stderr(output):
            try:
                main(list(args))
            except SystemExit as exit_status:
                return exit_status.code, output.getvalue()
        return 0, output.getvalue()

    def create(self, *args, marker="COI", goal="prepared_matrix", data=">Alpha\nATGTGAATG\n>Beta\nATGTGGATG\n"):
        source = self.base / "input.fasta"
        source.write_text(data)
        return self.invoke("analysis", "new", "--type", "phylogeny", "--goal", goal,
                           "--create-project", "--project-root", str(self.root), "--analysis-id", "demo",
                           "--input", f"{marker}={source}", *args)

    def test_code_required_and_stops_advisory(self):
        status, output = self.create()
        self.assertNotEqual(0, status)
        self.assertIn("--genetic-code", output)
        self.assertFalse(self.root.exists())
        status, output = self.create("--genetic-code", "1")
        self.assertEqual(0, status, output)
        self.assertIn('"genetic_code": 1', output)
        self.assertIn('"internal_stops": 1', output)
        self.assertIn('"zero_stop_tables"', output)

    def test_accession_table_from_public_records(self):
        self.import_public_coi()
        status, output = self.new_imported_coi()
        self.assertEqual(0, status, output)
        self.assertIn('"genetic_code": 9', output)
        self.assertIn('"policy": "GenBank transl_table"', output)

    def test_mixed_annotations_require_choice_for_selected_records(self):
        self.import_public_coi(mixed=True)
        status, output = self.new_imported_coi()
        self.assertNotEqual(0, status)
        self.assertIn("LC508203.1", output)
        self.assertIn("['5']", output)
        self.assertIn("['9']", output)
        status, output = self.new_imported_coi("--genetic-code", "5")
        self.assertEqual(0, status, output)
        self.assertIn('"annotation_review"', output)
        self.assertIn('"genetic_code": 5', output)
        status, output = self.new_imported_coi("--taxon", "Amemiyaia_pacifica")
        self.assertEqual(0, status, output)
        self.assertIn('"policy": "GenBank transl_table"', output)
        self.assertIn('"genetic_code": 5', output)

    def new_imported_coi(self, *options):
        return self.invoke("analysis", "new", "--type", "coi", "--goal", "qc_only", "--project-root", str(self.root), "--bootstrap-repository", *options)

    def import_public_coi(self, mixed=False):
        from Bio import SeqIO
        from arkhe.ncbi_records import FetchResult, record_from_seqrecord
        from arkhe.project import ProjectGeneConfig, ProjectStore

        frozen = Path(__file__).resolve().parents[1] / "examples/public_4gene/frozen_inputs"
        rows = (frozen / "accessions.tsv").read_text().splitlines()
        rows = [rows[0], *(row for row in rows[1:] if row.split("\t")[1] == "COI")]
        table = self.base / "coi.tsv"
        table.write_text("\n".join(rows) + "\n")
        records = []
        for row in rows[1:]:
            accession = row.split("\t")[0]
            source = SeqIO.read(frozen / "source_records" / (accession + ".embl"), "embl")
            if mixed and accession == "LC508203.1":
                for feature in source.features:
                    if feature.type == "CDS":
                        feature.qualifiers["transl_table"] = ["5"]
            records.append(record_from_seqrecord(source))
        ProjectStore(self.root).create("Accession test", genes=(ProjectGeneConfig("COI", "input/raw/COI.fasta", "protein-coding"),))
        with patch("arkhe.application.fetch_genbank_records", return_value=FetchResult(records, {})):
            status, output = self.invoke("add-accessions", "--batch", "--project-root", str(self.root), "--file", str(table), "--accept-confirmed", "--email", "test@example.org")
        self.assertEqual(0, status, output)

    def test_failed_step_reports_retry_without_prompt(self):
        self.tools("mafft", "clipkit")
        self.assertEqual(0, self.create(marker="16S")[0])
        status_doc = {"overall_state": "FAILED", "steps": {"mafft": {"state": "FAILED", "message": "stub failed"}}}
        with patch("arkhe.application.execute_resolved_workflow", return_value=status_doc), patch("builtins.input", side_effect=AssertionError("prompt")):
            status, output = self.invoke("analysis", "resume", "demo", "--project-root", str(self.root))
        self.assertNotEqual(0, status)
        self.assertIn("Failed step: mafft: stub failed", output)
        self.assertIn("--retry-failed", output)
        self.assertNotIn("Traceback", output)

    def tools(self, *installed):
        tools = {tool: str(self.base / tool) for tool in ("mafft", "clipkit", "iqtree", "mrbayes")}
        for tool in installed:
            executable = Path(tools[tool])
            executable.write_text("#!/bin/sh\nexit 1\n")
            executable.chmod(0o755)
        (self.base / "config.json").write_text(json.dumps({"tools": tools}))

    def test_missing_tools_before_execution(self):
        self.tools("mafft", "mrbayes")
        self.assertEqual(0, self.create(marker="16S", goal="ml_bi")[0])
        with patch("arkhe.application.execute_resolved_workflow", side_effect=AssertionError("started")):
            status, output = self.invoke("analysis", "resume", "demo", "--project-root", str(self.root))
        self.assertEqual(4, status)
        self.assertIn("missing required tools: clipkit, iqtree", output)
        self.assertIn("Retry: arkhe analysis resume demo", output)
        self.assertFalse((self.root / "runs/demo/workflow_execution_status.json").exists())

    def test_public_and_legacy_help(self):
        status, output = self.invoke("--help")
        self.assertEqual(0, status)
        self.assertIn("arkhe analysis new", output)
        self.assertNotIn("arkhe init", output)
        self.assertIn("arkhe init", self.invoke("help", "legacy")[1])
        self.assertIn("Usage: arkhe init", self.invoke("init", "--help")[1])

    def test_english_create_show_resume(self):
        self.tools("mafft", "mrbayes")
        for status, output in [self.create("--lang", "en", "--genetic-code", "5", goal="ml_bi"),
                               self.invoke("--lang", "en", "analysis", "show", "demo", "--project-root", str(self.root)),
                               self.invoke("--lang", "en", "analysis", "resume", "demo", "--project-root", str(self.root))]:
            self.assertIn(status, (0, 4), output)
            self.assertNotRegex(output, r"[\u3400-\u9fff]")

    def test_legacy_resume_failure_menu_has_one_return(self):
        self.tools("mafft", "clipkit")
        self.assertEqual(0, self.create(marker="16S")[0])
        args = ["resume", "demo", "--project-root", str(self.root)]
        status, output = self.invoke("analysis", *args)
        self.assertNotEqual(0, status, output)
        with patch("builtins.input", side_effect=["0", "q"]):
            _, output = self.invoke(*args)
        self.assertEqual(1, output.count("0. Return to project home"), output)
        self.assertNotIn("2. Return to project home", output)
        self.assertIn("1. Retry this failed step", output)

    def test_raw_qc_reports_only_marker_specific_length_outlier(self):
        self.tools("mafft", "clipkit")
        self.assertEqual(0, self.create(marker="16S", data=">Alpha\nAC\n>Beta\nACGTACGT\n>Gamma\nACGTACGT\n")[0])
        self.invoke("analysis", "resume", "demo", "--project-root", str(self.root))
        report = (self.root / "runs/demo/status_report.txt").read_text()
        self.assertNotIn("Raw sequences have unequal lengths", report)
        self.assertEqual(1, report.count("[16S] Length outlier"), report)

    def test_show_distinguishes_requested_and_frozen(self):
        self.assertEqual(0, self.create("--genetic-code", "5")[0])
        status, output = self.invoke("analysis", "show", "demo", "--project-root", str(self.root))
        self.assertEqual(0, status, output)
        requested, effective = output.split("Effective settings (frozen):")
        self.assertIn('"presets": {}', requested)
        self.assertIn('"genetic_code": 5', effective)
        self.assertIn('"mafft": {', effective)

    def test_new_defaults_and_help(self):
        status, help_text = self.invoke("analysis", "new", "--help")
        self.assertEqual(0, status)
        self.assertNotIn("--no-execute", help_text)
        self.assertIn("repository sequence ID", help_text)
        status, output = self.create(marker="16S")
        self.assertEqual(0, status, output)
        self.assertIn('"preset_id": "AUTO"', output.split('"resource":')[1])
        self.assertIn("NOT_STARTED", output)

    def test_outgroup_is_validated_and_frozen(self):
        status, output = self.create("--outgroup", "Absent", marker="16S")
        self.assertNotEqual(0, status)
        self.assertFalse(self.root.exists())
        status, output = self.create(marker="16S")
        self.assertEqual(0, status, output)
        self.assertIn("No outgroup specified", output)
        self.root = self.base / "rooted"
        status, output = self.create("--outgroup", "Beta", marker="16S")
        self.assertEqual(0, status, output)
        self.assertIn("Rooting reference: Beta", output)
        rules = json.loads((self.root / "runs/demo/dataset_snapshot.json").read_text())["selection_rules"]
        self.assertEqual(["Beta"], rules["rooting_reference"])
        self.assertEqual("outgroup", rules["role_assignments_by_taxon"]["Beta"])
