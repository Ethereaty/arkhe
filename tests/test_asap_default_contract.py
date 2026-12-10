"""The default planner spelling must be accepted by the ASAP adapter."""
from pathlib import Path
import tempfile
import unittest
from unittest import mock

from arkhe.analysis_service import create_coi_analysis
from arkhe.asap import run_asap
from arkhe.project import ProjectGeneConfig, ProjectStore


class AsapDefaultContractTests(unittest.TestCase):
    def test_default_model_reaches_tool_missing_instead_of_parameter_error(self):
        with tempfile.TemporaryDirectory() as directory:
            store = ProjectStore(Path(directory) / "project")
            store.create("ASAP contract", genes=(ProjectGeneConfig("COI", "input/COI.fasta", "protein-coding"),))
            source = store.project_root / "input/COI.fasta"
            source.parent.mkdir(parents=True, exist_ok=True)
            source.write_text(
                ">a\nGCTAAGTTTGCAGTAATTAACCGACATCTT\n"
                ">b\nGCTAAGTTTGCAGTAATTAACCGACATCTA\n"
            )
            created = create_coi_analysis(store, parameters={"coi": {"genetic_code": 9}}, analysis_id="default-asap")
            settings = created.resolved_workflow.resolved_parameters["asap"]
            self.assertEqual("K2P", settings["distance_model"])
            with mock.patch("arkhe.asap.find_asap_executable", return_value=None):
                result, _manifest = run_asap(source, created.project_run.run_dir / "asap", **settings)
            self.assertEqual("BLOCKED_TOOL_MISSING", result.state)
