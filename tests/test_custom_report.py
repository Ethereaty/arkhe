from types import SimpleNamespace
import unittest

from arkhe.provenance_reports import _result_status


class CustomReportTests(unittest.TestCase):
    def test_custom_ml_run_is_not_automatically_recommended_for_publication(self):
        workflow = SimpleNamespace(source=SimpleNamespace(result_label="CUSTOM"),
                                   steps=("taxon_audit", "iqtree", "final_report"))
        for state in ("COMPLETED_WITH_WARNINGS", "COMPLETED"):
            with self.subTest(state=state):
                self.assertEqual(("CUSTOM", False), _result_status(workflow, {}, state))
