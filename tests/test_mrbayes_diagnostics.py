from __future__ import annotations

import tempfile
import unittest
from pathlib import Path

from arkhe.mrbayes_diagnostics import parse_mrbayes_diagnostics


class MrBayesDiagnosticsTests(unittest.TestCase):
    def test_native_outputs_report_actual_nonconvergence_values(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            root = Path(temporary_directory)
            log = root / "BI_log.txt"
            pstat = root / "analysis.pstat"
            vstat = root / "analysis.vstat"
            log.write_text(
                "Average standard deviation of split frequencies: 0.2\n"
                "Average standard deviation of split frequencies = 0.005\n"
                "Average PSRF for parameter values = 1.01\n"
                "Maximum PSRF for parameter values = 1.08\n",
                encoding="utf-8",
            )
            pstat.write_text(
                "[ID: 1]\n"
                "Parameter\tMean\tminESS\tavgESS\tPSRF\n"
                "a\t1\t12.5\t20\t1.50\n"
                "b\t2\t250\t300\t1.00\n",
                encoding="utf-8",
            )
            vstat.write_text(
                "[ID: 1]\n"
                "Parameter\tMean\tPSRF\tNruns\n"
                "length[1]\t1\t1.10\t2\n",
                encoding="utf-8",
            )

            result = parse_mrbayes_diagnostics((log, pstat, vstat))

        self.assertEqual("not_converged", result["state"])
        self.assertEqual(0.005, result["metrics"]["ASDSF"])
        self.assertEqual(1.5, result["metrics"]["maximum_PSRF"])
        self.assertEqual(12.5, result["metrics"]["minimum_ESS"])
        self.assertEqual(160.0, result["metrics"]["average_ESS"])


if __name__ == "__main__":
    unittest.main()
