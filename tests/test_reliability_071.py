"""Regression cases derived from the public 0.7.0 reliability audit."""
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from arkhe import application as app
from arkhe import workflow_builder as builder
from arkhe.analysis_parameters import prepare_analysis_parameters
from arkhe.asap import run_asap
from arkhe.bptp import run_bptp
from arkhe.coi_tree import run_coi_ml_tree
from arkhe.provenance_reports import parse_actual_results, combined_reliability


class ReliabilityTests(unittest.TestCase):
    def test_merge_does_not_clear_mcmc_failure(self):
        doc = {"mcmc_convergence": {"state": "not_converged", "reasons": ["low ESS"]},
               "analysis_reliability": {"state": "unreliable", "reasons": ["low ESS"]}}
        with patch.object(app, "load_run_status", return_value=doc), patch.object(app, "write_run_status"):
            app.update_run_status_section("analysis_reliability", "reliable", {"reasons": []})
        self.assertEqual(doc["analysis_reliability"]["state"], "unreliable")
        self.assertIn("low ESS", doc["analysis_reliability"]["reasons"])

    def test_merge_matrix(self):
        for convergence, expected in [("not_converged", "unreliable"),
                                      ("not_assessed", "indeterminate"),
                                      ("converged", "reliable")]:
            for topology in ("reliable", "warning"):
                with self.subTest(convergence=convergence, topology=topology):
                    doc = {"support_merge": {"state": topology},
                           "mcmc_convergence": {"state": convergence}}
                    self.assertEqual(combined_reliability(doc)["state"],
                                     topology if convergence == "converged" else expected)
        self.assertEqual(combined_reliability({})["state"], "not_assessed")

    def test_inactive_and_dependent_parameters(self):
        values = {"coi_tree": {"model": "GTR+G", "threads": "1", "seed": 1}}
        with self.assertRaises(ValueError):
            prepare_analysis_parameters("coi_barcode", "genetic_distance", values, modules={})
        prepare_analysis_parameters("coi_barcode", "barcode", values, modules={"bptp": True})
        for seed in (1, 2147483647):
            prepare_analysis_parameters("coi_barcode", "barcode", {"coi_tree": {"seed": seed}})

    def test_strict_coi_settings(self):
        for group, values in [
            ("k2p", {"missing_policy": "complete_deletion"}),
            ("p_distance", {"missing_policy": "complete_deletion"}),
            ("asap", {"distance_model": "K80"}),
            ("coi_tree", {"modle": "JC"}), ("coi_tree", {"seed": True}),
            ("coi_tree", {"threads": 0}), ("coi_tree", {"ufboot": 999}),
            ("coi_tree", {"seed": 2147483648}), ("bptp", {"burnin": 1}),
            ("bptp", {"thinning": 0}), ("bptp", {"remove_outgroups": "false"}),
            ("bptp", {"outgroup_sequence_ids": ["a", "a"]}),
        ]:
            with self.subTest(group=group, values=values), self.assertRaises(ValueError):
                prepare_analysis_parameters("coi_barcode", "barcode", {group: values})

    def test_generated_seeds_and_log_value(self):
        with TemporaryDirectory() as tmp:
            p = Path(tmp) / "07_iqtree"
            p.mkdir()
            (p / "sample.log").write_text("Seed:    38737374 (Using SPRNG)\n")
            self.assertEqual(parse_actual_results(tmp).get("iqtree_reported_seed"), 38737374)
        for i in range(100):
            self.assertIn(builder.default_seed(str(i)), range(1, 2147483648))

    def test_sdist_inventory(self):
        manifest = (Path(__file__).resolve().parents[1] / "MANIFEST.in").read_text()
        for name in (".zenodo.json", ".github/workflows/release-070.yml"):
            self.assertIn("include " + name, manifest)


class ProviderTests(unittest.TestCase):
    def setUp(self):
        td = TemporaryDirectory()
        self.addCleanup(td.cleanup)
        self.root = Path(td.name)
        self.seq = self.root / "input.fa"
        self.seq.write_text(">a\nATG\n>b\nATA\n>c\nATT\n")
        self.dest = self.root / "results"
        self.dest.mkdir()
        self.tool = self.root / "tool"
        self.kw = dict(analysis_id="run", dataset_id="ds", expected_sequence_ids=("a","b","c"),
                       executable=str(self.tool))
        self.fake("exit 0")

    def fake(self, body):
        self.tool.write_text('#!/bin/sh\ncase "$1" in --version|-version|-h) exit 0;; esac\n' + body + '\n')
        self.tool.chmod(0o755)

    def test_asap_empty_and_invalid(self):
        for csv in (None, "", "a,1", "a,1\\nb,1\\nb,2", "a,0\\nb,2\\nc,3",
                    "a,1\\nb,2\\nd,3", "a,1\\nb,2\\nc,no"):
            if csv is not None:
                self.fake(f'printf "{csv}" > "$5/input.fa.Partition_1.csv"')
            with self.subTest(csv=csv):
                r,_ = run_asap(self.seq, self.dest, executable=str(self.tool))
                self.assertEqual(r.state, "FAILED")

    def test_asap_preserves_prior_attempt(self):
        self.fake('printf "a , 1\\nb , 1\\nc , 2\\n" > "$5/input.fa.Partition_1.csv"')
        r,m = run_asap(self.seq, self.dest, executable=str(self.tool))
        self.assertEqual(r.state, "COMPLETED")
        prev = m.read_bytes()
        self.fake("exit 0")
        r2,m2 = run_asap(self.seq, self.dest, executable=str(self.tool))
        self.assertEqual(r2.state, "FAILED")
        self.assertNotEqual(m.parent, m2.parent)
        self.assertEqual(m.read_bytes(), prev)

    def tree(self):
        return run_coi_ml_tree(self.seq, self.dest, alignment_artifact_id="align", **self.kw)

    def test_success_then_empty_tree_keeps_prior_files(self):
        self.fake('while [ "$1" != "--prefix" ]; do shift; done; echo "(a:1,b:1,c:1);" > "$2.treefile"')
        r, manifest = self.tree()
        prev = manifest.read_bytes()
        self.fake("exit 0")
        failed, other = self.tree()
        self.assertEqual(failed.state, "FAILED")
        self.assertNotEqual(manifest.parent, other.parent)
        self.assertEqual(prev, manifest.read_bytes())
        self.assertTrue(Path(r.tree_path).exists())

    def test_auto_threads_on_sequential_iqtree(self):
        self.fake('while [ "$1" != "--prefix" ]; do shift; done; echo "(a:1,b:1,c:1);" > "$2.treefile"')
        with patch("arkhe.coi_tree._tool_version", return_value="IQ-TREE single-core version 3"):
            result, _ = self.tree()
            self.assertEqual(result.requested_threads, "AUTO")
            self.assertEqual(result.command[result.command.index("-T")+1], "1")
            explicit, _ = run_coi_ml_tree(self.seq, self.dest, alignment_artifact_id="align",
                                          threads=3, **self.kw)
            self.assertEqual(explicit.command[explicit.command.index("-T")+1], "3")

    def test_old_tree(self):
        (self.dest / "coi_ml.treefile").write_text("(a:1,b:1,c:1);")
        r,_ = self.tree()
        self.assertEqual(r.state, "FAILED")

    def test_old_bptp(self):
        self.fake('while [ "$1" != "--prefix" ]; do shift; done; echo "(a:1,b:1,c:1);" > "$2.treefile"')
        r,m = self.tree()
        self.assertEqual(r.state, "COMPLETED")
        self.fake("exit 0")
        (self.dest / "bptp.PTPhSupportPartition.txt").write_text("Species 1 (support = 0.9)\n a,b,c\n")
        result,_ = run_bptp(r.tree_path, m, self.dest, tree_artifact_id="t", **self.kw)
        self.assertEqual(result.state, "FAILED")
