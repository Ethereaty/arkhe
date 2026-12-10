from __future__ import annotations

import csv
import importlib.util
import sys
import tempfile
import unittest
from pathlib import Path


REPO_ROOT = Path(__file__).resolve().parents[1]
ARKHE_APPLICATION = REPO_ROOT / "arkhe" / "application.py"
INPUT_DIR = REPO_ROOT / "tests" / "fixtures" / "inputs"


def load_treeweaver():
    module_name = "treeweaver_stage4_test"
    spec = importlib.util.spec_from_file_location(module_name, ARKHE_APPLICATION)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"Cannot load {ARKHE_APPLICATION}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[module_name] = module
    spec.loader.exec_module(module)
    return module


class TreeSupportAndRerootTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.treeweaver = load_treeweaver()

    def write_tree(self, directory: Path, filename: str, newick: str) -> Path:
        path = directory / filename
        path.write_text(newick.rstrip() + "\n", encoding="utf-8")
        return path

    def test_taxon_mismatch_stops_merge_and_writes_difference_report(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            output_dir = Path(temporary_directory)
            with self.assertRaisesRegex(ValueError, "without taking an intersection"):
                self.treeweaver.merge_ml_bi_support_files(
                    INPUT_DIR / "ml_mismatched.treefile",
                    INPUT_DIR / "bi_mismatched.con.tre",
                    output_dir,
                )
            report = output_dir / self.treeweaver.ML_BI_TAXON_DIFFERENCE_FILE.name
            self.assertTrue(report.is_file())
            with report.open("r", encoding="utf-8", newline="") as handle:
                rows = list(csv.DictReader(handle, delimiter="\t"))
            self.assertEqual([{"taxon": "Extra_ML", "status": "ML_only"}], rows)
            self.assertFalse((output_dir / self.treeweaver.ML_BI_COMBINED_TREE_FILE.name).exists())

    def test_ambiguous_bipartition_does_not_reuse_one_bi_probability(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            root = Path(temporary_directory)
            ml_path = self.write_tree(root, "ml.tree", "((A:1,B:1)90:1,(C:1,D:1)80:1);")
            bi_path = self.write_tree(root, "bi.tree", "((A:1,B:1)0.99:1,(C:1,D:1)0.99:1);")
            ml_tree = self.treeweaver.read_phylo_tree(ml_path)
            bi_tree = self.treeweaver.read_phylo_tree(bi_path)
            _, rows, _, _ = self.treeweaver.combine_phylo_supports(ml_tree, bi_tree)

        self.assertEqual(2, len(rows))
        self.assertTrue(all(not row.matched for row in rows))
        self.assertTrue(all(row.bi_posterior == "NA" for row in rows))

    def test_only_unique_exact_bipartitions_are_mapped(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            root = Path(temporary_directory)
            ml_path = self.write_tree(
                root,
                "ml.tree",
                "(((A:1,B:1)90:1,C:1)80:1,((D:1,E:1)70:1,F:1)60:1);",
            )
            bi_path = self.write_tree(
                root,
                "bi.tree",
                "(((A:1,B:1)0.91:1,C:1)0.92:1,((D:1,E:1)0.93:1,F:1)0.94:1);",
            )
            _, rows, topology_equal, _ = self.treeweaver.combine_phylo_supports(
                self.treeweaver.read_phylo_tree(ml_path),
                self.treeweaver.read_phylo_tree(bi_path),
            )

        matched = {(row.ml_clade, row.bi_posterior) for row in rows if row.matched}
        self.assertTrue(topology_equal)
        self.assertEqual({("A,B", "0.91"), ("D,E", "0.93")}, matched)
        self.assertTrue(all(row.bi_posterior == "NA" for row in rows if not row.matched))

    def test_mrbayes_nexus_with_dual_comments_uses_safe_fallback(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            path = Path(temporary_directory) / "real_style.con.tre"
            path.write_text(
                "#NEXUS\n"
                "begin trees;\n"
                "translate 1 A, 2 B, 3 C, 4 D;\n"
                "tree con = [&U] ((1[&prob=1.0]:1[&length_mean=1.0],"
                "2[&prob=1.0]:1[&length_mean=1.0])"
                "[&prob=0.99]:1[&length_mean=1.0],"
                "(3[&prob=1.0]:1[&length_mean=1.0],"
                "4[&prob=1.0]:1[&length_mean=1.0])"
                "[&prob=0.95]:1[&length_mean=1.0]);\n"
                "end;\n",
                encoding="utf-8",
            )

            tree = self.treeweaver.read_phylo_tree(path)
            index = self.treeweaver.phylo_split_index(tree)
            posteriors = {
                self.treeweaver.phylo_support_text(nodes[0], posterior=True)
                for nodes in index.values()
            }

        self.assertEqual({"A", "B", "C", "D"}, self.treeweaver.phylo_taxa(tree))
        self.assertIn("0.99", posteriors)

    def test_topology_conflict_preserves_both_trees_and_writes_shared_tree(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            root = Path(temporary_directory)
            input_dir = root / "input"
            output_dir = root / "output"
            input_dir.mkdir()
            ml_path = self.write_tree(
                input_dir,
                "ml.tree",
                "(((A:1,B:1)90:1,C:1)80:1,(D:1,E:1)70:1);",
            )
            bi_path = self.write_tree(
                input_dir,
                "bi.tree",
                "(((A:1,C:1)0.95:1,B:1)0.96:1,(D:1,E:1)0.99:1);",
            )
            outputs = self.treeweaver.merge_ml_bi_support_files(ml_path, bi_path, output_dir)

            self.assertNotIn("combined_tree", outputs)
            self.assertEqual(ml_path.read_bytes(), outputs["ml_tree"].read_bytes())
            self.assertEqual(bi_path.read_bytes(), outputs["bi_tree"].read_bytes())
            self.assertTrue(outputs["shared_clades_tree"].is_file())
            shared_tree = self.treeweaver.read_phylo_tree(outputs["shared_clades_tree"])
            self.assertEqual({"A", "B", "C", "D", "E"}, self.treeweaver.phylo_taxa(shared_tree))

    def test_topology_conflict_roots_ml_bi_and_shared_with_same_clade(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            root = Path(temporary_directory)
            ml_path = self.write_tree(
                root,
                "ml.tree",
                # The two root sides represent the SAME unrooted edge, so
                # their annotations must agree even though ML/BI disagree on AB.
                "(((A:1,B:1)90:1,C:1)80:1,(D:1,E:1)80:1);",
            )
            bi_path = self.write_tree(
                root,
                "bi.tree",
                "(((A:1,C:1)0.95:1,B:1)0.96:1,(D:1,E:1)0.96:1);",
            )
            output_dir = root / "output"
            outputs = self.treeweaver.merge_ml_bi_support_files(
                ml_path,
                bi_path,
                output_dir,
                ("D", "E"),
            )

            self.assertEqual(ml_path.read_bytes(), outputs["ml_tree"].read_bytes())
            self.assertEqual(bi_path.read_bytes(), outputs["bi_tree"].read_bytes())
            for key in ("ml_rooted_tree", "bi_rooted_tree", "rooted_tree"):
                self.assertTrue(outputs[key].is_file())
                tree = self.treeweaver.read_phylo_tree(outputs[key])
                self.assertEqual({"A", "B", "C", "D", "E"}, self.treeweaver.phylo_taxa(tree))

    def support_by_split(self, tree):
        result = {}
        for split, clades in self.treeweaver.phylo_split_index(tree).items():
            annotations = [
                (clade.confidence, clade.name, getattr(clade, "comment", None))
                for clade in clades
                if any(value is not None for value in (
                    clade.confidence, clade.name, getattr(clade, "comment", None)
                ))
            ]
            if annotations:
                result[split] = annotations
        return result

    def test_public_ml_reroot_keeps_76_on_original_split_not_ingroup_stem(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            root = Path(temporary_directory)
            source = self.write_tree(
                root, "public_ml.treefile",
                "(Amemiyaia_pacifica:0.0341276797,"
                "(Cestoplana_rubrocincta:0.0464234020,"
                "(Ceratoplana_sp_n_JR_2020:0.0338446984,"
                "Echinoplana_celerrima:0.0315792143)54:0.0182796047)"
                "76:0.0254600887,Discocelis_sp_YO_2019:0.0321925689);",
            )
            before = self.treeweaver.read_phylo_tree(source)
            unchanged = self.treeweaver.phylo_tree_to_newick(before)
            rooted = self.treeweaver.root_phylo_tree_at_outgroup(
                before, "Cestoplana_rubrocincta"
            )
            self.assertEqual(self.support_by_split(before), self.support_by_split(rooted))
            ad = rooted.common_ancestor("Amemiyaia_pacifica", "Discocelis_sp_YO_2019")
            self.assertEqual(76, ad.confidence)
            ingroup = next(clade for clade in rooted.root.clades if not clade.is_terminal())
            self.assertIsNone(ingroup.confidence)
            self.assertIsNone(rooted.root.confidence)
            written = self.treeweaver.write_phylo_tree(rooted, root / "rooted.treefile")
            self.assertEqual(
                self.support_by_split(before),
                self.support_by_split(self.treeweaver.read_phylo_tree(written)),
            )
            self.assertEqual(unchanged, self.treeweaver.phylo_tree_to_newick(before))

    def test_reroot_preserves_combined_labels_and_posterior_comments_by_split(self) -> None:
        for label in ("76/0.97", "76/NA", "[&prob=0.97654321,length_mean=0.2]", "0.97654321"):
            with self.subTest(label=label), tempfile.TemporaryDirectory() as directory:
                root = Path(directory)
                source = self.write_tree(
                    root, "support.treefile", f"(A:1,(Out:1,(C:1,E:1)54:1){label}:1,D:1);"
                )
                before = self.treeweaver.read_phylo_tree(source)
                rooted = self.treeweaver.root_phylo_tree_at_outgroup(before, "Out")
                written = self.treeweaver.write_phylo_tree(rooted, root / "rooted.treefile")
                self.assertEqual(self.support_by_split(before), self.support_by_split(rooted))
                self.assertEqual(
                    self.support_by_split(before),
                    self.support_by_split(self.treeweaver.read_phylo_tree(written)),
                )

    def test_conflicting_annotations_of_one_edge_refuse_reroot(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            source = self.write_tree(
                Path(directory), "conflicting.treefile",
                "(((A:1,B:1)90:1,C:1)80:1,(D:1,E:1)70:1);",
            )
            before = self.treeweaver.read_phylo_tree(source)
            unchanged = self.treeweaver.phylo_tree_to_newick(before)
            for outgroup in (("D", "E"), ("A",)):
                with self.subTest(outgroup=outgroup), self.assertRaisesRegex(
                    ValueError, "Conflicting support annotations for one unrooted split"
                ):
                    self.treeweaver.root_phylo_tree_at_outgroup_clade(before, outgroup)
            self.assertEqual(unchanged, self.treeweaver.phylo_tree_to_newick(before))

    def test_multitaxon_root_retains_outgroup_clade_and_one_support_per_edge(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            source = self.write_tree(
                Path(directory), "duplicate.treefile",
                "(((A:1,B:1)90:1,C:1)80:1,(D:1,E:1)80:1);",
            )
            before = self.treeweaver.read_phylo_tree(source)
            rooted = self.treeweaver.root_phylo_tree_at_outgroup_clade(before, ("D", "E"))
            self.assertEqual(2, len(rooted.root.clades))
            self.assertEqual(
                {frozenset(("A", "B", "C")), frozenset(("D", "E"))},
                {frozenset(t.name for t in clade.get_terminals()) for clade in rooted.root.clades},
            )
            outgroup = rooted.common_ancestor("D", "E")
            self.assertEqual(0, outgroup.branch_length)
            self.assertIsNone(outgroup.confidence)
            for split, annotations in self.support_by_split(rooted).items():
                self.assertEqual(1, len(annotations))
                self.assertEqual(self.support_by_split(before)[split][0], annotations[0])
            self.assertEqual(
                self.treeweaver.phylo_patristic_distances(before),
                self.treeweaver.phylo_patristic_distances(rooted),
            )
            rerooted = self.treeweaver.root_phylo_tree_at_outgroup_clade(rooted, ("D", "E"))
            self.assertEqual(self.support_by_split(rooted), self.support_by_split(rerooted))

    def test_semantic_internal_labels_are_not_silently_discarded(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            source = self.write_tree(root, "semantic.treefile", "(A:1,(Out:1,(C:1,E:1)clade_CE:1):1,D:1);")
            rooted = self.treeweaver.root_phylo_tree_at_outgroup(
                self.treeweaver.read_phylo_tree(source), "Out"
            )
            self.assertEqual("clade_CE", rooted.common_ancestor("C", "E").name)
            source = self.write_tree(root, "named_root.treefile", "((A:1,B:1):1,(C:1,D:1):1)named_root;")
            with self.assertRaisesRegex(ValueError, "discard a semantic internal node label"):
                self.treeweaver.root_phylo_tree_at_outgroup(
                    self.treeweaver.read_phylo_tree(source), "A"
                )

    def test_reroot_preserves_taxa_unrooted_topology_and_distances(self) -> None:
        tree = self.treeweaver.read_phylo_tree(INPUT_DIR / "reroot_input.treefile")
        before_taxa = self.treeweaver.phylo_taxa(tree)
        before_splits = set(self.treeweaver.phylo_split_index(tree))
        before_distances = self.treeweaver.phylo_patristic_distances(tree)

        rooted = self.treeweaver.root_phylo_tree_at_outgroup(tree, "Outgroup_taxon")

        self.assertEqual(before_taxa, self.treeweaver.phylo_taxa(rooted))
        self.assertEqual(before_splits, set(self.treeweaver.phylo_split_index(rooted)))
        after_distances = self.treeweaver.phylo_patristic_distances(rooted)
        for pair, distance in before_distances.items():
            self.assertAlmostEqual(distance, after_distances[pair], places=9)

    def test_multitaxon_reroot_preserves_invariants_and_requires_monophyly(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            path = self.write_tree(
                Path(temporary_directory),
                "clade.treefile",
                "(((A:1,B:1):1,C:1):1,(Out1:1,Out2:1):1);",
            )
            tree = self.treeweaver.read_phylo_tree(path)
            before_taxa = self.treeweaver.phylo_taxa(tree)
            before_splits = set(self.treeweaver.phylo_split_index(tree))
            before_distances = self.treeweaver.phylo_patristic_distances(tree)

            rooted = self.treeweaver.root_phylo_tree_at_outgroup_clade(
                tree, ("Out1", "Out2")
            )

            self.assertEqual(before_taxa, self.treeweaver.phylo_taxa(rooted))
            self.assertEqual(before_splits, set(self.treeweaver.phylo_split_index(rooted)))
            for pair, distance in before_distances.items():
                self.assertAlmostEqual(
                    distance,
                    self.treeweaver.phylo_patristic_distances(rooted)[pair],
                    places=9,
                )
            with self.assertRaisesRegex(ValueError, "does not form a monophyletic clade"):
                self.treeweaver.root_phylo_tree_at_outgroup_clade(tree, ("A", "Out1"))

    def test_written_rooted_tree_preserves_patristic_distances_at_file_precision(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            root = Path(temporary_directory)
            source = self.write_tree(
                root,
                "precise.treefile",
                "(((A:0.1234567890123,B:0.2345678901234):0.3456789012345,"
                "C:0.4567890123456):0.5678901234567,"
                "(Out1:0.6789012345678,Out2:0.7890123456789):0.890123456789);",
            )
            before = self.treeweaver.read_phylo_tree(source)
            before_distances = self.treeweaver.phylo_patristic_distances(before)
            rooted = self.treeweaver.root_phylo_tree_at_outgroup_clade(
                before, ("Out1", "Out2")
            )
            written = root / "rooted.treefile"
            self.treeweaver.write_phylo_tree(rooted, written)
            reread = self.treeweaver.read_phylo_tree(written)

            self.assertEqual(
                set(self.treeweaver.phylo_split_index(before)),
                set(self.treeweaver.phylo_split_index(reread)),
            )
            for pair, distance in before_distances.items():
                self.assertAlmostEqual(
                    distance,
                    self.treeweaver.phylo_patristic_distances(reread)[pair],
                    places=9,
                )


if __name__ == "__main__":
    unittest.main()
