"""Run with python -m unittest tests.scripts.test_domain_tree"""
import csv
from collections import defaultdict
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from Bio import Phylo
from Bio.Phylo.NewickIO import NewickError

from scripts.domain_tree import export

NODES = "domain_tree_nodes.tsv"
MEMBERS = "domain_tree_members.tsv"

DED = Path(__file__).resolve().parents[3] / "coral" / "notes" / "ded"


def rows(path):
    with path.open(newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def report(tree, legend="bootstrap supports (%)"):
    return f"Numbers in parentheses are {legend}\nTree in newick format:\n\n{tree}\n"


class ExportTest(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.out = Path(tmp.name)

    def check_tree(self, text):
        counts = export(text, "DED", self.out)
        nodes = rows(self.out / NODES)
        members = rows(self.out / MEMBERS)
        leaves = defaultdict(set)
        children = defaultdict(list)
        for r in members:
            self.assertEqual(r["Domain Type"], "DED")
            leaves[r["Node ID"]].add(r["Domain Accession"])
        self.assertEqual(len(members), sum(map(len, leaves.values())))
        self.assertEqual(len(nodes), len(leaves))
        self.assertEqual(set(leaves), {r["Node ID"] for r in nodes})
        for r in nodes:
            self.assertEqual(r["Domain Type"], "DED")
            children[r["Parent Node ID"]].append(r["Node ID"])
        self.assertEqual(len(children[""]), 1)
        self.assertTrue(set(children) <= set(leaves) | {""})
        self.assertEqual(counts, (len(leaves[children[""][0]]), len(nodes), len(members)))
        result = {}
        for r in nodes:
            key = r["Node ID"]
            subset = leaves[key]
            self.assertEqual(int(r["Leaf Count"]), len(subset))
            if children[key]:
                parts = [leaves[c] for c in children[key]]
                self.assertEqual(set.union(*parts), subset)
                self.assertEqual(sum(map(len, parts)), len(subset))
            else:
                self.assertEqual(len(subset), 1)
                self.assertEqual((r["SH-aLRT Support"], r["Bootstrap Support"]), ("", ""))
            result[frozenset(subset)] = r
        return result

    @unittest.skipUnless((DED / "ded.rep.msa.iqtree").exists(), "Local DED files absent")
    def test_ded(self):
        actual = self.check_tree((DED / "ded.rep.msa.iqtree").read_text())
        tree = Phylo.read(DED / "ded.rep.msa.treefile", "newick")
        reps = {r["Cluster Repr"] for r in rows(DED / "domain_cluster.tsv")
                if r["Domain Type"] == "DED"}
        self.assertEqual(reps, {n.name for n in tree.get_terminals()})
        self.assertEqual(len(actual), len(list(tree.find_clades())))
        for node in tree.find_clades():
            key = frozenset(n.name for n in node.get_terminals())
            row = actual[key]
            if node is tree.root:
                self.assertEqual((row["Parent Node ID"], row["Branch Length"]), ("", ""))
                continue
            self.assertEqual(float(row["Branch Length"]), node.branch_length)
            if not node.is_terminal():
                self.assertEqual([row["SH-aLRT Support"], row["Bootstrap Support"]],
                                 node.name.split("/"))

    def test_orientation_and_ids(self):
        a = self.check_tree(report("((A:0,B:1e-4)0:0,C,D);") +
                            "\nConsensus tree in newick format:\n(A,B,C,D);")
        b = self.check_tree(report("(D,C,(B:1e-4,A:0)0:0);"))
        self.assertEqual(a, b)
        self.assertEqual(a[frozenset("AB")]["Bootstrap Support"], "0")
        self.assertEqual(a[frozenset("A")]["Branch Length"], "0.0")
        self.assertEqual(a[frozenset("C")]["Branch Length"], "")

    def test_single_and_dual_support(self):
        for legend, label, expected in [
            ("SH-aLRT support (%)", "91.5", ("91.5", "")),
            ("bootstrap support (%) / SH-aLRT support (%)", "90/85", ("85", "90")),
            ("SH-aLRT support (%) / ultrafast bootstrap support (%)", "-/81", ("", "81")),
            ("bootstrap supports (%)", "", ("", "")),
        ]:
            row = self.check_tree(report(f"((A,B){label},C);", legend))[frozenset("AB")]
            self.assertEqual((row["SH-aLRT Support"], row["Bootstrap Support"]), expected)

    def test_no_support(self):
        self.check_tree("Tree in newick format:\n((A,B),\nC);")

    def test_custom_prefix(self):
        text = report("(A,B);")
        self.check_tree(text)
        export(text, "DED", self.out, output_prefix="ded.rep")
        for default, custom in [(NODES, "ded.rep_nodes.tsv"), (MEMBERS, "ded.rep_members.tsv")]:
            self.assertEqual((self.out / default).read_bytes(), (self.out / custom).read_bytes())

    def test_invalid_prefix(self):
        for prefix in ("", " ", "../ded", "dir/ded"):
            with self.subTest(prefix=prefix), self.assertRaises(ValueError):
                export(report("(A,B);"), "DED", self.out, output_prefix=prefix)

    def test_invalid_does_not_replace_previous_export(self):
        self.check_tree(report("(A,B);"))
        original = [(self.out / p).read_bytes() for p in (NODES, MEMBERS)]
        for tree in ["(A,A);", "(A,);", "((A),B);", "(A,B)", "(A,B));", "(A:bad,B);",
                     "(A:-1,B);", "(A:1e999,B);", "((A,B)101,C);", "((A,B)2/3,C);"]:
            with self.subTest(tree=tree):
                with self.assertRaises((ValueError, NewickError)):
                    export(report(tree), "DED", self.out)
                self.assertEqual(original, [(self.out / p).read_bytes() for p in (NODES, MEMBERS)])

    def test_ambiguous_input(self):
        for text in ["Consensus tree in newick format:\n(A,B);",
                     "Tree in newick format:\n((A,B)99,C);",
                     report("((A,B)95,C);", "aBayes")]:
            with self.assertRaises(ValueError):
                export(text, "DED", self.out)
        with self.assertRaises(ValueError):
            export(report("(A,B);"), " ", self.out)
