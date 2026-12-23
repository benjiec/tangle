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

    def test_expand_clusters(self):
        text = report("((A:0.1,B:0.2)90:0.3,C:0.4);")
        self.check_tree(text)
        original_nodes = rows(self.out / NODES)
        expected = {
            frozenset("A"): ["A", "a1", "a2"],
            frozenset("B"): ["B"],
            frozenset("C"): ["C", "c1"],
            frozenset("AB"): ["A", "B", "a1", "a2"],
            frozenset("ABC"): ["A", "B", "C", "a1", "a2", "c1"],
        }
        original_members = defaultdict(set)
        for row in rows(self.out / MEMBERS):
            original_members[row["Node ID"]].add(row["Domain Accession"])

        pairs = [("A", "a2"), ("B", "B"), ("C", "c1"), ("A", "a1"), ("A", "a2")]
        raw = "\n".join("\t".join(pair) for pair in pairs) + "\n"
        header = "Cluster Repr\tCluster Member"
        typed = header + "\tProtein Accession\tDomain Type\n"
        typed += "A\ta1\tother\tCARD\nD\tD\tD\tCARD\n"
        typed += "".join(f"{rep}\t{member}\t{member}\tDED\n" for rep, member in reversed(pairs))
        path = self.out / "clusters.tsv"
        for cluster_tsv in (raw, header + "\n" + raw, typed):
            with self.subTest(cluster_tsv=cluster_tsv):
                path.write_text(cluster_tsv, encoding="utf-8")
                counts = export(text, "DED", self.out, cluster_tsv=path)
                self.assertEqual(counts, (6, 5, 16))
                expanded = defaultdict(list)
                for row in rows(self.out / MEMBERS):
                    self.assertEqual(row["Domain Type"], "DED")
                    expanded[row["Node ID"]].append(row["Domain Accession"])
                self.assertEqual(set(expanded), set(original_members))
                expected_nodes = []
                for original in original_nodes:
                    node_id = original["Node ID"]
                    members = expected[frozenset(original_members[node_id])]
                    self.assertEqual(expanded[node_id], members)
                    expected_nodes.append({**original, "Leaf Count": str(len(members))})
                self.assertEqual(rows(self.out / NODES), expected_nodes)

    def test_singleton_clusters_match_unexpanded_export(self):
        text = report("(A,B);")
        counts = export(text, "DED", self.out)
        original = [(self.out / name).read_bytes() for name in (NODES, MEMBERS)]
        path = self.out / "clusters.tsv"
        path.write_bytes(b"\xef\xbb\xbfRepresentative\tMembers\r\n\r\nB\tB\r\nA\tA")
        self.assertEqual(export(text, "DED", self.out, cluster_tsv=path), counts)
        self.assertEqual([(self.out / name).read_bytes() for name in (NODES, MEMBERS)], original)

    def test_invalid_clusters_do_not_replace_previous_export(self):
        text = report("(A,B);")
        export(text, "DED", self.out)
        original = [(self.out / name).read_bytes() for name in (NODES, MEMBERS)]
        path = self.out / "clusters.tsv"
        for data, error in [
            ("", "missing representatives"),
            ("A\tA\n", "missing representatives.*B"),
            ("A\tA\nB\tB\nC\tC\n", "extra representatives.*C"),
            ("A\tx\nB\tx\n", "member 'x' belongs to both"),
            ("A\tB\nB\tB\n", "member 'B' belongs to both"),
            ("A\tA\nB\n", r"clusters\.tsv:2: expected 2"),
            ("A\tA\tthird\n", r"clusters\.tsv:1: expected 2"),
            ("A\tA\nB\t \n", r"clusters\.tsv:2: expected 2"),
            ("\tA\n", r"clusters\.tsv:1: expected 2"),
        ]:
            with self.subTest(data=data):
                path.write_text(data, encoding="utf-8")
                with self.assertRaisesRegex(ValueError, error):
                    export(text, "DED", self.out, cluster_tsv=path)
                self.assertEqual([(self.out / name).read_bytes() for name in (NODES, MEMBERS)], original)

    @unittest.skipUnless((DED / "domain_tree.iqtree").exists()
                         and (DED / "domain_cluster.tsv").exists(), "Local DED files absent")
    def test_ded_cluster_export(self):
        path = DED / "domain_cluster.tsv"
        expected = {row["Cluster Member"] for row in rows(path) if row["Domain Type"] == "DED"}
        counts = export((DED / "domain_tree.iqtree").read_text(encoding="utf-8"),
                        "DED", self.out, cluster_tsv=path)
        nodes = rows(self.out / NODES)
        root = next(row for row in nodes if not row["Parent Node ID"])
        members = defaultdict(set)
        for row in rows(self.out / MEMBERS):
            members[row["Node ID"]].add(row["Domain Accession"])
        self.assertEqual(members[root["Node ID"]], expected)
        self.assertEqual(counts, (len(expected), len(nodes), sum(map(len, members.values()))))
        for row in nodes:
            self.assertEqual(int(row["Leaf Count"]), len(members[row["Node ID"]]))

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
