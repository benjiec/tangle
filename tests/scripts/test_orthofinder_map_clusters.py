import csv
import gzip
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest


SCRIPT = Path(__file__).resolve().parents[2] / "scripts" / "orthofinder-map-clusters.py"
TREE_HEADER = "Orthogroup\tGene Tree Node\tParent Gene Tree Node\tIs Duplication\n"
PROTEIN_HEADER = "Protein Accession\tGenome Accession\tOrthogroup\tProtein Parent Node\n"
CLUSTER_HEADER = "Cluster Repr\tCluster Member\n"
OUTPUT_HEADER = [
    "Cluster Repr", "Orthogroup", "Gene Tree Node", "Cluster Coverage", "Node Coverage",
    "Cluster Size", "Node Size",
]


class TestOrthofinderMapClusters(unittest.TestCase):
    def setUp(self):
        temporary = TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        root = Path(temporary.name)
        self.results = root / "results"
        self.results.mkdir()
        self.trees = self.results / "gene_trees.tsv"
        self.proteins = self.results / "protein_parent_nodes.tsv"
        self.clusters = root / "clusters.tsv"
        self.output = root / "output" / "mapped.tsv"
        self.trees.write_text(TREE_HEADER
                              + "OG1\tn3\tn1\t0\nOG1\tn1\tn0\t0\nOG2\tn0\t\t0\n"
                              "OG1\tn2\tn0\t0\nOG1\tn0\t\t1\n", encoding="utf-8")
        self.proteins.write_text(PROTEIN_HEADER
                                 + "A\tG1\tOG1\tn3\nB\tG1\tOG1\tn1\nC\tG1\tOG1\tn2\n"
                                 "dup\tG1\tOG1\tn3\ndup\tG2\tOG1\tn2\ndup\tG1\tOG1\tn3\n"
                                 "X\tG1\tOG1\tn0\ncross\tG1\tOG1\tn3\ncross\tG2\tOG2\tn0\n"
                                 "only2\tG2\tOG2\tn0\ntip\tG3\tOG3\t\nA\tG3\tOG3\t\n",
                                 encoding="utf-8")

    def run_mapper(self, output=None):
        return subprocess.run([sys.executable, SCRIPT, "--orthofinder-results", self.results,
                               "--sequence-cluster-tsv", self.clusters, output or self.output],
                              capture_output=True, text=True)

    def read_output(self):
        with self.output.open(encoding="utf-8", newline="") as stream:
            return list(csv.reader(stream, delimiter="\t"))

    def test_maps_clusters_with_distinct_accessions_and_all_protein_matches(self):
        self.clusters.write_text(CLUSTER_HEADER
                                 + "nested\tA\nsingle\tC\nnested\tB\nnested\tB\n"
                                 "nested\tmissing\nnested\ttip\nall-matches\tdup\nall-matches\tmissing\n"
                                 "deep\tA\nroot\tA\nroot\tC\nsame-label\tonly2\n"
                                 "across\tcross\nseparate\tA\nseparate\tonly2\nunmapped\ttip\nunmapped\tmissing\n",
                                 encoding="utf-8")
        result = self.run_mapper()
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(self.read_output(), [
            OUTPUT_HEADER,
            ["nested", "OG1", "n1", "0.5", "0.5", "4", "4"],
            ["single", "OG1", "n2", "1.0", "0.5", "1", "2"],
            ["all-matches", "OG1", "n0", "0.5", str(2 / 7), "2", "7"],
            ["deep", "OG1", "n3", "1.0", str(1 / 3), "1", "3"],
            ["root", "OG1", "n0", "1.0", str(2 / 7), "2", "7"],
            ["same-label", "OG2", "n0", "1.0", "0.5", "1", "2"],
            ["across", "OG1", "n3", "0.5", str(1 / 3), "1", "3"],
            ["across", "OG2", "n0", "0.5", "0.5", "1", "2"],
            ["separate", "OG1", "n3", "0.5", str(1 / 3), "2", "3"],
            ["separate", "OG2", "n0", "0.5", "0.5", "2", "2"],
            ["unmapped", "", "", "", "", "2", ""],
        ])

    def test_splits_shared_accession_coverage_evenly_across_orthogroups(self):
        with self.trees.open("a", encoding="utf-8") as stream:
            stream.write("OG4\tn0\t\t0\n")
        with self.proteins.open("a", encoding="utf-8") as stream:
            stream.write("cross\tG4\tOG1\tn1\ncross\tG5\tOG4\tn0\n")
        self.clusters.write_text(CLUSTER_HEADER + "repr\tcross\nrepr\tA\nrepr\tmissing\n",
                                 encoding="utf-8")

        result = self.run_mapper()
        self.assertEqual(result.returncode, 0, result.stderr)
        header, *rows = self.read_output()
        self.assertEqual(header, OUTPUT_HEADER)
        self.assertEqual([row[:3] for row in rows],
                         [["repr", "OG1", "n1"], ["repr", "OG2", "n0"], ["repr", "OG4", "n0"]])
        self.assertEqual([row[4:] for row in rows],
                         [["0.6", "3", "5"], ["0.5", "3", "2"], ["1.0", "3", "1"]])
        coverages = [float(row[3]) for row in rows]
        for coverage, expected in zip(coverages, (4 / 9, 1 / 9, 1 / 9)):
            self.assertAlmostEqual(coverage, expected)
        self.assertAlmostEqual(sum(coverages), 2 / 3)

    def test_accepts_tree_nodes_filename_and_cluster_columns_in_any_order(self):
        self.trees.rename(self.results / "tree_nodes.tsv")
        self.clusters.write_bytes(gzip.compress(b"Cluster Member\tExtra\tCluster Repr\nA\textra\trepr\n"))
        result = self.run_mapper()
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(self.read_output(),
                         [OUTPUT_HEADER, ["repr", "OG1", "n3", "1.0", str(1 / 3), "1", "3"]])

    def test_header_only_clusters_produce_header_only_output(self):
        self.clusters.write_text(CLUSTER_HEADER, encoding="utf-8")
        result = self.run_mapper()
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(self.read_output(), [OUTPUT_HEADER])

    def test_tree_less_export_maps_no_cluster(self):
        self.trees.write_text(TREE_HEADER, encoding="utf-8")
        self.proteins.write_text(PROTEIN_HEADER + "tip\tG3\tOG3\t\n", encoding="utf-8")
        self.clusters.write_text(CLUSTER_HEADER + "repr\ttip\n", encoding="utf-8")
        result = self.run_mapper()
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(self.read_output(), [OUTPUT_HEADER, ["repr", "", "", "", "", "1", ""]])

    def test_invalid_tree_links_fail_without_publishing(self):
        self.clusters.write_text(CLUSTER_HEADER + "repr\tA\n", encoding="utf-8")
        for rows, error in (
            ("OG1\tn1\tabsent\t0\n", "parent 'absent'"),
            ("OG1\tn1\tn2\t0\nOG1\tn2\tn1\t0\n", "contain a cycle"),
            ("OG1\tn1\t\t0\nOG1\tn2\t\t0\n", "multiple roots in OG1"),
        ):
            with self.subTest(error=error):
                self.trees.write_text(TREE_HEADER + rows, encoding="utf-8")
                result = self.run_mapper()
                self.assertNotEqual(result.returncode, 0)
                self.assertIn(error, result.stderr)
                self.assertFalse(self.output.exists())

    def test_invalid_protein_parents_fail_without_publishing(self):
        self.clusters.write_text(CLUSTER_HEADER + "repr\tA\n", encoding="utf-8")
        for rows, error in (
            ("A\tG1\tOG1\tmissing\n", "protein parent 'missing' absent from OG1"),
            ("A\tG1\tOG1\tn1\nA\tG1\tOG1\tn3\n", "conflicting parents for 'A'"),
        ):
            with self.subTest(error=error):
                self.proteins.write_text(PROTEIN_HEADER + rows, encoding="utf-8")
                result = self.run_mapper()
                self.assertNotEqual(result.returncode, 0)
                self.assertIn(error, result.stderr)
                self.assertFalse(self.output.exists())

    def test_invalid_clusters_preserve_existing_output(self):
        self.output.parent.mkdir()
        self.output.write_text("previous mapping\n", encoding="utf-8")
        for cluster_table, error in (
            ("Cluster Repr\tOther\n", "expected exactly one 'Cluster Member' column"),
            (CLUSTER_HEADER + "repr\n", "expected 2 fields"),
            (CLUSTER_HEADER + "repr\t\n", "cluster representative and member must be present"),
        ):
            with self.subTest(error=error):
                self.clusters.write_text(cluster_table, encoding="utf-8")
                result = self.run_mapper()
                self.assertNotEqual(result.returncode, 0)
                self.assertIn(error, result.stderr)
                self.assertEqual(self.output.read_text(encoding="utf-8"), "previous mapping\n")

    def test_output_cannot_overwrite_an_input(self):
        content = CLUSTER_HEADER + "repr\tA\n"
        self.clusters.write_text(content, encoding="utf-8")
        result = self.run_mapper(output=self.clusters)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("Output TSV must differ from the input TSVs", result.stderr)
        self.assertEqual(self.clusters.read_text(encoding="utf-8"), content)
