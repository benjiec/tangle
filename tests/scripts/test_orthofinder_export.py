import csv
import gzip
import subprocess
import sys
import tempfile
import unittest
from collections import defaultdict
from pathlib import Path


SCRIPT = Path(__file__).resolve().parents[2] / "scripts" / "orthofinder-export.py"
GROUPS = "Orthogroups/Orthogroups.tsv"
TREES = "Resolved_Gene_Trees/Resolved_Gene_Trees.txt"
DUPLICATIONS = "Gene_Duplication_Events/Duplications.tsv"
HOGS = "Phylogenetic_Hierarchical_Orthogroups"
ORTHOLOGS = "Orthologs"


class TestOrthofinderExport(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name) / "Results"
        self.output = Path(temporary.name) / "tables"
        self.write(GROUPS, "Orthogroup\tA.1\tB.1\tC.1\n"
                   "OG1\tA1, A2\tshared\tshared\nOG2\tA3\tB2\t\n")
        self.write(TREES, "OG1: ((A_1_A1,A_1_A2)n42,B_1_shared,C_1_shared)n10;\n")
        self.write(DUPLICATIONS, "Orthogroup\tSpecies Tree Node\tGene Tree Node\tSupport\tType\n"
                   "OG1\tA.1\tn42\t1\tTerminal\n")
        header = "HOG\tOG\tGene Tree Parent Clade\tA.1\tB.1\tC.1\n"
        self.write(f"{HOGS}/N1.tsv", header
                   + "N1.HOG0\tOG1\tn42\tA1, A2\t\t\nN1.HOG1\tOG2\t-\tA3\tB2\t\n")
        self.write(f"{HOGS}/N2.tsv", header
                   + "N2.HOG0\tOG1\tn42\tA1\t\t\nN2.HOG1\tOG1\tn42\t\tshared\t\n")
        self.write(f"{ORTHOLOGS}/A.1.tsv.gz", "Orthogroup\tSpecies\tA.1\tOrthologs\n"
                   "OG1\tB.1\tA1, A2\tshared\nOG2\tB.1\tA3\tB2\n")
        self.write(f"{ORTHOLOGS}/B.1.tsv.gz", "Orthogroup\tSpecies\tB.1\tOrthologs\n"
                   "OG1\tA.1\tshared\tA1, A2\nOG2\tA.1\tB2\tA3\n")

    def write(self, relative_path, contents):
        path = self.root / relative_path
        path.parent.mkdir(parents=True, exist_ok=True)
        if path.suffix == ".gz":
            with gzip.open(path, "wt", encoding="utf-8") as stream:
                stream.write(contents)
        else:
            path.write_text(contents, encoding="utf-8")

    def run_script(self, *args):
        return subprocess.run([sys.executable, str(SCRIPT), str(self.root), *map(str, args)],
                              capture_output=True, text=True)

    def read_rows(self, filename):
        with (self.output / filename).open(encoding="utf-8", newline="") as stream:
            return list(csv.DictReader(stream, delimiter="\t"))

    def test_expands_nodes_and_joins_hogs_by_node_and_protein(self):
        result = self.run_script(self.output)
        self.assertEqual(result.returncode, 0, result.stderr)
        rows = self.read_rows("gene_tree_members.tsv")
        a1 = [row for row in rows if row["Protein Accession"] == "A1"]
        self.assertEqual({(row["Gene Tree Node"], row["Parent Gene Tree Node"],
                           row["Protein Parent Node"], row["HOG"], row["Is Duplication"]) for row in a1},
                         {("n10", "", "n42", "", "0"), ("n42", "n10", "n42", "N1.HOG0", "1"),
                          ("n42", "n10", "n42", "N2.HOG0", "1")})
        self.assertEqual(len(a1), 3)
        detached = next(row for row in rows if row["HOG"] == "N2.HOG1")
        self.assertEqual((detached["Genome Accession"], detached["Gene Tree Node"],
                          detached["Protein Parent Node"]), ("B.1", "", "n10"))
        no_tree = [row for row in rows if row["Orthogroup"] == "OG2"]
        self.assertEqual(len(no_tree), 2)
        self.assertTrue(all(row["HOG"] == "N1.HOG1" and row["Gene Tree Node"] == "" for row in no_tree))
        self.assertIn("1 HOG memberships without matching tree clade", result.stderr)

    def test_unordered_pairs_use_mrca_and_explicit_orthologs(self):
        result = self.run_script(self.output)
        self.assertEqual(result.returncode, 0, result.stderr)
        rows = self.read_rows("protein_pairs.tsv")
        self.assertEqual(len(rows), 14)
        self.assertEqual(tuple(rows[0]), ("Pair ID", "Orthogroup", "MRCA Gene Tree Node",
                                          "Protein Accession", "Genome Accession", "Relationship"))
        by_id = defaultdict(list)
        for row in rows:
            by_id[row["Pair ID"]].append(row)
        self.assertEqual(len(by_id), 7)
        by_pair = {}
        for pair_id, members in by_id.items():
            self.assertEqual(len(members), 2)
            left, right = members
            for column in ("Orthogroup", "MRCA Gene Tree Node", "Relationship"):
                self.assertEqual(left[column], right[column])
            self.assertTrue(pair_id.startswith(f"{left['Orthogroup']}:"))
            pair = (left["Genome Accession"], left["Protein Accession"],
                    right["Genome Accession"], right["Protein Accession"])
            self.assertNotIn(pair, by_pair)
            by_pair[pair] = (left["MRCA Gene Tree Node"], left["Relationship"])
        self.assertEqual(by_pair["A.1", "A1", "A.1", "A2"], ("n42", "paralog"))
        self.assertEqual(by_pair["A.1", "A1", "B.1", "shared"], ("n10", "ortholog"))
        self.assertEqual(by_pair["A.1", "A2", "B.1", "shared"], ("n10", "ortholog"))
        self.assertEqual(by_pair["B.1", "shared", "C.1", "shared"], ("n10", "unclassified"))
        self.assertEqual(by_pair["A.1", "A3", "B.1", "B2"], ("", "ortholog"))

    def test_flags_conflicting_evidence(self):
        self.write(DUPLICATIONS, "Orthogroup\tSpecies Tree Node\tGene Tree Node\nOG1\tN0\tn10\n")
        result = self.run_script(self.output, "--orthogroup", "OG1")
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn("2 conflicting protein pairs", result.stderr)
        pairs = self.read_rows("protein_pairs.tsv")
        self.assertEqual(sum(row["Relationship"] == "conflict" for row in pairs), 4)
        self.assertEqual(len({row["Pair ID"] for row in pairs if row["Relationship"] == "conflict"}), 2)

    def test_unlabeled_root_and_unprefixed_unique_accessions(self):
        self.write(TREES, "OG1: ((A1,A2)n42,B_1_shared,C_1_shared);\n")
        result = self.run_script(self.output, "--orthogroup", "OG1")
        self.assertEqual(result.returncode, 0, result.stderr)
        pairs = self.read_rows("protein_pairs.tsv")
        self.assertEqual(len(pairs), 12)
        self.assertEqual(sum(row["MRCA Gene Tree Node"] == "unlabeled_0" for row in pairs), 10)

    def test_unmatched_tree_tips_fail_without_publishing_tables(self):
        self.write(TREES, "OG1: ((A1,A2)n42,shared,other)n10;\n")
        result = self.run_script(self.output)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("could not uniquely map tree tip", result.stderr)
        self.assertFalse(self.output.exists())

    def test_unmatched_duplication_node_fails(self):
        self.write(DUPLICATIONS, "Orthogroup\tSpecies Tree Node\tGene Tree Node\nOG1\tN0\tn99\n")
        result = self.run_script(self.output)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("duplication nodes absent", result.stderr)
        self.assertFalse(self.output.exists())

    def test_estimate_and_group_filter(self):
        estimate = self.run_script("--estimate", "--orthogroup", "OG2")
        self.assertEqual(estimate.returncode, 0, estimate.stderr)
        self.assertIn("1 orthogroups, 1 protein pairs (2 rows)", estimate.stderr)
        result = self.run_script(self.output, "--orthogroup", "OG2")
        self.assertEqual(result.returncode, 0, result.stderr)
        filtered_rows = self.read_rows("protein_pairs.tsv")
        self.assertEqual([row["Orthogroup"] for row in filtered_rows], ["OG2", "OG2"])
        second = self.run_script(self.output)
        self.assertNotEqual(second.returncode, 0)
        self.assertIn("already exists", second.stderr)
        self.output = self.output.with_name("all-tables")
        full = self.run_script(self.output)
        self.assertEqual(full.returncode, 0, full.stderr)
        self.assertEqual([row for row in self.read_rows("protein_pairs.tsv") if row["Orthogroup"] == "OG2"],
                         filtered_rows)

    def test_unknown_group_and_unsorted_table_fail(self):
        unknown = self.run_script(self.output, "--orthogroup", "OG99")
        self.assertNotEqual(unknown.returncode, 0)
        self.assertIn("Unknown orthogroup", unknown.stderr)
        self.write(GROUPS, "Orthogroup\tA.1\nOG2\tA3\nOG1\tA1, A2\n")
        unsorted = self.run_script(self.output)
        self.assertNotEqual(unsorted.returncode, 0)
        self.assertIn("orthogroups are out of order", unsorted.stderr)
        self.assertFalse(self.output.exists())
