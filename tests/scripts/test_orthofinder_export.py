import csv
import gzip
import runpy
import shutil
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

    def test_exports_trees_and_protein_parents_and_rebuilds_membership(self):
        shutil.rmtree(self.root / ORTHOLOGS)
        result = self.run_script(self.output)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual({path.name for path in self.output.iterdir()},
                         {"gene_trees.tsv", "protein_parent_nodes.tsv", "gene_tree_members.tsv"})
        self.assertNotIn("protein pair", result.stderr)
        with_pairs = self.run_script(self.output, "--pairs")
        self.assertNotEqual(with_pairs.returncode, 0)
        self.assertIn("Expected Orthologs/*.tsv.gz", with_pairs.stderr)
        trees = self.read_rows("gene_trees.tsv")
        self.assertEqual(tuple(trees[0]), ("Orthogroup", "Gene Tree Node", "Parent Gene Tree Node",
                                           "Is Duplication"))
        self.assertEqual([tuple(row.values()) for row in trees],
                         [("OG1", "n42", "n10", "1"), ("OG1", "n10", "", "0")])

        parents = self.read_rows("protein_parent_nodes.tsv")
        self.assertEqual(tuple(parents[0]), ("Protein Accession", "Genome Accession", "Orthogroup",
                                             "Protein Parent Node"))
        self.assertEqual([tuple(row.values()) for row in parents], [
            ("A1", "A.1", "OG1", "n42"), ("A2", "A.1", "OG1", "n42"),
            ("shared", "B.1", "OG1", "n10"), ("shared", "C.1", "OG1", "n10"),
            ("A3", "A.1", "OG2", ""), ("B2", "B.1", "OG2", ""),
        ])

        memberships = self.read_rows("gene_tree_members.tsv")
        self.assertEqual(tuple(memberships[0]), (
            "Orthogroup", "Gene Tree Node", "Parent Gene Tree Node", "Protein Accession",
            "Genome Accession", "Protein Parent Node", "Is Duplication",
        ))
        self.assertEqual([tuple(row.values()) for row in memberships], [
            ("OG1", "n42", "n10", "A1", "A.1", "n42", "1"),
            ("OG1", "n42", "n10", "A2", "A.1", "n42", "1"),
            ("OG1", "n10", "", "A1", "A.1", "n42", "0"),
            ("OG1", "n10", "", "A2", "A.1", "n42", "0"),
            ("OG1", "n10", "", "shared", "B.1", "n10", "0"),
            ("OG1", "n10", "", "shared", "C.1", "n10", "0"),
            ("OG2", "", "", "A3", "A.1", "", ""),
            ("OG2", "", "", "B2", "B.1", "", ""),
        ])
        self.assertIn("8 node membership rows", result.stderr)

        rebuild = runpy.run_path(str(SCRIPT))["write_memberships"]
        with tempfile.TemporaryDirectory() as temporary:
            directory = Path(temporary)
            trees_path = directory / "gene_trees.tsv"
            parents_path = directory / "protein_parent_nodes.tsv"
            membership_path = directory / "gene_tree_members.tsv"
            shutil.copyfile(self.output / trees_path.name, trees_path)
            shutil.copyfile(self.output / parents_path.name, parents_path)
            self.assertEqual(rebuild(trees_path, parents_path, membership_path), len(memberships))
            self.assertEqual(membership_path.read_bytes(),
                             (self.output / membership_path.name).read_bytes())

    def test_single_tip_has_a_membership_with_no_internal_parent(self):
        self.write(GROUPS, "Orthogroup\tA.1\nOG2\tA3\n")
        self.write(TREES, "OG2: A_1_A3;\n")
        self.write(f"{ORTHOLOGS}/A.1.tsv.gz", "Orthogroup\tSpecies\tA.1\tOrthologs\n")
        self.write(f"{ORTHOLOGS}/B.1.tsv.gz", "Orthogroup\tSpecies\tB.1\tOrthologs\n")
        result = self.run_script(self.output, "--pairs", "--orthogroup", "OG2")
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(self.read_rows("gene_trees.tsv"), [])
        self.assertEqual(self.read_rows("protein_pairs.tsv"), [])
        self.assertEqual([tuple(row.values()) for row in self.read_rows("protein_parent_nodes.tsv")],
                         [("A3", "A.1", "OG2", "")])
        self.assertEqual([tuple(row.values()) for row in self.read_rows("gene_tree_members.tsv")],
                         [("OG2", "", "", "A3", "A.1", "", "")])

    def test_reused_node_ids_are_scoped_to_the_orthogroup(self):
        with (self.root / GROUPS).open("a", encoding="utf-8") as groups:
            groups.write("OG3\tA4\tB3\t\n")
        with (self.root / TREES).open("a", encoding="utf-8") as trees:
            trees.write("OG3: (B_1_B3,A_1_A4)n10;\n")
        with (self.root / DUPLICATIONS).open("a", encoding="utf-8") as duplications:
            duplications.write("OG3\tN0\tn10\t1\tNon-Terminal\n")
        result = self.run_script(self.output)
        self.assertEqual(result.returncode, 0, result.stderr)
        memberships = self.read_rows("gene_tree_members.tsv")
        self.assertEqual([row["Is Duplication"] for row in memberships
                          if row["Orthogroup"] == "OG1" and row["Gene Tree Node"] == "n10"],
                         ["0"] * 4)
        self.assertEqual([tuple(row.values()) for row in memberships if row["Orthogroup"] == "OG3"],
                         [("OG3", "n10", "", "B3", "B.1", "n10", "1"),
                          ("OG3", "n10", "", "A4", "A.1", "n10", "1")])

    def test_unordered_pairs_use_mrca_and_explicit_orthologs(self):
        result = self.run_script(self.output, "--pairs")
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
        result = self.run_script(self.output, "--pairs", "--orthogroup", "OG1")
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn("2 conflicting protein pairs", result.stderr)
        pairs = self.read_rows("protein_pairs.tsv")
        self.assertEqual(sum(row["Relationship"] == "conflict" for row in pairs), 4)
        self.assertEqual(len({row["Pair ID"] for row in pairs if row["Relationship"] == "conflict"}), 2)

    def test_unlabeled_root_and_unprefixed_unique_accessions(self):
        self.write(TREES, "OG1: ((A1,A2)n42,B_1_shared,C_1_shared);\n")
        result = self.run_script(self.output, "--pairs", "--orthogroup", "OG1")
        self.assertEqual(result.returncode, 0, result.stderr)
        pairs = self.read_rows("protein_pairs.tsv")
        self.assertEqual(len(pairs), 12)
        self.assertEqual(sum(row["MRCA Gene Tree Node"] == "unlabeled_0" for row in pairs), 10)
        trees = self.read_rows("gene_trees.tsv")
        self.assertEqual([tuple(row.values()) for row in trees],
                         [("OG1", "n42", "unlabeled_0", "1"), ("OG1", "unlabeled_0", "", "0")])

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
        result = self.run_script(self.output, "--pairs", "--orthogroup", "OG2")
        self.assertEqual(result.returncode, 0, result.stderr)
        filtered_rows = self.read_rows("protein_pairs.tsv")
        self.assertEqual([row["Orthogroup"] for row in filtered_rows], ["OG2", "OG2"])
        self.assertEqual(self.read_rows("gene_trees.tsv"), [])
        for filename in ("protein_parent_nodes.tsv", "gene_tree_members.tsv"):
            self.assertEqual([row["Orthogroup"] for row in self.read_rows(filename)], ["OG2", "OG2"])
        self.output = self.output.with_name("all-tables")
        full = self.run_script(self.output, "--pairs")
        self.assertEqual(full.returncode, 0, full.stderr)
        self.assertEqual([row for row in self.read_rows("protein_pairs.tsv") if row["Orthogroup"] == "OG2"],
                         filtered_rows)

    def test_reuses_output_directory_and_replaces_all_generated_tables(self):
        self.output.mkdir()
        notes = self.output / "notes.txt"
        notes.write_text("keep this file", encoding="utf-8")
        first = self.run_script(self.output, "--pairs", "--orthogroup", "OG2")
        self.assertEqual(first.returncode, 0, first.stderr)
        rerun = self.run_script(self.output, "--pairs")
        self.assertEqual(rerun.returncode, 0, rerun.stderr)

        fresh_output = self.output.with_name("fresh-tables")
        fresh = self.run_script(fresh_output, "--pairs")
        self.assertEqual(fresh.returncode, 0, fresh.stderr)
        self.assertEqual({path.name for path in self.output.iterdir()},
                         {"notes.txt", "gene_trees.tsv", "protein_parent_nodes.tsv",
                          "gene_tree_members.tsv", "protein_pairs.tsv"})
        for table in fresh_output.iterdir():
            self.assertEqual((self.output / table.name).read_bytes(), table.read_bytes())
        self.assertEqual(notes.read_text(encoding="utf-8"), "keep this file")

    def test_default_rerun_preserves_existing_pair_table(self):
        first = self.run_script(self.output, "--pairs")
        self.assertEqual(first.returncode, 0, first.stderr)
        pairs = self.output / "protein_pairs.tsv"
        original_pairs = pairs.read_bytes()
        original_tables = {path.name: path.read_bytes() for path in self.output.iterdir()}

        rerun = self.run_script(self.output)
        self.assertEqual(rerun.returncode, 0, rerun.stderr)
        self.assertEqual({path.name: path.read_bytes() for path in self.output.iterdir()}, original_tables)

        filtered = self.run_script(self.output, "--orthogroup", "OG2")
        self.assertEqual(filtered.returncode, 0, filtered.stderr)
        self.assertEqual(pairs.read_bytes(), original_pairs)
        self.assertEqual([row["Orthogroup"] for row in self.read_rows("gene_tree_members.tsv")],
                         ["OG2", "OG2"])

    def test_failed_rerun_preserves_existing_tables(self):
        result = self.run_script(self.output, "--pairs")
        self.assertEqual(result.returncode, 0, result.stderr)
        original = {path.name: path.read_bytes() for path in self.output.iterdir()}

        with (self.root / TREES).open("a", encoding="utf-8") as trees:
            trees.write("OG2: (A_1_A3,unknown)n10;\n")
        rerun = self.run_script(self.output, "--pairs")
        self.assertNotEqual(rerun.returncode, 0)
        self.assertIn("could not uniquely map tree tip", rerun.stderr)
        self.assertEqual({path.name: path.read_bytes() for path in self.output.iterdir()}, original)

    def test_directory_at_table_path_prevents_any_replacements(self):
        self.output.mkdir()
        existing_table = self.output / "gene_trees.tsv"
        existing_table.write_text("existing table", encoding="utf-8")
        directory = self.output / "protein_pairs.tsv"
        directory.mkdir()
        unrelated_file = directory / "notes.txt"
        unrelated_file.write_text("keep this file", encoding="utf-8")

        result = self.run_script(self.output, "--pairs")
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("Cannot replace a directory with an export TSV", result.stderr)
        self.assertEqual(set(self.output.iterdir()), {existing_table, directory})
        self.assertEqual(existing_table.read_text(encoding="utf-8"), "existing table")
        self.assertEqual(unrelated_file.read_text(encoding="utf-8"), "keep this file")

    def test_output_path_cannot_be_a_file(self):
        self.output.write_text("keep this file", encoding="utf-8")
        result = self.run_script(self.output)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("Output path is not a directory", result.stderr)
        self.assertEqual(self.output.read_text(encoding="utf-8"), "keep this file")

    def test_unknown_group_and_unsorted_table_fail(self):
        unknown = self.run_script(self.output, "--orthogroup", "OG99")
        self.assertNotEqual(unknown.returncode, 0)
        self.assertIn("Unknown orthogroup", unknown.stderr)
        self.write(GROUPS, "Orthogroup\tA.1\nOG2\tA3\nOG1\tA1, A2\n")
        unsorted = self.run_script(self.output)
        self.assertNotEqual(unsorted.returncode, 0)
        self.assertIn("orthogroups are out of order", unsorted.stderr)
        self.assertFalse(self.output.exists())
