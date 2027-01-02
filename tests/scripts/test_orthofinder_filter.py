import gzip
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest


SCRIPTS = Path(__file__).resolve().parents[2] / "scripts"
MEMBERS_HEADER = "Protein Accession\tOrthogroup\tGene Tree Node\n"
PAIRS_HEADER = "Pair ID\tOrthogroup\tProtein Accession\tGenome Accession\n"
TREES_HEADER = "Orthogroup\tGene Tree Node\tParent Gene Tree Node\tIs Duplication\n"
PARENTS_HEADER = "Protein Accession\tGenome Accession\tOrthogroup\tProtein Parent Node\n"
SELECTED_TREES = "OG0000001\tn1\tn0\t1\nOG0000001\tn0\t\t0\n"
SELECTED_PARENTS = "FIRST.1\tG1\tOG0000001\tn1\nSHARED.1\tG2\tOG0000001\tn0\n"
MEMBERS = (
    "SHARED.1\tOG0000010\tn0\n"
    "FIRST.10\tOG0000010\tn0\n"
    "FIRST.1\tOG0000001\tn0\n"
    "FIRST.1\tOG0000001\tn1\n"
    "SHARED.1\tOG0000001\tn0\n"
)
PAIRS = (
    "OG0000010:1\tOG0000010\tSHARED.1\tG1\n"
    "OG0000010:1\tOG0000010\tFIRST.10\tG2\n"
    "OG0000001:1\tOG0000001\tFIRST.1\tG1\n"
    "OG0000001:1\tOG0000001\tSHARED.1\tG2\n"
)


class TestOrthofinderFilter(unittest.TestCase):
    def setUp(self):
        temporary = TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name)
        self.results = self.root / "results"
        self.results.mkdir()
        self.members = self.results / "gene_tree_members.tsv"
        self.pairs = self.results / "protein_pairs.tsv"
        self.trees = self.results / "gene_trees.tsv"
        self.parents = self.results / "protein_parent_nodes.tsv"
        self.members.write_text(MEMBERS_HEADER + MEMBERS, encoding="utf-8")
        self.pairs.write_text(PAIRS_HEADER + PAIRS, encoding="utf-8")
        self.trees.write_text(TREES_HEADER + "OG0000010\tn0\t\t0\n" + SELECTED_TREES, encoding="utf-8")
        self.parents.write_text(PARENTS_HEADER + "SHARED.1\tG1\tOG0000010\tn0\n"
                                "FIRST.10\tG2\tOG0000010\tn0\n" + SELECTED_PARENTS, encoding="utf-8")
        self.output = self.root / "filtered"

    def run_script(self, script, *args, stdin=None):
        return subprocess.run([sys.executable, SCRIPTS / f"orthofinder-{script}.py", *args],
                              input=stdin, capture_output=True, text=True)

    def test_finds_all_exact_matches_and_reports_missing_on_stderr(self):
        accessions = self.root / "accessions.txt.gz"
        accessions.write_bytes(gzip.compress(b" SHARED.1 \nSHARED.1\nFIRST\nmissing\n\n"))
        result = self.run_script("find-groups", self.members, accessions)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(result.stdout, "OG0000001\nOG0000010\n")
        self.assertEqual(result.stderr, "Protein accession FIRST not assigned to an OG\n"
                                        "Protein accession missing not assigned to an OG\n")

    def test_pipeline_retains_entire_group_and_both_pair_rows(self):
        results = subprocess.run(
            ["bash", "-o", "pipefail", "-c", '"$1" "$2" "$3" - | "$1" "$4" "$5" - "$6" --with-protein-pairs',
             "orthofinder-pipeline", sys.executable, SCRIPTS / "orthofinder-find-groups.py",
             self.members, SCRIPTS / "orthofinder-emit.py", self.results, self.output],
            input="FIRST.1\nmissing\n", capture_output=True, text=True,
        )
        self.assertEqual(results.returncode, 0, results.stderr)
        self.assertEqual(results.stdout, "")
        self.assertEqual(results.stderr, "Protein accession missing not assigned to an OG\n")
        self.assertEqual((self.output / self.members.name).read_text(encoding="utf-8"),
                         MEMBERS_HEADER + "FIRST.1\tOG0000001\tn0\nFIRST.1\tOG0000001\tn1\nSHARED.1\tOG0000001\tn0\n")
        self.assertEqual((self.output / self.pairs.name).read_text(encoding="utf-8"),
                         PAIRS_HEADER + "OG0000001:1\tOG0000001\tFIRST.1\tG1\nOG0000001:1\tOG0000001\tSHARED.1\tG2\n")
        self.assertEqual((self.output / self.trees.name).read_text(encoding="utf-8"),
                         TREES_HEADER + SELECTED_TREES)
        self.assertEqual((self.output / self.parents.name).read_text(encoding="utf-8"),
                         PARENTS_HEADER + SELECTED_PARENTS)

    def test_default_emits_three_filtered_tables_without_pair_input(self):
        self.pairs.unlink()
        result = self.run_script("emit", self.results, "-", self.output, stdin="OG0000001\n")
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual({path.name for path in self.output.iterdir()},
                         {self.members.name, self.trees.name, self.parents.name})
        self.assertEqual((self.output / self.trees.name).read_text(encoding="utf-8"),
                         TREES_HEADER + SELECTED_TREES)
        self.assertEqual((self.output / self.parents.name).read_text(encoding="utf-8"),
                         PARENTS_HEADER + SELECTED_PARENTS)

    def test_legacy_export_without_tree_tables_emits_members(self):
        self.pairs.unlink()
        self.trees.unlink()
        self.parents.unlink()
        result = self.run_script("emit", self.results, "-", self.output, stdin="OG0000001\n")
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual({path.name for path in self.output.iterdir()}, {self.members.name})
        self.assertEqual((self.output / self.members.name).read_text(encoding="utf-8"),
                         MEMBERS_HEADER + "FIRST.1\tOG0000001\tn0\nFIRST.1\tOG0000001\tn1\nSHARED.1\tOG0000001\tn0\n")

    def test_empty_selection_emits_headers(self):
        groups = self.root / "groups.txt"
        groups.write_text("\n", encoding="utf-8")
        result = self.run_script("emit", self.results, groups, self.output, "--with-protein-pairs")
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual((self.output / self.members.name).read_text(encoding="utf-8"), MEMBERS_HEADER)
        self.assertEqual((self.output / self.pairs.name).read_text(encoding="utf-8"), PAIRS_HEADER)
        self.assertEqual((self.output / self.trees.name).read_text(encoding="utf-8"), TREES_HEADER)
        self.assertEqual((self.output / self.parents.name).read_text(encoding="utf-8"), PARENTS_HEADER)

    def test_missing_one_tree_table_does_not_publish_partial_output(self):
        for table in (self.trees, self.parents):
            with self.subTest(table=table.name):
                content = table.read_bytes()
                table.unlink()
                result = self.run_script("emit", self.results, "-", self.output, stdin="OG0000001\n")
                self.assertNotEqual(result.returncode, 0)
                self.assertIn(table.name, result.stderr)
                self.assertFalse(self.output.exists())
                table.write_bytes(content)

    def test_invalid_header_does_not_publish_partial_output(self):
        self.pairs.write_text("Wrong Header\n", encoding="utf-8")
        result = self.run_script("emit", self.results, "-", self.output, "--with-protein-pairs",
                                 stdin="OG0000001\n")
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("'Orthogroup' column", result.stderr)
        self.assertFalse(self.output.exists())

    def test_emit_reuses_output_and_replaces_only_requested_tables(self):
        self.output.mkdir()
        notes = self.output / "notes.txt"
        notes.write_text("keep this file", encoding="utf-8")
        first = self.run_script("emit", self.results, "-", self.output, "--with-protein-pairs",
                                stdin="OG0000001\n")
        self.assertEqual(first.returncode, 0, first.stderr)
        pair_output = self.output / self.pairs.name
        original_pairs = pair_output.read_bytes()

        second = self.run_script("emit", self.results, "-", self.output, stdin="OG0000010\n")
        self.assertEqual(second.returncode, 0, second.stderr)
        self.assertEqual({path.name for path in self.output.iterdir()},
                         {notes.name, self.members.name, self.trees.name, self.parents.name, self.pairs.name})
        self.assertEqual(notes.read_text(encoding="utf-8"), "keep this file")
        self.assertEqual(pair_output.read_bytes(), original_pairs)
        self.assertEqual((self.output / self.members.name).read_text(encoding="utf-8"),
                         MEMBERS_HEADER + "SHARED.1\tOG0000010\tn0\nFIRST.10\tOG0000010\tn0\n")
        self.assertEqual((self.output / self.trees.name).read_text(encoding="utf-8"),
                         TREES_HEADER + "OG0000010\tn0\t\t0\n")
        self.assertEqual((self.output / self.parents.name).read_text(encoding="utf-8"),
                         PARENTS_HEADER + "SHARED.1\tG1\tOG0000010\tn0\nFIRST.10\tG2\tOG0000010\tn0\n")

        third = self.run_script("emit", self.results, "-", self.output, "--with-protein-pairs",
                                stdin="OG0000010\n")
        self.assertEqual(third.returncode, 0, third.stderr)
        self.assertEqual(pair_output.read_text(encoding="utf-8"), PAIRS_HEADER
                         + "OG0000010:1\tOG0000010\tSHARED.1\tG1\nOG0000010:1\tOG0000010\tFIRST.10\tG2\n")

    def test_failed_rerun_preserves_existing_output(self):
        first = self.run_script("emit", self.results, "-", self.output, "--with-protein-pairs",
                                stdin="OG0000001\n")
        self.assertEqual(first.returncode, 0, first.stderr)
        original = {path.name: path.read_bytes() for path in self.output.iterdir()}
        self.pairs.write_text("Wrong Header\n", encoding="utf-8")

        second = self.run_script("emit", self.results, "-", self.output, "--with-protein-pairs",
                                 stdin="OG0000010\n")
        self.assertNotEqual(second.returncode, 0)
        self.assertIn("'Orthogroup' column", second.stderr)
        self.assertEqual({path.name: path.read_bytes() for path in self.output.iterdir()}, original)

    def test_directory_at_table_path_prevents_any_replacements(self):
        self.output.mkdir()
        existing = self.output / self.members.name
        existing.write_text("existing table", encoding="utf-8")
        collision = self.output / self.parents.name
        collision.mkdir()
        notes = collision / "notes.txt"
        notes.write_text("keep this file", encoding="utf-8")

        result = self.run_script("emit", self.results, "-", self.output, stdin="OG0000001\n")
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("Cannot replace a directory with a filtered TSV", result.stderr)
        self.assertEqual(set(self.output.iterdir()), {existing, collision})
        self.assertEqual(existing.read_text(encoding="utf-8"), "existing table")
        self.assertEqual(notes.read_text(encoding="utf-8"), "keep this file")

    def test_output_path_cannot_be_a_file(self):
        self.output.write_text("keep this file", encoding="utf-8")
        result = self.run_script("emit", self.results, "-", self.output, stdin="OG0000001\n")
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("Output path is not a directory", result.stderr)
        self.assertEqual(self.output.read_text(encoding="utf-8"), "keep this file")
