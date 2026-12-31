import gzip
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest


SCRIPTS = Path(__file__).resolve().parents[2] / "scripts"
MEMBERS_HEADER = "Protein Accession\tOrthogroup\tGene Tree Node\n"
PAIRS_HEADER = "Pair ID\tOrthogroup\tProtein Accession\tGenome Accession\n"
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
        self.members.write_text(MEMBERS_HEADER + MEMBERS, encoding="utf-8")
        self.pairs.write_text(PAIRS_HEADER + PAIRS, encoding="utf-8")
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
        self.assertEqual(result.stderr, "Protein accession not found: FIRST\nProtein accession not found: missing\n")

    def test_pipeline_retains_entire_group_and_both_pair_rows(self):
        results = subprocess.run(
            ["bash", "-o", "pipefail", "-c", '"$1" "$2" "$3" - | "$1" "$4" "$5" - "$6" --with-protein-pairs',
             "orthofinder-pipeline", sys.executable, SCRIPTS / "orthofinder-find-groups.py",
             self.members, SCRIPTS / "orthofinder-emit.py", self.results, self.output],
            input="FIRST.1\nmissing\n", capture_output=True, text=True,
        )
        self.assertEqual(results.returncode, 0, results.stderr)
        self.assertEqual(results.stdout, "")
        self.assertEqual(results.stderr, "Protein accession not found: missing\n")
        self.assertEqual((self.output / self.members.name).read_text(encoding="utf-8"),
                         MEMBERS_HEADER + "FIRST.1\tOG0000001\tn0\nFIRST.1\tOG0000001\tn1\nSHARED.1\tOG0000001\tn0\n")
        self.assertEqual((self.output / self.pairs.name).read_text(encoding="utf-8"),
                         PAIRS_HEADER + "OG0000001:1\tOG0000001\tFIRST.1\tG1\nOG0000001:1\tOG0000001\tSHARED.1\tG2\n")

    def test_default_emits_members_only_without_pair_input(self):
        self.pairs.unlink()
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

    def test_invalid_header_does_not_publish_partial_output(self):
        self.pairs.write_text("Wrong Header\n", encoding="utf-8")
        result = self.run_script("emit", self.results, "-", self.output, "--with-protein-pairs",
                                 stdin="OG0000001\n")
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("'Orthogroup' column", result.stderr)
        self.assertFalse(self.output.exists())

    def test_emit_refuses_to_replace_existing_output(self):
        self.output.mkdir()
        result = self.run_script("emit", self.results, "-", self.output, stdin="OG0000001\n")
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("already exists", result.stderr)
        self.assertEqual(list(self.output.iterdir()), [])
