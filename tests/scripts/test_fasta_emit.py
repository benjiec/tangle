from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest


SCRIPT = Path(__file__).resolve().parents[2] / "scripts" / "fasta-emit.py"
HEADER = "Cluster Repr\tCluster Member"
PROTEIN_HEADER = f"{HEADER}\tProtein Accession"


class TestFastaEmit(unittest.TestCase):
    def setUp(self):
        directory = TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.fasta = Path(directory.name) / "input.faa"
        self.identifiers = Path(directory.name) / "identifiers"

    def emit(self, fasta, identifiers, *options, stdin=False):
        self.fasta.write_text(fasta, encoding="utf-8")
        if not stdin:
            self.identifiers.write_bytes(identifiers.encode("utf-8"))
        return subprocess.run(
            [sys.executable, SCRIPT, self.fasta, "-" if stdin else self.identifiers, *options],
            input=identifiers if stdin else None, capture_output=True, text=True,
        )

    def test_default_cluster_selection_uses_first_occurrence_order(self):
        result = self.emit(
            ">a description\nAA\n>b other description\nA\nA\n>member\nCC\n",
            f"{HEADER}\r\nb\tmember\r\na\ta\r\nb\tb",
        )
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(result.stdout, ">b\nAA\n>a\nAA\n")

    def test_protein_mode_uses_only_self_rows_and_deduplicates_accessions(self):
        result = self.emit(
            ">XP_1.1 annotation\nAAAA\n>other_member\nN\n>XP_2.1\nCC\n",
            f"{PROTEIN_HEADER}\tDomain Type\n"
            "b\tx\tother_member\tDD\na\ta\tXP_1.1\tDD\n"
            "b\tb\tXP_2.1\tDD\nc\tc\tXP_1.1\tDD\nb\tb\tXP_2.1\tDD\n",
            "--protein", stdin=True,
        )
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(result.stdout, ">XP_2.1\nCC\n>XP_1.1\nAAAA\n")

    def test_plain_list_preserves_full_headers_order_and_missing_id_behavior(self):
        result = self.emit(
            ">b first\nBB\n>a second\nAA\n>p unmatched\nPP\n",
            "a second\nmissing\nb first\nb first\n",
            stdin=True,
        )
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(result.stdout, ">b first\nBB\n>a second\nAA\n")

    def test_prefix_list_preserves_sorted_matches_and_overlapping_prefixes(self):
        result = self.emit(
            ">p_extra_z\nF\n>prefix_not_requested\nN\n>p_b\nB\n>p_extra_a\nA\n>p\nP\n",
            "p_extra\np\nmissing\n",
            "--prefix-with-underscore",
        )
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(result.stdout, ">p_b\nB\n>p_extra_a\nA\n>p_extra_z\nF\n")

    def test_missing_or_malformed_cluster_data_fails_before_output(self):
        for identifiers, options, error in (
            (f"{HEADER}\na\ta\nb\tb\n", (), "missing FASTA accession 'b'"),
            (f"{HEADER}\na\ta\nb\n", (), "identifiers:3: expected 2"),
            (f"{HEADER}\na\t\n", (), "identifiers:2: empty Cluster Repr or Cluster Member"),
            (f"{HEADER}\na\ta\n", ("--protein",), "requires a Protein Accession column"),
            (f"{PROTEIN_HEADER}\na\tx\tx\n", ("--protein",), "missing representative row for 'a'"),
            (f"{PROTEIN_HEADER}\na\ta\t\n", ("--protein",), "empty Protein Accession"),
            (f"{PROTEIN_HEADER}\na\ta\ta\na\ta\tx\n", ("--protein",), "conflicting Protein Accession"),
            (f"{HEADER}\tCluster Repr\n", (), "duplicate cluster TSV column names"),
            ("a\n", ("--protein",), "--protein requires a TSV"),
            (f"{HEADER}\na\ta\n", ("--prefix-with-underscore",), "requires an ID list"),
        ):
            with self.subTest(identifiers=identifiers, options=options):
                result = self.emit(">a\nAA\n", identifiers, *options)
                self.assertNotEqual(result.returncode, 0)
                self.assertEqual(result.stdout, "")
                self.assertIn(error, result.stderr)

    def test_empty_selections_emit_nothing(self):
        for identifiers, options in (("", ()), (f"{HEADER}\n", ()), (f"{PROTEIN_HEADER}\n", ("--protein",))):
            with self.subTest(identifiers=identifiers, options=options):
                result = self.emit(">a\nAA\n", identifiers, *options)
                self.assertEqual(result.returncode, 0, result.stderr)
                self.assertEqual(result.stdout, "")
