import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest


SCRIPT = Path(__file__).resolve().parents[2] / "scripts" / "create-profile-tsv.py"
HEADER = "Profile Name\tProtein Accession\n"


class TestCreateProfileTsv(unittest.TestCase):
    def setUp(self):
        directory = TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.fasta = Path(directory.name) / "input.faa"
        self.output = Path(directory.name) / "output.tsv"

    def create(self, *options, output=None):
        return subprocess.run(
            [sys.executable, SCRIPT, *options, self.fasta, output or self.output],
            capture_output=True, text=True,
        )

    def test_uses_unique_accessions_in_first_seen_order(self):
        self.fasta.write_text(
            ">XP_002.1 description\nA\nA\n>db|XP_001.2\tannotation\nAA\n>XP_002.1 duplicate\nBB\n",
            encoding="utf-8",
        )
        result = self.create("--profile", "XYZ")
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(result.stdout, "")
        self.assertEqual(self.output.read_text(), f"{HEADER}XYZ\tXP_002.1\nXYZ\tdb|XP_001.2\n")

    def test_empty_input_writes_header_only(self):
        self.fasta.write_text("")
        result = self.create("--profile", "XYZ")
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(self.output.read_text(), HEADER)

    def test_profile_is_required_and_must_fit_one_tsv_field(self):
        self.fasta.write_text(">p\nAA\n")
        for options in ((), ("--profile", ""), ("--profile", "  "), ("--profile", "X\tY"),
                        ("--profile", "X\nY"), ("--profile", "X\rY")):
            with self.subTest(options=options):
                result = self.create(*options)
                self.assertEqual(result.returncode, 2)
                self.assertIn("--profile", result.stderr)
                self.assertFalse(self.output.exists())

    def test_rejects_output_paths_that_alias_input(self):
        original = ">p\nAA\n"
        self.fasta.write_text(original)
        alias = self.fasta.with_suffix(".link")
        os.link(self.fasta, alias)
        for output in (self.fasta, alias):
            with self.subTest(output=output):
                result = self.create("--profile", "XYZ", output=output)
                self.assertEqual(result.returncode, 1)
                self.assertIn("output refers to input", result.stderr)
                self.assertEqual(self.fasta.read_text(), original)

    def test_missing_accession_preserves_existing_output(self):
        self.fasta.write_text(">p\nAA\n>\nBB\n")
        self.output.write_text("previous output")
        result = self.create("--profile", "XYZ")
        self.assertEqual(result.returncode, 1)
        self.assertIn("FASTA record 2 has no accession", result.stderr)
        self.assertEqual(self.output.read_text(), "previous output")
        self.assertEqual(set(self.output.parent.iterdir()), {self.fasta, self.output})
