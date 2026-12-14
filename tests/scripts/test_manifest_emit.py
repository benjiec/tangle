import csv
import gzip
from io import StringIO
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest

from tangle.manifest import ManifestTable


SCRIPT = Path(__file__).resolve().parents[2] / "scripts" / "manifest-emit.py"


class TestManifestEmit(unittest.TestCase):
    def setUp(self):
        directory = TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        root = Path(directory.name)
        self.env = dict(os.environ, TANGLE_WORLD=str(root), TANGLE_AREA="test-area")
        self.manifest = root / "areas" / "test-area" / "genomics" / "sequences.tsv"
        self.manifest.parent.mkdir(parents=True)
        self.fasta = root / "input.faa"
        self.rows = [
            self.row("001", "db1", sequence_length="007"),
            self.row("other", "db1"),
            self.row("001", "db2", sequence_source="source\twith tab"),
            self.row("pipe|id", "db1"),
            self.row("db1|case", "db3"),
            self.row("case", "db1"),
            self.row("1", "db1"),
        ]

    @staticmethod
    def row(accession, database, **fields):
        return dict(
            dict.fromkeys(ManifestTable.fieldnames(), ""),
            sequence_accession=accession,
            sequence_database=database,
            sequence_type="protein",
            **fields,
        )

    def run_script(self, *args, stdin=None):
        fasta = self.fasta if stdin is None else "-"
        return subprocess.run(
            [sys.executable, SCRIPT, fasta, *args],
            env=self.env, input=stdin, capture_output=True, text=True,
        )

    def assert_subset(self, expected_rows, *, stdin=None):
        result = self.run_script(stdin=stdin)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(result.stderr, "")
        reader = csv.DictReader(StringIO(result.stdout), delimiter="\t")
        self.assertEqual(reader.fieldnames, ManifestTable.fieldnames())
        self.assertEqual(list(reader), expected_rows)

    def test_bare_ids_keep_all_rows_in_manifest_order(self):
        ManifestTable.write_tsv(str(self.manifest), self.rows)
        self.fasta.write_text(">pipe|id\nAC\n>missing\nAC\n>001 description\nA\nC\n>001\nAC\n")
        self.assert_subset([self.rows[i] for i in (0, 2, 3)])

    def test_pooled_ids_match_database_and_preserve_pipes_in_accessions(self):
        ManifestTable.write_tsv(str(self.manifest), self.rows)
        self.fasta.write_text(">db1|pipe|id\nAC\n>db2|001 description\nAC\n>db3|001\nAC\n")
        self.assert_subset([self.rows[i] for i in (2, 3)])

    def test_literal_accession_precedes_pooled_id_even_when_it_appears_later(self):
        ManifestTable.write_tsv(str(self.manifest), [self.rows[5], self.rows[4]])
        self.fasta.write_text(">db1|case\nAC\n")
        self.assert_subset([self.rows[4]])

    def test_empty_input_and_unknown_ids_write_header_only(self):
        ManifestTable.write_tsv(str(self.manifest), self.rows)
        for fasta in ("", ">unknown\nAC\n"):
            with self.subTest(fasta=fasta):
                self.fasta.write_text(fasta)
                self.assert_subset([])

    def test_header_only_source_manifest(self):
        ManifestTable.write_tsv(str(self.manifest), [])
        self.fasta.write_text(">001\nAC\n")
        self.assert_subset([])

    def test_gzip_inputs_write_plain_tsv_to_stdout(self):
        ManifestTable.write_tsv(f"{self.manifest}.gz", self.rows)
        self.fasta = self.fasta.with_suffix(".faa.gz")
        with gzip.open(self.fasta, "wt") as fasta:
            fasta.write(">db2|001\nAC\n")
        self.assert_subset([self.rows[2]])

    def test_fasta_from_stdin(self):
        ManifestTable.write_tsv(str(self.manifest), self.rows)
        self.assert_subset([self.rows[0]], stdin=">db1|001\nAC\n")

    def test_rejects_removed_output_option(self):
        result = self.run_script("--output", "subset.tsv")
        self.assertEqual(result.returncode, 2)
        self.assertEqual(result.stdout, "")
        self.assertIn("unrecognized arguments: --output", result.stderr)
