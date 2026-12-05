import csv
from io import StringIO
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest

from tangle.detected import DetectedTable


SCRIPT = Path(__file__).resolve().parents[2] / "scripts" / "detected-emit.py"


class TestDetectedEmit(unittest.TestCase):
    def setUp(self):
        directory = TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.tsv = Path(directory.name) / "protein's pfam.tsv"
        self.fields = DetectedTable.fieldnames()
        base = dict.fromkeys(self.fields, "")
        base.update(
            detection_type="sequence", detection_method="hmm", batch="b1", query_database="genome",
            query_type="protein", target_database="Pfam", query_start="1", query_end="20",
            evalue="1.00e-08", custom_metric_name="score\tname",
        )
        self.hits = [
            dict(base, query_accession="001", target_accession="PF00001"),
            dict(base, query_accession="001", target_accession="PF00002"),
        ]
        self.quoted_hit = dict(base, query_accession="O'Brien", target_accession="PF00003")
        self.write_tsv([
            *self.hits, self.quoted_hit,
            dict(base, query_accession="1", target_accession="PF00004"),
            dict(base, query_accession="0010", target_accession="PF00005"),
            dict(base, query_accession="o'brien", target_accession="PF00006"),
        ])

    def write_tsv(self, rows):
        with self.tsv.open("w", encoding="utf-8", newline="") as destination:
            writer = csv.DictWriter(destination, fieldnames=self.fields[::-1], delimiter="\t")
            writer.writeheader()
            writer.writerows(rows)

    def emit(self, accession, **kwargs):
        result = subprocess.run(
            [sys.executable, SCRIPT, accession, self.tsv], capture_output=True, text=True, **kwargs,
        )
        self.assertEqual(result.returncode, 0, result.stderr)
        reader = csv.DictReader(StringIO(result.stdout), delimiter="\t")
        self.assertEqual(reader.fieldnames, self.fields)
        return list(reader)

    def test_single_accession_keeps_every_exact_hit(self):
        self.assertCountEqual(self.emit("001"), self.hits)
        self.assertEqual(self.emit("O'Brien"), [self.quoted_hit])

    def test_stdin_list_ignores_duplicates_and_blank_lines(self):
        rows = self.emit("-", input=" 001 \n\nO'Brien\n001\nmissing\n")
        self.assertCountEqual(rows, [*self.hits, self.quoted_hit])

    def test_redirected_list(self):
        with TemporaryDirectory() as directory:
            accessions = Path(directory) / "accessions.txt"
            accessions.write_text("001\n", encoding="utf-8")
            with accessions.open(encoding="utf-8") as source:
                self.assertCountEqual(self.emit("-", stdin=source), self.hits)

    def test_header_only_output(self):
        self.assertEqual(self.emit("missing"), [])
        self.assertEqual(self.emit("-", input="\n \n"), [])
        self.write_tsv([])
        self.assertEqual(self.emit("001"), [])


if __name__ == "__main__":
    unittest.main()
