from pathlib import Path
import subprocess
import sys
import tempfile
import unittest


SCRIPT = Path(__file__).resolve().parents[2] / "scripts" / "fasta-unique-sequences.py"


class TestFastaUniqueSequencesScript(unittest.TestCase):

    def run_script(self, fasta_text, *options):
        with tempfile.TemporaryDirectory() as tmpd:
            input_fasta = Path(tmpd) / "input.faa"
            output_fasta = Path(tmpd) / "unique.faa"
            input_fasta.write_text(fasta_text, encoding="utf-8")
            result = subprocess.run(
                [sys.executable, SCRIPT, *options, input_fasta, output_fasta],
                capture_output=True, text=True,
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            return output_fasta.read_text(encoding="utf-8")

    def test_keeps_first_accession_for_each_unique_sequence_in_input_order(self):
        self.assertEqual(
            self.run_script(
                ">first description\nMSE\nQ\n"
                ">second\nAAAA\n"
                ">duplicate other description\nMSEQ\n"
                ">third\nBBBB\n"
                ">second_duplicate\nAAAA\n"
            ),
            ">first\nMSEQ\n>second\nAAAA\n>third\nBBBB\n",
        )

    def test_sequence_comparison_is_case_sensitive(self):
        self.assertEqual(
            self.run_script(">upper\nMSEQ\n>lower\nmseq\n"),
            ">upper\nMSEQ\n>lower\nmseq\n",
        )

    def test_writes_empty_fasta_for_empty_input(self):
        self.assertEqual(self.run_script(""), "")

    def test_accession_mode_keeps_first_record_per_accession(self):
        fasta = (
            ">first original description\nMSE\nQ\n"
            ">first different description\nAAAA\n"
            ">second\nMSEQ\n"
            ">third\nAAAA\n"
            ">first\nMSEQ\n"
        )
        self.assertEqual(
            self.run_script(fasta, "--by-accession-only"),
            ">first\nMSEQ\n>second\nMSEQ\n>third\nAAAA\n",
        )
        self.assertEqual(self.run_script(fasta), ">first\nMSEQ\n>first\nAAAA\n")

    def test_accession_mode_writes_empty_fasta_for_empty_input(self):
        self.assertEqual(self.run_script("", "--by-accession-only"), "")
