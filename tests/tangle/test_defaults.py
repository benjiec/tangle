import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from tangle.defaults import Defaults


ACCESSION = "GCA_000000001.1"
SCRIPT = Path(__file__).resolve().parents[2] / "scripts" / "defaults.py"


class TestNcbiAssemblyPaths(unittest.TestCase):
    def setUp(self):
        directory = TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        world = patch.dict(os.environ, {"TANGLE_WORLD": directory.name})
        world.start()
        self.addCleanup(world.stop)
        self.assembly = Path(directory.name) / "ncbi" / "ncbi_dataset" / "data" / ACCESSION
        self.assembly.mkdir(parents=True)

    def test_rna_path_prefers_plain_fasta_and_accepts_gzip(self):
        plain = self.assembly / "rna.fna"
        compressed = self.assembly / "rna.fna.gz"
        self.assertEqual(Defaults.ncbi_genome_rna_path(ACCESSION), plain)
        self.assertIsNone(Defaults.ncbi_genome_rna(ACCESSION))

        compressed.touch()
        self.assertEqual(Path(Defaults.ncbi_genome_rna_path(ACCESSION)), compressed)
        self.assertEqual(Path(Defaults.ncbi_genome_rna(ACCESSION)), compressed)

        plain.touch()
        self.assertEqual(Defaults.ncbi_genome_rna_path(ACCESSION), plain)
        self.assertEqual(Defaults.ncbi_genome_rna(ACCESSION), plain)

    def test_feature_table_path_uses_the_cached_gzip_filename(self):
        table = self.assembly / "feature_table.txt.gz"
        self.assertEqual(Defaults.ncbi_genome_feature_table_path(ACCESSION), table)
        self.assertIsNone(Defaults.ncbi_genome_feature_table(ACCESSION))

        table.touch()
        self.assertEqual(Defaults.ncbi_genome_feature_table(ACCESSION), table)

    def test_defaults_cli_exposes_paths_and_existence_checks(self):
        result = subprocess.run(
            [sys.executable, SCRIPT, "-m", "ncbi_genome_rna_path", "-m", "ncbi_genome_feature_table_path", ACCESSION],
            check=True, capture_output=True, text=True,
        )
        self.assertEqual(result.stdout.splitlines(), [
            str(self.assembly / "rna.fna"), str(self.assembly / "feature_table.txt.gz"),
        ])

        command = [sys.executable, SCRIPT, "-m", "ncbi_genome_rna", "-m", "ncbi_genome_feature_table", ACCESSION]
        result = subprocess.run(command, check=True, capture_output=True, text=True)
        self.assertEqual(result.stdout, "")

        rna = self.assembly / "rna.fna.gz"
        table = self.assembly / "feature_table.txt.gz"
        rna.touch()
        table.touch()
        result = subprocess.run(command, check=True, capture_output=True, text=True)
        self.assertEqual(result.stdout.splitlines(), [str(rna), str(table)])
