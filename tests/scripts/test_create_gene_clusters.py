import gzip
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest


SCRIPT = Path(__file__).resolve().parents[2] / "scripts" / "create-gene-clusters.py"
REFSEQ = "GCF_000000001.1"
GENBANK = "GCA_000000002.1"
CLUSTER_HEADER = "Cluster Repr\tCluster Member\tGenome Accession\n"


def cluster_rows(accession, rows):
    return "".join(f"{row}\t{accession}\n" for row in rows.splitlines())


class TestCreateGeneClusters(unittest.TestCase):
    def setUp(self):
        directory = TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.world = Path(directory.name)
        self.cache = self.world / "ncbi" / "ncbi_dataset" / "data"
        self.output = self.world / "output"

    def write_assembly(self, accession, rows, fasta, gff=None):
        root = self.cache / accession
        root.mkdir(parents=True, exist_ok=True)
        with gzip.open(root / "feature_table.txt.gz", "wt") as table:
            table.write("# feature\tproduct_accession\tGeneID\tlocus_tag\n")
            for row in rows:
                table.write("\t".join(row) + "\n")
        with gzip.open(root / "protein.faa.gz", "wt") as stream:
            stream.write(fasta)
        if gff is not None:
            (root / "genomic.gff").write_text(gff)

    def run_script(self, *args, stdin=None):
        return subprocess.run(
            [sys.executable, SCRIPT, "--output-dir", self.output, *args],
            env=dict(os.environ, TANGLE_WORLD=str(self.world)),
            input=stdin, capture_output=True, text=True, check=False,
        )

    def fasta(self, accession):
        return (self.output / f"{accession}.faa").read_text()

    def cluster_table(self):
        return (self.output / "gene_clusters.tsv").read_text()

    def test_select_precedence_and_multiple_assemblies_from_stdin_and_arguments(self):
        self.write_assembly(REFSEQ, [
            ("CDS", "NP_1.1", "1", ""), ("CDS", "NP_2.1", "1", ""),
            ("CDS", "NP_3.1", "1", ""), ("CDS", "NP_4.1", "2", ""),
            ("CDS", "NP_5.1", "2", ""),
        ], ">NP_1.1 desc\nMAAAAA\n>NP_2.1\nMAA\n>NP_3.1\nM\n>NP_4.1\nMA\n>NP_5.1\nMAA\n", (
            "##gff-version 3\n"
            "chr\tRefSeq\tCDS\t1\t9\t.\t+\t0\tprotein_id=NP_2.1;tag=RefSeq Select\n"
            "chr\tRefSeq\tCDS\t1\t3\t.\t+\t0\tprotein_id=NP_3.1;tag=MANE%20Select\n"
            "chr\tRefSeq\tCDS\t20\t25\t.\t+\t0\tprotein_id=NP_4.1;tag=other;tag=RefSeq Select\n"
            "##FASTA\n>chr\nATG\n"
        ))
        self.write_assembly(GENBANK, [
            ("CDS", "ABC2.1", "", "TAG_1"), ("CDS", "NP_3.1", "", "TAG_2"),
            ("CDS", "ABC1.1", "", "TAG_1"),
        ], ">ABC2.1\nMA*\n>NP_3.1\nM\n>ABC1.1\nMR\n")

        result = self.run_script(REFSEQ, "--accessions-file", "-", stdin=f"\n{REFSEQ}\n{GENBANK}\n")
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(result.stderr.count(REFSEQ), 1)
        self.assertEqual(self.fasta(REFSEQ), ">NP_3.1\nM\n>NP_4.1\nMA\n")
        self.assertEqual(self.fasta(GENBANK), ">ABC1.1\nMR\n>NP_3.1\nM\n")
        expected = CLUSTER_HEADER + cluster_rows(
            REFSEQ, "NP_3.1\tNP_1.1\nNP_3.1\tNP_2.1\nNP_3.1\tNP_3.1\nNP_4.1\tNP_4.1\nNP_4.1\tNP_5.1\n",
        ) + cluster_rows(GENBANK, "ABC1.1\tABC1.1\nABC1.1\tABC2.1\nNP_3.1\tNP_3.1\n")
        self.assertEqual(self.cluster_table(), expected)
        self.assertEqual({path.name for path in self.output.iterdir()}, {
            f"{REFSEQ}.faa", f"{GENBANK}.faa", "gene_clusters.tsv",
        })

    def test_gene_mapping_shared_products_ambiguity_and_row_order(self):
        rows = [
            ("gene", "", "1", "A"), ("gene", "", "1", "ALT"),
            ("gene", "", "2", "B"), ("gene", "", "3", "B"),
            ("CDS", "WP_1.1", "", "A"), ("CDS", "WP_1.1", "2", "B"),
            ("CDS", "WP_2.1", "1", "ALT"), ("CDS", "WP_2.1", "1", "ALT"),
            ("CDS", "WP_3.1", "", "B"), ("CDS", "WP_4.1", "", ""),
            ("CDS", "WP_5.1", "2", "B"),
        ]
        fasta = ">WP_1.1\nM\n>WP_2.1\nMA\n>WP_3.1\nM\n>WP_4.1\nM\n>WP_5.1\nMAA\n>WP_1.1\nM\n"
        gff = "chr\tRefSeq\tCDS\t1\t3\t.\t+\t0\tprotein_id=WP_1.1;Dbxref=GeneID:1;tag=RefSeq Select\n"
        self.write_assembly(REFSEQ, rows, fasta, gff)
        result = self.run_script(REFSEQ)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn("unassigned or ambiguous rows: WP_3.1, WP_4.1", result.stderr)
        expected = (
            ">WP_1.1|GeneID:1\nM\n>WP_5.1\nMAA\n>WP_3.1\nM\n>WP_4.1\nM\n",
            CLUSTER_HEADER + cluster_rows(
                REFSEQ, "WP_1.1|GeneID:1\tWP_1.1|GeneID:1\nWP_1.1|GeneID:1\tWP_2.1\n"
                "WP_5.1\tWP_1.1|GeneID:2\nWP_5.1\tWP_5.1\nWP_3.1\tWP_3.1\nWP_4.1\tWP_4.1\n",
            ),
        )
        self.assertEqual((self.fasta(REFSEQ), self.cluster_table()), expected)
        self.write_assembly(REFSEQ, reversed(rows), fasta, gff)
        result = self.run_script(REFSEQ)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual((self.fasta(REFSEQ), self.cluster_table()), expected)

    def test_skips_missing_sequences_and_keeps_unmatched_fasta_accessions(self):
        self.write_assembly(REFSEQ, [
            ("CDS", "NP_1.1", "1", ""), ("CDS", "NP_2.1", "1", ""),
            ("CDS", "NP_3.1", "2", ""),
        ], ">NP_1.2\nMR\n>NP_2.1\nMA\n>NP_4.1\nM\n", (
            "chr\tRefSeq\tCDS\t1\t6\t.\t+\t0\tprotein_id=NP_1.1;tag=MANE Select\n"
        ))
        self.write_assembly(GENBANK, [("CDS", "ABC1.1", "", "TAG_1")], ">ABC1.1\nM\n")

        result = self.run_script(REFSEQ, GENBANK)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn("cluster members missing from protein.faa and skipped: NP_1.1, NP_3.1", result.stderr)
        self.assertIn("kept as singletons: NP_1.2, NP_4.1", result.stderr)
        self.assertEqual(self.fasta(REFSEQ), ">NP_2.1\nMA\n>NP_1.2\nMR\n>NP_4.1\nM\n")
        self.assertEqual(self.fasta(GENBANK), ">ABC1.1\nM\n")
        self.assertEqual(self.cluster_table(), CLUSTER_HEADER + cluster_rows(
            REFSEQ, "NP_2.1\tNP_2.1\nNP_1.2\tNP_1.2\nNP_4.1\tNP_4.1\n",
        ) + cluster_rows(GENBANK, "ABC1.1\tABC1.1\n"))

    def test_invalid_accession_and_missing_inputs(self):
        result = self.run_script("../whatever")
        self.assertEqual(result.returncode, 2)
        self.assertIn("versioned GCF_ or GCA_", result.stderr)
        result = self.run_script(REFSEQ)
        self.assertEqual(result.returncode, 1)
        self.assertIn("requires both feature_table.txt.gz and protein.faa", result.stderr)
        self.assertEqual(list(self.output.iterdir()), [])

    def test_batch_failure_preserves_existing_outputs(self):
        rows = [("CDS", "NP_1.1", "1", "")]
        self.write_assembly(REFSEQ, rows, ">NP_1.1\nM\n")
        result = self.run_script(REFSEQ)
        self.assertEqual(result.returncode, 0, result.stderr)
        previous = self.fasta(REFSEQ), self.cluster_table()

        self.write_assembly(REFSEQ, rows, ">NP_1.1\nMA\n>NP_2.1\nM\n")
        result = self.run_script(REFSEQ, GENBANK)
        self.assertEqual(result.returncode, 1, result.stderr)
        self.assertIn(f"{GENBANK}: requires both", result.stderr)
        self.assertEqual((self.fasta(REFSEQ), self.cluster_table()), previous)
        self.assertEqual({path.name for path in self.output.iterdir()}, {f"{REFSEQ}.faa", "gene_clusters.tsv"})
