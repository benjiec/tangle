import csv
import gzip
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest


SCRIPT = Path(__file__).resolve().parents[2] / "scripts" / "transcript-count-tally-locus-evidence.py"
GENOME = "GCF_002042975.1"
COUNTS_HEADER = ("experiment_id", "genome_accession", "cohort", "timepoint", "sample",
                 "sequence_id", "sequence_type", "count")
OUTPUT_HEADER = ("experiment_id", "genome_accession", "rna_accession", "protein_accession",
                 "total_count_across_conditions_and_samples")


def alignment(query, rna, mapq, *tags, flag=0):
    return (query, flag, rna, 1, mapq, "4M", "*", 0, 0, "ACTG", "*", *tags)


def count(query, value, cohort="control", timepoint="0", sample="A",
          experiment="exp1", genome="x_orbicella_faveolata", sequence_type="transcript"):
    return (experiment, genome, cohort, timepoint, sample, query, sequence_type, value)


class TestTranscriptCountTally(unittest.TestCase):
    def setUp(self):
        directory = TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.root = Path(directory.name)
        self.sam = self.root / "input.sam"
        self.counts = self.root / "counts.tsv"
        self.features = self.root / "feature_table.txt.gz"
        self.write_rows(self.features, [
            ("# feature", "class", "product_accession", "related_accession"),
            ("mRNA", "", "XM_1.1", "XP_1.1"),
            ("CDS", "with_protein", "XP_1.1", "XM_1.1"),
            ("mRNA", "", "XM_2.1", "XP_2.1"),
            ("CDS", "with_protein", "XP_2.1", "XM_2.1"),
            ("CDS", "with_protein", "XP_3.1", "XM_2.1"),
            ("ncRNA", "lncRNA", "XR_1.1", ""),
            ("misc_RNA", "", "XR_2.1", ""),
        ])

    def write_rows(self, path, rows):
        opener = gzip.open if path.suffix == ".gz" else open
        with opener(path, "wt", newline="") as destination:
            csv.writer(destination, delimiter="\t").writerows(rows)

    def run_tally(self, args=(), feature_args=None):
        if feature_args is None:
            feature_args = ("--feature-table", self.features)
        return subprocess.run(
            [
                sys.executable, SCRIPT, "--sam", self.sam, "--counts", self.counts,
                "--genome-accession", GENOME, *feature_args, *args,
            ],
            env=dict(os.environ, TANGLE_WORLD=str(self.root)),
            capture_output=True, text=True, check=False,
        )

    def output_rows(self, result):
        self.assertEqual(result.returncode, 0, result.stderr)
        header, *rows = result.stdout.splitlines()
        self.assertEqual(header, "\t".join(OUTPUT_HEADER))
        return [tuple(row.split("\t")) for row in rows]

    def test_aggregates_samples_and_keeps_score_ties_at_both_cutoffs(self):
        self.write_rows(self.sam, [
            ("@HD", "VN:1.6"),
            alignment("q9", "XM_1.1", 9, "AS:i:-1", "XS:i:-2"),
            alignment("q10", "XM_1.1", 10),
            alignment("q19", "XM_1.1", 19),
            alignment("q20", "XM_1.1", 20),
            alignment("tie", "XM_1.1", 1, "AS:i:0", "XS:i:0"),
            alignment("tie", "XM_2.1", 0, "AS:i:0", flag=256),
            alignment("secondary_tie", "XM_2.1", 0, "AS:i:-1", flag=256),
            alignment("secondary_tie", "XM_1.1", 1, "AS:i:-1"),
            alignment("supplementary", "XM_1.1", 42, flag=2048),
            alignment("unmapped", "*", 0, flag=4),
            alignment("unavailable_mapq", "XM_1.1", 255),
            alignment("missing_count", "XM_1.1", 42),
        ])
        self.write_rows(self.counts, [
            COUNTS_HEADER,
            count("q9", 100), count("q10", 10), count("q19", 19), count("q20", 20),
            count("q10", "0.2", cohort="treatment"),
            count("q10", "0.1", timepoint="1"),
            count("q10", "0.3", sample="B"),
            count("q20", 8, experiment="exp2"),
            count("q20", 4, genome="other"),
            count("q20", 100, sequence_type="gene"),
            count("tie", 2), count("secondary_tie", 3),
            count("supplementary", 100), count("unmapped", 100),
            count("unavailable_mapq", 100), count("no_alignment", 100),
        ])
        result = self.run_tally()
        self.assertEqual(self.output_rows(result), [
            ("exp1", GENOME, "XM_1.1", "XP_1.1", "58.6"),
            ("exp2", GENOME, "XM_1.1", "XP_1.1", "8"),
        ])
        self.assertIn("Mapped Trinity IDs without transcript counts: 1", result.stderr)
        self.assertIn("Counted Trinity IDs with a reported score tie: 2", result.stderr)
        self.assertIn("Trinity IDs with counts excluded by MAPQ: 2", result.stderr)
        self.assertEqual(self.output_rows(self.run_tally(("--min-mapq", "20")))[0][-1], "29")

    def test_keeps_rna_evidence_when_protein_is_unresolved(self):
        self.write_rows(self.sam, [
            alignment("q1", "XM_2.1", 42),
            alignment("q2", "XR_1.1", 42),
            alignment("q3", "XR_2.1", 42),
            alignment("q4", "XR_unannotated.1", 42),
        ])
        self.write_rows(self.counts, [
            COUNTS_HEADER, count("q1", 7), count("q2", 0), count("q3", 2), count("q4", 3),
        ])
        result = self.run_tally()
        self.assertEqual(self.output_rows(result), [
            ("exp1", GENOME, "XM_2.1", "", "7"),
            ("exp1", GENOME, "XR_1.1", "", "0"),
            ("exp1", GENOME, "XR_2.1", "", "2"),
            ("exp1", GENOME, "XR_unannotated.1", "", "3"),
        ])
        self.assertIn("XM_2.1 has multiple linked proteins: XP_2.1, XP_3.1", result.stderr)
        self.assertIn("XR_unannotated.1 is missing from the feature table", result.stderr)

    def test_resolves_cached_feature_table_using_assembly_accession(self):
        cached = self.root / "ncbi" / "ncbi_dataset" / "data" / GENOME / self.features.name
        cached.parent.mkdir(parents=True)
        self.features.rename(cached)
        self.write_rows(self.sam, [alignment("q", "XM_1.1", 42)])
        self.write_rows(self.counts, [COUNTS_HEADER, count("q", 2)])
        result = self.run_tally(feature_args=())
        self.assertEqual(self.output_rows(result), [("exp1", GENOME, "XM_1.1", "XP_1.1", "2")])

    def test_requires_genome_accession_with_explicit_feature_table(self):
        result = subprocess.run(
            [sys.executable, SCRIPT, "--sam", self.sam, "--counts", self.counts,
             "--feature-table", self.features],
            capture_output=True, text=True, check=False,
        )
        self.assertEqual(result.returncode, 2)
        self.assertIn("required: --genome-accession", result.stderr)

    def test_rejects_duplicate_counts_and_invalid_inputs(self):
        self.write_rows(self.sam, [alignment("q", "XM_1.1", 42)])
        for rows, message in [
            ([count("q", 1)], "missing required transcript-counts header"),
            ([COUNTS_HEADER, count("q", 1), count("q", 2)], "duplicate count for q"),
            ([COUNTS_HEADER, count("q", "nan")], "invalid count for q"),
            ([COUNTS_HEADER, count("q", -1)], "invalid count for q"),
            ([COUNTS_HEADER, ("exp1",)], "invalid counts row width"),
        ]:
            with self.subTest(message=message):
                self.write_rows(self.counts, rows)
                result = self.run_tally()
                self.assertNotEqual(result.returncode, 0)
                self.assertIn(message, result.stderr)
                self.assertEqual(result.stdout, "")
        self.write_rows(self.counts, [COUNTS_HEADER, count("q", 1)])
        self.write_rows(self.sam, [alignment("q", "XM_1.1", 42), alignment("q", "XM_2.1", 42)])
        result = self.run_tally()
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("multiple primary alignments for q", result.stderr)

    def test_empty_join_produces_header(self):
        self.write_rows(self.sam, [alignment("q", "XM_1.1", 42)])
        self.write_rows(self.counts, [COUNTS_HEADER])
        self.assertEqual(self.output_rows(self.run_tally()), [])
