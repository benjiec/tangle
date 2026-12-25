import csv
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest


SCRIPT = Path(__file__).resolve().parents[2] / "scripts" / "create-architecture-strings.py"
MANIFEST_HEADER = ("sequence_accession", "sequence_database", "sequence_length")
HIT_HEADER = ("query_accession", "query_database", "target_accession", "query_start", "query_end")
CLANS_HEADER = ("Pfam ID", "Clan ID", "Name1", "Name2", "Description")


class TestCreateArchitectureStrings(unittest.TestCase):
    def setUp(self):
        directory = TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        root = Path(directory.name)
        self.manifest = root / "sequences.tsv"
        self.hits = root / "protein_pfam.tsv"
        self.clans = root / "Pfam-A.clans.tsv"
        self.output = root / "architecture strings.tsv"
        self.clan_rows = [
            ("PF00001", "CL0001", "ClanName", "DomainName", "Description"),
            ("PF00002", "CL0002", "FallbackName", "  ", "Description"),
            ("PF00003", "", "", "", "Description"),
        ]
        self.write_tsv(self.clans, [CLANS_HEADER, *self.clan_rows])

    @staticmethod
    def write_tsv(path, rows):
        with path.open("w", encoding="utf-8", newline="") as stream:
            csv.writer(stream, delimiter="\t").writerows(rows)

    def run_cli(self, *options, output=None):
        return subprocess.run(
            [sys.executable, SCRIPT, self.manifest, self.hits, self.clans,
             output or self.output, *options],
            capture_output=True, text=True,
        )

    def architectures(self, *options):
        result = self.run_cli(*options)
        self.assertEqual(result.returncode, 0, result.stderr)
        with self.output.open(encoding="utf-8", newline="") as stream:
            reader = csv.reader(stream, delimiter="\t")
            self.assertEqual(next(reader), ["sequence_accession", "architecture_string"])
            return list(map(tuple, reader))

    def test_terminal_gaps_and_manifest_order(self):
        self.write_tsv(self.manifest, [MANIFEST_HEADER, ("002", "db", 100), ("001", "db", 100),
                                       ("003", "db", 100), ("004", "db", 100)])
        self.write_tsv(self.hits, [HIT_HEADER, ("001", "db", "PF00001.3", 20, 80),
                                   ("002", "db", "PF00001.3", 21, 81),
                                   ("003", "db", "PF00001.3", 21, 80),
                                   ("004", "db", "PF00001.3", 20, 81)])
        self.assertEqual(self.architectures(), [
            ("002", "[L]-DomainName"), ("001", "DomainName-[T]"),
            ("003", "[L]-DomainName-[T]"), ("004", "DomainName"),
        ])
        self.assertEqual(self.architectures("--terminal-gap", "19"), [
            (accession, "[L]-DomainName-[T]") for accession in ("002", "001", "003", "004")
        ])

    def test_overlap_order_name_fallbacks_and_database_join(self):
        self.write_tsv(self.manifest, [MANIFEST_HEADER, ("A", "db1", 120), ("A", "db2", 20),
                                       ("A", "db3", 50), ("empty", "db1", 20)])
        self.write_tsv(self.hits, [HIT_HEADER, ("A", "db1", "PF09999.7", 65, 90),
                                   ("A", "db1", "PF00002", 45, 68),
                                   ("A", "db2", "PF00001", 1, 20),
                                   ("A", "db1", "PF00003", 25, 55),
                                   ("A", "db1", "PF00001.3", 12, 35),
                                   ("A", "unlisted", "PF00002", 1, 110)])
        expected = [
            ("A", "DomainName-PF00003-FallbackName-PF09999-[T]"),
            ("A", "DomainName"), ("A", ""), ("empty", ""),
        ]
        self.assertEqual(self.architectures(), expected)
        self.write_tsv(self.clans, self.clan_rows)
        self.assertEqual(self.architectures(), expected)

    def test_containment_and_either_hit_overlap_cutoff(self):
        self.write_tsv(self.manifest, [
            MANIFEST_HEADER, ("nested", "db", 100), ("exactly-80", "db", 40),
            ("above-80", "db", 40), ("below-80", "db", 40), ("longer-later", "db", 50),
        ])
        self.write_tsv(self.hits, [
            HIT_HEADER, ("nested", "db", "PF00002", 23, 50), ("nested", "db", "PF00001", 21, 85),
            ("exactly-80", "db", "PF00001", 1, 30), ("exactly-80", "db", "PF00002", 23, 32),
            ("above-80", "db", "PF00001", 1, 30), ("above-80", "db", "PF00002", 22, 31),
            ("below-80", "db", "PF00001", 1, 30), ("below-80", "db", "PF00002", 24, 33),
            ("longer-later", "db", "PF00002", 20, 29), ("longer-later", "db", "PF00001", 21, 40),
        ])
        self.assertEqual(self.architectures(), [
            ("nested", "[L]-DomainName"), ("exactly-80", "DomainName-FallbackName"),
            ("above-80", "DomainName"), ("below-80", "DomainName-FallbackName"),
            ("longer-later", "[L]-DomainName"),
        ])

    def test_equal_length_ties_and_discarded_hits(self):
        self.write_tsv(self.manifest, [MANIFEST_HEADER, ("tied", "db", 30), ("chain", "db", 120)])
        self.write_tsv(self.hits, [
            HIT_HEADER, ("tied", "db", "PF00003", 2, 11), ("tied", "db", "PF00002", 1, 10),
            ("tied", "db", "PF00001", 1, 10), ("chain", "db", "PF00002", 21, 110),
            ("chain", "db", "PF00003", 31, 120), ("chain", "db", "PF00001", 1, 100),
        ])
        self.assertEqual(self.architectures(), [
            ("tied", "FallbackName-[T]"), ("chain", "DomainName-PF00003"),
        ])

    def test_repeated_domain_hits_are_retained(self):
        self.write_tsv(self.manifest, [MANIFEST_HEADER, ("A", "db", 20)])
        self.write_tsv(self.hits, [HIT_HEADER, ("A", "db", "PF00001", 1, 5),
                                   ("A", "db", "PF00001", 16, 20)])
        self.assertEqual(self.architectures("--terminal-gap", "0"), [
            ("A", "[L]-DomainName-DomainName-[T]"),
        ])

    def test_hyphens_in_selected_pfam_names_become_underscores(self):
        self.write_tsv(self.clans, [
            CLANS_HEADER, ("PF00001", "CL0001", "Ignored-Name", "A-B-C", "Description"),
            ("PF00002", "CL0002", "D-E", "", "Description"),
        ])
        self.write_tsv(self.manifest, [MANIFEST_HEADER, ("A", "db", 60)])
        self.write_tsv(self.hits, [HIT_HEADER, ("A", "db", "PF00001", 21, 25),
                                   ("A", "db", "PF00002", 31, 40)])
        self.assertEqual(self.architectures(), [("A", "[L]-A_B_C-D_E-[T]")])

    def test_consecutive_domain_runs_collapse_at_three(self):
        self.write_tsv(self.manifest, [MANIFEST_HEADER, ("A", "db", 100)])
        cases = [
            ([1, 1, 1], "DomainName[xN]-[T]"),
            ([1, 1, 1, 1], "DomainName[xN]-[T]"),
            ([1, 1, 2, 1], "DomainName-DomainName-FallbackName-DomainName-[T]"),
        ]
        for domains, expected in cases:
            with self.subTest(domains=domains):
                hits = [("A", "db", f"PF{domain:05d}", start, start + 3)
                        for start, domain in zip(range(1, 21, 5), domains)]
                self.write_tsv(self.hits, [HIT_HEADER, *hits])
                self.assertEqual(self.architectures(), [("A", expected)])

    def test_numbered_ank_variants_collapse_only_within_runs(self):
        self.write_tsv(self.clans, [CLANS_HEADER, *self.clan_rows,
                                    ("PF00004", "", "", "Ank_2", "Description"),
                                    ("PF00005", "", "Ank_10", "", "Description")])
        self.write_tsv(self.manifest, [MANIFEST_HEADER, ("A", "db", 100)])
        self.write_tsv(self.hits, [
            HIT_HEADER, ("A", "db", "PF00004", 21, 30), ("A", "db", "PF00005", 31, 40),
            ("A", "db", "PF00001", 41, 50), ("A", "db", "PF00005", 51, 60),
        ])
        self.assertEqual(self.architectures(), [("A", "[L]-Ank[xN]-DomainName-Ank[xN]-[T]")])

    def test_only_numbered_lrr_variants_collapse_within_runs(self):
        names = ("LRR_1", "LRR_5", "LRR_8", "LRRCT", "LRRNT", "LRR_FBXL15", "TIR_2")
        self.write_tsv(self.clans, [CLANS_HEADER, *(
            (f"PF{index:05d}", "", "", name, "Description")
            for index, name in enumerate(names, 1)
        )])
        self.write_tsv(self.manifest, [MANIFEST_HEADER, ("A", "db", 200)])
        domains = (1, 2, 3, 3, 3, 7, 3, 4, 4, 5, 6, 2, 7)
        hits = [("A", "db", f"PF{domain:05d}", start, start + 4)
                for start, domain in zip(range(21, 21 + 5 * len(domains), 5), domains)]
        self.write_tsv(self.hits, [HIT_HEADER, *hits])
        self.assertEqual(self.architectures(), [
            ("A", "[L]-LRR[xN]-TIR_2-LRR[xN]-LRRCT-LRRCT-LRRNT-LRR_FBXL15-LRR[xN]-TIR_2-[T]"),
        ])

    def test_empty_manifest_writes_header(self):
        self.write_tsv(self.manifest, [MANIFEST_HEADER])
        self.write_tsv(self.hits, [HIT_HEADER])
        self.assertEqual(self.architectures(), [])

    def test_invalid_input_leaves_output_untouched(self):
        self.write_tsv(self.manifest, [MANIFEST_HEADER, ("A", "db", 20)])
        self.output.write_text("existing output\n", encoding="utf-8")
        for start, end, error in [(0, 10, "outside"), (10, 9, "outside"),
                                  (15, 21, "outside"), ("x", 10, "invalid")]:
            with self.subTest(start=start, end=end):
                self.write_tsv(self.hits, [HIT_HEADER, ("A", "db", "PF00001", start, end)])
                result = self.run_cli()
                self.assertNotEqual(result.returncode, 0)
                self.assertIn(error, result.stderr)
                self.assertEqual(self.output.read_text(encoding="utf-8"), "existing output\n")

    def test_rejects_negative_threshold_and_output_alias(self):
        self.write_tsv(self.manifest, [MANIFEST_HEADER])
        self.write_tsv(self.hits, [HIT_HEADER])
        self.assertIn("--terminal-gap must be nonnegative", self.run_cli("--terminal-gap", "-1").stderr)
        before = self.manifest.read_bytes()
        result = self.run_cli(output=self.manifest)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("output refers to input file", result.stderr)
        self.assertEqual(self.manifest.read_bytes(), before)
