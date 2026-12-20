import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest

from tangle.region_accession import format_region_accession, parse_protein_accession


SCRIPTS = Path(__file__).resolve().parents[2] / "scripts"
HEADER = "Cluster Repr\tCluster Member"
DOMAIN_HEADER = f"{HEADER}\tProtein Accession"
TYPED_DOMAIN_HEADER = f"{DOMAIN_HEADER}\tDomain Type"


class TestRegionAccessions(unittest.TestCase):
    def test_round_trip(self):
        for prefix in ("p", "p_1", "_p_a_b_c_", "p_PF00531_1_1", "p_PF00531_1_1_domain_1"):
            for pfam in ("PF00531", "PF00531.10"):
                for domain in (None, 1, 12):
                    with self.subTest(prefix=prefix, pfam=pfam, domain=domain):
                        identifier = format_region_accession(prefix, pfam, 2, 12, domain)
                        self.assertEqual(parse_protein_accession(identifier), prefix)

    def test_invalid_suffixes(self):
        for identifier in (
            "p", "_PF00531_1_1", "p_PF0053_1_1", "p_XX00531_1_1",
            "p_PF00531.bad_1_1", "p_PF00531_1", "p_PF00531_01_1",
            "p_PF00531_0_1", "p_PF00531_2_1", "p_PF00531_1_1_domain_",
            "p_PF00531_1_1_domain_0", "p_PF00531_1_1_domain_2", "p_PF00531_1_1 ",
            "p_PF00531_1_1_merged", "p_PF00531_1_1_domain_2_merged",
            "p_PF00531_1_1_domain_1_merged_merged",
            "p x_PF00531_1_1",
        ):
            with self.subTest(identifier=identifier), self.assertRaises(ValueError):
                parse_protein_accession(identifier)


class TestDomainClusterTsvs(unittest.TestCase):
    def setUp(self):
        directory = TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.root = Path(directory.name)
        self.output = self.root / "output.tsv"

    def input(self, name, body):
        path = self.root / name
        path.write_bytes(body.encode("utf-8"))
        return path

    def merge(self, *inputs, output=None):
        return subprocess.run(
            [sys.executable, SCRIPTS / "merge-cluster-tsvs.py", "--output", output or self.output, *inputs],
            capture_output=True, text=True, check=False,
        )

    def create(self, *args):
        return subprocess.run(
            [sys.executable, SCRIPTS / "create-domain-cluster-tsv.py", "--domain", "DD", *args],
            capture_output=True, text=True, check=False,
        )

    def test_create_from_headerless_rows(self):
        first = "rep\tXP_015769700.1_PF00531_1_1"
        last = "rep\tprotein_with_underscores_PF00531.10_1_2_domain_2"
        source = self.input("raw.tsv", f"{first}\r\n{first}\r\n{last}")
        result = self.create(source, self.output)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(
            self.output.read_text(),
            f"{TYPED_DOMAIN_HEADER}\n{first}\tXP_015769700.1\tDD\n{first}\tXP_015769700.1\tDD\n"
            f"{last}\tprotein_with_underscores\tDD\n",
        )

    def test_create_preserves_merged_domain_accessions(self):
        merged = "KAJ7358642.1_PF00069_1_4_domain_1_merged"
        standalone = "other_protein_PF00069_1_4_domain_1"
        source = self.input("pk_cluster.tsv", f"{merged}\t{merged}\n{merged}\t{standalone}\n")
        result = self.create(source, self.output)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(
            self.output.read_text(),
            f"{TYPED_DOMAIN_HEADER}\n"
            f"{merged}\t{merged}\tKAJ7358642.1\tDD\n"
            f"{merged}\t{standalone}\tother_protein\tDD\n",
        )

    def test_create_from_empty_input(self):
        result = self.create(self.input("empty.tsv", ""), self.output)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(self.output.read_text(), f"{TYPED_DOMAIN_HEADER}\n")

    def test_create_rejects_invalid_rows_and_preserves_output(self):
        for bad_row in ("", "rep", "rep\tp_PF00531_1_1\textra", "\tp_PF00531_1_1", "rep\t", "rep\tp"):
            with self.subTest(bad_row=bad_row):
                source = self.input("raw.tsv", f"rep\tp_PF00531_1_1\n{bad_row}\n")
                self.output.write_text("existing output")
                result = self.create(source, self.output)
                self.assertNotEqual(result.returncode, 0)
                self.assertIn(f"{source}:2:", result.stderr)
                self.assertEqual(self.output.read_text(), "existing output")
                self.assertEqual(set(self.root.iterdir()), {source, self.output})

    def test_create_rejects_header_and_input_alias(self):
        legacy = self.input("legacy.tsv", f"{HEADER}\n")
        result = self.create(legacy, self.output)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn(f"{legacy}:1:", result.stderr)
        self.assertFalse(self.output.exists())

        raw = self.input("raw.tsv", "rep\tp_PF00531_1_1\n")
        alias = self.root / "alias.tsv"
        os.link(raw, alias)
        for output in (raw, alias):
            with self.subTest(output=output):
                result = self.create(raw, output)
                self.assertNotEqual(result.returncode, 0)
                self.assertIn("output refers to input file", result.stderr)
                self.assertEqual(raw.read_text(), "rep\tp_PF00531_1_1\n")

    def test_combines_inputs_in_order(self):
        row = "repr\tp_a_b_c_PF00531_1_1"
        first = self.input("first.tsv", f"{HEADER}\r\n{row}\r\n{row}\r\n")
        empty = self.input("empty.tsv", HEADER)
        second = self.input("second.tsv", f"{DOMAIN_HEADER}\nrepr\tother_PF00531_1_2_domain_2\tother")
        result = self.merge(first, empty, second)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(
            self.output.read_text(),
            f"{HEADER}\tProtein Accession\n{row}\tp_a_b_c\n{row}\tp_a_b_c\n"
            "repr\tother_PF00531_1_2_domain_2\tother\n",
        )

    def test_invalid_annotated_rows_leave_output_intact(self):
        member = "r\tp_PF00531_1_1"
        for row in (member, f"{member}\t", f"{member}\twrong", f"{member}\tp\textra"):
            with self.subTest(row=row):
                source = self.input("annotated.tsv", f"{DOMAIN_HEADER}\n{row}\n")
                self.output.write_text("existing output")
                result = self.merge(source)
                self.assertNotEqual(result.returncode, 0)
                self.assertIn(f"{source}:2:", result.stderr)
                self.assertEqual(self.output.read_text(), "existing output")

    def test_invalid_later_input_leaves_output_intact(self):
        first = self.input("first.tsv", f"{HEADER}\nr\tp_PF00531_1_1\n")
        for body, line in (("wrong\n", 1), (f"{HEADER}\nr\n", 2), (f"{HEADER}\nr\tp\n", 2)):
            with self.subTest(body=body):
                later = self.input("later.tsv", body)
                self.output.write_text("existing output")
                result = self.merge(first, later)
                self.assertNotEqual(result.returncode, 0)
                self.assertIn(f"{later}:{line}:", result.stderr)
                self.assertEqual(self.output.read_text(), "existing output")
                self.assertEqual(set(self.root.iterdir()), {first, later, self.output})

    def test_rejects_input_as_output(self):
        source = self.input("source.tsv", HEADER)
        alias = self.root / "alias.tsv"
        alias.symlink_to(source)
        for output in (source, alias):
            with self.subTest(output=output):
                result = self.merge(source, output=output)
                self.assertNotEqual(result.returncode, 0)
                self.assertIn("output refers to input file", result.stderr)
                self.assertEqual(source.read_text(), HEADER)

    def test_compares_sequences_by_cluster_and_member(self):
        a, b, c = (f"{name}_PF00531_1_1" for name in "abc")
        legacy = self.input("legacy.tsv", f"{HEADER}\n{a}\t{a}\n")
        annotated = self.input("annotated.tsv", f"{DOMAIN_HEADER}\n{a}\t{c}\tc\n{b}\t{c}\tc\n")
        first = self.input("first.fasta", f">{a}\n>{c}\nABCD\n>{a}\nAB\nCD\n")
        second = self.input("second.fasta", f">{b}\n>{b}\nABCd\n>{c}\nABCD\n")
        result = self.merge(legacy, annotated, "--cluster-fasta", first, second, first)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(
            self.output.read_text(),
            f"{HEADER}\tProtein Accession\tSame as Cluster Repr\tContained\n"
            f"{a}\t{a}\ta\ttrue\ttrue\n{a}\t{c}\tc\ttrue\ttrue\n{b}\t{c}\tc\tfalse\tfalse\n",
        )

    def test_invalid_fasta_keeps_output_intact(self):
        a, b = (f"{name}_PF00531_1_1" for name in "ab")
        table = self.input("clusters.tsv", f"{HEADER}\n{a}\t{b}\n")
        valid = self.input("valid.fasta", f">{a}\n>{a}\nABC\n>{b}\nABC\n")
        for body, expected, other_files in (
            ("ABC\n", "broken.fasta:1:", []),
            (">\n", "broken.fasta:1:", []),
            (f">{a}\nABC\n", "before a cluster header", []),
            (f">{a}\n>{b}\nABC\n", "missing sequence for representative", []),
            (f">{a}\n>{a}\nABC\n", "clusters.tsv:2: missing FASTA sequences", []),
            (f">{a}\n>{a}\nABD\n>{b}\nABD\n", "conflicting sequences", [valid]),
            (f">{a}\n>{a}\nABC\n>{b}\nABC\n>{b}\nABD\n", "conflicting sequences", []),
            (f">{a}\n>{a}\nABC\n>{b}\nABC\n>{b}\n", "missing sequence for representative", []),
        ):
            with self.subTest(body=body):
                broken = self.input("broken.fasta", body)
                self.output.write_text("existing output")
                result = self.merge(table, "--cluster-fasta", *other_files, broken)
                self.assertNotEqual(result.returncode, 0)
                self.assertIn(expected, result.stderr)
                self.assertEqual(self.output.read_text(), "existing output")

    def test_rejects_fasta_as_output(self):
        table = self.input("clusters.tsv", HEADER)
        fasta = self.input("input.fasta", ">rep\n>rep\nABC\n")
        result = self.merge(table, "--cluster-fasta", fasta, output=fasta)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("output refers to input file", result.stderr)
        self.assertEqual(fasta.read_text(), ">rep\n>rep\nABC\n")

    def test_containment_in_both_directions(self):
        a, b, c = (f"{name}_PF00531_1_1" for name in "abc")
        table = self.input("clusters.tsv", f"{HEADER}\n{a}\t{b}\n{a}\t{c}\n")
        fasta = self.input("clusters.fasta", f">{a}\n>{a}\nBCD\n>{b}\nABCDE\n>{c}\nCD\n")
        result = self.merge(table, "--cluster-fasta", fasta)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(
            self.output.read_text(),
            f"{HEADER}\tProtein Accession\tSame as Cluster Repr\tContained\n"
            f"{a}\t{b}\tb\tfalse\ttrue\n{a}\t{c}\tc\tfalse\ttrue\n",
        )
