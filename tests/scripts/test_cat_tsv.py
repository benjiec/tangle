import gzip
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest


SCRIPT = Path(__file__).resolve().parents[2] / "scripts" / "cat-tsv.py"


class TestCatTsv(unittest.TestCase):
    def setUp(self):
        directory = TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.directory = Path(directory.name)

    def write_input(self, filename, content):
        path = self.directory / filename
        path.write_bytes(content)
        return path

    def merge(self, *paths, stdin=None):
        return subprocess.run(
            [sys.executable, SCRIPT, *paths], input=stdin, capture_output=True,
        )

    def assert_output(self, result, expected):
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(result.stdout, expected)

    def test_aligns_columns_and_preserves_input_and_row_order(self):
        first = self.write_input("first.tsv", b"b\ta\nb2\ta2\nb1\ta1\n")
        second = self.write_input("second.tsv", b"a\tc\tb\na3\t\tb3\n")
        third = self.write_input("third.tsv", b"d\nd1")
        self.assert_output(
            self.merge(first, second, third, first),
            b"b\ta\tc\td\nb2\ta2\t\t\nb1\ta1\t\t\nb3\ta3\t\t\n"
            b"\t\t\td1\nb2\ta2\t\t\nb1\ta1\t\t\n",
        )

    def test_header_only_files_add_columns_with_no_rows(self):
        first = self.write_input("first.tsv", b"a\tb\n")
        second = self.write_input("second.tsv", b"b\tc\n")
        self.assert_output(self.merge(first, second), b"a\tb\tc\n")

    def test_preserves_quoted_fields_and_empty_final_field(self):
        path = self.write_input(
            "quoted.tsv", b'a\tb\r\n"tab\tand\rCR\nLF\r\n""quote"""\t\r\n',
        )
        self.assert_output(
            self.merge(path), b'a\tb\n"tab\tand\rCR\nLF\r\n""quote"""\t\n',
        )

    def test_reads_gzip_and_stdin_in_argument_order(self):
        first = self.write_input("first.tsv", gzip.compress(b"a\nfile1\n"))
        third = self.write_input("third.tsv", b"a\tb\nfile2\tlast\n")
        self.assert_output(
            self.merge(first, "-", third, stdin=b"b\nstream\n"),
            b"a\tb\nfile1\t\n\tstream\nfile2\tlast\n",
        )

    def test_csv_aligns_headers_and_writes_tsv(self):
        first = self.write_input("first.csv", b'"last, first",note\r\n"Doe, Jane","a\tb"\r\n')
        second = self.write_input("second.csv.gz", gzip.compress(b'note,id,"last, first"\n,42,Smith\n'))
        self.assert_output(
            self.merge("--csv", first, "-", second, stdin=b'id,note\n7,"in, stream"\n'),
            b'last, first\tnote\tid\nDoe, Jane\t"a\tb"\t\n\tin, stream\t7\nSmith\t\t42\n',
        )

    def test_csv_rejects_malformed_input(self):
        for content, error in (
            (b"", b"missing CSV header"),
            (b"a,a\n", b"duplicate column names in CSV header"),
            (b"a,b\n1\n", b":2: expected 2 fields, got 1"),
            (b"a\n1,2\n", b":2: expected 1 fields, got 2"),
            (b'a,b\n"unclosed,2\n', b":2: unexpected end of data"),
        ):
            with self.subTest(content=content):
                path = self.write_input("bad.csv", content)
                result = self.merge("--csv", path)
                self.assertNotEqual(result.returncode, 0)
                self.assertIn(path.name.encode(), result.stderr)
                self.assertIn(error, result.stderr)

    def test_rejects_malformed_input(self):
        for content, error in (
            (b"", b"missing TSV header"),
            (b"a\ta\n", b"duplicate column names"),
            (b"a\tb\n1\n", b":2: expected 2 fields, got 1"),
            (b"a\n1\t2\n", b":2: expected 1 fields, got 2"),
            (b'a\n"unclosed\n', b":2: unexpected end of data"),
        ):
            with self.subTest(content=content):
                path = self.write_input("bad.tsv", content)
                result = self.merge(path)
                self.assertNotEqual(result.returncode, 0)
                self.assertIn(path.name.encode(), result.stderr)
                self.assertIn(error, result.stderr)

    def test_rejects_missing_paths_and_repeated_stdin(self):
        for paths, error in (
            ([], b"required"),
            ([self.directory / "missing.tsv"], b"missing.tsv"),
            (["-", "-"], b"can only be used once"),
        ):
            with self.subTest(paths=paths):
                result = self.merge(*paths, stdin=b"")
                self.assertNotEqual(result.returncode, 0)
                self.assertEqual(result.stdout, b"")
                self.assertIn(error, result.stderr)
