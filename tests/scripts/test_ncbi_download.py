from contextlib import redirect_stdout
import gzip
import importlib.util
from io import BytesIO, StringIO
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import MagicMock, patch
import zipfile

import requests


SCRIPT = Path(__file__).resolve().parents[2] / "scripts" / "world" / "ncbi-download.py"
ACCESSION = "GCA_029204205.1"
ASSEMBLY = f"{ACCESSION}_Loph_1.0"
FTP_DIRECTORY = f"ftp.ncbi.nlm.nih.gov/genomes/all/GCA/029/204/205/{ASSEMBLY}"
FEATURE_BYTES = gzip.compress(b"# feature\tclass\ngene\tprotein_coding\n")


def response(content=b"", *, status=200, payload=None):
    reply = MagicMock()
    reply.__enter__.return_value = reply
    reply.status_code = status
    reply.iter_content.return_value = [content]
    reply.json.return_value = payload
    if status >= 400:
        reply.raise_for_status.side_effect = requests.HTTPError(str(status))
    return reply


def dataset(files):
    archive = BytesIO()
    with zipfile.ZipFile(archive, "w") as package:
        for filename, content in files.items():
            package.writestr(f"ncbi_dataset/data/{ACCESSION}/{filename}", content)
        package.writestr("ncbi_dataset/data/dataset_catalog.json", b"{}\n")
    return response(archive.getvalue())


def assembly_link(accession=ACCESSION, directory=FTP_DIRECTORY):
    return response(payload={"assembly_links": [{
        "accession": accession, "assembly_link_type": "FTP_LINK",
        "resource_link": f"ftp://{directory}/",
    }]})


class TestNcbiDownload(unittest.TestCase):
    def setUp(self):
        spec = importlib.util.spec_from_file_location("ncbi_download", SCRIPT)
        self.script = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(self.script)
        directory = TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.cache = Path(directory.name)
        self.data = self.cache / "ncbi_dataset" / "data"
        self.assembly = self.data / ACCESSION
        self.log = StringIO()
        stdout = redirect_stdout(self.log)
        stdout.__enter__()
        self.addCleanup(stdout.__exit__, None, None, None)

    def cache_files(self, **files):
        self.assembly.mkdir(parents=True, exist_ok=True)
        for filename, data in files.items():
            (self.assembly / filename).write_bytes(data)

    def download(self, replies):
        with patch.object(self.script.requests, "get", side_effect=replies) as get:
            result = self.script.download_and_extract_by_accession(ACCESSION, self.cache)
        self.assertEqual(Path(result), self.assembly)
        self.assertFalse(list(self.data.glob(".ncbi-*")))
        return get.call_args_list

    def test_fresh_download_keeps_rna_and_genomic_fasta_distinct(self):
        calls = self.download([
            dataset({
                "rna.fna": b">transcript\nGG\n",
                f"{ASSEMBLY}_genomic.fna": b">contig\nAA\n",
                "protein.faa": b">protein\nM\n",
                "genomic.gff": b"##gff-version 3\n",
            }),
            assembly_link(),
            response(FEATURE_BYTES),
        ])
        self.assertEqual(calls[0].kwargs["params"], {
            "include_annotation_type": ["GENOME_FASTA", "PROT_FASTA", "GENOME_GFF", "RNA_FASTA"],
        })
        self.assertEqual(calls[1].kwargs["params"], {"assembly_link_types": "FTP_LINK"})
        self.assertEqual(calls[2].args[0], f"https://{FTP_DIRECTORY}/{ASSEMBLY}_feature_table.txt.gz")
        self.assertEqual((self.assembly / "rna.fna").read_bytes(), b">transcript\nGG\n")
        self.assertEqual((self.assembly / "genomic.fna").read_bytes(), b">contig\nAA\n")
        self.assertEqual((self.assembly / "feature_table.txt.gz").read_bytes(), FEATURE_BYTES)
        self.assertTrue((self.data / "dataset_catalog.json").is_file())

    def test_only_requests_rna_when_other_files_are_cached(self):
        old = {
            "genomic.fna.gz": gzip.compress(b"genome"), "genomic.gff": b"gff",
            "protein.faa": b"protein", "feature_table.txt.gz": FEATURE_BYTES,
        }
        self.cache_files(**old)
        (self.data / "dataset_catalog.json").write_text("previous catalog")
        calls = self.download([dataset({"rna.fna": b"rna", "genomic.fna": b"unrequested"})])
        self.assertEqual(len(calls), 1)
        self.assertEqual(calls[0].kwargs["params"], {"include_annotation_type": ["RNA_FASTA"]})
        self.assertEqual({path.name: path.read_bytes() for path in self.assembly.iterdir()}, dict(old, **{"rna.fna": b"rna"}))
        self.assertEqual((self.data / "dataset_catalog.json").read_text(), "previous catalog")

    def test_only_downloads_feature_table_then_skips_complete_cache(self):
        self.cache_files(**{
            "genomic.fna": b"genome", "genomic.gff": b"gff", "protein.faa": b"protein", "rna.fna": b"rna",
        })
        calls = self.download([assembly_link(), response(FEATURE_BYTES)])
        self.assertEqual(len(calls), 2)
        self.assertTrue(calls[0].args[0].endswith("/links"))
        self.assertEqual(self.download([]), [])

    def test_partial_cache_only_requests_missing_types(self):
        self.cache_files(**{"genomic.fna": b"old genome", "feature_table.txt.gz": FEATURE_BYTES})
        calls = self.download([dataset({"genomic.gff": b"gff", "protein.faa": b"protein", "rna.fna": b"rna"})])
        self.assertEqual(calls[0].kwargs["params"], {"include_annotation_type": ["PROT_FASTA", "GENOME_GFF", "RNA_FASTA"]})
        self.assertEqual((self.assembly / "genomic.fna").read_bytes(), b"old genome")

    def test_missing_rna_and_feature_table_are_reported_and_can_be_retried(self):
        self.cache_files(**{"genomic.fna": b"genome", "genomic.gff": b"gff", "protein.faa": b"protein"})
        calls = self.download([dataset({}), assembly_link(), response(status=404)])
        self.assertEqual(len(calls), 3)
        self.assertIn("omitted RNA_FASTA", self.log.getvalue())
        self.assertIn("feature table unavailable", self.log.getvalue())
        self.assertFalse((self.assembly / "rna.fna").exists())
        self.assertFalse((self.assembly / "feature_table.txt.gz").exists())
        self.download([dataset({"rna.fna": b"rna"}), assembly_link(), response(FEATURE_BYTES)])

    def test_refuses_link_to_a_different_assembly(self):
        self.cache_files(**{
            "genomic.fna": b"genome", "genomic.gff": b"gff", "protein.faa": b"protein", "rna.fna": b"rna",
        })
        for reply in (
            assembly_link(accession="GCA_029204205.2"),
            assembly_link(directory=FTP_DIRECTORY.replace(ACCESSION, "GCA_029204205.2")),
        ):
            with self.subTest(reply=reply.json.return_value):
                calls = self.download([reply])
                self.assertEqual(len(calls), 1)
                self.assertIn("feature table unavailable", self.log.getvalue())
                self.assertFalse((self.assembly / "feature_table.txt.gz").exists())

    def test_failed_downloads_preserve_cached_files_and_clean_up_staging(self):
        original = {"genomic.fna": b"genome", "genomic.gff": b"gff", "protein.faa": b"protein"}
        self.cache_files(**original)
        for replies, error in (
            ([response(status=503)], requests.HTTPError),
            ([response(b"broken zip")], zipfile.BadZipFile),
        ):
            with self.subTest(error=error):
                with patch.object(self.script.requests, "get", side_effect=replies), self.assertRaises(error):
                    self.script.download_and_extract_by_accession(ACCESSION, self.cache)
                self.assertEqual({path.name: path.read_bytes() for path in self.assembly.iterdir()}, original)
                self.assertFalse(list(self.data.glob(".ncbi-*")))

    def test_bad_gzip_does_not_discard_valid_dataset_files(self):
        with (
            patch.object(self.script.requests, "get", side_effect=[
                dataset({"rna.fna": b"rna"}), assembly_link(), response(FEATURE_BYTES[:-3]),
            ]),
            self.assertRaises(EOFError),
        ):
            self.script.download_and_extract_by_accession(ACCESSION, self.cache)
        self.assertEqual((self.assembly / "rna.fna").read_bytes(), b"rna")
        self.assertFalse((self.assembly / "feature_table.txt.gz").exists())
        self.assertFalse(list(self.data.glob(".ncbi-*")))
