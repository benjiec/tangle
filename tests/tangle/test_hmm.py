import csv
import os
import subprocess
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from tangle.hmm import hmm_results_to_detected_table, hmmscan, parse_hmm_domtbl


DOMTBL_HEADER = (
    "# target name  accession  tlen  query name  accession  qlen  E-value  "
    "score  bias  #  of  c-Evalue  i-Evalue  score  bias  from  to  from  to\n"
)


class TestDomTblParser(unittest.TestCase):

    def test_parse_hmm_domtbl_returns_matches(self):

        with tempfile.TemporaryDirectory() as temp_dir:

            temp_file_path = os.path.join(temp_dir, 'domtbl.txt')
            with open(temp_file_path, 'w') as f:
                f.write(DOMTBL_HEADER)
                f.write("cand_0 _ 81 _ _ 5 0.1 100 _ _ _ 0.005 0.05 201 _ 11 12 13 14\n")
                f.write("cand_0 _ 82 _ _ 6 0.2 101 _ _ _ 0.004 0.04 202 _ 21 22 23 24\n")

            matches = parse_hmm_domtbl(temp_file_path)
            self.assertEqual(len(matches), 2)
            self.assertEqual(matches[0]["target_name"], "cand_0")
            self.assertEqual(matches[0]["target_length"], 81)
            self.assertEqual(matches[0]["seq_evalue"], 0.1)
            self.assertEqual(matches[0]["seq_score"], 100)
            self.assertEqual(matches[0]["dom_evalue"], 0.05) # using i-Evalue, not c-Evalue
            self.assertEqual(matches[0]["dom_evalue_cond"], 0.005)
            self.assertEqual(matches[0]["dom_score"], 201)
            self.assertEqual(matches[0]["query_length"], 5)
            self.assertEqual(matches[0]["hmm_from"], 11)
            self.assertEqual(matches[0]["hmm_to"], 12)
            self.assertEqual(matches[0]["ali_from"], 13)
            self.assertEqual(matches[0]["ali_to"], 14)
            self.assertEqual(matches[1]["target_name"], "cand_0")
            self.assertEqual(matches[1]["target_length"], 82)
            self.assertEqual(matches[1]["seq_evalue"], 0.2)
            self.assertEqual(matches[1]["seq_score"], 101)
            self.assertEqual(matches[1]["dom_evalue"], 0.04) # using i-Evalue, not c-Evalue
            self.assertEqual(matches[1]["dom_evalue_cond"], 0.004)
            self.assertEqual(matches[1]["dom_score"], 202)
            self.assertEqual(matches[1]["query_length"], 6)
            self.assertEqual(matches[1]["hmm_from"], 21)
            self.assertEqual(matches[1]["hmm_to"], 22)
            self.assertEqual(matches[1]["ali_from"], 23)
            self.assertEqual(matches[1]["ali_to"], 24)

    def test_parse_hmm_domtbl_asserts_has_expected_headers(self):

        with tempfile.TemporaryDirectory() as temp_dir:

            temp_file_path = os.path.join(temp_dir, 'domtbl.txt')
            with open(temp_file_path, 'w') as f:
                # BAD unexpected header
                f.write("# target name  accession  tlen  query name  accession  qlen  E-value  score  from  to  from  to\n")
                f.write("cand_0 _ _ _ _ _ 0.1 100 11 12 13 14\n")
                f.write("cand_0 _ _ _ _ _ 0.2 101 21 22 23 24\n")

            with self.assertRaises(AssertionError):
                parse_hmm_domtbl(temp_file_path)

    def test_parse_hmm_domtbl_accepts_no_hits(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            path = Path(temp_dir) / "empty.domtbl"
            path.write_text("# HMMER output\n" + DOMTBL_HEADER + "# [ok]\n")
            self.assertEqual(parse_hmm_domtbl(path), [])


class TestHmmscan(unittest.TestCase):

    def test_passes_options_and_parses_output(self):
        cases = (
            ({}, ["--cut_ga"]),
            ({"cpu": 3, "cutoff": False}, ["--cpu", "3"]),
        )
        for options, flags in cases:
            with self.subTest(options=options), patch("tangle.hmm.run_command") as run:
                output_index = len(flags) + 2

                def write_output(command):
                    output = Path(command[output_index])
                    self.assertEqual(
                        command,
                        ["hmmscan", *flags, "--domtblout", str(output), "models.hmm", "query.faa"],
                    )
                    output.write_text(
                        DOMTBL_HEADER + "model - 81 query - 5 0.1 100 0 1 1 0.005 0.05 201 0 11 12 1 2\n"
                    )

                run.side_effect = write_output
                matches = hmmscan("models.hmm", "query.faa", **options)
                run.assert_called_once()
                self.assertEqual([match["target_name"] for match in matches], ["model"])
                self.assertFalse(Path(run.call_args.args[0][output_index]).exists())

    def test_propagates_command_failure(self):
        failure = subprocess.CalledProcessError(1, ["hmmscan"])
        with patch("tangle.hmm.subprocess.run", side_effect=failure) as run:
            with self.assertRaises(subprocess.CalledProcessError) as raised:
                hmmscan("models.hmm", "query.faa")
            self.assertIs(raised.exception, failure)
            self.assertTrue(run.call_args.kwargs["check"])


class TestParsingHMMResultsToTable(unittest.TestCase):

    def test_hmmscan_mode_writes_results_correctly(self):

        hmm_results = [
          dict(query_accession="a",
               query_name="b",
               target_accession="c",
               target_name="d",
               hmm_from=2,
               hmm_to=3,
               ali_from=4,
               ali_to=5,
               dom_evalue=1e-11,
               dom_score=13,
               dom_evalue_cond=5e-13),
          dict(query_accession="e",
               query_name="f",
               target_accession="g",
               target_name="h",
               hmm_from=12,
               hmm_to=13,
               ali_from=14,
               ali_to=15,
               dom_evalue=2e-11,
               dom_score=15,
               dom_evalue_cond=7e-13)
        ]

        with tempfile.TemporaryDirectory() as tmpd:
            tmpf = os.path.join(tmpd, "test.tsv")

            hmm_results_to_detected_table(
                hmm_results,
                tmpf,
                "q", "protein", "t", "protein",
                "hmmscan",
                batch = "20260327_530fecb5"
            )

            expected = """
detection_type	detection_method	batch	query_accession	query_database	query_type	target_accession	target_database	target_type	target_model	query_start	query_end	target_start	target_end	evalue	bitscore	bitscore_threshold	custom_metric_name	custom_metric_value
sequence	hmm	20260327_530fecb5	a	q	protein	c	t	protein		4	5	2	3	1e-11	13.0\t\t\t
sequence	hmm	20260327_530fecb5	e	q	protein	g	t	protein		14	15	12	13	2e-11	15.0\t\t\t
"""

            with open(tmpf, "r") as f:
                self.assertEqual(f.read().strip(), expected.strip())


    def test_non_hmmscan_mode_reverses_query_target(self):

        hmm_results = [
          dict(query_accession="a",
               query_name="b",
               target_accession="c",
               target_name="d",
               hmm_from=2,
               hmm_to=3,
               ali_from=4,
               ali_to=5,
               dom_evalue=1e-11,
               dom_score=13,
               dom_evalue_cond=5e-13)
        ]

        with tempfile.TemporaryDirectory() as tmpd:
            tmpf = os.path.join(tmpd, "test.tsv")

            hmm_results_to_detected_table(
                hmm_results,
                tmpf,
                "q", "protein", "t", "protein",
                "hmmsearch",
                batch = "20260327_530fecb5"
            )

            expected = """
detection_type	detection_method	batch	query_accession	query_database	query_type	target_accession	target_database	target_type	target_model	query_start	query_end	target_start	target_end	evalue	bitscore	bitscore_threshold	custom_metric_name	custom_metric_value
sequence	hmm	20260327_530fecb5	c	q	protein	a	t	protein		2	3	4	5	1e-11	13.0\t\t\t
"""

            with open(tmpf, "r") as f:
                self.assertEqual(f.read().strip(), expected.strip())

    def test_uses_name_if_accession_is_empty_or_dash(self):

        hmm_results = [
          dict(query_accession="",
               query_name="b",
               target_accession=" - ",
               target_name="d",
               hmm_from=2,
               hmm_to=3,
               ali_from=4,
               ali_to=5,
               dom_evalue=1e-11,
               dom_score=13,
               dom_evalue_cond=5e-13),
          dict(query_accession="-",
               query_name="f",
               target_accession=" ",
               target_name="h",
               hmm_from=12,
               hmm_to=13,
               ali_from=14,
               ali_to=15,
               dom_evalue=2e-11,
               dom_score=15,
               dom_evalue_cond=7e-13)
        ]

        with tempfile.TemporaryDirectory() as tmpd:
            tmpf = os.path.join(tmpd, "test.tsv")

            hmm_results_to_detected_table(
                hmm_results,
                tmpf,
                "q", "protein", "t", "protein",
                "hmmscan",
                batch = "20260327_530fecb5"
            )

            expected = """
detection_type	detection_method	batch	query_accession	query_database	query_type	target_accession	target_database	target_type	target_model	query_start	query_end	target_start	target_end	evalue	bitscore	bitscore_threshold	custom_metric_name	custom_metric_value
sequence	hmm	20260327_530fecb5	b	q	protein	d	t	protein		4	5	2	3	1e-11	13.0\t\t\t
sequence	hmm	20260327_530fecb5	f	q	protein	h	t	protein		14	15	12	13	2e-11	15.0\t\t\t
"""

            with open(tmpf, "r") as f:
                self.assertEqual(f.read().strip(), expected.strip())

    def test_repeated_domains_with_and_without_aggregation(self):
        first = dict(
            query_accession="query", target_accession="model",
            ali_from=4, ali_to=8, hmm_from=2, hmm_to=6,
            dom_evalue=1e-5, dom_score=10,
        )
        second = dict(first, ali_from=1, ali_to=5, hmm_from=7, hmm_to=11, dom_evalue=1e-8, dom_score=20)
        other = dict(first, target_accession="other")
        columns = (
            "target_accession", "query_start", "query_end", "target_start", "target_end", "evalue", "bitscore",
        )
        first_row = ("model", "4", "8", "2", "6", "1e-05", "10.0")
        second_row = ("model", "1", "5", "7", "11", "1e-08", "20.0")
        other_row = ("other", *first_row[1:])
        aggregated_row = ("model", "1", "8", "2", "11", "1e-08", "30.0")
        cases = ((True, [aggregated_row, other_row]), (False, [first_row, second_row, other_row]))
        for aggregate, expected in cases:
            with self.subTest(aggregate=aggregate), tempfile.TemporaryDirectory() as temp_dir:
                path = os.path.join(temp_dir, "detected.tsv")
                hmm_results_to_detected_table(
                    [first, second, other], path, "q", "protein", "t", "protein", "hmmscan",
                    batch="batch", aggregate=aggregate,
                )
                with open(path, newline="") as stream:
                    reader = csv.DictReader(stream, delimiter="\t")
                    rows = [tuple(row[column] for column in columns) for row in reader]
                self.assertEqual(rows, expected)
