#!/usr/bin/env python3

import argparse
import csv
import sys

import duckdb

from tangle.detected import DetectedTable


def main():
    parser = argparse.ArgumentParser(description="Emit DetectedTable rows for matching query accessions.")
    parser.add_argument("accession", help="Query accession, or - to read one accession per line from stdin")
    parser.add_argument("detected_tsv", help="Input DetectedTable TSV path")
    args = parser.parse_args()

    accession_lines = sys.stdin if args.accession == "-" else [args.accession]
    accessions = {line.strip() for line in accession_lines} - {""}
    fields = DetectedTable.fieldnames()
    projection = ", ".join(f'detected."{field}"' for field in fields)
    query = f"""
        SELECT {projection}
        FROM read_csv(?, delim = '\t', header = true, all_varchar = true) AS detected
        SEMI JOIN unnest(?::VARCHAR[]) AS requested(accession)
            ON detected.query_accession = requested.accession
    """

    with duckdb.connect() as connection:
        result = connection.execute(query, [args.detected_tsv, sorted(accessions)])
        writer = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
        writer.writerow(fields)
        while rows := result.fetchmany(8192):
            writer.writerows(rows)


if __name__ == "__main__":
    main()
