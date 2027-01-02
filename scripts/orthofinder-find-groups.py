#!/usr/bin/env python3
"""Find root orthogroups containing any of the supplied protein accessions."""

import argparse
import csv
import sys

from tangle import open_file_to_read


def find_groups(members_path, accessions):
    groups = set()
    found = set()
    with open_file_to_read(members_path) as source:
        rows = csv.reader(source, delimiter="\t", strict=True)
        header = next(rows, [])
        for column in ("Orthogroup", "Protein Accession"):
            if header.count(column) != 1:
                raise ValueError(f"{members_path}: expected exactly one {column!r} column")
        group_column = header.index("Orthogroup")
        accession_column = header.index("Protein Accession")
        if accessions:
            for row in rows:
                if len(row) != len(header):
                    raise ValueError(f"{members_path}:{rows.line_num}: expected {len(header)} fields")
                accession = row[accession_column]
                if accession in accessions:
                    groups.add(row[group_column])
                    found.add(accession)
    return groups, accessions - found


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("members_tsv", help="gene_tree_members.tsv")
    parser.add_argument("accessions", help="one protein accession per line, or - for stdin")
    args = parser.parse_args()

    try:
        with open_file_to_read(args.accessions) as source:
            accessions = {line.strip() for line in source if line.strip()}
        groups, missing = find_groups(args.members_tsv, accessions)
        for group in sorted(groups):
            print(group)
        for accession in sorted(missing):
            print(f"Protein accession {accession} not assigned to an OG", file=sys.stderr)
    except (OSError, ValueError, csv.Error) as error:
        parser.exit(1, f"{parser.prog}: {error}\n")


if __name__ == "__main__":
    main()
