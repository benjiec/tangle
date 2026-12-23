#!/usr/bin/env python3

import argparse
import sys

from Bio import SeqIO

from tangle import open_file_to_read, open_file_to_write


def write_unique_sequences(input_fasta, output_fasta, *, by_accession_only=False):
    seen = set()
    with (
        open_file_to_read(input_fasta) as input_f,
        open_file_to_write(output_fasta, "wt") as output_f,
    ):
        for record in SeqIO.parse(input_f, "fasta"):
            sequence = str(record.seq)
            key = record.id if by_accession_only else sequence
            if key in seen:
                continue
            seen.add(key)
            output_f.write(f">{record.id}\n{sequence}\n")


def main(argv=None):
    parser = argparse.ArgumentParser()
    parser.add_argument("input_fasta")
    parser.add_argument("output_fasta")
    parser.add_argument(
        "--by-accession-only",
        action="store_true",
        help="Keep the first record for each accession, even if sequences are identical.",
    )
    args = parser.parse_args(argv)

    write_unique_sequences(
        args.input_fasta, args.output_fasta, by_accession_only=args.by_accession_only
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
