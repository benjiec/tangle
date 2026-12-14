#!/usr/bin/env python3

import argparse
import csv
from pathlib import Path
from tempfile import NamedTemporaryFile

from Bio import SeqIO

from tangle import open_file_to_read


def create_profile_tsv(fasta, output, profile):
    if fasta.resolve() == output.resolve() or (output.exists() and fasta.samefile(output)):
        raise ValueError(f"output refers to input file {fasta}")

    temporary = None
    try:
        with open_file_to_read(fasta) as source, NamedTemporaryFile(
            mode="w", encoding="utf-8", newline="", dir=output.parent, delete=False,
        ) as stream:
            temporary = Path(stream.name)
            writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
            writer.writerow(("Profile Name", "Protein Accession"))
            seen = set()
            for number, record in enumerate(SeqIO.parse(source, "fasta"), 1):
                accession = record.id
                if not accession:
                    raise ValueError(f"{fasta}: FASTA record {number} has no accession")
                if accession not in seen:
                    writer.writerow((profile, accession))
                    seen.add(accession)
        temporary.replace(output)
    finally:
        if temporary is not None:
            temporary.unlink(missing_ok=True)


def main(argv=None):
    parser = argparse.ArgumentParser(description="Create a profile membership TSV from a protein FASTA.")
    parser.add_argument("--profile", required=True, help="profile name to write on every row")
    parser.add_argument("input", type=Path, help="input protein FASTA")
    parser.add_argument("output", type=Path, help="output profile TSV")
    args = parser.parse_args(argv)
    if not args.profile.strip() or any(separator in args.profile for separator in "\t\r\n"):
        parser.error("--profile must be nonblank and cannot contain tabs or line breaks")
    try:
        create_profile_tsv(args.input, args.output, args.profile)
    except (OSError, ValueError) as error:
        parser.exit(1, f"{parser.prog}: {error}\n")


if __name__ == "__main__":
    main()
