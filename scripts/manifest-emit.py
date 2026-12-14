import argparse
import csv

from tangle import open_file_to_read
from tangle.defaults import Defaults
from tangle.manifest import ManifestTable
from tangle.sequence import read_fasta_as_dict


def matching_rows(rows, fasta_ids):
    exact_matches = set()
    candidates = []
    for row in rows:
        accession = row["sequence_accession"]
        qualified = f"{row['sequence_database']}|{accession}"
        if accession in fasta_ids:
            exact_matches.add(accession)
            candidates.append((row, None))
        elif qualified in fasta_ids:
            candidates.append((row, qualified))

    # A literal accession anywhere in the manifest takes precedence.
    for row, qualified in candidates:
        if qualified not in exact_matches:
            yield row


def main():
    parser = argparse.ArgumentParser(description="Write matching area sequence manifest rows to stdout.")
    parser.add_argument("fasta", help="Input FASTA with accession or database|accession IDs")
    args = parser.parse_args()

    manifest_path = Defaults.area_sequence_manifest_tsv()
    fasta_ids = set(read_fasta_as_dict(args.fasta))
    with open_file_to_read(manifest_path) as source:
        rows = csv.DictReader(source, delimiter="\t")
        ManifestTable.write_tsv("-", matching_rows(rows, fasta_ids))


if __name__ == "__main__":
    main()
