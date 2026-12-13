import argparse
import csv
from pathlib import Path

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
    parser = argparse.ArgumentParser(description="Subset the area sequence manifest by FASTA ID.")
    parser.add_argument("fasta", help="Input FASTA with accession or database|accession IDs")
    parser.add_argument("--output", required=True, help="Output manifest (.tsv or .tsv.gz)")
    args = parser.parse_args()

    manifest_path = Defaults.area_sequence_manifest_tsv()
    output_path = Path(args.output)
    if args.output != "-" and output_path.exists():
        for source in (args.fasta, manifest_path):
            if source != "-" and output_path.samefile(source):
                parser.error("--output must differ from both input files")

    fasta_ids = set(read_fasta_as_dict(args.fasta))
    with open_file_to_read(manifest_path) as source:
        rows = csv.DictReader(source, delimiter="\t")
        ManifestTable.write_tsv(args.output, matching_rows(rows, fasta_ids))


if __name__ == "__main__":
    main()
