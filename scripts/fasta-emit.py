import argparse

from tangle import open_file_to_read
from tangle.sequence import read_fasta_as_dict, write_fasta_from_dict


def cluster_accessions(source, path, header, protein):
    representative_index = header.index("Cluster Repr")
    member_index = header.index("Cluster Member")
    if protein and "Protein Accession" not in header:
        raise ValueError(f"{path}:1: --protein requires a Protein Accession column")
    if len(set(header)) != len(header):
        raise ValueError(f"{path}:1: duplicate cluster TSV column names")
    if protein:
        protein_index = header.index("Protein Accession")

    representatives = {}
    proteins_by_representative = {}
    for line_number, line in enumerate(source, 2):
        fields = line.rstrip("\r\n").split("\t")
        if len(fields) != len(header):
            raise ValueError(f"{path}:{line_number}: expected {len(header)} tab-separated columns")
        representative = fields[representative_index]
        member = fields[member_index]
        if not representative.strip() or not member.strip():
            raise ValueError(f"{path}:{line_number}: empty Cluster Repr or Cluster Member")
        representatives[representative] = None
        if protein and representative == member:
            accession = fields[protein_index]
            if not accession.strip():
                raise ValueError(f"{path}:{line_number}: empty Protein Accession for {representative!r}")
            if proteins_by_representative.setdefault(representative, accession) != accession:
                raise ValueError(
                    f"{path}:{line_number}: conflicting Protein Accession values for {representative!r}"
                )

    if not protein:
        return representatives
    for representative in representatives:
        if representative not in proteins_by_representative:
            raise ValueError(f"{path}: missing representative row for {representative!r}")
    return dict.fromkeys(proteins_by_representative[representative] for representative in representatives)


def select_list_sequences(sequences, identifiers, prefix_with_underscore):
    if not prefix_with_underscore:
        return {accession: sequence for accession, sequence in sequences.items() if accession in identifiers}

    return {
        accession: sequences[accession]
        for accession in sorted(sequences)
        if any(accession[:index] in identifiers for index, character in enumerate(accession) if character == "_")
    }


def main(argv=None):
    parser = argparse.ArgumentParser(
        description="Emit FASTA records selected by an ID list or the representatives in a cluster TSV."
    )
    parser.add_argument("fasta_file")
    parser.add_argument("identifier_file", help="one ID per line or a headered cluster TSV")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--prefix-with-underscore", action="store_true", help="match prefixes from an ID list")
    mode.add_argument("--protein", action="store_true", help="select the protein accessions of cluster representatives")
    args = parser.parse_args(argv)

    try:
        with open_file_to_read(args.identifier_file) as source:
            first_line = next(source, None)
            header = (first_line or "").rstrip("\r\n").split("\t")
            is_cluster_tsv = "Cluster Repr" in header and "Cluster Member" in header
            if is_cluster_tsv:
                if args.prefix_with_underscore:
                    parser.error("--prefix-with-underscore requires an ID list")
                identifiers = cluster_accessions(source, args.identifier_file, header, args.protein)
            else:
                if args.protein:
                    parser.error("--protein requires a TSV with Cluster Repr and Cluster Member columns")
                identifiers = {line.strip() for line in source}
                if first_line is not None:
                    identifiers.add(first_line.strip())

        sequences = read_fasta_as_dict(args.fasta_file, preserve_full_accession=not is_cluster_tsv)
        if is_cluster_tsv:
            selected = {}
            for accession in identifiers:
                if accession not in sequences:
                    raise ValueError(f"{args.fasta_file}: missing FASTA accession {accession!r}")
                selected[accession] = sequences[accession]
        else:
            selected = select_list_sequences(sequences, identifiers, args.prefix_with_underscore)
        write_fasta_from_dict(selected, "-")
    except (OSError, ValueError) as error:
        parser.exit(1, f"{parser.prog}: {error}\n")


if __name__ == "__main__":
    main()
