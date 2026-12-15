"""Aggregate Trinity counts by the RNA and protein accessions they support."""

import argparse
from collections import defaultdict
import csv
from decimal import Decimal, InvalidOperation
import os
import sys

from tangle import open_file_to_read
from tangle.defaults import Defaults


SAMPLE_COLUMNS = ("experiment_id", "genome_accession", "cohort", "timepoint", "sample")
OUTPUT_COLUMNS = (
    "experiment_id", "genome_accession", "rna_accession", "protein_accession",
    "total_count_across_conditions_and_samples",
)


def read_alignments(path):
    primaries = {}
    secondary_scores = {}
    with open_file_to_read(path) as source:
        for line_number, line in enumerate(source, 1):
            if line.startswith("@") or not line.strip():
                continue
            fields = line.rstrip("\r\n").split("\t")
            try:
                query, flag, reference, _, mapq = fields[:5]
                flag, mapq = int(flag), int(mapq)
                if len(fields) < 11 or not 0 <= mapq <= 255:
                    raise ValueError
                if flag & (0x4 | 0x800) or reference == "*":
                    continue
                scores = {
                    tag[:2]: int(tag[5:]) for tag in fields[11:]
                    if tag.startswith(("AS:i:", "XS:i:"))
                }
            except ValueError:
                raise ValueError(f"{path}:{line_number}: invalid SAM record") from None

            score = scores.get("AS")
            if flag & 0x100:
                if score is not None:
                    secondary_scores[query] = max(secondary_scores.get(query, score), score)
                continue
            if query in primaries:
                raise ValueError(f"{path}:{line_number}: multiple primary alignments for {query}")
            primaries[query] = reference, mapq, score, scores.get("XS")
    return {
        query: (reference, mapq, score is not None and score in (alternate, secondary_scores.get(query)))
        for query, (reference, mapq, score, alternate) in primaries.items()
    }


def read_feature_links(path):
    annotated_rnas = set()
    mrna_pairs = set()
    cds_pairs = set()
    with open_file_to_read(path) as source:
        table = csv.DictReader(source, delimiter="\t")
        columns = ("# feature", "class", "product_accession", "related_accession")
        if not set(columns).issubset(table.fieldnames or ()):
            raise ValueError(f"{path}: missing NCBI feature table columns")
        for row in table:
            feature, feature_class, product, related = (row[column] for column in columns)
            if None in (feature, feature_class, product, related):
                raise ValueError(f"{path}:{table.line_num}: incomplete feature table row")
            if product and feature.lower().endswith("rna"):
                annotated_rnas.add(product)
                if feature == "mRNA" and related:
                    mrna_pairs.add((product, related))
            elif feature == "CDS" and feature_class == "with_protein" and product and related:
                cds_pairs.add((related, product))

    proteins_by_rna = defaultdict(set)
    for rna, protein in mrna_pairs | cds_pairs:
        proteins_by_rna[rna].add(protein)
    return annotated_rnas, proteins_by_rna, mrna_pairs ^ cds_pairs


def tally_counts(path, alignments, proteins_by_rna, genome_accession, min_mapq):
    totals = defaultdict(Decimal)
    seen_by_sample = defaultdict(set)
    matched_ids = set()
    tied_ids = set()
    filtered_ids = set()
    with open_file_to_read(path) as source:
        table = csv.DictReader(source, delimiter="\t")
        columns = (*SAMPLE_COLUMNS, "sequence_id", "sequence_type", "count")
        if not set(columns).issubset(table.fieldnames or ()):
            raise ValueError(f"{path}: missing required transcript-counts header columns")
        for row in table:
            if None in row or any(row[column] is None for column in columns):
                raise ValueError(f"{path}:{table.line_num}: invalid counts row width")
            query = row["sequence_id"]
            if row["sequence_type"] != "transcript" or query not in alignments:
                continue

            matched_ids.add(query)
            rna, mapq, tied = alignments[query]
            if not tied and (mapq == 255 or mapq < min_mapq):
                filtered_ids.add(query)
                continue
            if tied:
                tied_ids.add(query)

            sample = tuple(row[column] for column in SAMPLE_COLUMNS)
            seen = seen_by_sample[sample]
            if query in seen:
                raise ValueError(f"{path}:{table.line_num}: duplicate count for {query} in sample {sample}")
            seen.add(query)
            try:
                count = Decimal(row["count"])
                if not count.is_finite() or count < 0:
                    raise InvalidOperation
            except InvalidOperation:
                raise ValueError(f"{path}:{table.line_num}: invalid count for {query}") from None
            proteins = proteins_by_rna.get(rna, ())
            protein = next(iter(proteins)) if len(proteins) == 1 else ""
            totals[sample[0], genome_accession, rna, protein] += count

    print(f"Mapped Trinity IDs without transcript counts: {len(alignments.keys() - matched_ids)}", file=sys.stderr)
    print(f"Counted Trinity IDs with a reported score tie: {len(tied_ids)}", file=sys.stderr)
    print(f"Trinity IDs with counts excluded by MAPQ: {len(filtered_ids)}", file=sys.stderr)
    return totals


def mapq_cutoff(value):
    cutoff = int(value)
    if not 0 <= cutoff <= 254:
        raise argparse.ArgumentTypeError("MAPQ cutoff must be between 0 and 254")
    return cutoff


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sam", required=True, help="Bowtie 2 SAM for the clustered transcripts")
    parser.add_argument("--counts", required=True, help="Headed transcript-counts TSV")
    parser.add_argument(
        "--genome-accession", required=True,
        help="NCBI assembly accession to report and use for the default feature table path",
    )
    parser.add_argument("--feature-table", help="Override the cached NCBI feature table with a plain or gzip file")
    parser.add_argument(
        "--min-mapq", type=mapq_cutoff, default=10,
        help="Minimum MAPQ for alignments without a reported score tie (default: %(default)s)",
    )
    args = parser.parse_args()
    feature_table = args.feature_table
    if feature_table is None:
        if not os.environ.get("TANGLE_WORLD"):
            parser.error("set TANGLE_WORLD to locate the cached feature table or pass --feature-table")
        feature_table = Defaults.ncbi_genome_feature_table_path(args.genome_accession)
    if (args.sam, args.counts, feature_table).count("-") > 1:
        parser.error("at most one input can read from stdin")

    try:
        annotated_rnas, proteins_by_rna, unconfirmed_pairs = read_feature_links(feature_table)
        alignments = read_alignments(args.sam)
        totals = tally_counts(args.counts, alignments, proteins_by_rna, args.genome_accession, args.min_mapq)
    except (OSError, ValueError, csv.Error) as error:
        parser.exit(1, f"{error}\n")

    reported_rnas = {rna for _, _, rna, _ in totals}
    for rna in sorted(reported_rnas):
        proteins = proteins_by_rna.get(rna, ())
        if len(proteins) > 1:
            print(f"{rna} has multiple linked proteins: {', '.join(sorted(proteins))}", file=sys.stderr)
        elif rna not in annotated_rnas and not proteins:
            print(f"{rna} is missing from the feature table", file=sys.stderr)
    for rna, protein in sorted(unconfirmed_pairs):
        if rna in reported_rnas:
            print(f"{rna} and {protein} lack a reciprocal mRNA/CDS link", file=sys.stderr)

    writer = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    writer.writerow(OUTPUT_COLUMNS)
    for key, total in sorted(totals.items()):
        writer.writerow((*key, format(total, "f")))


if __name__ == "__main__":
    main()
