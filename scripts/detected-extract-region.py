#!/usr/bin/env python3

import argparse
import sys

import duckdb

from tangle import open_file_to_read, open_file_to_write, unique_batch
from tangle.detected import DetectedTable
from tangle.models import CSVSource, Schema
from tangle.region_accession import format_region_accession


def positive_int(value):
    parsed = int(value)
    if parsed < 1:
        raise argparse.ArgumentTypeError("match count must be at least 1")
    return parsed


def nonnegative_int(value):
    parsed = int(value)
    if parsed < 0:
        raise argparse.ArgumentTypeError("merge limits must be nonnegative")
    return parsed


def _sql_string(value):
    return "'" + str(value).replace("'", "''") + "'"


def read_unique_fasta(path):
    sequences = {}
    accession = None
    parts = []

    def store():
        if accession is None:
            return
        if accession not in sequences:
            sequences[accession] = "".join(parts)

    with open_file_to_read(path) as stream:
        for raw_line in stream:
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith(">"):
                store()
                header = line[1:].strip()
                if not header:
                    raise ValueError("FASTA header has no accession")
                accession = header.split(None, 1)[0]
                parts = []
            else:
                if accession is None:
                    raise ValueError("FASTA sequence occurs before its first header")
                parts.append(line)
    store()
    return sequences


def find_match_regions(tsv, pfam_accession, *, include_hmm=False):
    accession = _sql_string(pfam_accession)
    version_prefix = _sql_string(f"{pfam_accession}.")
    filters = [
        f"(target_accession = {accession} OR starts_with(target_accession, {version_prefix}))"
    ]
    schema = Schema("__pfam_extract_region__" + unique_batch())
    schema.add_table(CSVSource(DetectedTable, tsv, load_filters=filters))
    schema.duckdb_load()
    try:
        hmm_columns = ", target_start, target_end" if include_hmm else ""
        rows = duckdb.execute(f"""
            SELECT DISTINCT query_accession, query_start, query_end{hmm_columns}
              FROM {schema.name}.{DetectedTable.name}
             ORDER BY query_accession, least(query_start, query_end),
                      greatest(query_start, query_end)
        """).fetchall()
    finally:
        schema.duckdb_drop()

    regions = {}
    for query_accession, query_start, query_end, *hmm in rows:
        left = min(query_start, query_end)
        right = max(query_start, query_end)
        regions.setdefault(query_accession, []).append((left, right, *hmm))
    return regions


def merge_regions(matches, max_protein_insertion, max_hmm_gap, max_hmm_overlap):
    """Yield each span with its first original index and whether it was merged."""
    previous_end = previous_hmm_end = None
    chain_index = chain_start = None
    merged = False
    for index, ((start, end), hmm_positions) in enumerate(sorted(matches.items()), 1):
        hmm_start = hmm_end = None
        if len(hmm_positions) == 1:
            candidate_start, candidate_end = next(iter(hmm_positions))
            if candidate_start is not None and candidate_end is not None:
                if 1 <= candidate_start <= candidate_end:
                    hmm_start, hmm_end = candidate_start, candidate_end

        if previous_hmm_end is not None and hmm_start is not None:
            insertion = start - previous_end - 1
            hmm_gap = hmm_start - previous_hmm_end - 1
            joins_previous = (
                1 <= insertion <= max_protein_insertion
                and -max_hmm_overlap <= hmm_gap <= max_hmm_gap
            )
        else:
            joins_previous = False

        if joins_previous:
            merged = True
        else:
            if chain_index is not None:
                yield chain_index, (chain_start, previous_end), merged
            chain_index, chain_start = index, start
            merged = False
        previous_end, previous_hmm_end = end, hmm_end

    if chain_index is not None:
        yield chain_index, (chain_start, previous_end), merged


def extract_regions(
    sequences, matches, pfam_accession, minimum, maximum, report=None,
    *, left_index=None, right_index=None, left_offset=0, right_offset=0,
    domain_only=False, merge=False, max_protein_insertion=150,
    max_hmm_gap=5, max_hmm_overlap=10,
):
    if minimum < 1 or maximum < 1:
        raise ValueError("match counts must be at least 1")
    if minimum > maximum:
        raise ValueError("minimum matches cannot exceed maximum matches")
    if domain_only and (left_index is not None or right_index is not None):
        raise ValueError("--domain-only cannot be combined with --left-index or --right-index")
    if merge and not domain_only:
        raise ValueError("--merge requires --domain-only")
    if min(max_protein_insertion, max_hmm_gap, max_hmm_overlap) < 0:
        raise ValueError("merge limits must be nonnegative")
    report = report or (lambda message: print(message, file=sys.stderr))
    extracted = {}

    for accession, sequence in sequences.items():
        hits = matches.get(accession, [])
        if merge:
            matches_by_span = {}
            for start, end, hmm_start, hmm_end in hits:
                matches_by_span.setdefault((start, end), set()).add((hmm_start, hmm_end))
            sequence_matches = sorted(matches_by_span)
        else:
            sequence_matches = sorted(hits)
        count = len(sequence_matches)
        if not minimum <= count <= maximum:
            report(
                f"Ignoring {accession}: expected {minimum}-{maximum} {pfam_accession} "
                f"matches, found {count}"
            )
            continue

        if any(index is not None and not 1 <= index <= count
               for index in (left_index, right_index)):
            report(
                f"Ignoring {accession}: domain indices {left_index}, {right_index} "
                f"must be between 1 and {count}"
            )
            continue

        if merge:
            regions = merge_regions(
                matches_by_span, max_protein_insertion, max_hmm_gap, max_hmm_overlap,
            )
        elif domain_only:
            regions = ((index, span, False) for index, span in enumerate(sequence_matches, 1))
        else:
            start = (sequence_matches[left_index - 1][0] if left_index is not None
                     else min(region[0] for region in sequence_matches))
            end = (sequence_matches[right_index - 1][1] if right_index is not None
                   else max(region[1] for region in sequence_matches))
            regions = [(1, (start, end), False)]

        for domain_index, (start, end), merged in regions:
            start += left_offset
            end += right_offset
            label = f"{accession} domain {domain_index}" if domain_only else accession
            if not (1 <= start <= len(sequence) and 1 <= end <= len(sequence)):
                report(
                    f"Ignoring {label}: match boundaries {start}-{end} are outside "
                    f"sequence length {len(sequence)}"
                )
                continue
            if start > end:
                report(f"Ignoring {label}: start {start} exceeds end {end}")
                continue

            record_id = format_region_accession(
                accession, pfam_accession, minimum, maximum,
                domain_index if domain_only else None,
            )
            if merged:
                record_id += "_merged"
            extracted[record_id] = sequence[start - 1:end]

    return extracted


def write_fasta(sequences, output):
    with open_file_to_write(output, "wt") as stream:
        for accession, sequence in sequences.items():
            stream.write(f">{accession}\n{sequence}\n")


def main(argv=None):
    parser = argparse.ArgumentParser(
        description="Extract FASTA regions spanning a required number of Pfam matches."
    )
    parser.add_argument("fasta", help="input protein FASTA")
    parser.add_argument("tsv", help="detected-table TSV containing Pfam matches")
    parser.add_argument("pfam_accession", help="Pfam accession, for example PF00023")
    parser.add_argument("minimum", type=positive_int, help="minimum match count (inclusive)")
    parser.add_argument("maximum", type=positive_int, help="maximum match count (inclusive)")
    parser.add_argument("output", help="output FASTA")
    parser.add_argument(
        "--domain-only", action="store_true",
        help="extract each matching domain separately after count filtering; applies offsets "
             "to each domain and cannot be combined with domain indices",
    )
    parser.add_argument(
        "--merge", action="store_true",
        help="with --domain-only, replace eligible adjacent hits with a single merged span",
    )
    parser.add_argument(
        "--max-protein-insertion", type=nonnegative_int, default=150,
        help="maximum intervening protein residues for a merge (minimum 1, default: 150)",
    )
    parser.add_argument(
        "--max-hmm-gap", type=nonnegative_int, default=5,
        help="maximum missing HMM positions for a merge (default: 5)",
    )
    parser.add_argument(
        "--max-hmm-overlap", type=nonnegative_int, default=10,
        help="maximum overlapping HMM positions for a merge (default: 10)",
    )
    parser.add_argument(
        "--left-index", type=int,
        help="1-based domain index in sequence order for the start (default: earliest start)",
    )
    parser.add_argument(
        "--right-index", type=int,
        help="1-based domain index in sequence order for the end (default: latest end)",
    )
    parser.add_argument(
        "--left-offset", type=int, default=0,
        help="signed residue offset added to the selected start (default: 0)",
    )
    parser.add_argument(
        "--right-offset", type=int, default=0,
        help="signed residue offset added to the selected inclusive end (default: 0)",
    )
    args = parser.parse_args(argv)

    if args.minimum > args.maximum:
        parser.error("minimum matches cannot exceed maximum matches")
    if args.domain_only and (args.left_index is not None or args.right_index is not None):
        parser.error("--domain-only cannot be combined with --left-index or --right-index")
    if args.merge and not args.domain_only:
        parser.error("--merge requires --domain-only")

    sequences = read_unique_fasta(args.fasta)
    matches = find_match_regions(args.tsv, args.pfam_accession, include_hmm=args.merge)
    extracted = extract_regions(
        sequences,
        matches,
        args.pfam_accession,
        args.minimum,
        args.maximum,
        left_index=args.left_index,
        right_index=args.right_index,
        left_offset=args.left_offset,
        right_offset=args.right_offset,
        domain_only=args.domain_only,
        merge=args.merge,
        max_protein_insertion=args.max_protein_insertion,
        max_hmm_gap=args.max_hmm_gap,
        max_hmm_overlap=args.max_hmm_overlap,
    )
    write_fasta(extracted, args.output)
    return 0


if __name__ == "__main__":
    sys.exit(main())
