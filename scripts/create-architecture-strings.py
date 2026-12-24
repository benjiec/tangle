#!/usr/bin/env python3

import argparse
from collections import defaultdict
import csv
from itertools import chain, groupby, islice
from pathlib import Path
import re


MANIFEST_COLUMNS = ("sequence_accession", "sequence_database", "sequence_length")
HIT_COLUMNS = ("query_accession", "query_database", "target_accession", "query_start", "query_end")


def read_tsv(path, columns):
    with path.open(encoding="utf-8-sig", newline="") as source:
        reader = csv.DictReader(source, delimiter="\t")
        missing = set(columns).difference(reader.fieldnames or ())
        if missing:
            raise ValueError(f"{path}: missing columns: {', '.join(sorted(missing))}")
        for row in reader:
            location = f"{path}:{reader.line_num}"
            values = tuple(row[column] for column in columns)
            for column, value in zip(columns, values):
                if value is None or not value.strip():
                    raise ValueError(f"{location}: empty {column}")
            yield location, values


def read_pfam_names(path):
    names = {}
    columns = ("Pfam ID", "Name1", "Name2")
    with path.open(encoding="utf-8-sig", newline="") as source:
        reader = csv.reader(source, delimiter="\t")
        first = next((row for row in reader if row), None)
        if first is None:
            return names
        if "Pfam ID" in first:
            missing = set(columns).difference(first)
            if missing:
                raise ValueError(f"{path}: missing columns: {', '.join(sorted(missing))}")
            indices = tuple(first.index(column) for column in columns)
            rows = reader
        else:
            indices = (0, 2, 3)
            rows = chain((first,), reader)
        for row in rows:
            if not row:
                continue
            if len(row) <= max(indices) or not row[indices[0]].strip():
                raise ValueError(f"{path}:{reader.line_num}: expected Pfam ID, Name1, and Name2")
            pfam_id, name1, name2 = (row[index].strip() for index in indices)
            names[pfam_id] = (name2 or name1).replace("-", "_") or pfam_id
    return names


def read_manifest(path):
    manifest = []
    for location, (accession, database, length_text) in read_tsv(path, MANIFEST_COLUMNS):
        try:
            length = int(length_text)
        except ValueError:
            raise ValueError(f"{location}: invalid sequence_length {length_text!r}") from None
        if length < 0:
            raise ValueError(f"{location}: sequence_length must be nonnegative")
        manifest.append(((accession, database), length))
    return manifest


def read_hits(path, sequence_lengths, names):
    hits = defaultdict(list)
    for location, (accession, database, target, start_text, end_text) in read_tsv(path, HIT_COLUMNS):
        key = (accession, database)
        if key not in sequence_lengths:
            continue
        try:
            start, end = int(start_text), int(end_text)
        except ValueError:
            raise ValueError(f"{location}: invalid query coordinates {start_text!r}, {end_text!r}") from None
        length = sequence_lengths[key]
        if not 1 <= start <= end <= length:
            raise ValueError(f"{location}: query coordinates {start}-{end} outside 1-{length} for {accession}")
        pfam_id = target.partition(".")[0]
        hits[key].append((start, end, names.get(pfam_id, pfam_id)))
    return {key: nonredundant_domains(domains) for key, domains in hits.items()}


def nonredundant_domains(domains):
    kept = []
    for start, end, name in sorted(domains, key=lambda domain: (domain[0] - domain[1], domain[0])):
        length = end - start + 1
        # The candidate is no longer than any kept hit, so only its fraction is needed.
        if any(
            5 * (min(end, kept_end) - max(start, kept_start) + 1) > 4 * length
            for kept_start, kept_end, _ in kept
        ):
            continue
        kept.append((start, end, name))
    return sorted(kept, key=lambda domain: (domain[0], domain[1]))


def collapse_repeats(names):
    ank_repeat = "Ank[xN]"
    normalized = (ank_repeat if re.fullmatch(r"Ank_[0-9]+", name) else name for name in names)
    for name, run in groupby(normalized):
        if name == ank_repeat:
            yield name
            continue
        first_three = list(islice(run, 3))
        if len(first_three) == 3:
            yield f"{name}[xN]"
        else:
            yield from first_three


def architecture_string(length, domains, terminal_gap):
    parts = []
    if domains:
        if domains[0][0] - 1 >= terminal_gap:
            parts.append("[L]")
        parts.extend(collapse_repeats(name for _, _, name in domains))
        if length - domains[-1][1] >= terminal_gap:
            parts.append("[T]")
    return "-".join(parts)


def main(argv=None):
    parser = argparse.ArgumentParser(
        description="Create Pfam architecture strings for a sequence manifest.",
        epilog="Process longer hits first and discard hits that overlap a retained hit by more "
               "than 80% of the shorter span. Break equal-length ties by earlier start, then input order.",
    )
    parser.add_argument("manifest", type=Path, help="sequence manifest TSV")
    parser.add_argument("detected_tsv", type=Path, help="Pfam DetectedTable TSV with 1-based inclusive query coordinates")
    parser.add_argument("pfam_clans", type=Path, help="Pfam-A.clans.tsv, with or without a header")
    parser.add_argument("output", type=Path, help="output architecture TSV")
    parser.add_argument("--terminal-gap", type=int, default=20, help="minimum terminal gap in amino acids (default: %(default)s)")
    args = parser.parse_args(argv)
    if args.terminal_gap < 0:
        parser.error("--terminal-gap must be nonnegative")

    try:
        for source in (args.manifest, args.detected_tsv, args.pfam_clans):
            if args.output.resolve() == source.resolve() or (
                args.output.exists() and source.exists() and args.output.samefile(source)
            ):
                raise ValueError(f"output refers to input file {source}")
        manifest = read_manifest(args.manifest)
        sequence_lengths = {}
        for key, length in manifest:
            if sequence_lengths.setdefault(key, length) != length:
                raise ValueError(f"{args.manifest}: conflicting lengths for {key[0]} in {key[1]}")
        names = read_pfam_names(args.pfam_clans)
        hits = read_hits(args.detected_tsv, sequence_lengths, names)
        with args.output.open("w", encoding="utf-8", newline="") as destination:
            writer = csv.writer(destination, delimiter="\t", lineterminator="\n")
            writer.writerow(("sequence_accession", "architecture_string"))
            for key, length in manifest:
                writer.writerow((key[0], architecture_string(length, hits.get(key, ()), args.terminal_gap)))
    except (OSError, ValueError, csv.Error) as error:
        parser.exit(1, f"{parser.prog}: {error}\n")


if __name__ == "__main__":
    main()
