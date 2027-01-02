#!/usr/bin/env python3
"""Emit the exported OrthoFinder TSV rows for selected root orthogroups."""

import argparse
import csv
from pathlib import Path
from tempfile import TemporaryDirectory

from tangle import open_file_to_read


def filter_table(input_path, output_path, groups):
    with open_file_to_read(input_path) as source, output_path.open("w", encoding="utf-8", newline="") as output:
        rows = csv.reader(source, delimiter="\t", strict=True)
        header = next(rows, [])
        if header.count("Orthogroup") != 1:
            raise ValueError(f"{input_path}: expected exactly one 'Orthogroup' column")
        group_column = header.index("Orthogroup")
        writer = csv.writer(output, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        if groups:
            for row in rows:
                if len(row) != len(header):
                    raise ValueError(f"{input_path}:{rows.line_num}: expected {len(header)} fields")
                if row[group_column] in groups:
                    writer.writerow(row)


def emit(results_dir, groups, output_dir, *, with_protein_pairs=False):
    reuse_output = output_dir.is_dir()
    if not reuse_output and (output_dir.exists() or output_dir.is_symlink()):
        raise ValueError(f"Output path is not a directory: {output_dir}")
    filenames = ["gene_tree_members.tsv"]
    tree_tables = ("gene_trees.tsv", "protein_parent_nodes.tsv")
    if any((results_dir / filename).exists() for filename in tree_tables):
        filenames.extend(tree_tables)
    if with_protein_pairs:
        filenames.append("protein_pairs.tsv")

    staging_parent = output_dir if reuse_output else output_dir.parent
    staging_parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix=".orthofinder-emit-", dir=staging_parent) as temporary:
        staged_output = Path(temporary) / "tables"
        staged_output.mkdir()
        for filename in filenames:
            filter_table(results_dir / filename, staged_output / filename, groups)
        if reuse_output:
            for filename in filenames:
                target = output_dir / filename
                if target.is_dir():
                    raise ValueError(f"Cannot replace a directory with a filtered TSV: {target}")
            for filename in filenames:
                (staged_output / filename).replace(output_dir / filename)
        else:
            staged_output.rename(output_dir)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("results_dir", type=Path, help="directory containing the exported TSVs")
    parser.add_argument("groups", help="one orthogroup ID per line, or - for stdin")
    parser.add_argument("output_dir", type=Path, help="directory to write or replace the filtered TSVs")
    parser.add_argument("--with-protein-pairs", action="store_true",
                        help="also filter protein_pairs.tsv")
    args = parser.parse_args()

    try:
        with open_file_to_read(args.groups) as source:
            groups = {line.strip() for line in source if line.strip()}
        emit(args.results_dir, groups, args.output_dir, with_protein_pairs=args.with_protein_pairs)
    except (OSError, ValueError, csv.Error) as error:
        parser.exit(1, f"{parser.prog}: {error}\n")


if __name__ == "__main__":
    main()
