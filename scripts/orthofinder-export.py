#!/usr/bin/env python3
"""Export gene trees, protein parents, memberships, and pairs from OrthoFinder 3.2."""

import argparse
import csv
import gzip
import heapq
import io
import shutil
import sys
from collections import Counter, defaultdict
from contextlib import nullcontext
from itertools import groupby, product
from pathlib import Path
from tempfile import TemporaryDirectory

from Bio import Phylo


TREE_COLUMNS = ("Orthogroup", "Gene Tree Node", "Parent Gene Tree Node", "Is Duplication")
PROTEIN_PARENT_COLUMNS = ("Protein Accession", "Genome Accession", "Orthogroup", "Protein Parent Node")
MEMBERSHIP_COLUMNS = (
    "Orthogroup", "Gene Tree Node", "Parent Gene Tree Node", "Protein Accession",
    "Genome Accession", "Protein Parent Node", "Is Duplication",
)
PAIR_COLUMNS = (
    "Pair ID", "Orthogroup", "MRCA Gene Tree Node", "Protein Accession",
    "Genome Accession", "Relationship",
)
GROUP_TABLE = "Orthogroups/Orthogroups.tsv"
TREE_FILE = "Resolved_Gene_Trees/Resolved_Gene_Trees.txt"
DUPLICATION_TABLE = "Gene_Duplication_Events/Duplications.tsv"


def tsv_rows(path):
    open_file = gzip.open if path.suffix == ".gz" else open
    with open_file(path, "rt", encoding="utf-8", newline="") as stream:
        for line in stream:
            if line.strip():
                yield line.rstrip("\r\n").split("\t")


def proteins(cell):
    return (accession.strip() for accession in cell.split(",") if accession.strip())


def members(genomes, cells):
    return tuple((genome, protein) for genome, cell in zip(genomes, cells)
                 for protein in proteins(cell))


def checked_records(path, records, selected):
    previous = ""
    last_selected = max(selected, default=None)
    for group, kind, data in records:
        if group < previous:
            raise ValueError(f"{path}: orthogroups are out of order at {group}")
        previous = group
        if last_selected is not None and group > last_selected:
            break
        if not selected or group in selected:
            yield group, kind, data


def table_records(path, kind, selected):
    rows = tsv_rows(path)
    header = next(rows, [])
    prefixes = {
        "group": ["Orthogroup"],
        "duplication": ["Orthogroup", "Species Tree Node", "Gene Tree Node"],
        "ortholog": ["Orthogroup", "Species"],
    }
    prefix = prefixes[kind]
    if header[:len(prefix)] != prefix or (kind == "ortholog" and len(header) != 4):
        raise ValueError(f"{path}: unexpected {kind} header")

    def records():
        for row in rows:
            if len(row) != len(header):
                raise ValueError(f"{path}: unexpected number of fields in row {row[0]}")
            if kind == "group":
                yield row[0], kind, (header[1:], row[1:])
            elif kind == "duplication":
                yield row[0], kind, row[2]
            else:
                yield row[0], kind, (header[2], row[1], row[2], row[3])

    yield from checked_records(path, records(), selected)


def tree_records(path, selected):
    with path.open(encoding="utf-8") as stream:
        def records():
            for line in stream:
                if line.strip():
                    group, separator, newick = line.partition(":")
                    if not separator:
                        raise ValueError(f"{path}: missing orthogroup separator")
                    yield group.strip(), "tree", newick.strip()

        yield from checked_records(path, records(), selected)


def group_inputs(results, selected, *, with_pairs):
    streams = [
        table_records(results / GROUP_TABLE, "group", selected),
        tree_records(results / TREE_FILE, selected),
        table_records(results / DUPLICATION_TABLE, "duplication", selected),
    ]
    if with_pairs:
        ortholog_paths = sorted((results / "Orthologs").glob("*.tsv.gz"))
        if not ortholog_paths:
            raise ValueError("Expected Orthologs/*.tsv.gz in the results directory")
        streams.extend(table_records(path, "ortholog", selected) for path in ortholog_paths)
    for group, records in groupby(heapq.merge(*streams, key=lambda record: record[0]),
                                  key=lambda record: record[0]):
        data = defaultdict(list)
        for _, kind, payload in records:
            data[kind].append(payload)
        if len(data["group"]) != 1 or len(data["tree"]) > 1:
            raise ValueError(f"{group}: expected one final orthogroup row and at most one tree")
        yield group, data


def tree_nodes(group, newick, entries, *, with_pairs):
    """Return internal nodes and tip parents, with child memberships for pairs."""
    root = Phylo.read(io.StringIO(newick), "newick").root
    parents = {root: None}
    preorder = []
    stack = [root]
    while stack:
        node = stack.pop()
        preorder.append(node)
        for child in node.clades:
            parents[child] = node
        stack.extend(reversed(node.clades))

    labels = {}
    for number, node in enumerate(preorder):
        if node.clades:
            labels[node] = node.name or f"unlabeled_{number}"
    if len(set(labels.values())) != len(labels):
        raise ValueError(f"{group}: duplicate internal gene-tree node IDs")

    # Generate the exact OrthoFinder names from the final table, avoiding
    # ambiguous prefix splitting and preserving the input assembly identifier.
    tree_ids = defaultdict(set)
    accession_ids = defaultdict(set)
    for index, (genome, protein) in enumerate(entries):
        tree_ids[f"{genome.replace('.', '_')}_{protein}"].add(index)
        accession_ids[protein].add(index)

    descendants = {}
    protein_parents = {}
    internals = []
    for node in reversed(preorder):
        parent = labels.get(parents[node], "")
        if node.clades:
            children = ()
            if with_pairs:
                children = tuple(descendants.pop(child) for child in node.clades)
                descendants[node] = tuple(index for child in children for index in child)
            internals.append((labels[node], parent, children))
        else:
            matches = tree_ids.get(node.name) or accession_ids.get(node.name, ())
            if len(matches) != 1:
                raise ValueError(f"{group}: could not uniquely map tree tip {node.name!r}")
            index = next(iter(matches))
            if index in protein_parents:
                raise ValueError(f"{group}: repeated tree tip {node.name!r}")
            if with_pairs:
                descendants[node] = (index,)
            protein_parents[index] = parent
    if len(protein_parents) != len(entries):
        raise ValueError(f"{group}: tree tips and final orthogroup members differ")
    return internals, protein_parents


def ortholog_masks(group, rows, index):
    """Represent each protein's reported orthologs as a compact bit set."""
    bits = [1 << i for i in range(len(index))]
    masks = [0] * len(index)
    for genome_a, genome_b, cell_a, cell_b in rows:
        try:
            side_a = [index[genome_a, protein] for protein in proteins(cell_a)]
            side_b = [index[genome_b, protein] for protein in proteins(cell_b)]
        except KeyError as error:
            raise ValueError(f"{group}: ortholog entry outside the final group: {error}") from error
        mask_a = 0
        mask_b = 0
        for i in side_a:
            mask_a |= bits[i]
        for i in side_b:
            mask_b |= bits[i]
        for i in side_a:
            masks[i] |= mask_b
        for i in side_b:
            masks[i] |= mask_a
    return masks, bits


def pairs_at_node(children):
    for i, left in enumerate(children):
        for right in children[i + 1:]:
            yield from product(left, right)


def write_group(group, data, tree_writer, protein_parent_writer, pair_writer, stats):
    genomes, cells = data["group"][0]
    entries = sorted(members(genomes, cells))
    index = {entry: i for i, entry in enumerate(entries)}
    if len(index) != len(entries):
        raise ValueError(f"{group}: duplicate protein accession within an input genome")
    if data["tree"]:
        nodes, protein_parents = tree_nodes(group, data["tree"][0], entries,
                                            with_pairs=pair_writer is not None)
        # The parser visits tips in reverse Newick order.
        protein_order = reversed(protein_parents)
        stats["resolved trees"] += 1
    else:
        nodes = []
        protein_parents = {}
        protein_order = range(len(entries))

    duplications = set(data["duplication"])
    missing = duplications - {node for node, _, _ in nodes}
    if missing:
        raise ValueError(f"{group}: duplication nodes absent from resolved tree: {', '.join(sorted(missing))}")

    for i in protein_order:
        genome, protein = entries[i]
        protein_parent_writer.writerow((protein, genome, group, protein_parents.get(i, "")))
    for node, parent, _ in nodes:
        tree_writer.writerow((group, node, parent, "1" if node in duplications else "0"))

    if pair_writer is None:
        return
    if not data["tree"]:
        # Keep pairs for small groups even without a tree.
        nodes = [("", "", tuple((i,) for i in range(len(entries))))]
    write_pairs(group, nodes, entries, index, duplications, data["ortholog"], pair_writer, stats)


def write_pairs(group, nodes, entries, index, duplications, orthologs, pair_writer, stats):
    masks, bits = ortholog_masks(group, orthologs, index)
    pair_number = 0
    for node, _, children in nodes:
        duplication = node in duplications
        conflicts = 0
        for left, right in pairs_at_node(children):
            if left > right:
                left, right = right, left
            genome_a, protein_a = entries[left]
            genome_b, protein_b = entries[right]
            if masks[left] & bits[right]:
                relationship = "conflict" if duplication else "ortholog"
                conflicts += duplication
            else:
                relationship = "paralog" if duplication else "unclassified"
            pair_number += 1
            pair_id = f"{group}:{pair_number}"
            pair_writer.writerow((pair_id, group, node, protein_a, genome_a, relationship))
            pair_writer.writerow((pair_id, group, node, protein_b, genome_b, relationship))
        stats["conflicting protein pairs"] += conflicts
        if conflicts and stats["reported conflict examples"] < 5:
            print(f"{group} {node}: {conflicts:,} pair(s) have both an ortholog call "
                  "and a duplication at the MRCA", file=sys.stderr)
            stats["reported conflict examples"] += 1

    stats["protein pairs"] += pair_number


def write_memberships(tree_path, protein_parent_path, membership_path):
    """Rebuild memberships from the two exported TSVs, one orthogroup at a time."""
    row_count = 0
    with tree_path.open(encoding="utf-8", newline="") as trees, \
         protein_parent_path.open(encoding="utf-8", newline="") as protein_parents, \
         membership_path.open("w", encoding="utf-8", newline="") as memberships:
        def orthogroup(row):
            return row["Orthogroup"]

        tree_groups = groupby(csv.DictReader(trees, delimiter="\t"), key=orthogroup)
        protein_groups = groupby(csv.DictReader(protein_parents, delimiter="\t"), key=orthogroup)
        writer = csv.writer(memberships, delimiter="\t", lineterminator="\n")
        writer.writerow(MEMBERSHIP_COLUMNS)
        tree_group, tree_rows = next(tree_groups, (None, ()))
        for group, protein_rows in protein_groups:
            nodes = {}
            if group == tree_group:
                nodes = {row["Gene Tree Node"]: (row["Parent Gene Tree Node"], row["Is Duplication"])
                         for row in tree_rows}
                tree_group, tree_rows = next(tree_groups, (None, ()))

            descendants = defaultdict(list)
            for row in protein_rows:
                parent = row["Protein Parent Node"]
                protein = (row["Protein Accession"], row["Genome Accession"], parent)
                if not parent:
                    descendants[""].append(protein)
                node = parent
                while node:
                    descendants[node].append(protein)
                    node, _ = nodes[node]

            for node, (parent, duplication) in nodes.items():
                for protein in descendants[node]:
                    writer.writerow((group, node, parent, *protein, duplication))
                    row_count += 1
            for protein in descendants[""]:
                writer.writerow((group, "", "", *protein, ""))
                row_count += 1
    return row_count


def scan_groups(results, selected, *, count_pairs):
    groups = set()
    pair_count = minimum_bytes = 0
    for group, _, (genomes, cells) in table_records(results / GROUP_TABLE, "group", selected):
        groups.add(group)
        if not count_pairs:
            continue
        entries = members(genomes, cells)
        size = len(entries)
        pairs = size * (size - 1) // 2
        pair_count += pairs
        # Each protein appears in size-1 rows. Each pair contributes two rows
        # with a group ID, a pair ID (group, colon, at least one digit), and
        # five tabs and a newline. Leave the MRCA and relationship fields out
        # of the lower bound.
        minimum_bytes += 2 * pairs * (2 * len(group.encode()) + 8)
        minimum_bytes += max(0, size - 1) * sum(
            len(genome.encode()) + len(protein.encode()) for genome, protein in entries
        )
    if selected - groups:
        raise ValueError(f"Unknown orthogroup(s): {', '.join(sorted(selected - groups))}")
    return len(groups), pair_count, minimum_bytes


def estimate(results, selected):
    group_count, pair_count, minimum_bytes = scan_groups(results, selected, count_pairs=True)
    gib = 1024 ** 3
    mib = 1024 ** 2
    size_label = (f"{minimum_bytes / gib:.2f} GiB" if minimum_bytes >= gib
                  else f"{minimum_bytes / mib:.2f} MiB")
    print(f"{group_count:,} orthogroups, {pair_count:,} protein pairs ({2 * pair_count:,} rows). "
          f"Pair TSV alone: at least {size_label} "
          f"before MRCA and relationship fields.", file=sys.stderr)
    return minimum_bytes


def export(results, output, selected, *, with_pairs=False):
    reuse_output = output.is_dir()
    if not reuse_output and (output.exists() or output.is_symlink()):
        raise ValueError(f"Output path is not a directory: {output}")
    minimum_bytes = None
    if with_pairs:
        minimum_bytes = estimate(results, selected)
    else:
        scan_groups(results, selected, count_pairs=False)
    staging_parent = output if reuse_output else output.parent
    staging_parent.mkdir(parents=True, exist_ok=True)
    if minimum_bytes is not None and minimum_bytes >= shutil.disk_usage(staging_parent).free:
        raise ValueError("Insufficient free space for the pair TSV. Select fewer groups or another output location.")

    stats = Counter()
    with TemporaryDirectory(prefix=".orthofinder-export-", dir=staging_parent) as temporary:
        staged_output = Path(temporary) / "tables"
        staged_output.mkdir()
        tree_path = staged_output / "gene_trees.tsv"
        protein_parent_path = staged_output / "protein_parent_nodes.tsv"
        pair_path = staged_output / "protein_pairs.tsv"
        with (pair_path.open("w", encoding="utf-8", newline="") if with_pairs else nullcontext()) as pairs, \
             tree_path.open("w", encoding="utf-8", newline="") as trees, \
             protein_parent_path.open("w", encoding="utf-8", newline="") as protein_parents:
            tree_writer = csv.writer(trees, delimiter="\t", lineterminator="\n")
            protein_parent_writer = csv.writer(protein_parents, delimiter="\t", lineterminator="\n")
            tree_writer.writerow(TREE_COLUMNS)
            protein_parent_writer.writerow(PROTEIN_PARENT_COLUMNS)
            pair_writer = None
            if pairs is not None:
                pair_writer = csv.writer(pairs, delimiter="\t", lineterminator="\n")
                pair_writer.writerow(PAIR_COLUMNS)
            for group, data in group_inputs(results, selected, with_pairs=with_pairs):
                write_group(group, data, tree_writer, protein_parent_writer, pair_writer, stats)
        stats["node membership rows"] = write_memberships(
            tree_path, protein_parent_path, staged_output / "gene_tree_members.tsv")
        if reuse_output:
            tables = sorted(staged_output.iterdir())
            for table in tables:
                target = output / table.name
                if target.is_dir():
                    raise ValueError(f"Cannot replace a directory with an export TSV: {target}")
            for table in tables:
                table.replace(output / table.name)
        else:
            staged_output.rename(output)
    metrics = ("resolved trees", "node membership rows")
    if with_pairs:
        print(f"{2 * stats['protein pairs']:,} protein pair rows", file=sys.stderr)
        metrics += ("protein pairs", "conflicting protein pairs")
    for metric in metrics:
        print(f"{stats[metric]:,} {metric}", file=sys.stderr)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("results", type=Path, help="OrthoFinder Results_* directory")
    parser.add_argument("output", type=Path, nargs="?", help="directory to write or replace the exported TSVs")
    parser.add_argument("--pairs", action="store_true", help="also export pairwise protein relationships")
    parser.add_argument("--orthogroup", action="append", default=[], metavar="OG_ID",
                        help="export only this orthogroup (repeat to include several)")
    parser.add_argument("--estimate", action="store_true", help="report pair count and minimum size without exporting")
    args = parser.parse_args()
    if not args.estimate and args.output is None:
        parser.error("provide an output directory or --estimate")
    try:
        if args.estimate:
            estimate(args.results, set(args.orthogroup))
        else:
            export(args.results, args.output, set(args.orthogroup), with_pairs=args.pairs)
    except (OSError, ValueError) as error:
        parser.exit(1, f"orthofinder-export: {error}\n")


if __name__ == "__main__":
    main()
