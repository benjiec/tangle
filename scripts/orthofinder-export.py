#!/usr/bin/env python3
"""Export node membership and protein-pair tables from OrthoFinder 3.2."""

import argparse
import csv
import gzip
import heapq
import io
import re
import shutil
import sys
from collections import Counter, defaultdict
from itertools import groupby, product
from pathlib import Path
from tempfile import TemporaryDirectory

from Bio import Phylo


NODE_COLUMNS = (
    "Orthogroup", "Gene Tree Node", "Parent Gene Tree Node", "Protein Accession",
    "Genome Accession", "Protein Parent Node", "Is Duplication", "HOG",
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
        "hog": ["HOG", "OG", "Gene Tree Parent Clade"],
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
            if kind == "hog":
                yield row[1], kind, (row[0], row[2], header[3:], row[3:])
            elif kind == "group":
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


def group_inputs(results, selected):
    hog_paths = sorted(path for path in (results / "Phylogenetic_Hierarchical_Orthogroups").glob("N*.tsv")
                       if re.fullmatch(r"N\d+\.tsv", path.name))
    ortholog_paths = sorted((results / "Orthologs").glob("*.tsv.gz"))
    if not hog_paths or not ortholog_paths:
        raise ValueError("Expected N*.tsv HOG files and Orthologs/*.tsv.gz in the results directory")
    streams = [
        table_records(results / GROUP_TABLE, "group", selected),
        tree_records(results / TREE_FILE, selected),
        table_records(results / DUPLICATION_TABLE, "duplication", selected),
        *(table_records(path, "hog", selected) for path in hog_paths),
        *(table_records(path, "ortholog", selected) for path in ortholog_paths),
    ]
    for group, records in groupby(heapq.merge(*streams, key=lambda record: record[0]),
                                  key=lambda record: record[0]):
        data = defaultdict(list)
        for _, kind, payload in records:
            data[kind].append(payload)
        if len(data["group"]) != 1 or len(data["tree"]) > 1:
            raise ValueError(f"{group}: expected one final orthogroup row and at most one tree")
        yield group, data


def tree_nodes(group, newick, entries):
    """Return internal nodes in postorder, and their leaf-index memberships."""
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
            children = tuple(descendants.pop(child) for child in node.clades)
            below = tuple(index for child in children for index in child)
            descendants[node] = below
            internals.append((labels[node], parent, children, below))
        else:
            matches = tree_ids.get(node.name) or accession_ids.get(node.name, ())
            if len(matches) != 1:
                raise ValueError(f"{group}: could not uniquely map tree tip {node.name!r}")
            index = next(iter(matches))
            if index in protein_parents:
                raise ValueError(f"{group}: repeated tree tip {node.name!r}")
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


def write_group(group, data, node_writer, pair_writer, stats):
    genomes, cells = data["group"][0]
    entries = sorted(members(genomes, cells))
    index = {entry: i for i, entry in enumerate(entries)}
    if len(index) != len(entries):
        raise ValueError(f"{group}: duplicate protein accession within an input genome")
    if data["tree"]:
        nodes, protein_parents = tree_nodes(group, data["tree"][0], entries)
        stats["resolved trees"] += 1
    else:
        # Keep memberships and pairs for small groups even without a tree.
        nodes = [("", "", tuple((i,) for i in range(len(entries))), range(len(entries)))]
        protein_parents = {}

    duplications = set(data["duplication"])
    missing = duplications - {node for node, _, _, _ in nodes if node}
    if missing:
        raise ValueError(f"{group}: duplication nodes absent from resolved tree: {', '.join(sorted(missing))}")

    hogs = defaultdict(set)
    for hog, node, hog_genomes, hog_cells in data["hog"]:
        if node == "-":
            node = ""
        for entry in members(hog_genomes, hog_cells):
            if entry not in index:
                raise ValueError(f"{group}: HOG {hog} protein outside the final group: {entry}")
            hogs[node, index[entry]].add(hog)

    masks, bits = ortholog_masks(group, data["ortholog"], index)
    pair_number = 0
    for node, parent, children, descendants in nodes:
        is_duplication = ("1" if node in duplications else "0") if node else ""
        for i in descendants:
            genome, protein = entries[i]
            for hog in sorted(hogs.pop((node, i), ("",))):
                node_writer.writerow((group, node, parent, protein, genome,
                                      protein_parents.get(i, ""), is_duplication, hog))
                stats["node membership rows"] += 1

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

    # Preserve HOG memberships whose reported clade did not match a tree
    # membership, without asserting a tree node for the unmatched row.
    for (_, i), memberships in sorted(hogs.items()):
        genome, protein = entries[i]
        for hog in sorted(memberships):
            node_writer.writerow((group, "", "", protein, genome, protein_parents.get(i, ""), "", hog))
            stats["HOG memberships without matching tree clade"] += 1
            stats["node membership rows"] += 1


def estimate(results, selected):
    groups = set()
    pair_count = minimum_bytes = 0
    for group, _, (genomes, cells) in table_records(results / GROUP_TABLE, "group", selected):
        entries = members(genomes, cells)
        size = len(entries)
        pairs = size * (size - 1) // 2
        groups.add(group)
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
    gib = 1024 ** 3
    mib = 1024 ** 2
    size_label = (f"{minimum_bytes / gib:.2f} GiB" if minimum_bytes >= gib
                  else f"{minimum_bytes / mib:.2f} MiB")
    print(f"{len(groups):,} orthogroups, {pair_count:,} protein pairs ({2 * pair_count:,} rows). "
          f"Pair TSV alone: at least {size_label} "
          f"before MRCA and relationship fields.", file=sys.stderr)
    return minimum_bytes


def export(results, output, selected):
    if output.exists():
        raise ValueError(f"Output directory already exists: {output}")
    minimum_bytes = estimate(results, selected)
    output.parent.mkdir(parents=True, exist_ok=True)
    if minimum_bytes >= shutil.disk_usage(output.parent).free:
        raise ValueError("Insufficient free space for the pair TSV. Select fewer groups or another output location.")

    stats = Counter()
    with TemporaryDirectory(prefix=".orthofinder-export-", dir=output.parent) as temporary:
        staged_output = Path(temporary) / "tables"
        staged_output.mkdir()
        with (staged_output / "gene_tree_members.tsv").open("w", encoding="utf-8", newline="") as nodes, \
             (staged_output / "protein_pairs.tsv").open("w", encoding="utf-8", newline="") as pairs:
            node_writer = csv.writer(nodes, delimiter="\t", lineterminator="\n")
            pair_writer = csv.writer(pairs, delimiter="\t", lineterminator="\n")
            node_writer.writerow(NODE_COLUMNS)
            pair_writer.writerow(PAIR_COLUMNS)
            for group, data in group_inputs(results, selected):
                write_group(group, data, node_writer, pair_writer, stats)
        staged_output.rename(output)
    print(f"{2 * stats['protein pairs']:,} protein pair rows", file=sys.stderr)
    for metric in ("resolved trees", "node membership rows", "protein pairs",
                   "conflicting protein pairs", "HOG memberships without matching tree clade"):
        print(f"{stats[metric]:,} {metric}", file=sys.stderr)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("results", type=Path, help="OrthoFinder Results_* directory")
    parser.add_argument("output", type=Path, nargs="?", help="new directory for the two TSVs")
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
            export(args.results, args.output, set(args.orthogroup))
    except (OSError, ValueError) as error:
        parser.exit(1, f"orthofinder-export: {error}\n")


if __name__ == "__main__":
    main()
