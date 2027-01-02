#!/usr/bin/env python3
"""Map sequence clusters to the smallest containing OrthoFinder gene-tree nodes."""

import argparse
import csv
from collections import Counter, defaultdict
from math import fsum
from pathlib import Path
from tempfile import TemporaryDirectory

from tangle import open_file_to_read


TREE_COLUMNS = ("Orthogroup", "Gene Tree Node", "Parent Gene Tree Node")
PROTEIN_COLUMNS = ("Protein Accession", "Genome Accession", "Orthogroup", "Protein Parent Node")
CLUSTER_COLUMNS = ("Cluster Repr", "Cluster Member")
OUTPUT_COLUMNS = (
    "Cluster Repr", "Orthogroup", "Gene Tree Node", "Cluster Coverage", "Node Coverage",
    "Cluster Size", "Node Size",
)


def read_columns(path, columns):
    with open_file_to_read(path) as source:
        rows = csv.reader(source, delimiter="\t", strict=True)
        header = next(rows, [])
        for column in columns:
            if header.count(column) != 1:
                raise ValueError(f"{path}: expected exactly one {column!r} column")
        indices = [header.index(column) for column in columns]
        for row in rows:
            if not row:
                continue
            if len(row) != len(header):
                raise ValueError(f"{path}:{rows.line_num}: expected {len(header)} fields")
            yield rows.line_num, tuple(row[index] for index in indices)


def read_trees(path):
    parents = {}
    for line, (group, node, parent) in read_columns(path, TREE_COLUMNS):
        if not group or not node:
            raise ValueError(f"{path}:{line}: orthogroup and gene-tree node must be present")
        key = (group, node)
        if key in parents:
            raise ValueError(f"{path}:{line}: duplicate node {node!r} in {group}")
        parents[key] = (group, parent) if parent else None

    children = defaultdict(list)
    roots = {}
    for node, parent in parents.items():
        group, label = node
        if parent is None:
            if group in roots:
                raise ValueError(f"{path}: multiple roots in {group}")
            roots[group] = node
        else:
            if parent not in parents:
                raise ValueError(f"{path}: parent {parent[1]!r} of node {label!r} absent from {group}")
            children[parent].append(node)

    depths = {}
    stack = list(roots.values())
    while stack:
        node = stack.pop()
        parent = parents[node]
        depths[node] = 0 if parent is None else depths[parent] + 1
        stack.extend(children.get(node, ()))
    if len(depths) != len(parents):
        raise ValueError(f"{path}: gene-tree parent links contain a cycle")
    return parents, depths


def read_proteins(path, tree_parents):
    assignments = defaultdict(dict)
    counts = Counter()
    for line, (protein, genome, group, parent) in read_columns(path, PROTEIN_COLUMNS):
        if not protein or not genome or not group:
            raise ValueError(f"{path}:{line}: protein, genome, and orthogroup must be present")
        node = (group, parent) if parent else None
        if node is not None and node not in tree_parents:
            raise ValueError(f"{path}:{line}: protein parent {parent!r} absent from {group}")
        key = (genome, group)
        by_genome_and_group = assignments[protein]
        if key in by_genome_and_group:
            if by_genome_and_group[key] != node:
                raise ValueError(f"{path}:{line}: conflicting parents for {protein!r} in {genome}, {group}")
            continue
        by_genome_and_group[key] = node
        if node is not None:
            counts[node] += 1
    return assignments, counts


def read_clusters(path):
    clusters = defaultdict(set)
    for line, (representative, member) in read_columns(path, CLUSTER_COLUMNS):
        if not representative or not member:
            raise ValueError(f"{path}:{line}: cluster representative and member must be present")
        clusters[representative].add(member)
    return clusters


def lowest_common_ancestor(left, right, parents, depths):
    while depths[left] > depths[right]:
        left = parents[left]
    while depths[right] > depths[left]:
        right = parents[right]
    while left != right:
        left = parents[left]
        right = parents[right]
    return left


def cluster_mappings(clusters, assignments, parents, depths, counts):
    for representative, members in clusters.items():
        cluster_size = len(members)
        hits_by_group = defaultdict(Counter)
        accession_shares = defaultdict(list)
        for accession in members:
            groups = set()
            for node in assignments.get(accession, {}).values():
                if node is not None:
                    group, _ = node
                    hits_by_group[group][node] += 1
                    groups.add(group)
            if groups:
                # Each accession contributes one unit of cluster coverage across its groups.
                share = 1 / len(groups)
                for group in groups:
                    accession_shares[group].append(share)
        if not hits_by_group:
            yield representative, "", "", "", "", cluster_size, ""
            continue

        for group, hits in sorted(hits_by_group.items()):
            ancestor = next(iter(hits))
            for node in hits:
                ancestor = lowest_common_ancestor(ancestor, node, parents, depths)
            node_size = counts[ancestor]
            cluster_coverage = fsum(accession_shares[group]) / cluster_size
            yield (representative, *ancestor, cluster_coverage,
                   sum(hits.values()) / node_size, cluster_size, node_size)


def map_clusters(results, cluster_path, output):
    tree_path = results / "gene_trees.tsv"
    fallback_tree = results / "tree_nodes.tsv"
    if not tree_path.exists() and fallback_tree.exists():
        tree_path = fallback_tree
    protein_path = results / "protein_parent_nodes.tsv"
    if any(output.resolve() == path.resolve() for path in (tree_path, protein_path, cluster_path)):
        raise ValueError("Output TSV must differ from the input TSVs")

    parents, depths = read_trees(tree_path)
    assignments, counts = read_proteins(protein_path, parents)
    # Reversing the root-first traversal puts every child before its parent.
    for node in reversed(depths):
        parent = parents[node]
        if parent is not None:
            counts[parent] += counts[node]
    clusters = read_clusters(cluster_path)

    output.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix=".orthofinder-map-clusters-", dir=output.parent) as temporary:
        staged_output = Path(temporary) / output.name
        with staged_output.open("w", encoding="utf-8", newline="") as stream:
            writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
            writer.writerow(OUTPUT_COLUMNS)
            writer.writerows(cluster_mappings(clusters, assignments, parents, depths, counts))
        staged_output.replace(output)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--orthofinder-results", required=True, type=Path,
                        help="directory containing the exported gene trees and protein parents")
    parser.add_argument("--sequence-cluster-tsv", required=True, type=Path,
                        help="TSV containing Cluster Repr and Cluster Member columns")
    parser.add_argument("output", type=Path, help="output TSV")
    args = parser.parse_args()
    try:
        map_clusters(args.orthofinder_results, args.sequence_cluster_tsv, args.output)
    except (OSError, ValueError, csv.Error) as error:
        parser.exit(1, f"{parser.prog}: {error}\n")


if __name__ == "__main__":
    main()
