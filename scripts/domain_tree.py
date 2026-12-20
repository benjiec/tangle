"""Export the displayed IQ-TREE ML hierarchy and representative memberships.

For unrooted trees the top node is a display convention. Support and length
refer to the edge to the parent. IDs identify descendant sets within a domain
type. Use separate prefixes or directories for different domain types.
"""
import argparse
import csv
import hashlib
import math
import re
from io import StringIO
from pathlib import Path
from tempfile import TemporaryDirectory

from Bio import Phylo
from Bio.Phylo.NewickIO import NewickError

DEFAULT_PREFIX = "domain_tree"
NODE_FIELDS = ["Domain Type", "Node ID", "Parent Node ID", "Leaf Count",
               "SH-aLRT Support", "Bootstrap Support", "Branch Length"]
MEMBER_FIELDS = ["Domain Type", "Node ID", "Domain Accession"]


def read_ml(report):
    header = re.search(r"^Tree in newick format:[ \t]*$", report, re.M | re.I)
    if not header:
        raise ValueError("Missing ML 'Tree in newick format:' section")
    section = report[header.end():].lstrip().split("\n\n", 1)[0].strip()
    if not section.startswith("(") or not section.endswith(";") or section.count(";") != 1:
        raise ValueError("Expected one complete ML Newick tree")
    # Bio.Phylo can silently read a malformed length as a new leaf label.
    if re.search(r":(?!\s*[+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?\s*[,);])", section):
        raise ValueError("Invalid or negative branch length")
    tree = Phylo.read(StringIO(section), "newick")
    legends = re.findall(r"^Numbers in parentheses are (.+)$", report[:header.start()], re.M | re.I)
    fields = []
    if legends:
        for label in legends[-1].lower().split("/"):
            if "sh-alrt" in label:
                fields.append("sh")
            elif "bootstrap" in label:
                fields.append("boot")
            else:
                raise ValueError(f"Unsupported support measure {label!r}")
        if len(set(fields)) != len(fields):
            raise ValueError("Duplicate support measure")
    return tree.root, fields


def supports(node, fields):
    label = node.name if node.name is not None else node.confidence
    if node.is_terminal() or label is None:
        return "", ""
    parts = str(label).split("/")
    if len(parts) != len(fields):
        raise ValueError(f"Missing or inconsistent support legend for {label!r}")
    scores = {}
    for field, part in zip(fields, parts):
        if part in ("-", "?"):
            continue
        if not 0 <= float(part) <= 100:
            raise ValueError(f"Support outside 0–100 for {label!r}")
        scores[field] = part
    return scores.get("sh", ""), scores.get("boot", "")


def export(report, domain, output, output_prefix=DEFAULT_PREFIX):
    if not output_prefix.strip() or Path(output_prefix).name != output_prefix:
        raise ValueError("Expected a nonempty filename prefix without a directory")
    nodes_file = f"{output_prefix}_nodes.tsv"
    members_file = f"{output_prefix}_members.tsv"
    domain = domain.strip()
    if not domain or any(c in domain for c in "\t\r\n"):
        raise ValueError("Expected a nonempty single-line domain type")
    root, fields = read_ml(report)
    parents = {root: None}
    order = [root]
    for node in order:
        if len(node.clades) == 1:
            raise ValueError("Unary nodes cannot have unique descendant-set IDs")
        for child in node.clades:
            parents[child] = node
            order.append(child)

    ids = {None: ""}
    sizes = {}
    pending = {}
    seen = set()
    total = 0
    output.mkdir(parents=True, exist_ok=True)
    # Stage both files so validation failures leave previous exports intact.
    with TemporaryDirectory(dir=output) as tmp:
        stage = Path(tmp)
        with (stage / members_file).open("w", newline="", encoding="utf-8") as f:
            writer = csv.writer(f, delimiter="\t", lineterminator="\n")
            writer.writerow(MEMBER_FIELDS)
            for node in reversed(order):
                if node.is_terminal():
                    name = node.name
                    if not name or not name.strip() or any(c in name for c in "\t\r\n"):
                        raise ValueError("Invalid leaf accession")
                    if name in seen:
                        raise ValueError(f"Duplicate leaf accession {name}")
                    seen.add(name)
                    leaves = [name]
                else:
                    leaves = sorted(a for child in node.clades for a in pending.pop(child))
                pending[node] = leaves
                ids[node] = "N" + hashlib.sha256("\n".join(leaves).encode()).hexdigest()[:20]
                sizes[node] = len(leaves)
                writer.writerows((domain, ids[node], a) for a in leaves)
                total += len(leaves)
        if len(set(ids.values())) != len(ids) or sizes[root] != len(seen):
            raise ValueError("Inconsistent node IDs or root membership")
        with (stage / nodes_file).open("w", newline="", encoding="utf-8") as f:
            writer = csv.writer(f, delimiter="\t", lineterminator="\n")
            writer.writerow(NODE_FIELDS)
            for node in order:
                length = node.branch_length
                if length is not None and not math.isfinite(length):
                    raise ValueError("Nonfinite branch length")
                sh, boot = ("", "") if node is root else supports(node, fields)
                writer.writerow((domain, ids[node], ids[parents[node]], sizes[node],
                                 sh, boot, None if node is root else length))
        for name in (nodes_file, members_file):
            (stage / name).replace(output / name)
    return len(seen), len(order), total


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("report", type=Path, help="IQ-TREE .iqtree report")
    parser.add_argument("--domain-type", required=True)
    parser.add_argument("--output-dir", type=Path, default=Path("."),
                        help="Directory for both TSVs. Existing exports are replaced.")
    parser.add_argument("--output-prefix", default=DEFAULT_PREFIX,
                        help="Prefix for _nodes.tsv and _members.tsv (default: %(default)s)")
    args = parser.parse_args()
    try:
        leaves, nodes, rows = export(args.report.read_text(encoding="utf-8"),
                                    args.domain_type, args.output_dir, args.output_prefix)
    except (OSError, ValueError, NewickError) as exc:
        parser.error(str(exc))
    print(f"{args.domain_type}  {leaves} leaves, {nodes} nodes, {rows} memberships")


if __name__ == "__main__":
    main()
