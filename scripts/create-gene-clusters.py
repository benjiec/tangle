"""Write one representative per annotated gene and singleton clusters for unmapped proteins."""

import argparse
from collections import Counter, defaultdict
import csv
import os
from pathlib import Path
import re
import sys
from tempfile import TemporaryDirectory
from urllib.parse import unquote

from Bio.SeqIO.FastaIO import SimpleFastaParser

from tangle import open_file_to_read
from tangle.defaults import Defaults
from tangle.domain_cluster_tsv import CLUSTER_HEADER
from tangle.sequence import write_fasta_from_dict


FEATURE_COLUMNS = ("# feature", "product_accession", "GeneID", "locus_tag")
SELECT_RANK = {"MANE Select": 0, "RefSeq Select": 1}
UNSELECTED = len(SELECT_RANK)


def read_clusters(path):
    gene_ids_by_tag = defaultdict(set)
    coding_products = set()
    with open_file_to_read(path) as source:
        table = csv.DictReader(source, delimiter="\t", quoting=csv.QUOTE_NONE)
        if not set(FEATURE_COLUMNS).issubset(table.fieldnames or ()):
            raise ValueError(f"{path}: missing required feature-table columns")
        for row in table:
            if None in row or None in row.values():
                raise ValueError(f"{path}:{table.line_num}: invalid feature-table row width")
            feature, protein, gene_id, tag = (row[column].strip() for column in FEATURE_COLUMNS)
            if gene_id and tag:
                gene_ids_by_tag[tag].add(gene_id)
            if feature == "CDS" and protein:
                coding_products.add((protein, gene_id, tag))

    clusters = defaultdict(set)
    skipped = set()
    for protein, gene_id, tag in coding_products:
        if gene_id:
            key = f"GeneID:{gene_id}"
        elif tag and len(gene_ids_by_tag[tag]) == 1:
            key = f"GeneID:{next(iter(gene_ids_by_tag[tag]))}"
        elif tag and not gene_ids_by_tag[tag]:
            key = f"locus_tag:{tag}"
        else:
            skipped.add(protein)
            continue
        clusters[key].add(protein)
    return clusters, skipped


def read_proteins(path):
    sequences = {}
    with open_file_to_read(path) as source:
        for title, sequence in SimpleFastaParser(source):
            if not title.strip() or not sequence:
                raise ValueError(f"{path}: empty FASTA identifier or sequence")
            protein = title.split()[0]
            if sequences.setdefault(protein, sequence) != sequence:
                raise ValueError(f"{path}: conflicting FASTA sequences for {protein}")
    return sequences


def read_select_ranks(path, genes_by_protein):
    ranks = {}
    with open_file_to_read(path) as source:
        for line_number, line in enumerate(source, 1):
            if line.rstrip() == "##FASTA":
                break
            if line.startswith("#") or not line.strip():
                continue
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) != 9:
                raise ValueError(f"{path}:{line_number}: expected nine GFF3 columns")
            if fields[2] != "CDS" or "tag=" not in fields[8]:
                continue

            attributes = defaultdict(list)
            for attribute in fields[8].split(";"):
                key, separator, values = attribute.partition("=")
                if separator:
                    attributes[key].extend(unquote(value) for value in values.split(","))
            rank = min((SELECT_RANK.get(tag, UNSELECTED) for tag in attributes["tag"]), default=UNSELECTED)
            if rank == UNSELECTED:
                continue

            for protein in attributes["protein_id"]:
                genes = genes_by_protein.get(protein, set())
                if len(genes) > 1:
                    references = set(attributes["Dbxref"])
                    references.update(f"locus_tag:{tag}" for tag in attributes["locus_tag"])
                    genes = genes & references
                for gene in genes:
                    key = (gene, protein)
                    ranks[key] = min(rank, ranks.get(key, UNSELECTED))
    return ranks


def report_accessions(assembly, message, proteins):
    if proteins:
        accessions = ", ".join(sorted(proteins)[:5])
        suffix = ", ..." if len(proteins) > 5 else ""
        print(f"{assembly}: {len(proteins)} {message}: {accessions}{suffix}", file=sys.stderr)


def write_assembly(assembly, output):
    table = Defaults.ncbi_genome_feature_table(assembly)
    fasta_path = Defaults.ncbi_genome_proteins(assembly)
    if table is None or fasta_path is None:
        raise ValueError("requires both feature_table.txt.gz and protein.faa in the Tangle NCBI cache")

    clusters, skipped = read_clusters(table)
    sequences = read_proteins(fasta_path)
    genes_by_protein = defaultdict(set)
    for gene, members in clusters.items():
        for protein in members:
            genes_by_protein[protein].add(gene)
    singletons = sequences.keys() - genes_by_protein.keys()
    missing = genes_by_protein.keys() - sequences.keys()
    report_accessions(assembly, "CDS accessions with unassigned or ambiguous rows", skipped)
    report_accessions(assembly, "FASTA accessions without a gene cluster kept as singletons", singletons)
    report_accessions(assembly, "cluster members missing from protein.faa and skipped", missing)

    gff = Defaults.ncbi_genome_gff(assembly)
    ranks = read_select_ranks(gff, genes_by_protein) if gff is not None else {}
    representatives = {}
    cluster_rows = []
    selections = Counter()
    for gene, members in sorted(clusters.items()):
        members = members - missing
        if not members:
            continue
        representative = min(members, key=lambda protein: (
            ranks.get((gene, protein), UNSELECTED),
            -len(sequences[protein].removesuffix("*")),
            protein,
        ))
        member_ids = {
            protein: f"{protein}|{gene}" if len(genes_by_protein[protein]) > 1 else protein
            for protein in sorted(members)
        }
        representative_id = member_ids[representative]
        representatives[representative_id] = sequences[representative]
        cluster_rows.extend((representative_id, member) for member in member_ids.values())
        selections[ranks.get((gene, representative), UNSELECTED)] += 1

    for protein in sorted(singletons):
        representatives[protein] = sequences[protein]
        cluster_rows.append((protein, protein))

    write_fasta_from_dict(representatives, str(output / f"{assembly}.faa"))
    print(f"{assembly}: {len(representatives)} clusters ({selections[0]} MANE Select, "
          f"{selections[1]} RefSeq Select, {selections[UNSELECTED]} longest protein, "
          f"{len(singletons)} unmapped singletons)", file=sys.stderr)
    return cluster_rows


def write_batch(accessions, output):
    output.mkdir(parents=True, exist_ok=True)
    failed = False
    with TemporaryDirectory(dir=output) as staging_dir:
        staging = Path(staging_dir)
        cluster_table = staging / "gene_clusters.tsv"
        with cluster_table.open("w", encoding="utf-8", newline="") as destination:
            destination.write(f"{CLUSTER_HEADER}\tGenome Accession\n")
            writer = csv.writer(destination, delimiter="\t", lineterminator="\n")
            for accession in accessions:
                try:
                    rows = write_assembly(accession, staging)
                except (OSError, ValueError, csv.Error) as error:
                    print(f"{accession}: {error}", file=sys.stderr)
                    failed = True
                    continue
                writer.writerows((representative, member, accession) for representative, member in rows)

        if failed:
            return 1
        for accession in accessions:
            fasta = staging / f"{accession}.faa"
            fasta.replace(output / fasta.name)
        cluster_table.replace(output / cluster_table.name)
    return 0


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("accessions", metavar="ACCESSION", nargs="*", help="Versioned NCBI assembly accession")
    parser.add_argument("--accessions-file", metavar="FILE", help="One accession per line, or - for stdin")
    parser.add_argument("--output-dir", type=Path, required=True,
                        help="Directory for assembly FASTAs and the combined gene_clusters.tsv")
    args = parser.parse_args()

    accessions = args.accessions
    if args.accessions_file is not None:
        try:
            with open_file_to_read(args.accessions_file) as source:
                accessions.extend(line.strip() for line in source if line.strip())
        except (OSError, ValueError) as error:
            parser.error(str(error))
    if not accessions:
        parser.error("provide at least one assembly accession")
    for accession in accessions:
        if not re.fullmatch(r"GC[AF]_\d+\.\d+", accession):
            parser.error(f"expected a versioned GCF_ or GCA_ assembly accession, got {accession!r}")
    if not os.environ.get("TANGLE_WORLD"):
        parser.error("set TANGLE_WORLD to locate the cached NCBI inputs")

    try:
        return write_batch(list(dict.fromkeys(accessions)), args.output_dir)
    except (OSError, ValueError, csv.Error) as error:
        parser.exit(1, f"{error}\n")


if __name__ == "__main__":
    sys.exit(main())
