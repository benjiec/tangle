"""Read and write cluster rows for extracted Pfam regions."""

from pathlib import Path
from tempfile import NamedTemporaryFile

from tangle.region_accession import parse_protein_accession


CLUSTER_HEADER = "Cluster Repr\tCluster Member"
DOMAIN_CLUSTER_HEADER = f"{CLUSTER_HEADER}\tProtein Accession"
TYPED_DOMAIN_CLUSTER_HEADER = f"{DOMAIN_CLUSTER_HEADER}\tDomain Type"


def read_cluster_header(source, path):
    header = source.readline().rstrip("\n")
    if header not in (CLUSTER_HEADER, DOMAIN_CLUSTER_HEADER, TYPED_DOMAIN_CLUSTER_HEADER):
        raise ValueError(f"{path}:1: expected a two-, three-, or four-column cluster header")
    return header


def domain_cluster_rows(source, path, *, header=None):
    width = (header or CLUSTER_HEADER).count("\t") + 1
    first_row = 2 if header is not None else 1
    for line_number, line in enumerate(source, first_row):
        fields = line.rstrip("\n").split("\t")
        if len(fields) != width:
            raise ValueError(f"{path}:{line_number}: expected {width} tab-separated columns")
        representative, member = fields[:2]
        if not representative.strip():
            raise ValueError(f"{path}:{line_number}: empty Cluster Repr")
        try:
            protein = parse_protein_accession(member)
        except ValueError as error:
            raise ValueError(f"{path}:{line_number}: {error}") from error
        if width >= 3 and fields[2] != protein:
            raise ValueError(
                f"{path}:{line_number}: Protein Accession {fields[2]!r} "
                f"does not match {protein!r} from Cluster Member"
            )
        yield line_number, (representative, member, protein, *fields[3:])


def write_domain_cluster_tsv(output, header, rows):
    temporary = None
    try:
        with NamedTemporaryFile(
            mode="w", encoding="utf-8", newline="\n", dir=output.parent, delete=False,
        ) as stream:
            temporary = Path(stream.name)
            stream.write(header + "\n")
            for row in rows:
                stream.write("\t".join(row) + "\n")
        temporary.replace(output)
    finally:
        if temporary is not None:
            temporary.unlink(missing_ok=True)
