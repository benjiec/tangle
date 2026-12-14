#!/usr/bin/env python3

import argparse
from pathlib import Path

from tangle.domain_cluster_tsv import (
    TYPED_DOMAIN_CLUSTER_HEADER,
    domain_cluster_rows,
    write_domain_cluster_tsv,
)


def main(argv=None):
    parser = argparse.ArgumentParser(
        description="Add protein accessions and a domain type to a raw MMseqs cluster TSV."
    )
    parser.add_argument("input", type=Path, help="headerless MMseqs cluster TSV")
    parser.add_argument("output", type=Path, help="domain cluster TSV")
    parser.add_argument("--domain", required=True, help="domain type to write on every row")
    args = parser.parse_args(argv)
    if not args.domain.strip() or any(separator in args.domain for separator in "\t\r\n"):
        parser.error("--domain must be nonblank and cannot contain tabs or line breaks")

    try:
        if args.input.resolve() == args.output.resolve() or (
            args.output.exists() and args.input.samefile(args.output)
        ):
            raise ValueError(f"output refers to input file {args.input}")
        with args.input.open(encoding="utf-8") as source:
            rows = (row + (args.domain,) for _, row in domain_cluster_rows(source, args.input))
            write_domain_cluster_tsv(args.output, TYPED_DOMAIN_CLUSTER_HEADER, rows)
    except (OSError, ValueError) as error:
        parser.exit(1, f"{parser.prog}: {error}\n")


if __name__ == "__main__":
    main()
