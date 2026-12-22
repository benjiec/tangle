#!/usr/bin/env python3
"""Concatenate TSV or CSV inputs by column name and write TSV output."""

import argparse
from contextlib import ExitStack, contextmanager
import csv
import sys

from tangle import open_file_to_read


@contextmanager
def open_table(path, delimiter):
    with open_file_to_read(path) as source:
        reader = csv.reader(source, delimiter=delimiter, strict=True)
        try:
            yield reader
        except csv.Error as error:
            raise ValueError(f"{path}:{reader.line_num}: {error}") from error


class LFOutput:
    def write(self, record):
        # Let csv quote both CR and LF, then remove the CR from the terminator.
        sys.stdout.write(record[:-2] + "\n")


def write_rows(writer, reader, path, header, columns):
    for row in reader:
        if len(row) != len(header):
            raise ValueError(
                f"{path}:{reader.line_num}: expected {len(header)} fields, got {len(row)}"
            )
        values = dict(zip(header, row))
        writer.writerow(values.get(column, "") for column in columns)


def merge(paths, delimiter):
    input_format = "CSV" if delimiter == "," else "TSV"
    headers = []
    with ExitStack() as stack:
        for path in paths:
            if path == "-":
                stdin_reader = stack.enter_context(open_table(path, delimiter))
                header = next(stdin_reader, None)
            else:
                with open_table(path, delimiter) as reader:
                    header = next(reader, None)
            if not header:
                raise ValueError(f"{path}: missing {input_format} header")
            if len(set(header)) != len(header):
                raise ValueError(f"{path}: duplicate column names in {input_format} header")
            headers.append(header)

        columns = list(dict.fromkeys(column for header in headers for column in header))
        writer = csv.writer(LFOutput(), delimiter="\t", lineterminator="\r\n")
        writer.writerow(columns)

        for path, header in zip(paths, headers):
            if path == "-":
                write_rows(writer, stdin_reader, path, header, columns)
            else:
                with open_table(path, delimiter) as reader:
                    if next(reader, None) != header:
                        raise ValueError(f"{path}: {input_format} header changed while merging")
                    write_rows(writer, reader, path, header, columns)


def main():
    parser = argparse.ArgumentParser(description="Concatenate tables by column name as TSV on stdout.")
    parser.add_argument("--csv", action="store_true", help="read comma-delimited inputs (default: tabs)")
    parser.add_argument("paths", metavar="PATH", nargs="+", help="input path (use - once for stdin)")
    args = parser.parse_args()
    if args.paths.count("-") > 1:
        parser.error("standard input (-) can only be used once")
    try:
        merge(args.paths, delimiter="," if args.csv else "\t")
    except (OSError, ValueError) as error:
        parser.exit(1, f"{parser.prog}: {error}\n")


if __name__ == "__main__":
    main()
