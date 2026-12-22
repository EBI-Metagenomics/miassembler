#!/usr/bin/env python3

"""
Final filtering of assembled contigs:
  1. trim leading and trailing Ns (case-insensitive)
  2. drop contigs shorter than --min-length (measured after trimming)
  3. drop contigs containing any character other than the nucleotide/IUPAC codes
     a, c, g, t, u, b, d, h, k, m, n, r, s, v, w, y (case-insensitive)

Reads plain or gzipped FASTA and writes FASTA with 60-base lines.
Writes gzip to a file or plain FASTA to stdout and reports filter counts as JSON.
"""

import argparse
import gzip
import json
import logging
import re
import sys
from collections.abc import Iterator
from contextlib import nullcontext
from pathlib import Path
from typing import TextIO

VALID_SEQUENCE = re.compile(r"^[ACGTUBDHKMNRSVWYacgtubdhkmnrsvwy]+$")
LINE_WIDTH = 60


def open_fasta(path: Path) -> TextIO:
    """Open a FASTA file for reading.

    :param path: The input FASTA file. It can be gzipped.
    :return: A text handle to the file.
    """
    # Check the gzip magic bytes because the file name does not always have a ".gz" suffix.
    with open(path, "rb") as handle:
        is_gzipped = handle.read(2) == b"\x1f\x8b"
    return gzip.open(path, "rt") if is_gzipped else open(path, "r")


def open_output(path: str) -> TextIO:
    """Open the output FASTA file for writing.

    :param path: The output gzipped FASTA file, or ``-`` for plain FASTA on stdout.
    :return: A text handle to the output.
    """
    # nullcontext keeps the "with" block from closing stdout.
    return nullcontext(sys.stdout) if path == "-" else gzip.open(path, "wt", compresslevel=6)


def read_fasta(handle: TextIO) -> Iterator[tuple[str, str]]:
    """Read the records of a FASTA file.

    :param handle: A text handle to the FASTA file.
    :return: The header line and the sequence of each record.
    :raises ValueError: If a sequence line comes before the first header.
    """
    header, chunks = None, []
    for line in handle:
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if header is not None:
                yield header, "".join(chunks)
            header, chunks = line, []
        else:
            if header is None:
                raise ValueError("Input is not a FASTA file: sequence found before the first header")
            chunks.append(line)
    if header is not None:
        yield header, "".join(chunks)


def filter_contigs(input_path: Path, output_path: str, min_length: int) -> dict[str, int]:
    """Trim terminal Ns and remove short contigs and contigs with invalid characters.

    :param input_path: The input contigs FASTA file. It can be gzipped.
    :param output_path: The output gzipped FASTA file, or ``-`` for plain FASTA on stdout.
    :param min_length: The minimum contig length after N trimming.
    :return: The number of contigs for each filter step.
    """
    stats = {"input": 0, "kept": 0, "trimmed": 0, "too_short": 0, "invalid_characters": 0}

    with open_fasta(input_path) as in_handle, open_output(output_path) as out_handle:
        for header, sequence in read_fasta(in_handle):
            stats["input"] += 1

            trimmed = sequence.strip("Nn")
            if len(trimmed) != len(sequence):
                stats["trimmed"] += 1

            if len(trimmed) < min_length:
                stats["too_short"] += 1
                continue

            if not VALID_SEQUENCE.match(trimmed):
                stats["invalid_characters"] += 1
                continue

            stats["kept"] += 1
            out_handle.write(header + "\n")
            for start in range(0, len(trimmed), LINE_WIDTH):
                out_handle.write(trimmed[start : start + LINE_WIDTH] + "\n")

    return stats


def main(argv: list[str] | None = None) -> None:
    """Parse the arguments, filter the contigs and report the filter counts.

    :param argv: The command-line arguments. If ``None``, use ``sys.argv``.
    """
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("-i", "--input", type=Path, required=True, help="Input contigs FASTA (plain or gzipped)")
    parser.add_argument("-o", "--output", required=True, help="Output gzipped FASTA, or '-' for plain FASTA on stdout")
    parser.add_argument("-m", "--min-length", type=int, required=True, help="Minimum contig length after N trimming")
    parser.add_argument("--stats", type=Path, help="Write filter counts as JSON to this file (default: log to stderr)")
    args = parser.parse_args(argv)

    logging.basicConfig(level=logging.INFO, format="%(levelname)s: %(message)s")

    stats = filter_contigs(args.input, args.output, args.min_length)

    summary = json.dumps({"min_length": args.min_length, **stats}, indent=2)
    if args.stats is None:
        logging.info(summary)
    else:
        args.stats.write_text(summary + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
