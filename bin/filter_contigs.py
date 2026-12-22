#!/usr/bin/env python3

"""
Final filtering of assembled contigs:
  1. trim leading and trailing Ns (case-insensitive)
  2. drop contigs shorter than --min-length (measured after trimming)
  3. drop contigs containing any character other than the nucleotide/IUPAC codes
     a, c, g, t, u, b, d, h, k, m, n, r, s, v, w, y (case-insensitive)

Reads plain or gzipped FASTA, writes gzipped FASTA (60 bp lines) and prints a
summary of what was removed.
"""

import argparse
import gzip
import re
import sys

TERMINAL_NS = re.compile(r"^[Nn]+|[Nn]+$")
VALID_SEQUENCE = re.compile(r"^[ACGTUBDHKMNRSVWYacgtubdhkmnrsvwy]+$")
LINE_WIDTH = 60


def open_fasta(path):
    with open(path, "rb") as handle:
        is_gzipped = handle.read(2) == b"\x1f\x8b"
    return gzip.open(path, "rt") if is_gzipped else open(path, "r")


def read_fasta(handle):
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


def filter_contigs(input_path, output_path, min_length):
    stats = {"input": 0, "kept": 0, "trimmed": 0, "too_short": 0, "invalid_characters": 0}

    with open_fasta(input_path) as in_handle, gzip.open(output_path, "wt", compresslevel=6) as out_handle:
        for header, sequence in read_fasta(in_handle):
            stats["input"] += 1

            trimmed = TERMINAL_NS.sub("", sequence)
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


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("-i", "--input", required=True, help="Input contigs FASTA (plain or gzipped)")
    parser.add_argument("-o", "--output", required=True, help="Output gzipped FASTA")
    parser.add_argument("-m", "--min-length", type=int, required=True, help="Minimum contig length after N trimming")
    args = parser.parse_args(argv)

    stats = filter_contigs(args.input, args.output, args.min_length)

    print(
        f"min_length={args.min_length}\t"
        + "\t".join(f"{key}={value}" for key, value in stats.items())
    )


if __name__ == "__main__":
    sys.exit(main())
