"""Summarize the project's unwrapped FASTQ reads with Phred+33 scores."""

from itertools import islice
from pathlib import Path

import pandas as pd


def read_fastq(path, max_reads=None):
    """Yield (sequence, quality) pairs from at most max_reads records."""
    with open(path, encoding="ascii") as stream:
        for number, header in enumerate(islice(stream, max_reads), start=1):
            sequence = stream.readline().rstrip("\n")
            separator = stream.readline()
            quality = stream.readline().rstrip("\n")
            if not (header.startswith("@") and separator.startswith("+")
                    and sequence and len(sequence) == len(quality)):
                raise ValueError(f"Invalid FASTQ record {number} in {path}")
            yield sequence, quality


def count_reads(path):
    """Count all four-line records, including those beyond the summary sample."""
    with open(path, "rb") as stream:
        records, remainder = divmod(sum(1 for _ in stream), 4)
    if remainder:
        raise ValueError(f"Incomplete FASTQ record in {path}")
    return records


def summarize(path, max_reads=20_000):
    """Count all reads and compute length and base-weighted GC and Phred means."""
    n = bases = gc = quality_sum = 0
    for sequence, quality in read_fastq(path, max_reads):
        n += 1
        bases += len(sequence)
        gc += sequence.count("G") + sequence.count("C")
        quality_sum += sum(quality.encode("ascii")) - 33 * len(quality)
    if not n:
        raise ValueError(f"No reads selected from {path}")
    return {
        "file": Path(path).name,
        "reads": count_reads(path),
        "mean_length": bases / n,
        "gc_percent": 100 * gc / bases,
        "mean_quality": quality_sum / bases,
    }


def quality_by_position(path, max_reads=20_000):
    """Return mean Phred scores, counting only reads that reach each position."""
    totals, counts = [], []
    for _, quality in read_fastq(path, max_reads):
        for pos, value in enumerate(quality.encode("ascii")):
            if pos == len(totals):
                totals.append(0)
                counts.append(0)
            totals[pos] += value - 33
            counts[pos] += 1
    return pd.Series(
        [total / n for total, n in zip(totals, counts)],
        index=range(1, len(totals) + 1),
        name=Path(path).name,
        dtype=float,
    )
