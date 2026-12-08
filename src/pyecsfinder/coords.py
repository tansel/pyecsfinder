"""Alignment columns to genome coordinates.

Intervals are 0-based half-open on the forward genome. name_file keeps the Java
1-based closed form. The three coordinate fixes (gap_first_start,
minus_strand_offset, reference_row) are switched by the run config; with all
three off this reproduces Java's oldMafBasedCoordinates exactly.
"""

from __future__ import annotations

import re
from dataclasses import dataclass


@dataclass(frozen=True)
class Interval:
    chrom: str
    start: int
    end: int
    strand: str


def ref_pattern(ref: str) -> re.Pattern:
    """Java's -ref rule: /regex/ is a regex, anything else a case-insensitive substring."""
    if len(ref) > 2 and ref.startswith("/") and ref.endswith("/"):
        return re.compile(ref[1:-1], re.IGNORECASE)
    return re.compile(re.escape(ref), re.IGNORECASE)


def reference_row(block, ref: str):
    """The first row whose source name matches -ref, or None."""
    pat = ref_pattern(ref)
    for row in block.rows:
        if pat.search(row.src):
            return row
    return None


def _bases(s: str) -> int:
    return len(s) - s.count("-")


def columns_to_interval(row, col_start: int, col_end: int):
    """Columns col_start..col_end (1-based, inclusive) of a row as an Interval, or None
    when those columns hold no base of the row. Both strands, gaps before the motif
    not counted.
    """
    offset = _bases(row.seq[:col_start - 1])
    length = _bases(row.seq[col_start - 1:col_end])
    if length == 0:
        return None
    if row.strand == "+":
        start = row.start + offset
    else:
        block_end = row.src_size - row.start      # forward end of the block (exclusive)
        start = block_end - offset - length
    return Interval(chrom=row.contig, start=start, end=start + length, strand=row.strand)


def name_file_coords(interval: Interval) -> tuple:
    """The Java name_file coordinates: 1-based closed."""
    return (interval.start + 1, interval.end)


def java_name_coords(first_row, col_start: int, motif_seq: str) -> tuple:
    """Java's oldMafBasedCoordinates, defects included (legacy mode).

    Counts bases in columns 1..col_start (so the motif's first column too), adds
    the offset from the left end on either strand, and takes the motif length from
    motif_seq (the first Stockholm row). Returns (start, end) as Java names them,
    or None where Java returns -1.
    """
    seq = first_row.seq
    if col_start < 0 or col_start > len(seq):
        return None
    offset = _bases(seq[:col_start])
    if first_row.strand == "+":
        forward_start = first_row.start
    else:
        forward_start = first_row.src_size - (first_row.start + first_row.size)
    start = forward_start + offset
    return (start, start + _bases(motif_seq) - 1)


def window_coords(block, col_start: int, col_end: int, stk_rows: list, config):
    """The name_file (start, end), the Interval and the row used, for one window.

    One formula covers every combination of the three coordinate fixes; with all
    three off it is Java's oldMafBasedCoordinates, with all three on it equals
    columns_to_interval on the reference row. Returns the string reason
    "no reference row" when the reference row or its Stockholm sequence is
    missing, and an Interval of None when the motif holds no base of that row.
    """
    if config.fix("reference_row"):
        row = reference_row(block, config.ref)
        motif = None if row is None else next((s for n, s in stk_rows if n == row.src), None)
        if row is None or motif is None:
            return "no reference row"
    else:
        row, motif = block.rows[0], stk_rows[0][1]
    seq = row.seq
    if col_start < 1 or col_start > len(seq):
        return "no reference row"

    # Bases of the row before the motif. Java counts columns 1..col_start, which
    # includes the motif's first column; that is one too many unless it is a gap.
    if config.fix("gap_first_start"):
        before = _bases(seq[:col_start - 1])
    else:
        before = _bases(seq[:col_start]) - 1
    length = _bases(motif)
    if row.strand == "-" and config.fix("minus_strand_offset"):
        block_end = row.src_size - row.start   # forward end of the block, 1-based closed
        start1 = block_end - before - length + 1
    else:
        left = row.start if row.strand == "+" else row.src_size - (row.start + row.size)
        start1 = left + before + 1
    end1 = start1 + length - 1
    iv = Interval(chrom=row.contig, start=start1 - 1, end=end1, strand=row.strand) if length > 0 else None
    return (start1, end1), iv, row
