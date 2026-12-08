"""Per-window statistics and filters: the first half of Java's ScanItFast.run.

This is a line-by-line port. Quirks that change features are kept on purpose
, each marked "Java:" below, so --legacy parity holds. The Java
reverse-strand column removal (the reverse-strand defect) is the recorded fix
reverse_strand_columns; gap-gap pairs still count as identical in MPI.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

FWD = {"A": 0, "T": 1, "C": 2, "G": 3, "N": 4, "-": 5}
REV = {"A": 1, "T": 0, "C": 3, "G": 2, "N": 4, "-": 5}
LETTERS = "ATCGN-"


def normalise_species(name: str) -> str:
    """Java normalizeSpeciesName: drop from the first dot, keep the first two _ parts."""
    dot = name.find(".")
    base = name[:dot] if dot >= 0 else name
    parts = base.split("_")
    return parts[0] + "_" + parts[1] if len(parts) >= 2 else base


def java_sum(values) -> float:
    """Left-to-right float sum, as Java's loop does it.

    Python 3.12's sum() of floats uses compensated summation, which is more accurate
    and so not Java's arithmetic; a last-bit difference can move a truncated MPI from
    63.9 to 64.0 (found by the Java parity benchmark, 2026-10-23).
    """
    total = 0.0
    for v in values:
        total += v
    return total


def trunc(x: float, digits: int) -> float:
    """Java (double)(int)(10^d * x) / 10^d: truncation toward zero, NaN to 0."""
    if math.isnan(x):
        return 0.0
    f = 10 ** digits
    return int(x * f) / f


def java_double(x: float) -> str:
    """Java Double.toString for the values ECSFinder writes into names."""
    if x == int(x) and abs(x) < 1e7:
        return f"{x:.1f}"
    return repr(x)


@dataclass
class WindowStats:
    names: list
    forward: list        # rows as strings over ATCGN-
    reverse: list        # reverse complements, columns removed the Java way
    n_seqs: int
    mpi: float           # percent
    mpi_sd: float
    shannon: float
    gc: float
    gaps: float          # percent

    def bed_stem(self, chrom: str, start: int, end: int) -> str:
        """Java's BedFile with tabs as underscores: coordinates and stats."""
        return "_".join([
            chrom, str(start), str(end),
            str(self.n_seqs), java_double(trunc(self.mpi, 1)), java_double(trunc(self.mpi_sd, 1)),
            java_double(trunc(self.shannon, 2)), java_double(trunc(self.gc, 1)),
            java_double(trunc(self.gaps, 1))])


def window_stats(rows: list, ref_pattern, reverse_strand_columns: bool = True) -> tuple:
    """Filter a window's rows and compute its statistics.

    With reverse_strand_columns (the default) the reverse rows lose the
    mirror image of the forward all-gap columns, which are their own all-gap
    columns; without it, the Java indices (the reverse-strand defect).

    Returns (WindowStats, None) or (None, reason) with reason one of the run's
    drop reasons.
    """
    fwd_rows, rev_rows, names = [], [], []
    for name, seq in rows:
        s = seq.upper()
        f = [0] * len(s)
        r = [0] * len(s)
        for i, ch in enumerate(s):
            if ch not in FWD:
                continue  # Java: an invalid character is left as 0, which reads as A
            f[i] = FWD[ch]
            r[len(s) - i - 1] = REV[ch]
        sp = normalise_species(name)
        if sp not in names:
            names.append(sp)
            fwd_rows.append(f)
            rev_rows.append(r)

    if not fwd_rows:
        return None, "too few sequences"
    # Java: drop rows where N or gaps make up half the window or more.
    required = int(0.5 * len(fwd_rows[0]))
    keep = [i for i, f in enumerate(fwd_rows) if f.count(4) < required and f.count(5) < required]
    fwd_rows = [fwd_rows[i] for i in keep]
    rev_rows = [rev_rows[i] for i in keep]
    names = [names[i] for i in keep]
    if len(fwd_rows) <= 3:
        return None, "gap filter"

    ncols = len(fwd_rows[0])
    drop = {c for c in range(ncols) if all(f[c] in (4, 5) for f in fwd_rows)}
    fwd_rows = [[x for c, x in enumerate(f) if c not in drop] for f in fwd_rows]
    # The reverse rows run backwards, so forward column c is column ncols-1-c
    # there. Java removes index c itself (the reverse-strand defect, --legacy).
    rev_drop = {ncols - 1 - c for c in drop} if reverse_strand_columns else drop
    rev_rows = [[x for c, x in enumerate(r) if c not in rev_drop] for r in rev_rows]

    n = len(fwd_rows)
    # Java checks goodSeqs <= 3 again here; removing columns cannot change the
    # row count, so that second check never fires and is not repeated.
    if not any(ref_pattern.search(nm) for nm in names):
        return None, "no reference row"

    out_cols = len(fwd_rows[0])
    column = []
    for k in range(out_cols):
        # Java counts pairs i < j where neither is N (gaps, 5, count as comparable),
        # and identical pairs among them. From symbol counts that is C(m, 2) pairs
        # and the sum of C(count, 2) per symbol: the same integers, in O(n).
        counts = [0] * 6
        for row in fwd_rows:
            counts[row[k]] += 1
        m = n - counts[4]
        total = m * (m - 1) // 2
        ident = sum(c * (c - 1) // 2 for i, c in enumerate(counts) if i != 4)
        column.append(ident / total if total > 0 else 0.0)
    mpi = java_sum(column) / len(column) if column else 0.0

    total_chars = [0.0] * 5
    shannon = 0.0
    for c in range(out_cols):
        chars = [0.0] * 5
        for j in range(n):
            x = fwd_rows[j][c]
            idx = 4 if x == 5 else x
            chars[idx] += 1.0
            total_chars[idx] += 1.0
        for z in range(5):
            if chars[z] != 0:
                p = chars[z] / n
                shannon += p * (math.log(p) / math.log(2))

    var = java_sum((v - mpi) ** 2 for v in column)
    sd = math.sqrt(var / (len(column) - 1)) if len(column) > 1 else float("nan")
    acgt = total_chars[0] + total_chars[1] + total_chars[2] + total_chars[3]
    stats = WindowStats(
        names=names,
        forward=["".join(LETTERS[x] for x in f) for f in fwd_rows],
        reverse=["".join(LETTERS[x] for x in r) for r in rev_rows],
        n_seqs=n, mpi=mpi * 100, mpi_sd=sd,
        shannon=-1 * shannon / out_cols,
        gc=100 * (total_chars[2] + total_chars[3]) / acgt if acgt else float("nan"),
        gaps=100 * total_chars[4] / (out_cols * n))
    return stats, None


def clustal(names: list, rows: list) -> str:
    """Java's Clustal file: name cut to 20, padded to 25, then the row."""
    lines = ["CLUSTAL format \n\n"]
    for nm, row in zip(names, rows):
        short = nm[:20]
        lines.append(short + " " * (25 - len(short)) + row + "\n")
    return "".join(lines)
