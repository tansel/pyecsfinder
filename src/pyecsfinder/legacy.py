"""Deliberate differences from Java, legacy mode and the parity checks
.

Each name in FIXES is one behaviour that differs from Java ECSFinder 4fe5ac7 on
purpose. --legacy switches all of them off and gives SISSIz the one
constant seed the Java reference runs used.
"""

from __future__ import annotations

import dataclasses
import math
import statistics
from pathlib import Path
from dataclasses import dataclass

FIXES = (
    "both_strands",         # the reverse strand is scored even when the sense strand fails
    "gap_first_start",      # start no longer off by one when the motif starts on a gap
    "minus_strand_offset",  # minus-strand rows measured from the right end
    "reference_row",        # coordinates from the -ref row, not the first row
    "fresh_outputs",        # never append to an earlier run's outputs
    "reverse_strand_columns",  # the reverse strand loses its own all-gap columns
    "maf_blocks",           # a MAF block runs from one "a" line to the next
)


def fixes() -> list:
    """The deliberate differences from Java, in a fixed order."""
    return list(FIXES)


def apply_legacy(config, reference_seed: int):
    """The config for a --legacy run: no fixes, and the reference runs' constant seed."""
    return dataclasses.replace(config, legacy=True, active_fixes=(), seed=reference_seed,
                               prefilter=False)


@dataclass
class Comparison:
    equal: bool
    n_only_python: int
    n_only_java: int
    n_label_mismatch: int
    max_rel_diff: float
    worst: str


def _rel(a: float, b: float) -> float:
    if a == b or (math.isnan(a) and math.isnan(b)):
        return 0.0
    # NaN on one side only, or an infinity against anything else, never compares
    # equal. Without the NaN case the difference would be NaN, and NaN > x is
    # false, so the mismatch would pass unnoticed.
    if math.isnan(a) or math.isnan(b) or math.isinf(a) or math.isinf(b):
        return math.inf
    return abs(a - b) / max(abs(a), abs(b), 1e-300)


def compare_runs(python_rows: dict, java_rows: dict, python_labels: dict,
                 java_labels: dict, tol: float = 1e-9) -> Comparison:
    """Compare a --legacy run with a Java reference run.

    Rows map name_file to its nine features; labels map name_file to TP or FP.
    """
    only_py = set(python_rows) - set(java_rows)
    only_java = set(java_rows) - set(python_rows)
    worst, max_rel = "", 0.0
    for name in sorted(set(python_rows) & set(java_rows)):
        for key, a in python_rows[name].items():
            r = _rel(float(a), float(java_rows[name][key]))
            if r > max_rel:
                max_rel, worst = r, f"{name}:{key}"
    mism = sum(1 for n in set(python_labels) & set(java_labels)
               if python_labels[n] != java_labels[n])
    return Comparison(
        equal=(not only_py and not only_java and max_rel <= tol and mism == 0),
        n_only_python=len(only_py), n_only_java=len(only_java),
        n_label_mismatch=mism, max_rel_diff=max_rel, worst=worst)


@dataclass
class VersionBar:
    passed: bool
    call_agreement: float
    median_rel_diff: float
    n_paired: int
    n_unpaired: int
    n_disagree: int


def count_hybrid_blocks(hybrid_dir: Path) -> int:
    """How many hybrid-block MAF files a checkout holds (538 at ECSFinder 4fe5ac7).

    The set is named by its files, not by a fixed number.
    """
    return len(list(Path(hybrid_dir).glob("*/*.maf")))


def version_bar(n_blocks: int, expected_blocks: int, new: dict, old: dict) -> VersionBar:
    """The tool-version bar from a paired run on the hybrid blocks.

    n_blocks is how many blocks the paired run covered and expected_blocks how many
    the checkout holds (count_hybrid_blocks); the contract requires them equal.

    new and old map a candidate key (chrom, start, end, strand) to a pair
    (label, features). A candidate found by only one side counts as a
    disagreement.
    """
    if not (n_blocks == expected_blocks > 0):
        raise ValueError(f"the paired run covered {n_blocks} blocks; the checkout holds "
                         f"{expected_blocks}, and the bar needs every one")
    keys = set(new) | set(old)
    paired = set(new) & set(old)
    unpaired = len(keys - paired)
    disagree = unpaired + sum(1 for k in paired if new[k][0] != old[k][0])
    diffs = [_rel(float(a), float(old[k][1][f]))
             for k in paired for f, a in new[k][1].items()]
    agreement = 1.0 - disagree / len(keys) if keys else 1.0
    med = statistics.median(diffs) if diffs else 0.0
    return VersionBar(passed=(agreement >= 0.99 and med <= 0.01),
                      call_agreement=agreement, median_rel_diff=med,
                      n_paired=len(paired), n_unpaired=unpaired, n_disagree=disagree)
