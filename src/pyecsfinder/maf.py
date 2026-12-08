"""MAF reading, merging and filtering, as Java's MergeNFilter does it.

A block runs from one "a" line to the next; "i", "e" and "q" lines and blank
lines never end it (fix maf_blocks). Java instead treats a block as a run
of consecutive "s" lines, so in a UCSC multiz MAF every "i" line cuts a block;
--legacy keeps that reading for parity.
"""

from __future__ import annotations

import gzip
from dataclasses import dataclass, field
from pathlib import Path

from .errors import InputError


def open_maf(path: Path):
    """Open a MAF file for reading text, gzip-compressed (.gz) or not."""
    path = Path(path)
    if path.suffix == ".gz":
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return open(path, encoding="utf-8", errors="replace")


@dataclass(frozen=True)
class MafRow:
    src: str
    start: int
    size: int
    strand: str
    src_size: int
    seq: str

    @property
    def species(self) -> str:
        dot = self.src.find(".")
        return self.src[:dot] if dot > 0 else self.src

    @property
    def contig(self) -> str:
        """Java's mafContig: the part after the first dot, or the whole name."""
        dot = self.src.find(".")
        return self.src[dot + 1:] if 0 <= dot < len(self.src) - 1 else self.src


@dataclass
class Block:
    number: int  # 1-based, counted like Java's blockAln over output.maf
    rows: list = field(default_factory=list)


def parse_row(line: str, where: str = "") -> MafRow:
    tok = line.split()
    at = f"{where}: " if where else ""
    if len(tok) < 7:
        raise InputError(f"{at}MAF s line has {len(tok)} fields, need 7: {line[:60]!r}")
    try:
        row = MafRow(src=tok[1], start=int(tok[2]), size=int(tok[3]), strand=tok[4],
                     src_size=int(tok[5]), seq=tok[-1])
    except ValueError:
        raise InputError(f"{at}MAF s line has a non-integer position: {line[:60]!r}") from None
    if row.strand not in ("+", "-"):
        raise InputError(f"{at}MAF s line has strand {row.strand!r}, need + or -")
    return row


def _s_runs(path: Path):
    """Yield each run of consecutive s lines in a MAF file, as Java reads it."""
    run = []
    with open_maf(path) as fh:
        for n, raw in enumerate(fh, 1):
            line = raw.rstrip("\n")
            if line.startswith("s"):
                run.append((line, f"{path}:{n}"))
            elif run:
                yield run
                run = []
    if run:
        yield run


def _a_blocks(path: Path):
    """Yield the s lines of each block, a block running from one "a" line to the next."""
    run = None
    with open_maf(path) as fh:
        for n, raw in enumerate(fh, 1):
            line = raw.rstrip("\n")
            if line.startswith("a"):
                if run:
                    yield run
                run = []
            elif line.startswith("s ") or line.startswith("s\t"):
                if run is None:
                    run = []          # an s line before any "a" line still forms a block
                run.append((line, f"{path}:{n}"))
    if run:
        yield run


def iter_blocks(paths: list, proper_blocks: bool = True):
    """Yield (block, removed rows) one block at a time, numbered across all files.

    Drops ancestral rows and later rows of a species already seen; keeps blocks with
    at least two species. proper_blocks reads blocks from "a" line to "a" line;
    without it, as runs of consecutive "s" lines (Java). The numbering does not depend
    on any later filter, so a shard or region run numbers blocks as the full run does.
    """
    reader = _a_blocks if proper_blocks else _s_runs
    number = 0
    for path in paths:
        for run in reader(Path(path)):
            kept, dups = {}, []
            for line, where in run:
                row = parse_row(line, where)
                if row.species == "ancestral_sequences":
                    continue
                if row.species in kept:
                    dups.append(row)
                else:
                    kept[row.species] = row
            lengths = {len(r.seq) for r in kept.values()}
            if len(lengths) > 1:
                raise InputError(f"{run[0][1]}: the rows of this block have different lengths "
                                 f"({sorted(lengths)})")
            if len(kept) > 1:
                number += 1
                yield Block(number=number, rows=list(kept.values())), dups
            elif dups:
                yield None, dups


def merge_and_filter(paths: list, proper_blocks: bool = True) -> tuple:
    """All blocks at once: (blocks, removed rows). For small inputs and tests;
    runs stream with iter_blocks."""
    blocks, removed = [], []
    for block, dups in iter_blocks(paths, proper_blocks):
        removed.extend(dups)
        if block is not None:
            blocks.append(block)
    return blocks, removed


def write_header(fh) -> None:
    fh.write("##maf version=2\n# merged and filtered by PyECSFinder\n\n")


def write_block(fh, block) -> None:
    """One block of output.maf, tab-separated like the Java output."""
    fh.write("a\n")
    for r in block.rows:
        fh.write("\t".join(["s", r.src, str(r.start), str(r.size), r.strand,
                            str(r.src_size), r.seq]) + "\n")
    fh.write("\n")


def write_maf(blocks: list, path: Path) -> None:
    """Write the merged alignment (output.maf), tab-separated like the Java output."""
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("##maf version=2\n# merged and filtered by PyECSFinder\n\n")
        for b in blocks:
            fh.write("a\n")
            for r in b.rows:
                fh.write("\t".join(["s", r.src, str(r.start), str(r.size), r.strand,
                                    str(r.src_size), r.seq]) + "\n")
            fh.write("\n")
