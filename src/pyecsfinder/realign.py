"""The optional MAFFT step (-mafft, or the paper preset), as Java's MAFFT path does it.

A block is split into parts of max_block columns overlapping by overlap columns,
each part is realigned with mafft-ginsi and folded with RNALalifold, and window
columns are mapped back to the genome through the realigned reference row.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

from . import coords, fold, tools


@dataclass
class Part:
    block: int
    part: int
    start: int          # genome span of the part, 1-based closed (Java's coordinateMap)
    end: int
    strand: str
    ref_aligned: str    # the reference row after realignment


def _bases(s: str) -> int:
    return len(s) - s.count("-")


def split_block(block, ref_row, max_block: int, overlap: int) -> list:
    """Java splitAndWriteBlocks: (part number, column slice, genome start, end)."""
    full = len(block.rows[0].seq)
    out, part = [], 1
    for i in range(0, full, max_block - overlap):
        j = min(i + max_block, full)
        up_to = _bases(ref_row.seq[:i])
        n = _bases(ref_row.seq[i:j])
        if ref_row.strand == "+":
            g_start = ref_row.start + up_to + 1
            g_end = g_start + n - 1
        else:
            g_end = ref_row.src_size - ref_row.start - up_to
            g_start = g_end - n + 1
        out.append((part, slice(i, j), min(g_start, g_end), max(g_start, g_end)))
        part += 1
    return out


def parse_fasta(text: str) -> list:
    rows, name, seq = [], None, []
    for line in text.splitlines():
        if line.startswith(">"):
            if name is not None:
                rows.append((name, "".join(seq)))
            name, seq = line[1:].strip(), []
        elif name is not None:
            seq.append(line.strip())
    if name is not None:
        rows.append((name, "".join(seq)))
    return rows


def realign_block(block, config, paths, workdir: Path, fold_timeout: int | None = None) -> tuple:
    """Realign and fold one block; returns ([(Window, Part)], early drops)."""
    ref = coords.reference_row(block, config.ref)
    if ref is None:
        return [], [("block", f"b{block.number}", "no reference row", "needed to realign")]
    found, drops = [], []
    if fold_timeout is None:
        fold_timeout = 0 if config.legacy else config.timeout_s    # Java waits on MAFFT
    wd = workdir / f"b{block.number}"
    wd.mkdir(parents=True, exist_ok=True)
    for part, cols, g_start, g_end in split_block(block, ref, config.max_block, config.overlap):
        fasta = wd / f"part_{part}.fasta"
        fold.write_fasta([(r.src, r.seq[cols].replace(".", "")) for r in block.rows], fasta)
        res = tools.run_tool(tools.mafft_command(paths["mafft-ginsi"], fasta.name, config.threads),
                             fold_timeout, cwd=wd)
        if res.status != "ok":
            drops.append(("block", f"b{block.number}.p{part}", "timeout" if res.status == "timeout"
                          else "tool error", "mafft-ginsi"))
            continue
        aligned = [(n, s.upper()) for n, s in parse_fasta(res.stdout)]
        ref_aligned = next((s for n, s in aligned if n == ref.src), None)
        if ref_aligned is None:
            drops.append(("block", f"b{block.number}.p{part}", "no reference row", "after MAFFT"))
            continue
        info = Part(block.number, part, g_start, g_end, ref.strand, ref_aligned)
        windows, r2 = fold.run_rnalalifold(paths["RNALalifold"], aligned, block.number,
                                           wd / f"fold_{part}", config.max_bp_span, fold_timeout,
                                           part=part, id_start=part)
        if r2.status != "ok":
            drops.append(("block", f"b{block.number}.p{part}",
                          "timeout" if r2.status == "timeout" else "tool error", "RNALalifold"))
            continue
        found.extend((w, info) for w in windows)
    return found, drops


def window_coords(block, window, part: Part, config):
    """Java getRealCoordinates for one realigned window: name_file coords, Interval, row."""
    row = coords.reference_row(block, config.ref) if config.fix("reference_row") else block.rows[0]
    if config.fix("reference_row"):
        motif = next((s for n, s in window.rows if n == row.src), None) if row else None
        if motif is None:
            return "no reference row"
    else:
        motif = window.rows[0][1]
    if window.col_start < 1 or window.col_start > len(part.ref_aligned) + 1:
        return "no reference row"
    offset = _bases(part.ref_aligned[:window.col_start - 1])
    length = _bases(motif)
    if part.strand == "+":
        s1 = part.start + offset
        e1 = s1 + length - 1
    else:
        e1 = part.end - offset
        s1 = e1 - length + 1
    if s1 > e1:
        s1, e1 = e1, s1
    iv = coords.Interval(chrom=row.contig, start=s1 - 1, end=e1, strand=row.strand) if length else None
    return (s1, e1), iv, row
