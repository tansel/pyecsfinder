"""RNALalifold windows and Stockholm parsing, as the Java pipeline reads them."""

from __future__ import annotations

import re
from dataclasses import dataclass
from pathlib import Path

from . import tools


@dataclass
class Window:
    """One RNALalifold local structure: alignment columns and the rows over them."""

    block: int
    record: int          # order within the block's Stockholm output
    part: int            # realignment part (1 when not split)
    col_start: int       # 1-based, from the GF ID
    col_end: int
    rows: list           # [(name, aligned sequence)] as written in the Stockholm record
    rf: str
    ss_cons: str

    @property
    def window_id(self) -> str:
        return f"b{self.block}.p{self.part}.r{self.record}.c{self.col_start}-{self.col_end}"


def write_fasta(rows, path: Path) -> None:
    with open(path, "w", encoding="utf-8") as fh:
        for name, seq in rows:
            fh.write(f">{name}\n{seq}\n")


def _gfid_start_end(line: str):
    """Java parseMotifStartFromGFID: every integer in the ID split on _ and ., the
    last two being start and end."""
    nums = []
    for tok in re.split(r"[_.]", line):
        try:
            nums.append(int(tok))
        except ValueError:
            pass
    if not nums:
        return None
    if len(nums) == 1:
        return nums[0], nums[0]
    return nums[-2], nums[-1]


def parse_stockholm(text: str, block: int, part: int = 1) -> list:
    """Parse RNALalifold's multi-record Stockholm output into Windows, in file order."""
    windows, rows, rf, ss, ids = [], [], "", "", None
    for line in text.splitlines():
        if line.startswith("#=GF ID "):
            ids, rows = _gfid_start_end(line), []
        elif line.startswith("#=GC RF"):
            rf = line.split(" ")[-1]
        elif line.startswith("#=GC SS_cons"):
            ss = line.split(" ")[-1]
        elif line.startswith("//"):
            if rows and ids is not None:
                windows.append(Window(block=block, record=len(windows) + 1, part=part,
                                      col_start=ids[0], col_end=ids[1], rows=rows,
                                      rf=rf, ss_cons=ss))
            rows = []
        elif line and not line.startswith("#"):
            name, _, seq = line.partition(" ")
            rows.append((name, seq.strip()))
    return windows


def run_rnalalifold(binary: str, rows, block: int, workdir: Path, max_bp_span: int,
                    timeout_s: int, part: int = 1, id_start=None):
    """Fold one block (or realigned part); returns (windows, ToolResult)."""
    workdir.mkdir(parents=True, exist_ok=True)
    fasta = workdir / f"block_{block}_part_{part}.fasta"
    write_fasta(rows, fasta)
    prefix = f"alifold_{block}"
    res = tools.run_tool(tools.rnalalifold_command(binary, str(fasta), prefix, max_bp_span,
                                                   id_start), timeout_s, cwd=workdir)
    if res.status != "ok":
        return [], res
    text = "".join(p.read_text(encoding="utf-8") for p in sorted(workdir.glob(f"{prefix}_*.stk")))
    for p in workdir.glob(f"{prefix}_*.stk"):
        p.unlink()
    return parse_stockholm(text, block, part), res
