"""Scoring one window on both strands: the second half of Java's ScanItFast.run
.

Each strand goes through SISSIz, RNAalifold and R-scape and becomes an Outcome:
kept with its features, or dropped with a reason. Both strands are scored on
their own. An unexpected error drops the window's candidates with the error
described; it never escapes to end the run.
"""

from __future__ import annotations

import shutil
import tempfile
from dataclasses import dataclass, field
from pathlib import Path

from . import candidate, coords, features, fold, outputs, seeds, tools

DROP_REASONS = ["too few sequences", "too short", "gap filter", "MPI filter",
                "no reference row", "pre-filter", "z-score cut", "timeout", "tool error"]


def drop_reasons() -> list:
    return list(DROP_REASONS)


@dataclass
class Outcome:
    candidate_id: str
    strand: str                 # "+" or "-" on the genome
    sense: bool                 # True for the block's own strand
    status: str                 # "kept" or "dropped"
    reason: str | None = None
    detail: str = ""
    name_file: str = ""
    interval: coords.Interval | None = None
    features: dict | None = None
    clustal: str = ""
    stockholm: str = ""
    structure: str = ""         # RNAalifold consensus structure of the scored alignment
    timings: dict = field(default_factory=dict)   # tool name -> seconds


@dataclass
class WindowTask:
    window: fold.Window
    stats_rows: list            # Stockholm rows, for the statistics
    coords: tuple               # name_file (start, end)
    interval: coords.Interval | None
    chrom: str
    block_strand: str
    config: object              # config.RunConfig (not imported, to keep this module light)
    paths: dict


def _drop(cid, strand, sense, reason, detail="", timings=None):
    return Outcome(cid, strand, sense, "dropped", reason=reason, detail=detail,
                   timings=dict(timings or {}))


def _timed(timings: dict, name: str, result):
    timings[name] = timings.get(name, 0.0) + result.elapsed_s
    return result


def score_strand(task: WindowTask, stats, sense: bool, workdir: Path) -> Outcome:
    cfg, paths = task.config, task.paths
    tag = "sense" if sense else "antisense"
    cid = f"{task.window.window_id}:{tag}"
    strand = task.block_strand if sense else ("-" if task.block_strand == "+" else "+")
    stem = stats.bed_stem(task.chrom, *task.coords) + ("" if sense else "rc")
    rows = stats.forward if sense else stats.reverse
    t: dict = {}
    workdir.mkdir(parents=True, exist_ok=True)
    # On disk every name is made safe (a MAF source name may hold "../");
    # name_file keeps the Java form. For ordinary names the two are the same.
    aln = workdir / f"{outputs.safe_file_name(stem)}.aln"
    aln.write_text(candidate.clustal(stats.names, rows), encoding="utf-8")

    seed = seeds.sissiz_seed(cfg, cid)
    r = _timed(t, "SISSIz", tools.run_tool(tools.sissiz_command(paths["SISSIz"], aln.name, seed),
                                           cfg.timeout_s, cwd=workdir))
    if r.status == "timeout":
        return _drop(cid, strand, sense, "timeout", "SISSIz", t)
    try:
        sz = features.parse_sissiz(r.stdout)
    except features.ParseError as exc:
        return _drop(cid, strand, sense, "tool error", f"SISSIz: {exc}", t)
    if sz is None:
        return _drop(cid, strand, sense, "tool error", "SISSIz: no result line", t)
    if sz.zscore > cfg.sszr:
        return _drop(cid, strand, sense, "z-score cut", f"z={sz.zscore}", t)

    final = stats.bed_stem(task.chrom, *task.coords) + f"_{int(sz.zscore * -100)}_{strand}"
    disk = outputs.safe_file_name(final)
    final_aln = workdir / f"{disk}.aln"
    shutil.move(aln, final_aln)
    ra = _timed(t, "RNAalifold", tools.run_tool(
        tools.rnaalifold_command(paths["RNAalifold"], final_aln.name, disk), cfg.timeout_s, cwd=workdir))
    if ra.status == "timeout":
        return _drop(cid, strand, sense, "timeout", "RNAalifold", t)
    if ra.status != "ok":
        return _drop(cid, strand, sense, "tool error", "RNAalifold", t)
    stk = workdir / f"{disk}.stk"
    rs = _timed(t, "R-scape", tools.run_tool(
        tools.rscape_command(paths["R-scape"], stk.name, seeds.rscape_seed()), cfg.timeout_s,
        cwd=workdir))
    if rs.status == "timeout":
        return _drop(cid, strand, sense, "timeout", "R-scape", t)
    if rs.status != "ok" or any("Fatal exception" in ln or "IncompleteGamma" in ln
                                for ln in rs.stdout.splitlines()):
        return _drop(cid, strand, sense, "tool error", "R-scape", t)
    try:
        # Java: no energy line reads as 0 and 0 (FilterOutput.processTxtFile).
        energies = features.parse_rnaalifold(ra.stdout)
        rsc = features.parse_rscape(workdir, disk)
    except features.ParseError as exc:
        return _drop(cid, strand, sense, "tool error", str(exc), t)
    length = task.coords[1] - task.coords[0]
    feats = features.build_features(energies, rsc, sz, stats.mpi, length)
    iv = task.interval
    if iv is not None and not sense:
        iv = coords.Interval(iv.chrom, iv.start, iv.end, strand)
    return Outcome(cid, strand, sense, "kept", name_file=f"{final}.aln", interval=iv,
                   features=feats, clustal=final_aln.read_text(encoding="utf-8", errors="replace"),
                   stockholm=stk.read_text(encoding="utf-8", errors="replace") if stk.exists() else "",
                   structure=features.consensus_structure(ra.stdout), timings=t)


def score_window(task: WindowTask) -> list:
    """Both strands of one window, as two outcomes: sense first."""
    w = task.window
    anti = "-" if task.block_strand == "+" else "+"
    ids = (f"{w.window_id}:sense", f"{w.window_id}:antisense")
    try:
        return _score_window(task, ids, anti)
    except Exception as exc:  # noqa: BLE001  (contained, described, never fatal)
        detail = f"unexpected error: {type(exc).__name__}: {exc}"[:500]
        return [_drop(ids[0], task.block_strand, True, "tool error", detail),
                _drop(ids[1], anti, False, "tool error", detail)]


def _score_window(task: WindowTask, ids: tuple, anti: str) -> list:
    cfg = task.config
    stats, reason = candidate.window_stats(task.stats_rows, coords.ref_pattern(cfg.ref),
                                           cfg.fix("reverse_strand_columns"))
    if stats is None:
        return [_drop(ids[0], task.block_strand, True, reason),
                _drop(ids[1], anti, False, reason)]
    if not (stats.gaps <= cfg.max_gaps and stats.mpi >= cfg.min_mpi):
        reason = "gap filter" if stats.gaps > cfg.max_gaps else "MPI filter"
        return [_drop(ids[0], task.block_strand, True, reason),
                _drop(ids[1], anti, False, reason)]
    with tempfile.TemporaryDirectory(prefix="pyecsf-") as tmp:
        sense = score_strand(task, stats, True, Path(tmp) / "s")
        if sense.status == "dropped" and not cfg.fix("both_strands"):
            # Java returns from run() here, so the reverse strand is never scored.
            other = _drop(ids[1], anti, False, sense.reason,
                          "not scored: the sense strand failed (Java behaviour, --legacy)")
        else:
            other = score_strand(task, stats, False, Path(tmp) / "a")
    return [sense, other]
