"""The streamed, sharded run.

Blocks are read one at a time. Folding a block is one job; each of its windows is
another, in the same pool, so workers are never idle while a block folds. When a
block's last window is scored, the block is classified and written as one shard
(parts/b<number>.json, written to a temporary name and renamed). Only a bounded
number of blocks are in flight, so memory does not grow with the input. The final
outputs are built from the shards in block order. --resume skips blocks that
already have a shard, after checking that the run's fingerprint matches.
"""

from __future__ import annotations

import concurrent.futures as cf
import json
import os
import sys
import tempfile
import time
from dataclasses import dataclass, field
from pathlib import Path

from . import classify, coords, fold, maf, scoring
from .errors import OutputDirError

MIN_SEQS_PER_BLOCK = 5
MIN_SPAN = 50          # Java: windows whose name_file end - start is below 50 are skipped
PREFILTER_JACCARD = 0.9


# --- block selection -------------------------------------------------------

def block_span(row):
    """The forward-genome span of a block's row: (contig, start, end), 0-based half-open."""
    if row.strand == "+":
        return row.contig, row.start, row.start + row.size
    return row.contig, row.src_size - row.start - row.size, row.src_size - row.start


def read_regions(path) -> dict:
    """A BED file as {chrom: [(start, end)]}; header and comment lines skipped."""
    regions: dict = {}
    with open(path, encoding="utf-8") as fh:
        for n, line in enumerate(fh, 1):
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            f = line.split()
            try:
                regions.setdefault(f[0], []).append((int(f[1]), int(f[2])))
            except (IndexError, ValueError):
                from .errors import InputError
                raise InputError(f"{path}:{n}: not a BED line: {line.strip()[:60]!r}") from None
    return regions


def selected(block, config, regions) -> bool:
    """Whether a block is in this run: shard k/N by block number, then regions and chromosomes."""
    if config.shard:
        k, n = config.shard
        if (block.number - 1) % n != k - 1:
            return False
    if regions is None and not config.chroms:
        return True
    ref = coords.reference_row(block, config.ref)
    if ref is None:
        return False
    chrom, s, e = block_span(ref)
    if config.chroms and chrom not in config.chroms:
        return False
    if regions is not None:
        return any(rs < e and s < re_ for rs, re_ in regions.get(chrom, ()))
    return True


# --- jobs run in workers ---------------------------------------------------------

def fold_block(block, config, paths, tmp_root: str):
    """Fold one block into window tasks; returns (tasks, early drops). Never raises."""
    from . import realign
    drops = []
    try:
        workdir = Path(tmp_root) / f"b{block.number}"
        fold_timeout = 0 if config.legacy else config.timeout_s      # legacy folds untimed
        if config.realign:
            parts, part_drops = realign.realign_block(block, config, paths, workdir,
                                                      fold_timeout=fold_timeout)
            drops.extend(part_drops)
        else:
            windows, res = fold.run_rnalalifold(paths["RNALalifold"],
                                                [(r.src, r.seq) for r in block.rows], block.number,
                                                workdir, config.max_bp_span, fold_timeout)
            if res.status != "ok":
                reason = "timeout" if res.status == "timeout" else "tool error"
                return [], [("block", f"b{block.number}", reason, "RNALalifold")]
            parts = [(w, None) for w in windows]
        tasks, kept_spans = [], []
        for w, part in parts:
            got = realign.window_coords(block, w, part, config) if part else \
                coords.window_coords(block, w.col_start, w.col_end, w.rows, config)
            if isinstance(got, str):
                drops.append(("window", w.window_id, got, ""))
                continue
            (s1, e1), iv, row = got
            if e1 - s1 < MIN_SPAN:
                drops.append(("window", w.window_id, "too short", f"{e1 - s1 + 1} nt"))
                continue
            if config.prefilter and not config.legacy and iv is not None:
                dup = next((k for k in kept_spans if _jaccard(k, (iv.start, iv.end)) >= PREFILTER_JACCARD),
                           None)
                if dup is not None:
                    drops.append(("window", w.window_id, "pre-filter",
                                  f"overlaps an earlier window by {PREFILTER_JACCARD:.0%} or more"))
                    continue
                kept_spans.append((iv.start, iv.end))
            strand = row.strand if config.fix("reference_row") else block.rows[0].strand
            chrom = row.contig if config.fix("reference_row") else block.rows[0].contig
            tasks.append(scoring.WindowTask(window=w, stats_rows=w.rows, coords=(s1, e1), interval=iv,
                                          chrom=chrom, block_strand=strand, config=config, paths=paths))
        return tasks, drops
    except Exception as exc:  # noqa: BLE001 
        return [], drops + [("block", f"b{block.number}", "tool error",
                             f"unexpected error: {type(exc).__name__}: {exc}"[:500])]


def _jaccard(a, b) -> float:
    inter = max(0, min(a[1], b[1]) - max(a[0], b[0]))
    union = max(a[1], b[1]) - min(a[0], b[0])
    return inter / union if union else 0.0


class _Serial(cf.Executor):
    """An executor that runs each job at once, in this process (threads == 1)."""

    def submit(self, fn, /, *args, **kwargs):
        f = cf.Future()
        try:
            f.set_result(fn(*args, **kwargs))
        except BaseException as exc:  # noqa: BLE001
            f.set_exception(exc)
        return f


# --- shards ----------------------------------------------------------------------

def _iv(iv):
    return None if iv is None else [iv.chrom, iv.start, iv.end, iv.strand]


def shard_record(block_number: int, drops: list, outcomes: list, preds: dict) -> dict:
    """What a block contributes to the outputs; alignments are kept for TPs only."""
    rows = []
    for o in outcomes:
        p = preds.get(o.candidate_id)
        tp = p is not None and p.label == "TP"
        rows.append({
            "id": o.candidate_id, "strand": o.strand, "sense": o.sense, "status": o.status,
            "reason": o.reason, "detail": o.detail, "name_file": o.name_file,
            "interval": _iv(o.interval), "features": o.features,
            "probability": None if p is None else p.probability,
            "label": None if p is None else p.label, "structure": o.structure,
            "timings": o.timings,
            "clustal": o.clustal if tp else "", "stockholm": o.stockholm if tp else ""})
    return {"block": block_number, "drops": drops, "candidates": rows}


def shard_path(parts: Path, number: int) -> Path:
    return parts / f"b{number:09d}.json"


def write_shard(parts: Path, record: dict) -> None:
    final = shard_path(parts, record["block"])
    tmp = final.with_suffix(".json.tmp")
    tmp.write_text(json.dumps(record, separators=(",", ":"), default=str), encoding="utf-8")
    os.replace(tmp, final)          # atomic: a half-written shard is never read


def read_shards(parts: Path):
    """Every complete shard, in block order."""
    for p in sorted(parts.glob("b*.json")):
        yield json.loads(p.read_text(encoding="utf-8"))


def _order(row) -> tuple:
    """Rows within a block: by part, then record, sense before antisense."""
    wid, tag = row["id"].rsplit(":", 1)
    b, p, r, _ = wid.split(".", 3)
    return int(p[1:]), int(r[1:]), tag != "sense"


# --- progress --------------------------------------------------------------------

@dataclass
class Progress:
    out: Path
    every_s: float
    show: bool
    t0: float = field(default_factory=time.monotonic)
    last: float = 0.0
    blocks_read: int = 0
    blocks_done: int = 0
    blocks_resumed: int = 0
    windows_done: int = 0
    candidates: int = 0
    reasons: dict = field(default_factory=dict)

    def tick(self, force: bool = False) -> None:
        now = time.monotonic()
        if not force and now - self.last < self.every_s:
            return
        self.last = now
        state = {"elapsed_s": round(now - self.t0, 1), "blocks_read": self.blocks_read,
                 "blocks_done": self.blocks_done, "blocks_resumed": self.blocks_resumed,
                 "windows_done": self.windows_done, "candidates": self.candidates,
                 "drops_by_reason": dict(sorted(self.reasons.items()))}
        tmp = self.out / "progress.json.tmp"
        tmp.write_text(json.dumps(state, indent=1) + "\n", encoding="utf-8")
        os.replace(tmp, self.out / "progress.json")
        if self.show:
            drops = ", ".join(f"{k} {v}" for k, v in sorted(self.reasons.items())) or "none"
            print(f"[{state['elapsed_s']:>8.0f}s] blocks {self.blocks_done}/{self.blocks_read} done"
                  f" ({self.blocks_resumed} resumed), {self.windows_done} windows, "
                  f"{self.candidates} candidates; drops: {drops}", file=sys.stderr)


# --- the run ---------------------------------------------------------------------

@dataclass
class _Block:
    number: int
    drops: list
    folded: bool = False        # the fold job has returned
    pending: int = 0            # score jobs still running
    outcomes: list = field(default_factory=list)


def stream(files: list, out: Path, config, paths: dict, model, resume: bool, removed_fh, maf_fh,
           progress: Progress) -> None:
    """Fold, score and shard every selected block; returns when all shards are written."""
    parts = out / "parts"
    parts.mkdir(exist_ok=True)
    for stale in parts.glob("*.tmp"):
        stale.unlink()
    regions = read_regions(config.regions) if config.regions else None
    limit = max(2, 2 * config.threads)
    executor = _Serial() if config.threads == 1 else cf.ProcessPoolExecutor(max_workers=config.threads)
    blocks = maf.iter_blocks(files, proper_blocks=config.fix("maf_blocks"))
    in_flight: dict = {}
    futures: dict = {}
    exhausted = False
    with tempfile.TemporaryDirectory(prefix="pyecsfinder-") as tmp:
        try:
            while True:
                while not exhausted and len(in_flight) < limit:
                    try:
                        block, dups = next(blocks)
                    except StopIteration:
                        exhausted = True
                        break
                    for r in dups:
                        removed_fh.write("\t".join(["s", r.src, str(r.start), str(r.size), r.strand,
                                                    str(r.src_size), r.seq]) + "\n")
                    if block is None:
                        continue
                    maf.write_block(maf_fh, block)
                    progress.blocks_read = block.number
                    if not selected(block, config, regions):
                        continue
                    if resume and shard_path(parts, block.number).exists():
                        progress.blocks_resumed += 1
                        progress.blocks_done += 1
                        continue
                    st = _Block(block.number, [])
                    in_flight[block.number] = st
                    if len(block.rows) < MIN_SEQS_PER_BLOCK:
                        st.drops.append(("block", f"b{block.number}", "too few sequences",
                                         f"{len(block.rows)} sequences, need {MIN_SEQS_PER_BLOCK}"))
                        _finish(st, parts, model, config, in_flight, progress)
                        continue
                    futures[executor.submit(fold_block, block, config, paths, tmp)] = ("fold", st)
                if not futures:
                    # The refill loop stops only when the input is exhausted or the
                    # in-flight limit is reached, and every block in flight has a
                    # pending job, so no futures means everything is done.
                    if in_flight:  # pragma: no cover  (would be a logic error, never a hang)
                        raise RuntimeError(f"internal error: blocks {sorted(in_flight)} have no jobs")
                    break
                done, _ = cf.wait(list(futures), return_when=cf.FIRST_COMPLETED, timeout=None)
                for f in done:
                    kind, st = futures.pop(f)
                    if kind == "fold":
                        try:
                            tasks, drops = f.result()
                        except Exception as exc:  # noqa: BLE001  (a worker died)
                            tasks, drops = [], [("block", f"b{st.number}", "tool error",
                                                 f"worker failed: {type(exc).__name__}: {exc}"[:500])]
                        st.drops.extend(drops)
                        st.folded = True
                        st.pending = len(tasks)
                        for t in tasks:
                            futures[executor.submit(scoring.score_window, t)] = ("score", st)
                    else:
                        try:
                            got = f.result()
                        except Exception as exc:  # noqa: BLE001  (a worker died)
                            got = []
                            st.drops.append(("window", f"b{st.number}", "tool error",
                                             f"worker failed: {type(exc).__name__}: {exc}"[:500]))
                        st.outcomes.extend(got)
                        st.pending -= 1
                        progress.windows_done += 1
                    if st.folded and st.pending == 0:
                        _finish(st, parts, model, config, in_flight, progress)
                progress.tick()
        finally:
            executor.shutdown(wait=True, cancel_futures=True)
    progress.tick(force=True)


def _finish(st: _Block, parts: Path, model, config, in_flight: dict, progress: Progress) -> None:
    kept = [o for o in st.outcomes if o.status == "kept"]
    preds = classify.predict(model, [o.features for o in kept], config.threshold)
    record = shard_record(st.number, st.drops, st.outcomes, {o.candidate_id: p for o, p in zip(kept, preds)})
    record["candidates"].sort(key=_order)
    write_shard(parts, record)
    in_flight.pop(st.number, None)
    progress.blocks_done += 1
    progress.candidates += len(st.outcomes)
    for reason in [o.reason for o in st.outcomes if o.status == "dropped"] + [d[2] for d in st.drops]:
        progress.reasons[reason] = progress.reasons.get(reason, 0) + 1


# --- fingerprint for --resume ----------------------------------------------

def fingerprint(config, files: list, versions: dict, model_sha: str, version: str) -> dict:
    params = config.to_record()
    for k in ("threads", "verbose"):
        params.pop(k, None)
    return {"pyecsfinder": version, "parameters": params, "run_seed": config.seed,
            "tool_versions": versions, "model_sha256": model_sha,
            "inputs": [[str(f), Path(f).stat().st_size] for f in files]}


def check_resume(out: Path, fp: dict) -> None:
    man = out / "parts" / "manifest.json"
    if not man.exists():
        raise OutputDirError(f"{out} has no parts/manifest.json: nothing to resume")
    old = json.loads(man.read_text(encoding="utf-8"))
    diff = sorted(k for k in fp if old.get(k) != fp[k])
    if diff:
        raise OutputDirError(f"cannot resume {out}: it was made with different {', '.join(diff)}")
