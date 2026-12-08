"""A vote across seeds.

pyecsfinder-vote combines ordinary runs made with different --seed values. Each run
stays an ordinary run; the vote reads only their calls. A window is matched
across runs by reference contig, start, end and strand (0-based half-open, from the
chrom, start, end and strand columns of final.csv), within the same alignment block
(the "bN" that starts candidate_id). Runs with identical inputs number their blocks
identically, and the block keeps apart two blocks that reuse one contig name, as the
benchmark's hybrid alignments do. Rows with no reference coordinates (legacy mode)
are matched by candidate_id.

A window is called when more than half the runs call it TP, or, with vote_min m,
when at least m do. A run that did not score a window counts as not calling it.
The outputs carry vote counts and each run's own call and probability; nothing is
averaged.
"""

from __future__ import annotations

import csv
import datetime as dt
import hashlib
import json
from dataclasses import dataclass, field
from itertools import zip_longest
from pathlib import Path

from . import __version__, outputs
from .errors import ConfigError, InputError
from .run import prepare_output_dir

# Run record fields two runs must share; the seed, paths, timings and counts may differ.
COMPARED = ("pyecsfinder", "inputs", "parameters", "tool_versions", "model_sha256",
            "sissiz_sci_check", "rscape_seed", "prefilter")
# Parameters that may differ: the seed itself, and two that do not change results.
FREE_PARAMETERS = ("seed", "threads", "verbose")


def called_by_vote(votes: int, k: int, vote_min: int | None) -> bool:
    """Whether a window with `votes` TP calls in k runs is called."""
    return votes >= vote_min if vote_min is not None else votes * 2 > k


def run_differences(base: dict, other: dict) -> list:
    """The run record fields in which two runs differ, other than the seed."""
    diffs = []
    for f in COMPARED:
        a, b = base.get(f), other.get(f)
        if f == "parameters":
            a = {k: v for k, v in (a or {}).items() if k not in FREE_PARAMETERS}
            b = {k: v for k, v in (b or {}).items() if k not in FREE_PARAMETERS}
        if isinstance(a, dict) and isinstance(b, dict):
            diffs += [f"{f}.{k}" for k in sorted(set(a) | set(b)) if a.get(k) != b.get(k)]
        elif a != b:
            diffs.append(f)
    return diffs


@dataclass
class WindowVote:
    """One window and its call in each run, in seed order."""
    chrom: str
    start: int | None
    end: int | None
    strand: str
    block: str
    candidate_id: str
    calls: list            # "TP", "FP", or "" where the run did not score the window
    probabilities: list    # each run's own probability as written, "" where not scored
    votes: int = 0
    called: bool = False
    name_file: str = ""    # from the lowest-seed run that called it
    structure: str = ""    # likewise


@dataclass
class VoteResult:
    out_dir: Path
    k: int
    seeds: list
    vote_min: int | None
    windows: list
    called: list
    n_windows: int
    n_called: int
    record: dict = field(default_factory=dict)
    warnings: list = field(default_factory=list)

    def summary(self) -> str:
        return (f"{self.k} runs (seeds {', '.join(map(str, self.seeds))}), {self.record['rule']}: "
                f"{self.n_called} of {self.n_windows} windows called")


@dataclass
class _Run:
    path: Path
    record: dict
    seed: int
    rows: list
    structures: dict


def _read_run(d) -> _Run:
    d = Path(d)
    missing = [n for n in ("run.json", "final.csv", "predictions.csv") if not (d / n).exists()]
    if missing:
        raise InputError(f"{d} is not a finished PyECSFinder run (no {', '.join(missing)})")
    record = json.loads((d / "run.json").read_text(encoding="utf-8"))
    seed = record.get("run_seed")
    if not isinstance(seed, int):
        raise InputError(f"{d}/run.json has no run seed")
    rows = []
    with open(d / "final.csv", newline="", encoding="utf-8") as ffh, \
            open(d / "predictions.csv", newline="", encoding="utf-8") as pfh:
        for f, p in zip_longest(csv.DictReader(ffh), csv.DictReader(pfh)):
            if f is None or p is None or any(f[c] != p[c] for c in ["name_file"] + outputs.COORD_COLS):
                raise InputError(f"{d}: final.csv and predictions.csv do not list the same rows")
            rows.append({"chrom": f["chrom"], "start": int(f["start"]) if f["start"] else None,
                         "end": int(f["end"]) if f["end"] else None, "strand": f["strand"],
                         "candidate_id": f["candidate_id"], "name_file": f["name_file"],
                         "label": p["Predicted_Class"], "probability": p["Predicted_Probabilities"]})
    structures = {}
    if (d / "tp_summary.tsv").exists():
        with open(d / "tp_summary.tsv", newline="", encoding="utf-8") as fh:
            structures = {r["candidate_id"]: r["structure"] for r in csv.DictReader(fh, delimiter="\t")}
    return _Run(d, record, seed, rows, structures)


def _key(row) -> tuple:
    if row["start"] is None:
        return (row["chrom"], None, None, row["strand"], row["candidate_id"])
    return (row["chrom"], row["start"], row["end"], row["strand"], row["candidate_id"].split(".", 1)[0])


def _order(w: WindowVote) -> tuple:
    block = w.block[1:] if w.start is not None else ""
    return (w.chrom, w.start is None, w.start or 0, w.end or 0, w.strand,
            int(block) if block.isdigit() else -1, w.block)


def _sissiz_sha256(record: dict):
    if record.get("sissiz_sha256"):
        return record["sissiz_sha256"]
    p = Path((record.get("tool_paths") or {}).get("SISSIz") or "")
    return hashlib.sha256(p.read_bytes()).hexdigest() if p.is_file() else None


def _check(runs: list) -> None:
    seen = {}
    for r in runs:
        if r.seed in seen:
            raise InputError(f"{seen[r.seed]} and {r.path} were both run with seed {r.seed}: "
                             "a vote needs a different seed for each run")
        seen[r.seed] = r.path
    base = runs[0]
    for r in runs[1:]:
        diff = run_differences(base.record, r.record)
        if diff:
            raise InputError(f"{r.path} differs from {base.path} in more than the seed: "
                             f"{', '.join(diff)}. pyecsfinder-vote combines only runs that differ "
                             "in the seed alone")


def vote_runs(run_dirs, out_dir, vote_min: int | None = None) -> VoteResult:
    """Combine k finished runs made with different seeds by a vote on their TP calls."""
    dirs = list(run_dirs)
    k = len(dirs)
    if k < 2:
        raise InputError(f"a vote needs at least 2 runs, got {k}")
    if vote_min is not None and not 1 <= vote_min <= k:
        raise ConfigError(f"--vote-min must be between 1 and the number of runs ({k}), got {vote_min}")
    runs = sorted((_read_run(d) for d in dirs), key=lambda r: r.seed)
    _check(runs)
    out = prepare_output_dir(Path(out_dir), fresh=True).path
    warnings = []
    if k % 2 == 0 and vote_min is None:
        warnings.append(f"{k} runs: a window called TP in exactly {k // 2} of them is a tie and is not "
                        "called (use an odd number of runs, or --vote-min)")
    for r in runs:
        if r.record.get("repeatable") is False:
            warnings.append(f"{r.path} had timeouts and is not guaranteed repeatable")

    table, origin, dups = {}, {}, 0
    for i, r in enumerate(runs):
        for row in r.rows:
            key = _key(row)
            w = table.get(key)
            if w is None:
                w = table[key] = WindowVote(row["chrom"], row["start"], row["end"], row["strand"], key[4],
                                            row["candidate_id"], [""] * k, [""] * k)
            if w.calls[i]:      # two windows of one block with the same reference interval
                dups += 1
                w.probabilities[i] += ";" + row["probability"]
                if row["label"] == "TP":
                    w.calls[i] = "TP"
            else:
                w.calls[i], w.probabilities[i] = row["label"], row["probability"]
            if row["label"] == "TP":
                origin.setdefault(key, {}).setdefault(i, row)

    ordered = sorted(table.items(), key=lambda kv: _order(kv[1]))
    windows = [w for _, w in ordered]
    disagreements = []
    for key, w in ordered:
        w.votes = w.calls.count("TP")
        w.called = called_by_vote(w.votes, k, vote_min)
        if not w.called:
            continue
        tp = origin[key]
        first = tp[min(tp)]
        w.name_file = first["name_file"]
        found = {str(runs[i].seed): runs[i].structures[row["candidate_id"]] for i, row in sorted(tp.items())
                 if runs[i].structures.get(row["candidate_id"])}
        w.structure = next(iter(found.values()), "")
        if len(set(found.values())) > 1:
            label = f"{w.chrom}:{w.start}-{w.end}:{w.strand} {w.block}"
            disagreements.append({"window": label, "structures": found})
            warnings.append(f"window {label} has different consensus structures in the runs that "
                            f"called it; ecs.gff3 and tp_summary.tsv give seed {next(iter(found))}'s")
    called = [w for w in windows if w.called]

    base = runs[0].record
    params = {p: v for p, v in (base.get("parameters") or {}).items() if p not in FREE_PARAMETERS}
    tps = [{"id": w.candidate_id, "name_file": w.name_file, "interval": (w.chrom, w.start, w.end, w.strand),
            "votes": w.votes, "structure": w.structure} for w in called if w.start is not None]
    outputs.write_beds(out, outputs.merge_overlaps(tps, score="votes") if params.get("merge_overlaps")
                       else tps, runs=k)
    _write_votes(out / "votes.tsv", windows, [r.seed for r in runs], k)

    by_votes = {}
    for w in windows:
        by_votes[str(w.votes)] = by_votes.get(str(w.votes), 0) + 1
    rule = (f"at least {vote_min} of {k} runs call the window TP" if vote_min is not None
            else f"more than half the runs call the window TP (at least {k // 2 + 1} of {k})")
    record = {
        "pyecsfinder": __version__, "command": "pyecsfinder-vote",
        "created": dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds"),
        "runs": [{"dir": str(r.path.resolve()), "seed": r.seed,
                  "sissiz_path": (r.record.get("tool_paths") or {}).get("SISSIz"),
                  "sissiz_sha256": _sissiz_sha256(r.record), "scored": len(r.rows),
                  "tp": sum(row["label"] == "TP" for row in r.rows),
                  "repeatable": r.record.get("repeatable")} for r in runs],
        "k": k, "vote_min": vote_min, "rule": rule,
        "matching": ("reference contig, start, end and strand within the same alignment block; "
                     "a window a run did not score counts as not called in that run"),
        "coordinates": "ecs.bed, ecs.bed9, tp_summary.tsv, votes.tsv: 0-based half-open; ecs.gff3: 1-based closed",
        "score": "BED score round(1000 * votes / k); GFF3 score votes / k; names and attributes carry votes=v/k",
        "inputs": base.get("inputs"), "parameters": params, "tool_versions": base.get("tool_versions"),
        "model_sha256": base.get("model_sha256"),
        "counts": {"windows": len(windows), "called": len(called),
                   "windows_by_votes": dict(sorted(by_votes.items(), key=lambda kv: int(kv[0]))),
                   "duplicate_rows": dups},
        "structure_disagreements": disagreements, "warnings": warnings,
    }
    (out / "vote.json").write_text(json.dumps(record, indent=2, default=str) + "\n", encoding="utf-8")
    return VoteResult(out_dir=out, k=k, seeds=[r.seed for r in runs], vote_min=vote_min, windows=windows,
                      called=called, n_windows=len(windows), n_called=len(called), record=record,
                      warnings=warnings)


def _write_votes(path: Path, windows: list, seeds: list, k: int) -> None:
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["chrom", "start", "end", "strand", "block", "candidate_id"]
                   + [c for s in seeds for c in (f"call_seed{s}", f"probability_seed{s}")]
                   + ["votes", "runs", "called"])
        for x in windows:
            w.writerow([x.chrom, "" if x.start is None else x.start, "" if x.end is None else x.end,
                        x.strand, x.block, x.candidate_id]
                       + [v for pair in zip(x.calls, x.probabilities) for v in pair]
                       + [x.votes, k, "yes" if x.called else "no"])
