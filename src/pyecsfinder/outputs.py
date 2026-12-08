"""Writing a run's outputs from its shards.

final.csv and predictions.csv keep the Java columns, with name_file in Java's
1-based closed form, and add chrom, start, end and strand in 0-based half-open
. ecs.bed is BED6 and ecs.bed9 BED9 (0-based half-open); ecs.gff3 is
1-based closed, as GFF requires. Rows follow block order, then window and
strand; they never depend on completion order.
"""

from __future__ import annotations

import csv
import json
from pathlib import Path

from .features import FEATURES

COORD_COLS = ["chrom", "start", "end", "strand"]


def safe_file_name(name: str) -> str:
    """A name that stays inside its directory: no separators, no "..", no NUL.

    name_file comes from MAF source names, which a hostile file could fill with
    "../". The CSV keeps name_file as Java writes it; only the file name changes.
    """
    out = name.replace("/", "_").replace("\\", "_").replace("\0", "_")
    return "_" + out if out.startswith(".") else out


def _java_number(x) -> str:
    """Numbers as the R script and Java both read them back."""
    if isinstance(x, float):
        if x != x:
            return "NaN"
        if x in (float("inf"), float("-inf")):
            return "Infinity" if x > 0 else "-Infinity"
        return repr(x)
    return str(x)


def _coords(c) -> list:
    iv = c["interval"]
    return list(iv) if iv else ["", "", "", c["strand"]]


def _open_table(path: Path, header: list, append: bool, delimiter: str = ","):
    """Open a table for writing; in append mode (legacy) a header only when new, as Java."""
    new = not (append and path.exists())
    fh = open(path, "a" if append else "w", newline="", encoding="utf-8")
    w = csv.writer(fh, delimiter=delimiter)
    if new:
        w.writerow(header)
    return fh, w


def merge_overlaps(tps: list, score: str = "probability") -> list:
    """Keep the best-scoring TP of each group overlapping on one chrom and strand.

    score names the field that ranks a group: the probability in a run, the vote
    count in a vote across seeds."""
    tps = sorted(tps, key=lambda c: (c["interval"][0], c["interval"][3], c["interval"][1],
                                     c["interval"][2]))
    groups, cur, cur_end = [], [], None
    for c in tps:
        chrom, s, e, strand = c["interval"]
        if cur and (chrom, strand) == (cur[0]["interval"][0], cur[0]["interval"][3]) and s < cur_end:
            cur.append(c)
            cur_end = max(cur_end, e)
        else:
            if cur:
                groups.append(cur)
            cur, cur_end = [c], e
    if cur:
        groups.append(cur)
    return [max(g, key=lambda c: (c[score], c["interval"][2] - c["interval"][1], c["id"]))
            for g in groups]


def _rgb(p: float) -> str:
    """Probability as a colour from light to dark red (BED9 itemRgb)."""
    t = max(0.0, min(1.0, p))
    return f"{int(255 - 95 * t)},{int(200 - 180 * t)},{int(200 - 180 * t)}"


def write_outputs(out: Path, shards, config, record: dict) -> dict:
    """Stream shards (in block order) into the outputs; returns the run's counts."""
    append = not config.fix("fresh_outputs")
    counts = {"blocks_scored": 0, "windows": 0, "candidates": 0, "kept": 0, "dropped": 0,
              "timeouts": 0, "block_timeouts": 0, "tp": 0, "blocks_skipped": 0}
    tool_s: dict = {}
    tps = []
    aln = out / "aln"
    aln.mkdir(exist_ok=True)
    final_fh, final_w = _open_table(out / "final.csv",
                                    ["name_file"] + FEATURES + COORD_COLS + ["candidate_id"], append)
    pred_fh, pred_w = _open_table(out / "predictions.csv",
                                  ["name_file", "Predicted_Probabilities", "Predicted_Class"] + COORD_COLS,
                                  append)
    drop_fh, drop_w = _open_table(out / "drops.tsv", ["level", "id", "strand", "reason", "detail"],
                                  False, "\t")
    with final_fh, pred_fh, drop_fh:
        for sh in shards:
            counts["blocks_scored"] += 1
            for level, ident, reason, detail in sh["drops"]:
                drop_w.writerow([level, ident, "", reason, detail])
                if level == "block":
                    counts["blocks_skipped"] += 1
                    counts["block_timeouts"] += reason == "timeout"
            cands = sh["candidates"]
            counts["candidates"] += len(cands)
            counts["windows"] += len(cands) // 2
            for c in cands:
                for tool, sec in (c.get("timings") or {}).items():
                    tool_s[tool] = tool_s.get(tool, 0.0) + sec
                if c["status"] == "dropped":
                    counts["dropped"] += 1
                    counts["timeouts"] += c["reason"] == "timeout"
                    drop_w.writerow(["candidate", c["id"], c["strand"], c["reason"], c["detail"]])
                    continue
                counts["kept"] += 1
                final_w.writerow([c["name_file"]] + [_java_number(c["features"][f]) for f in FEATURES]
                                 + _coords(c) + [c["id"]])
                pred_w.writerow([c["name_file"], repr(c["probability"]), c["label"]] + _coords(c))
                if c["label"] == "TP":
                    counts["tp"] += 1
                    _write_alignment(aln, c)
                    if c["interval"]:
                        tps.append({k: c[k] for k in ("id", "name_file", "interval", "probability",
                                                      "strand", "structure")})
    write_beds(out, merge_overlaps(tps) if config.merge_overlaps else tps)
    record["counts"] = counts
    record["tool_seconds"] = {k: round(v, 3) for k, v in sorted(tool_s.items())}
    record["repeatable"] = counts["timeouts"] + counts["block_timeouts"] == 0
    (out / "run.json").write_text(json.dumps(record, indent=2, sort_keys=True, default=str) + "\n",
                                  encoding="utf-8")
    return counts


def _write_alignment(aln: Path, c: dict) -> None:
    fname = safe_file_name(c["name_file"])
    target = aln / fname
    n = 0
    while target.exists():          # Java's collision suffix: .aln_1, .aln_2, ... in block order
        n += 1
        target = aln / f"{fname}_{n}"
    target.write_text(c["clustal"], encoding="utf-8")
    if c["stockholm"]:
        target.with_name(target.name.replace(".aln", "") + ".stk").write_text(
            c["stockholm"], encoding="utf-8")


def write_beds(out: Path, tps: list, runs: int | None = None) -> None:
    """ecs.bed, ecs.bed9, ecs.gff3 and tp_summary.tsv for a list of TP windows.

    With runs (a vote across seeds), each window carries its vote count
    instead of a probability: the BED score is round(1000 * votes / runs), the
    names and attributes carry votes=v/runs, and no probability is written.
    """
    tps = sorted(tps, key=lambda c: (c["interval"][0], c["interval"][1], c["interval"][2],
                                     c["interval"][3]))
    what = "probability" if runs is None else "seed vote: runs calling TP over runs"
    with open(out / "ecs.bed", "w", encoding="utf-8") as bed, \
            open(out / "ecs.bed9", "w", encoding="utf-8") as bed9, \
            open(out / "ecs.gff3", "w", encoding="utf-8") as gff, \
            open(out / "tp_summary.tsv", "w", newline="", encoding="utf-8") as summ:
        bed.write("#chrom\tstart\tend\tname\tscore\tstrand\t(0-based half-open)\n")
        bed9.write(f'track name="ECSFinder" description="Conserved RNA structures ({what})" '
                   'itemRgb="On"\n')
        gff.write("##gff-version 3\n")
        sw = csv.writer(summ, delimiter="\t")
        sw.writerow(["name_file", "chrom", "start", "end", "strand"]
                    + (["probability"] if runs is None else ["votes", "runs"])
                    + ["structure", "candidate_id"])
        for c in tps:
            chrom, s, e, strand = c["interval"]
            name = c["name_file"]
            if runs is None:
                frac, tag, cols = c["probability"], f"probability={c['probability']}", \
                    [repr(c["probability"])]
            else:
                frac, tag, cols = c["votes"] / runs, f"votes={c['votes']}/{runs}", [c["votes"], runs]
                name = f"{name}|{tag}"
            score = int(round(frac * 1000))
            bed.write(f"{chrom}\t{s}\t{e}\t{name}\t{score}\t{strand}\n")
            bed9.write(f"{chrom}\t{s}\t{e}\t{name}\t{score}\t{strand}\t{s}\t{e}\t{_rgb(frac)}\n")
            attrs = f"ID={c['id'].replace(':', '_')};Name={c['name_file']};{tag}"
            if c["structure"]:
                attrs += f";structure={c['structure']}"
            gff.write(f"{chrom}\tPyECSFinder\tncRNA\t{s + 1}\t{e}\t{frac:.3f}\t"
                      f"{strand}\t.\t{attrs}\n")
            sw.writerow([c["name_file"], chrom, s, e, strand] + cols + [c["structure"], c["id"]])
