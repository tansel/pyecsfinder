"""Every benchmark comparison, computed from the records in bench/results/ only.

Writes bench/results/summary.json and bench/results/SUMMARY.md.
"""

from __future__ import annotations

import json
import os
import math
import statistics
import sys
import time
from pathlib import Path

BENCH = Path(__file__).resolve().parent
RESULTS = Path(os.environ.get("BENCH_RESULTS", BENCH / "results"))
# Further result folders, searched after RESULTS: "machine=path,machine=path".
EXTRA = [tuple(x.split("=", 1)) for x in os.environ.get("BENCH_RESULTS_EXTRA", "").split(",") if x]
MACHINE = os.environ.get("BENCH_MACHINE", "local")
TRAIN_SCI = (0.3819, 2.8192)          # range of SCI in the model's 1,574 training rows


def load(name, machine=None):
    """A record by arm name, tagged with the machine it ran on.

    With machine=None the primary folder is searched first, then the extra ones."""
    places = [(MACHINE, RESULTS)] + [(m, Path(d)) for m, d in EXTRA]
    for m, d in places:
        if machine not in (None, m):
            continue
        p = d / f"{name}.json"
        if p.exists():
            rec = json.loads(p.read_text())
            rec["_machine"] = m
            return rec
    return None


def same_machine(*recs):
    ms = {r.get("_machine") for r in recs}
    if len(ms) > 1:
        raise ValueError(f"comparison mixes machines {sorted(ms)}: tools and builds differ")


def subset():
    return json.loads((BENCH / "data" / "subset.json").read_text())["files"]


def parse_name(name: str):
    """(start0, end, strand) from a name_file, read from the right (chrom may hold '_')."""
    t = name[:-4].split("_") if name.endswith(".aln") else name.split("_")
    start1, end1, strand = int(t[-10]), int(t[-9]), t[-1]
    return start1 - 1, end1, strand


def is_true(row, files) -> bool:
    """The paper's rule: sense strand and at least 60% of the candidate inside the insert."""
    s, e, strand = parse_name(row["name"])
    if strand != "+" or e <= s:
        return False
    i0, i1 = files[row["file"]]["insert"]
    return max(0, min(e, i1) - max(s, i0)) / (e - s) >= 0.6


def key(row):
    """Exact identity: file and full name (the name includes the z-score)."""
    return (row["file"], row["name"])


def locus(row):
    """Position identity for comparing runs whose seeds differ: file, interval, strand.

    The name carries the z-score, which changes with the seed, so it cannot pair
    candidates across unseeded or differently seeded runs."""
    s, e, strand = parse_name(row["name"])
    return (row["file"], s, e, strand)


def jaccard(a: set, b: set):
    return len(a & b) / len(a | b) if (a or b) else 1.0


def repeat(a, b) -> dict:
    """How far two runs agree: scored sets, TP sets, identical features on shared candidates."""
    same_machine(a, b)
    ka = {locus(r): r for r in a["rows"]}
    kb = {locus(r): r for r in b["rows"]}
    shared = set(ka) & set(kb)
    same = sum(ka[k]["features"] == kb[k]["features"] for k in shared)
    tpa = {k for k, r in ka.items() if r["label"] == "TP"}
    tpb = {k for k, r in kb.items() if r["label"] == "TP"}
    return {"scored": [len(ka), len(kb)], "scored_jaccard": round(jaccard(set(ka), set(kb)), 4),
            "tp": [len(tpa), len(tpb)], "tp_jaccard": round(jaccard(tpa, tpb), 4),
            "shared": len(shared), "shared_identical_features": same,
            "shared_identical_share": round(same / len(shared), 4) if shared else None,
            "identical_runs": set(ka) == set(kb) and same == len(shared)}


def by_window(a, b) -> dict:
    """Pair candidates by file and feature vector instead of reported position.

    The coordinate corrections move a window's reported start and end without changing
    the window, so position pairing would count a corrected window as two different
    candidates. Identical features on the same file mean the same window."""
    same_machine(a, b)
    ka = {(r["file"], tuple(r["features"])): r for r in a["rows"]}
    kb = {(r["file"], tuple(r["features"])): r for r in b["rows"]}
    shared = set(ka) & set(kb)
    shifts = [abs(parse_name(ka[k]["name"])[0] - parse_name(kb[k]["name"])[0]) for k in shared]
    return {"n": [len(ka), len(kb)], "shared": len(shared),
            "same_calls": sum(ka[k]["label"] == kb[k]["label"] for k in shared),
            "tp": [sum(r["label"] == "TP" for r in ka.values()), sum(r["label"] == "TP" for r in kb.values())],
            "moved": sum(x > 0 for x in shifts), "max_shift": max(shifts, default=0),
            "identical_windows": set(ka) == set(kb)}


def cross_platform(arms=("P-def", "P-seed2", "P-def-s1001", "P-legp")) -> dict | None:
    """The same arm, seed and patched SISSIz on two machines, paired by position.

    The one comparison allowed across machines, and labelled as such: it measures what
    a fixed seed does and does not reproduce between platforms."""
    from pyecsfinder.features import FEATURES
    ms = machines()
    if len(ms) < 2:
        return None
    per, total, same, worst, cols = {}, 0, 0, 0.0, set()
    for arm in arms:
        x, y = load(arm, ms[0]), load(arm, ms[1])
        if not (x and y):
            continue
        kx, ky = {locus(r): r for r in x["rows"]}, {locus(r): r for r in y["rows"]}
        shared = set(kx) & set(ky)
        calls = sum(kx[k]["label"] == ky[k]["label"] for k in shared)
        w = 0.0
        for k in shared:
            for i, (p, q) in enumerate(zip(kx[k]["features"], ky[k]["features"])):
                if p != q:
                    cols.add(FEATURES[i])
                    w = max(w, _rel(p, q))
        per[arm] = {"n": [len(kx), len(ky)], "shared": len(shared), "same_calls": calls,
                    "max_rel_diff": round(w, 4)}
        total += len(set(kx) | set(ky))
        same += calls if len(shared) == len(kx) == len(ky) else 0
        worst = max(worst, w)
    if not per:
        return None
    return {"machines": ms[:2], "arms": per, "candidates": total, "same_calls": same,
            "all_calls_agree": same == total, "max_rel_diff": round(worst, 4),
            "features_differing": sorted(cols)}


def _rel(p, q):
    if p == q:
        return 0.0
    if not (math.isfinite(p) and math.isfinite(q)):
        return math.inf
    return abs(p - q) / max(abs(p), abs(q), 1e-300)


def parity(a, b) -> dict:
    same_machine(a, b)
    ka, kb = {key(r): r for r in a["rows"]}, {key(r): r for r in b["rows"]}
    worst = 0.0
    for k in set(ka) & set(kb):
        for x, y in zip(ka[k]["features"], kb[k]["features"]):
            if x != y:
                d = abs(x - y) / max(abs(x), abs(y), 1e-300) if math.isfinite(x) and math.isfinite(y) \
                    else math.inf
                worst = max(worst, d)
    mism = sum(ka[k]["label"] != kb[k]["label"] for k in set(ka) & set(kb))
    return {"n": [len(ka), len(kb)], "only_first": len(set(ka) - set(kb)),
            "only_second": len(set(kb) - set(ka)), "max_rel_diff": worst, "label_mismatches": mism,
            "equal": set(ka) == set(kb) and worst <= 1e-9 and mism == 0}


def auc(pos, neg):
    if not pos or not neg:
        return None
    wins = sum((p > n) + 0.5 * (p == n) for p in pos for n in neg)
    return wins / (len(pos) * len(neg))


def labelled(rec, files) -> dict:
    rows = rec["rows"]
    truth = [is_true(r, files) for r in rows]
    tp_calls = [r for r, t in zip(rows, truth) if r["label"] == "TP"]
    true_tp = [r for r, t in zip(rows, truth) if r["label"] == "TP" and t]
    found = {r["file"] for r in true_tp}
    probs_pos = [r["probability"] for r, t in zip(rows, truth) if t]
    probs_neg = [r["probability"] for r, t in zip(rows, truth) if not t]
    antisense = sum(parse_name(r["name"])[2] == "-" for r in rows)
    sense_tp = [r for r in tp_calls if parse_name(r["name"])[2] == "+"]
    return {"scored": len(rows), "scored_true": sum(truth), "scored_antisense": antisense,
            "tp_calls": len(tp_calls), "true_tp_calls": len(true_tp),
            "precision": round(len(true_tp) / len(tp_calls), 4) if tp_calls else None,
            "sense_tp_calls": len(sense_tp),
            "sense_precision": round(len(true_tp) / len(sense_tp), 4) if sense_tp else None,
            "antisense_tp_calls": len(tp_calls) - len(sense_tp),
            "inserts_found": len(found), "inserts": len(files),
            "insert_recall": round(len(found) / len(files), 4),
            "auc_scored": round(auc(probs_pos, probs_neg), 4) if auc(probs_pos, probs_neg) else None,
            "sci_nonpositive": sum(r["features"][8] <= 0 for r in rows),
            "sci_outside_training_range": sum(not (TRAIN_SCI[0] <= r["features"][8] <= TRAIN_SCI[1])
                                              for r in rows)}


SEED_ARMS = {"P-def": 1234, "P-seed2": 999, "P-def-s1001": 1001, "P-def-s1002": 1002, "P-def-s1003": 1003}
SPREAD_KEYS = ("scored", "tp_calls", "true_tp_calls", "precision", "inserts_found", "sense_precision")


def seed_spread(files, machine) -> dict | None:
    """The default pipeline at every seed that ran on one machine: per-seed values, the
    mean, the sample standard deviation and the range, and pairwise TP-set Jaccard."""
    recs = {s: load(a, machine) for a, s in SEED_ARMS.items()}
    recs = {s: r for s, r in recs.items() if r}
    if len(recs) < 2:
        return None
    per = {s: labelled(r, files) for s, r in recs.items()}
    out = {"machine": machine, "seeds": sorted(per), "per_seed": per, "summary": {}}
    for k in SPREAD_KEYS:
        v = [per[s][k] for s in per if per[s][k] is not None]
        out["summary"][k] = {"mean": round(statistics.mean(v), 4),
                             "sd": round(statistics.stdev(v), 4) if len(v) > 1 else None,
                             "min": min(v), "max": max(v), "n": len(v)}
    seeds = sorted(recs)
    js = [repeat(recs[a], recs[b])["tp_jaccard"] for i, a in enumerate(seeds) for b in seeds[i + 1:]]
    out["tp_jaccard_between_seeds"] = {"min": min(js), "max": max(js),
                                       "mean": round(statistics.mean(js), 4), "pairs": len(js)}
    return out


VOTE_SEEDS = (1234, 999, 1001, 1002, 1003, 2001, 2002, 2003, 2004, 2005)


def locus_true(locus, files) -> bool:
    """The paper's rule on a (file, start0, end, strand) locus."""
    f, s, e, strand = locus
    if strand != "+" or e <= s:
        return False
    i0, i1 = files[f]["insert"]
    return max(0, min(e, i1) - max(s, i0)) / (e - s) >= 0.6


def seed_vote(files, machine) -> dict | None:
    """Ten ordinary runs at ten seeds, combined by their calls.

    A window (locus) is called by a vote when at least 3 of 5 runs call it TP. Two votes
    from disjoint seed sets (the first five seeds and the last five) show how steady a
    vote is, against the agreement of single runs with each other."""
    runs = {}
    for seed in VOTE_SEEDS:
        r = load("P-gpu" if seed == 1234 else f"P-gpu-s{seed}", machine)
        if not r:
            return None
        runs[seed] = {locus(x) for x in r["rows"] if x["label"] == "TP"}
    seeds = list(VOTE_SEEDS)
    pairs = [jaccard(runs[a], runs[b]) for i, a in enumerate(seeds) for b in seeds[i + 1:]]

    def vote(group):
        counts = {}
        for sd in group:
            for loc in runs[sd]:
                counts[loc] = counts.get(loc, 0) + 1
        return {loc for loc, c in counts.items() if c * 2 > len(group)}

    va, vb = vote(seeds[:5]), vote(seeds[5:])

    def quality(calls):
        true = [c for c in calls if locus_true(c, files)]
        sense = [c for c in calls if c[3] == "+"]
        return {"tp_calls": len(calls), "true_tp_calls": len(true),
                "precision": round(len(true) / len(calls), 4) if calls else None,
                "sense_precision": round(len(true) / len(sense), 4) if sense else None,
                "inserts_found": len({c[0] for c in true})}

    singles = [quality(runs[sd]) for sd in seeds]
    return {"machine": machine, "seeds": seeds, "vote_rule": "TP in at least 3 of 5 runs",
            "single_run_tp_jaccard": {"mean": round(statistics.mean(pairs), 4), "min": round(min(pairs), 4),
                                      "max": round(max(pairs), 4), "pairs": len(pairs)},
            "vote_a_vs_vote_b_tp_jaccard": round(jaccard(va, vb), 4),
            "vote_a": quality(va), "vote_b": quality(vb),
            "single_runs": {k: {"mean": round(statistics.mean(q[k] for q in singles), 4),
                                "min": min(q[k] for q in singles), "max": max(q[k] for q in singles)}
                            for k in ("tp_calls", "true_tp_calls", "precision", "inserts_found")}}


def tool_seconds(rec):
    return (rec.get("run_json") or {}).get("tool_seconds")


def classifier_check() -> dict:
    sys.path.insert(0, str(BENCH.parent / "src"))
    import os
    os.environ.setdefault("PYECSFINDER_CACHE", "0")
    from pyecsfinder import classify
    from pyecsfinder.features import FEATURES
    m = classify.load_model()
    rows = [dict(zip(FEATURES, x)) for _, x, _ in m.check.rows]
    t0 = time.perf_counter()
    classify.predict(m, rows, 0.679)
    per_row_ms = 1000 * (time.perf_counter() - t0) / len(rows)
    kinds = {}
    for k, _, _ in m.check.rows:
        kinds[k] = kinds.get(k, 0) + 1
    return {"check_rows": len(m.check.rows), "by_kind": kinds, "mismatches": m.check.mismatches,
            "backend": m.backend, "python_ms_per_row": round(per_row_ms, 3)}


def machines():
    return [MACHINE] + [m for m, _ in EXTRA]


def pair(a, b, machine):
    ra, rb = load(a, machine), load(b, machine)
    return (ra, rb) if ra and rb else (None, None)


def speed(java, port) -> dict:
    jw = [p["wall_s"] for p in java["per_file"]]
    pw = [p["wall_s"] for p in port["per_file"]]
    return {"machine": java["_machine"], "java_total_s": round(sum(jw), 1), "port_total_s": round(sum(pw), 1),
            "median_per_file_ratio_java_over_port": round(statistics.median(
                j / q for j, q in zip(jw, pw) if q > 0), 3),
            "java_max_rss_mb": round(java["max_rss"] / 2 ** 20, 1),
            "port_max_rss_mb": round(port["max_rss"] / 2 ** 20, 1),
            "note": "same files, tools, SISSIz build and seed, run file by file with the same "
                    "worker count; RSS is the largest single process, not the sum over workers"}


def main() -> None:
    files = subset()
    out = {"machines": machines(), "subset_files": len(files), "records": {}}
    for m in machines():
        for name in ("J-u1", "J-u2", "J-s1", "J-s2", "P-leg", "P-unp", "P-def", "P-def-c5", "P-seed2",
                     "P-def-s1001", "P-def-s1002", "P-def-s1003", "P-legp", "P-fixp", "P-pre", "P-gpu"):
            r = load(name, m)
            if r:
                out["records"][f"{m}:{name}"] = {
                    "port_commit": r["port_commit"], "sissiz_sha256": r["sissiz_sha256"],
                    "tools": r["tools"], "workers": r["workers"], "wall_s": round(r["wall_s"], 1),
                    "failed_files": r["failed_files"], "scored": len(r["rows"])}
    for m in machines():
        res = {}
        a, b = pair("J-s1", "P-leg", m)
        if a:
            res["B1_parity_java_vs_legacy"] = parity(a, b)
            res["B6_speed_memory"] = speed(a, b)
            res["java_seeded_labelled"] = labelled(a, files)
        a, b = pair("J-s1", "P-fixp", m)
        if a:
            res["B1_positive_control_java_vs_fixes"] = parity(a, b)
        for key, (x, y) in {"B2a_java_unseeded_repeat": ("J-u1", "J-u2"),
                            "B2b_java_seeded_repeat": ("J-s1", "J-s2"),
                            "B2c_port_workers_repeat": ("P-def", "P-def-c5")}.items():
            a, b = pair(x, y, m)
            if a:
                res[key] = repeat(a, b)
        sp = seed_spread(files, m)
        if sp:
            res["B2d_seed_spread"] = sp
        a, b = pair("P-unp", "P-def", m)
        if a:
            res["B3_sissiz_unpatched_vs_patched"] = {
                "seed": 1234, "unpatched": labelled(a, files), "patched": labelled(b, files),
                "agreement": repeat(a, b)}
        a, b = pair("P-legp", "P-fixp", m)
        if a:
            sense = lambda r: {**r, "rows": [x for x in r["rows"] if parse_name(x["name"])[2] == "+"]}
            res["B4_fixes"] = {"seed": 1234, "without_fixes": labelled(a, files),
                               "with_fixes": labelled(b, files), "agreement": repeat(a, b),
                               "sense_agreement": repeat(sense(a), sense(b)),
                               "sense_by_window": by_window(sense(a), sense(b))}
        a, b = pair("P-def", "P-pre", m)
        if a:
            res["B9_prefilter"] = {"without": labelled(a, files), "with": labelled(b, files),
                                   "tool_seconds_without": tool_seconds(a),
                                   "tool_seconds_with": tool_seconds(b),
                                   "windows_without": a["run_json"]["counts"]["windows"],
                                   "windows_with": b["run_json"]["counts"]["windows"],
                                   "agreement": repeat(a, b)}
        a, b = pair("P-def", "P-gpu", m)
        if a:
            res["B12_gpu_arm"] = {"parity": parity(a, b), "gpu_build_commit": b.get("gpu_build_commit"),
                                  "wall_s": [round(a["wall_s"], 1), round(b["wall_s"], 1)],
                                  "sissiz_tool_seconds": [round(tool_seconds(a)["SISSIz"], 1),
                                                          round(tool_seconds(b)["SISSIz"], 1)],
                                  "cpu_run_date": "2026-10-23", "machine": b.get("machine")}
        sv = seed_vote(files, m)
        if sv:
            res["B13_seed_vote"] = sv
        for special in ("scaling", "resume", "ucsc"):
            rec = load(special, m)
            if rec:
                res[f"B_{special}"] = rec
        out[m] = res
    out["B11_cross_platform"] = cross_platform()
    out["B10_classifier"] = classifier_check()
    RESULTS.mkdir(parents=True, exist_ok=True)
    (RESULTS / "summary.json").write_text(json.dumps(out, indent=1, default=str) + "\n")
    (RESULTS / "SUMMARY.md").write_text(report(out))
    print(report(out))


def report(out) -> str:
    """The summary as plain tables, every number read from summary.json."""
    L = ["# PyECSFinder benchmark summary", "",
         f"Machines: {', '.join(out['machines'])}. Subset: {out['subset_files']} hybrid blocks "
         "(6 per category). Labelled figures use the paper's rule (sense strand, at least 60% "
         "inside the insert) and are in-sample: the model was trained on these alignments, so "
         "they compare arms and do not measure accuracy.", ""]
    for m in out["machines"]:
        res = out.get(m, {})
        if not res:
            continue
        L += [f"## {m}", ""]
        if "B1_parity_java_vs_legacy" in res:
            q = res["B1_parity_java_vs_legacy"]
            L += [f"- Java vs --legacy: {q['n'][0]} vs {q['n'][1]} candidates, {q['only_first']} only in Java, "
                  f"{q['only_second']} only in the port, {q['label_mismatches']} call mismatches, "
                  f"largest relative feature difference {q['max_rel_diff']:.1e}; equal: {q['equal']}."]
        if "B1_positive_control_java_vs_fixes" in res:
            q = res["B1_positive_control_java_vs_fixes"]
            L += [f"- Positive control, Java vs the port with all fixes: equal: {q['equal']} "
                  f"({q['only_first']} only in Java, {q['only_second']} only in the port)."]
        for k, label in (("B2a_java_unseeded_repeat", "Java unseeded, two runs"),
                         ("B2b_java_seeded_repeat", "Java seeded, two runs"),
                         ("B2c_port_workers_repeat", "Port, 12 vs 5 workers")):
            if k in res:
                q = res[k]
                L += [f"- {label}: scored Jaccard {q['scored_jaccard']}, TP Jaccard {q['tp_jaccard']}, "
                      f"identical features on {q['shared_identical_features']} of {q['shared']} shared; "
                      f"identical runs: {q['identical_runs']}."]
        if "B2d_seed_spread" in res:
            q = res["B2d_seed_spread"]
            L += ["", f"Seed spread, default pipeline, seeds {q['seeds']} (sd is the sample standard "
                  f"deviation over {len(q['seeds'])} seeds):", "",
                  "| measure | mean | sd | min | max |", "|---|---|---|---|---|"]
            for k, v in q["summary"].items():
                L += [f"| {k} | {v['mean']} | {v['sd']} | {v['min']} | {v['max']} |"]
            j = q["tp_jaccard_between_seeds"]
            L += ["", f"TP-set Jaccard between seeds: {j['min']} to {j['max']} over {j['pairs']} pairs.", ""]
        for k, title, x, y in (("B3_sissiz_unpatched_vs_patched", "SISSIz unpatched vs patched (seed 1234)",
                                "unpatched", "patched"),
                               ("B4_fixes", "Without vs with the seven fixes (patched SISSIz, seed 1234)",
                                "without_fixes", "with_fixes"),
                               ("B9_prefilter", "Without vs with the pre-filter", "without", "with")):
            if k in res:
                q = res[k]
                L += ["", f"{title}:", "", f"| measure | {x} | {y} |", "|---|---|---|"]
                for f in ("scored", "scored_antisense", "tp_calls", "sense_tp_calls", "true_tp_calls",
                          "precision", "sense_precision", "inserts_found", "sci_outside_training_range"):
                    L += [f"| {f} | {q[x][f]} | {q[y][f]} |"]
                L += [f"| TP Jaccard | {q['agreement']['tp_jaccard']} | |"]
                if k == "B9_prefilter":
                    L += [f"| windows | {q['windows_without']} | {q['windows_with']} |",
                          f"| SISSIz seconds | {(q['tool_seconds_without'] or {}).get('SISSIz')} | "
                          f"{(q['tool_seconds_with'] or {}).get('SISSIz')} |"]
        if "B6_speed_memory" in res:
            q = res["B6_speed_memory"]
            L += ["", f"Speed and memory ({q['note']}): Java {q['java_total_s']} s, port {q['port_total_s']} s, "
                  f"median per-file ratio Java/port {q['median_per_file_ratio_java_over_port']}; peak RSS "
                  f"Java {q['java_max_rss_mb']} MB, port {q['port_max_rss_mb']} MB."]
        if "B12_gpu_arm" in res:
            q = res["B12_gpu_arm"]
            L += ["", f"GPU SISSIz arm (build {q['gpu_build_commit']}, {q['machine']}): identical to the CPU arm: "
                  f"{q['parity']['equal']}; wall {q['wall_s'][0]} s (CPU, {q['cpu_run_date']}) against {q['wall_s'][1]} s; "
                  f"SISSIz {q['sissiz_tool_seconds'][0]} s against {q['sissiz_tool_seconds'][1]} s."]
        if "B13_seed_vote" in res:
            q = res["B13_seed_vote"]; j = q["single_run_tp_jaccard"]
            L += ["", f"Seed vote ({q['vote_rule']}, seeds {q['seeds']}): two single runs share {j['min']} to "
                  f"{j['max']} of their TP calls (mean {j['mean']}, {j['pairs']} pairs); the two votes from "
                  f"disjoint seed sets share {q['vote_a_vs_vote_b_tp_jaccard']}.", "",
                  "| calls | TP calls | true TP | precision | inserts found |", "|---|---|---|---|---|"]
            for k in ("vote_a", "vote_b"):
                v = q[k]
                L += [f"| {k} | {v['tp_calls']} | {v['true_tp_calls']} | {v['precision']} | {v['inserts_found']} |"]
            sr = q["single_runs"]
            L += [f"| single runs (mean) | {sr['tp_calls']['mean']} | {sr['true_tp_calls']['mean']} | "
                  f"{sr['precision']['mean']} | {sr['inserts_found']['mean']} |"]
        if "B_scaling" in res:
            runs = res["B_scaling"]["runs"]
            base = next((r["wall_s"] for r in runs if r["workers"] == 1), None)
            L += ["", "| workers | wall s | speed-up |", "|---|---|---|"]
            for r in runs:
                L += [f"| {r['workers']} | {r['wall_s']:.0f} | {base / r['wall_s']:.1f} |" if base else
                      f"| {r['workers']} | {r['wall_s']:.0f} | |"]
        if "B_resume" in res:
            q = res["B_resume"]
            L += ["", f"Resume: stopped after {q['stop_after_s']:.0f} s with {q['shards_after_stop']} blocks done; "
                  f"resumed run exit {q['resume_exit']}; outputs identical to an uninterrupted run: "
                  f"{all(q['identical_to_uninterrupted'].values())}."]
        if "B_ucsc" in res:
            L += ["", "UCSC-format input:", ""]
            for name, r in res["B_ucsc"]["runs"].items():
                L += [f"- {name}: exit {r['exit']}, {r['scored']} scored, {r['tp']} TP, final.csv {r['final_sha256'][:12]}"]
        L += [""]
    c = out["B10_classifier"]
    L += ["## Classifier", "", f"Python forest against R on {c['check_rows']} check rows: {c['mismatches']} "
          f"mismatches; {c['python_ms_per_row']} ms per row.", ""]
    return "\n".join(L) + "\n"


if __name__ == "__main__":
    main()
