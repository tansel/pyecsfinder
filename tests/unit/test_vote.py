"""pyecsfinder-vote: a vote across seeds.

Most tests build run directories with the run's own writer (outputs.write_outputs), so
final.csv, predictions.csv, tp_summary.tsv and run.json are exactly as a run writes them;
one test votes over real runs made with the fake tools.
"""

import csv
import hashlib
import json

import pytest

from pyecsfinder import api, cli, config as cfg, outputs, run as run_mod, vote
from pyecsfinder.errors import ConfigError, InputError, OutputDirError
from pyecsfinder.features import FEATURES

MODEL = "e0c6b945219232e54828113c8ed2219a2f35b96ce78b071bb22d7d92772dc071"

# name: (chrom, start, end, strand, candidate id); coordinates 0-based half-open.
WIN = {
    "A": ("chr7", 100, 160, "+", "b1.p0.r1.c5-70:sense"),
    "B": ("chr7", 100, 160, "-", "b1.p0.r1.c5-70:antisense"),
    "C": ("chr7", 300, 380, "+", "b2.p0.r1.c3-90:sense"),
    "D": ("chr9", 50, 120, "+", "b3.p0.r2.c1-75:sense"),
    # E has A's coordinates in another block, as the benchmark's hybrid alignments do.
    "E": ("chr7", 100, 160, "+", "b4.p0.r1.c5-70:sense"),
    # F overlaps C on the same strand.
    "F": ("chr7", 340, 420, "+", "b2.p0.r2.c40-130:sense"),
}


def record(seed, sissiz_path="/opt/sissiz/SISSIz", tool_versions=None, model=MODEL, **params):
    params.setdefault("threads", 4)
    return {"pyecsfinder": "0.1.0", "inputs": ["/data/a.maf"],
            "tool_versions": tool_versions or {"R-scape": "R-scape 2.6.4", "RNALalifold": "RNALalifold 2.7.2",
                                               "RNAalifold": "RNAalifold 2.7.2", "SISSIz": "SISSIz 3.0"},
            "tool_paths": {"R-scape": "/opt/R-scape", "RNALalifold": "/opt/RNALalifold",
                           "RNAalifold": "/opt/RNAalifold", "SISSIz": str(sissiz_path)},
            "versions_validated": False, "sissiz_sci_check": "skipped in legacy mode"
            if params.get("legacy") else "passed",
            "run_seed": seed, "rscape_seed": 42, "model_sha256": model, "model_backend": "python",
            "parameters": cfg.make_config(seed=seed, **params).to_record(), "prefilter": False,
            "warnings": [], "repeatable": True}


def make_run(path, seed, calls, structures=None, timeouts=0, rec=None, **params):
    """A finished run whose scored windows are `calls`: {name: (label, probability)}."""
    structures = structures or {}
    cands = []
    for name, (label, prob) in calls.items():
        chrom, s, e, strand, cid = WIN[name]
        cands.append({"id": cid, "strand": strand, "sense": cid.endswith(":sense"), "status": "kept",
                      "reason": "", "detail": "", "name_file": f"{chrom}_{s + 1}_{e}_z{seed}_{strand}.aln",
                      "interval": [chrom, s, e, strand], "features": {f: 0.5 for f in FEATURES},
                      "probability": prob, "label": label, "clustal": "CLUSTAL W\n", "stockholm": "",
                      "structure": structures.get(name, "((((...))))"), "timings": {}})
    for i in range(timeouts):
        cands.append({"id": f"b9.p0.r{i}.c1-60:sense", "strand": "+", "sense": True, "status": "dropped",
                      "reason": "timeout", "detail": "SISSIz", "name_file": "", "interval": None,
                      "features": None, "probability": None, "label": None, "clustal": "", "stockholm": "",
                      "structure": "", "timings": {}})
    path.mkdir(parents=True)
    known = cfg.RunConfig.__dataclass_fields__
    conf = cfg.make_config(seed=seed, **{k: v for k, v in params.items() if k in known})
    outputs.write_outputs(path, [{"drops": [], "candidates": cands}], conf, rec or record(seed, **params))
    return path


def lines(p):
    return [l.rstrip("\n").split("\t") for l in p.read_text().splitlines()]


def table(p):
    with open(p, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def three(tmp_path, calls_by_seed, **params):
    return [make_run(tmp_path / f"r{s}", s, c, **params) for s, c in calls_by_seed.items()]


# --- the rule ------------------------------------------------------------------------------

def test_the_rule_is_more_than_half_or_at_least_vote_min():
    """Contract: pyecsfinder.vote.called_by_vote."""
    assert vote.called_by_vote(2, 3, None) and not vote.called_by_vote(1, 3, None)
    assert not vote.called_by_vote(2, 4, None) and vote.called_by_vote(3, 4, None)
    assert vote.called_by_vote(1, 3, 1) and not vote.called_by_vote(2, 3, 3)


def test_majority_with_an_odd_number_of_runs(tmp_path):
    dirs = three(tmp_path, {1: {"A": ("TP", 0.9), "B": ("TP", 0.8), "C": ("FP", 0.2)},
                            2: {"A": ("TP", 0.7), "B": ("FP", 0.5), "C": ("FP", 0.3)},
                            3: {"A": ("FP", 0.6), "B": ("FP", 0.4), "C": ("TP", 0.75)}})
    res = vote.vote_runs(dirs, tmp_path / "v")
    got = {(w.chrom, w.start, w.end, w.strand): (w.votes, w.called) for w in res.windows}
    assert got == {("chr7", 100, 160, "+"): (2, True), ("chr7", 100, 160, "-"): (1, False),
                   ("chr7", 300, 380, "+"): (1, False)}
    assert res.k == 3 and res.seeds == [1, 2, 3] and res.n_called == 1 and res.n_windows == 3
    assert not res.warnings
    assert "1 of 3 windows called" in res.summary()


def test_a_tie_with_an_even_number_of_runs_is_not_called_and_warned(tmp_path, capsys):
    dirs = three(tmp_path, {1: {"A": ("TP", 0.9), "C": ("TP", 0.9)}, 2: {"A": ("TP", 0.8), "C": ("TP", 0.9)},
                            3: {"A": ("FP", 0.5), "C": ("TP", 0.9)}, 4: {"A": ("FP", 0.4), "C": ("FP", 0.6)}})
    res = vote.vote_runs(dirs, tmp_path / "v")
    assert {w.candidate_id: (w.votes, w.called) for w in res.windows} == {
        WIN["A"][4]: (2, False), WIN["C"][4]: (3, True)}
    assert any("tie" in w for w in res.warnings)
    assert cli.vote_main([str(d) for d in dirs] + ["-o", str(tmp_path / "v2")]) == 0
    assert "warning:" in capsys.readouterr().err and "tie" in res.warnings[0]
    # an explicit --vote-min states the rule exactly: no tie warning
    assert not vote.vote_runs(dirs, tmp_path / "v3", vote_min=2).warnings


def test_vote_min(tmp_path):
    dirs = three(tmp_path, {1: {"A": ("TP", 0.9), "B": ("TP", 0.9)}, 2: {"A": ("TP", 0.9), "B": ("FP", 0.1)},
                            3: {"A": ("TP", 0.9), "B": ("FP", 0.1)}})
    assert vote.vote_runs(dirs, tmp_path / "v1", vote_min=1).n_called == 2
    res = vote.vote_runs(dirs, tmp_path / "v3", vote_min=3)
    assert [w.candidate_id for w in res.called] == [WIN["A"][4]]
    assert res.record["rule"].startswith("at least 3 of 3") and res.record["vote_min"] == 3
    for bad in (0, 4):
        with pytest.raises(ConfigError, match="--vote-min"):
            vote.vote_runs(dirs, tmp_path / f"bad{bad}", vote_min=bad)
    assert cli.vote_main([str(d) for d in dirs] + ["-o", str(tmp_path / "b"), "--vote-min", "4"]) == 2


def test_a_window_absent_from_a_run_counts_as_not_called_there(tmp_path):
    dirs = three(tmp_path, {1: {"A": ("TP", 0.9), "D": ("TP", 0.9)}, 2: {"A": ("TP", 0.8)},
                            3: {"D": ("TP", 0.95)}})
    res = vote.vote_runs(dirs, tmp_path / "v")
    by = {w.candidate_id: w for w in res.windows}
    assert by[WIN["A"][4]].calls == ["TP", "TP", ""] and by[WIN["A"][4]].called
    assert by[WIN["D"][4]].calls == ["TP", "", "TP"] and by[WIN["D"][4]].probabilities == ["0.9", "", "0.95"]
    assert by[WIN["D"][4]].called


def test_windows_with_the_same_coordinates_in_different_blocks_are_kept_apart(tmp_path):
    dirs = three(tmp_path, {1: {"A": ("TP", 0.9), "E": ("FP", 0.1)}, 2: {"A": ("TP", 0.9), "E": ("FP", 0.2)},
                            3: {"A": ("FP", 0.3), "E": ("TP", 0.9)}})
    res = vote.vote_runs(dirs, tmp_path / "v")
    assert sorted((w.block, w.votes, w.called) for w in res.windows) == [("b1", 2, True), ("b4", 1, False)]


def test_runs_are_taken_in_seed_order_whatever_order_they_are_named_in(tmp_path):
    dirs = three(tmp_path, {7: {"A": ("TP", 0.9)}, 3: {"A": ("FP", 0.1), "C": ("TP", 0.8)},
                            5: {"A": ("TP", 0.7), "C": ("TP", 0.8)}})
    a = vote.vote_runs(dirs, tmp_path / "a")
    b = vote.vote_runs(list(reversed(dirs)), tmp_path / "b")
    assert a.seeds == b.seeds == [3, 5, 7]
    for name in ("ecs.bed", "ecs.bed9", "ecs.gff3", "tp_summary.tsv", "votes.tsv"):
        assert (tmp_path / "a" / name).read_text() == (tmp_path / "b" / name).read_text()


# --- refusals ------------------------------------------------------------------------------

def test_run_differences_ignores_the_seed_paths_and_workers():
    """Contract: pyecsfinder.vote.run_differences."""
    a, b = record(1), record(2, sissiz_path="/gpu/SISSIz", threads=12)
    assert vote.run_differences(a, b) == []
    assert vote.run_differences(a, record(2, sszr=-2.0)) == ["parameters.sszr"]
    assert vote.run_differences(a, record(2, model="0" * 64)) == ["model_sha256"]
    assert vote.run_differences(a, {**record(2), "inputs": ["/data/b.maf"]}) == ["inputs"]


@pytest.mark.parametrize("params,named", [
    ({"sszr": -2.0}, "parameters.sszr"),
    ({"threshold": 0.5}, "parameters.threshold"),
    ({"legacy": True}, "parameters.legacy"),
    ({"model": "0" * 64}, "model_sha256"),
    ({"tool_versions": {"R-scape": "R-scape 2.6.4", "RNALalifold": "RNALalifold 2.7.2",
                        "RNAalifold": "RNAalifold 2.7.2", "SISSIz": "SISSIz 3.1"}}, "tool_versions.SISSIz"),
])
def test_runs_that_differ_in_more_than_the_seed_are_refused(tmp_path, capsys, params, named):
    a = make_run(tmp_path / "a", 1, {"A": ("TP", 0.9)})
    rec_params = {k: v for k, v in params.items() if k in ("model", "tool_versions")}
    run_params = {k: v for k, v in params.items() if k not in rec_params}
    b = make_run(tmp_path / "b", 2, {"A": ("TP", 0.9)}, rec=record(2, **params), **run_params)
    with pytest.raises(InputError, match=named.replace(".", r"\.")) as exc:
        vote.vote_runs([a, b], tmp_path / "v")
    assert "more than the seed" in str(exc.value)
    assert cli.vote_main([str(a), str(b), "-o", str(tmp_path / "v2")]) == 2
    assert named in capsys.readouterr().err
    assert not (tmp_path / "v").exists()


def test_a_legacy_run_differs_in_its_fixes_too(tmp_path):
    a = make_run(tmp_path / "a", 1, {"A": ("TP", 0.9)})
    b = make_run(tmp_path / "b", 2, {"A": ("TP", 0.9)}, legacy=True)
    with pytest.raises(InputError, match="parameters.active_fixes"):
        vote.vote_runs([a, b], tmp_path / "v")


def test_duplicate_seeds_and_fewer_than_two_runs_are_refused(tmp_path, capsys):
    a = make_run(tmp_path / "a", 5, {"A": ("TP", 0.9)})
    b = make_run(tmp_path / "b", 5, {"A": ("FP", 0.1)})
    with pytest.raises(InputError, match="seed 5"):
        vote.vote_runs([a, b], tmp_path / "v")
    with pytest.raises(InputError, match="at least 2 runs"):
        vote.vote_runs([a], tmp_path / "v")
    assert cli.vote_main([str(a), "-o", str(tmp_path / "v")]) == 2
    assert "at least 2 runs" in capsys.readouterr().err


def test_unfinished_or_unreadable_runs_are_refused(tmp_path):
    a = make_run(tmp_path / "a", 1, {"A": ("TP", 0.9)})
    (tmp_path / "x").mkdir()
    with pytest.raises(InputError, match="not a finished"):
        vote.vote_runs([a, tmp_path / "x"], tmp_path / "v")
    b = make_run(tmp_path / "b", 2, {"A": ("TP", 0.9)})
    rec = json.loads((b / "run.json").read_text())
    rec["run_seed"] = None
    (b / "run.json").write_text(json.dumps(rec))
    with pytest.raises(InputError, match="no run seed"):
        vote.vote_runs([a, b], tmp_path / "v")
    c = make_run(tmp_path / "c", 3, {"A": ("TP", 0.9), "C": ("FP", 0.1)})
    pred = (c / "predictions.csv").read_text().splitlines()
    (c / "predictions.csv").write_text("\n".join(pred[:-1]) + "\n")
    with pytest.raises(InputError, match="same rows"):
        vote.vote_runs([a, c], tmp_path / "v")


def test_the_output_directory_must_be_new_or_empty(tmp_path, capsys):
    dirs = three(tmp_path, {1: {"A": ("TP", 0.9)}, 2: {"A": ("TP", 0.9)}})
    (tmp_path / "v").mkdir()
    (tmp_path / "v" / "old").write_text("x")
    with pytest.raises(OutputDirError):
        vote.vote_runs(dirs, tmp_path / "v")
    assert cli.vote_main([str(d) for d in dirs] + ["-o", str(tmp_path / "v")]) == 2


def test_cpu_and_gpu_sissiz_builds_may_be_combined_and_are_recorded(tmp_path):
    cpu, gpu = tmp_path / "cpu_SISSIz", tmp_path / "gpu_SISSIz"
    cpu.write_bytes(b"cpu build")
    gpu.write_bytes(b"gpu build")
    a = make_run(tmp_path / "a", 1, {"A": ("TP", 0.9)}, rec=record(1, sissiz_path=cpu))
    b = make_run(tmp_path / "b", 2, {"A": ("TP", 0.9)}, rec=record(2, sissiz_path=gpu))
    c = make_run(tmp_path / "c", 3, {"A": ("TP", 0.9)},
                 rec={**record(3, sissiz_path=tmp_path / "gone"), "sissiz_sha256": "ab" * 32})
    res = vote.vote_runs([a, b, c], tmp_path / "v")
    runs = json.loads((tmp_path / "v" / "vote.json").read_text())["runs"]
    assert [r["sissiz_sha256"] for r in runs] == [hashlib.sha256(b"cpu build").hexdigest(),
                                                  hashlib.sha256(b"gpu build").hexdigest(), "ab" * 32]
    assert [r["seed"] for r in runs] == [1, 2, 3] and res.n_called == 1
    d = make_run(tmp_path / "d", 4, {"A": ("TP", 0.9)}, rec=record(4, sissiz_path=tmp_path / "gone"))
    runs = vote.vote_runs([a, d], tmp_path / "v2").record["runs"]
    assert runs[1]["sissiz_sha256"] is None


# --- outputs ------------------------------------------------------------------------

def test_outputs_carry_vote_counts_in_the_stated_coordinates(tmp_path):
    dirs = three(tmp_path, {1: {"A": ("TP", 0.9), "D": ("TP", 0.81)}, 2: {"A": ("TP", 0.8), "D": ("TP", 0.7)},
                            3: {"A": ("FP", 0.6), "D": ("TP", 0.99)}},
                 )
    vote.vote_runs(dirs, tmp_path / "v")
    out = tmp_path / "v"
    bed = lines(out / "ecs.bed")
    assert bed[0][0] == "#chrom" and "0-based half-open" in bed[0][-1]
    assert bed[1:] == [["chr7", "100", "160", "chr7_101_160_z1_+.aln|votes=2/3", "667", "+"],
                       ["chr9", "50", "120", "chr9_51_120_z1_+.aln|votes=3/3", "1000", "+"]]
    bed9 = lines(out / "ecs.bed9")
    assert "seed vote" in bed9[0][0] and bed9[1][:9][6:8] == ["100", "160"] and len(bed9[1]) == 9
    gff = lines(out / "ecs.gff3")
    assert gff[0] == ["##gff-version 3"]
    assert gff[1][:8] == ["chr7", "PyECSFinder", "ncRNA", "101", "160", "0.667", "+", "."]
    assert "votes=2/3" in gff[1][8] and "structure=((((...))))" in gff[1][8]
    summ = table(out / "tp_summary.tsv")
    assert [(r["chrom"], r["start"], r["end"], r["votes"], r["runs"], r["structure"]) for r in summ] == [
        ("chr7", "100", "160", "2", "3", "((((...))))"), ("chr9", "50", "120", "3", "3", "((((...))))")]


def test_votes_tsv_has_every_window_with_each_runs_call_and_probability(tmp_path):
    dirs = three(tmp_path, {11: {"A": ("TP", 0.9), "C": ("FP", 0.25)}, 22: {"A": ("FP", 0.5)},
                            33: {"A": ("TP", 0.75)}})
    vote.vote_runs(dirs, tmp_path / "v")
    rows = table(tmp_path / "v" / "votes.tsv")
    assert list(rows[0]) == ["chrom", "start", "end", "strand", "block", "candidate_id",
                             "call_seed11", "probability_seed11", "call_seed22", "probability_seed22",
                             "call_seed33", "probability_seed33", "votes", "runs", "called"]
    assert [(r["start"], r["call_seed11"], r["probability_seed11"], r["call_seed22"], r["probability_seed22"],
             r["call_seed33"], r["votes"], r["called"]) for r in rows] == [
        ("100", "TP", "0.9", "FP", "0.5", "TP", "2", "yes"), ("300", "FP", "0.25", "", "", "", "0", "no")]


def test_no_averaged_feature_or_probability_anywhere(tmp_path):
    dirs = three(tmp_path, {1: {"A": ("TP", 0.9)}, 2: {"A": ("TP", 0.85)}, 3: {"A": ("TP", 0.7)}})
    vote.vote_runs(dirs, tmp_path / "v")
    out = tmp_path / "v"
    assert sorted(p.name for p in out.iterdir()) == ["ecs.bed", "ecs.bed9", "ecs.gff3", "tp_summary.tsv",
                                                    "vote.json", "votes.tsv"]
    for p in out.iterdir():
        text = p.read_text().replace(str(tmp_path), "").lower()    # not the test folder name
        for word in ("mean", "average", "median", "0.816", "0.817"):
            assert word not in text, (p.name, word)
    assert "probability" not in (out / "ecs.gff3").read_text()
    assert "probability" not in (out / "tp_summary.tsv").read_text()
    assert not any(f in (out / "votes.tsv").read_text() for f in FEATURES)


def test_vote_json_records_the_runs_the_rule_and_the_counts(tmp_path):
    dirs = three(tmp_path, {1: {"A": ("TP", 0.9), "C": ("FP", 0.1)}, 2: {"A": ("TP", 0.8)},
                            3: {"A": ("FP", 0.7)}})
    vote.vote_runs(dirs, tmp_path / "v")
    rec = json.loads((tmp_path / "v" / "vote.json").read_text())
    assert rec["k"] == 3 and rec["vote_min"] is None and rec["rule"].startswith("more than half")
    assert rec["counts"] == {"windows": 2, "called": 1, "windows_by_votes": {"0": 1, "2": 1},
                             "duplicate_rows": 0}
    assert [r["seed"] for r in rec["runs"]] == [1, 2, 3] and rec["runs"][0]["scored"] == 2
    assert rec["runs"][0]["tp"] == 1 and rec["model_sha256"] == MODEL
    assert "seed" not in rec["parameters"] and rec["parameters"]["sszr"] == -3.0
    assert "0-based half-open" in rec["coordinates"]


def test_structures_are_taken_from_the_runs_and_a_disagreement_is_reported(tmp_path):
    dirs = three(tmp_path, {1: {"A": ("FP", 0.1)}, 2: {"A": ("TP", 0.9)}, 3: {"A": ("TP", 0.9)}},
                 )
    res = vote.vote_runs(dirs, tmp_path / "v")
    assert res.called[0].structure == "((((...))))" and res.called[0].name_file.endswith("z2_+.aln")
    assert not res.record["structure_disagreements"]
    a = make_run(tmp_path / "a", 4, {"A": ("TP", 0.9)}, structures={"A": "((....))"})
    b = make_run(tmp_path / "b", 5, {"A": ("TP", 0.9)}, structures={"A": "(((...)))"})
    res = vote.vote_runs([a, b], tmp_path / "w")
    assert res.record["structure_disagreements"] == [
        {"window": "chr7:100-160:+ b1", "structures": {"4": "((....))", "5": "(((...)))"}}]
    assert any("consensus structures" in w for w in res.warnings)
    (b / "tp_summary.tsv").unlink()
    (a / "tp_summary.tsv").unlink()
    res = vote.vote_runs([a, b], tmp_path / "x")
    assert res.called[0].structure == "" and not res.record["structure_disagreements"]


def test_overlapping_voted_windows_are_merged_when_the_runs_merged_them(tmp_path):
    calls = {1: {"C": ("TP", 0.9), "F": ("TP", 0.95)}, 2: {"C": ("TP", 0.8), "F": ("FP", 0.4)},
             3: {"C": ("TP", 0.7), "F": ("TP", 0.9)}}
    merged = three(tmp_path / "m", calls, merge_overlaps=True)
    vote.vote_runs(merged, tmp_path / "vm")
    assert [l[1] for l in lines(tmp_path / "vm" / "ecs.bed")[1:]] == ["300"]
    assert len(table(tmp_path / "vm" / "votes.tsv")) == 2
    plain = three(tmp_path / "p", calls)
    vote.vote_runs(plain, tmp_path / "vp")
    assert [l[1] for l in lines(tmp_path / "vp" / "ecs.bed")[1:]] == ["300", "340"]


def test_two_rows_with_one_key_in_a_run_count_once(tmp_path):
    WIN["G"] = ("chr7", 100, 160, "+", "b1.p0.r9.c6-71:sense")   # A's coordinates, same block
    try:
        dirs = three(tmp_path, {1: {"A": ("FP", 0.2), "G": ("TP", 0.9)}, 2: {"A": ("FP", 0.1)},
                                3: {"A": ("TP", 0.8)}})
        res = vote.vote_runs(dirs, tmp_path / "v")
    finally:
        del WIN["G"]
    (w,) = res.windows
    assert w.calls == ["TP", "FP", "TP"] and w.probabilities[0] == "0.2;0.9" and w.called
    assert res.record["counts"]["duplicate_rows"] == 1


def test_rows_without_reference_coordinates_are_matched_by_candidate_id(tmp_path):
    dirs = three(tmp_path, {1: {"A": ("TP", 0.9)}, 2: {"A": ("TP", 0.9)}, 3: {"A": ("TP", 0.9)}})
    for d in dirs:
        for name in ("final.csv", "predictions.csv"):
            p = d / name
            p.write_text(p.read_text().replace("chr7,100,160,+", ",,,+"))
    res = vote.vote_runs(dirs, tmp_path / "v")
    (w,) = res.windows
    assert (w.start, w.block, w.called) == (None, WIN["A"][4], True)
    assert len(lines(tmp_path / "v" / "ecs.bed")) == 1        # header only: no coordinates to place
    assert table(tmp_path / "v" / "votes.tsv")[0]["start"] == ""


def test_a_run_with_timeouts_is_flagged(tmp_path):
    a = make_run(tmp_path / "a", 1, {"A": ("TP", 0.9)}, timeouts=1)
    b = make_run(tmp_path / "b", 2, {"A": ("TP", 0.9)})
    res = vote.vote_runs([a, b], tmp_path / "v")
    assert any("not guaranteed repeatable" in w for w in res.warnings)
    assert res.record["runs"][0]["repeatable"] is False


# --- command line, API and real runs ---------------------------------------------------------

def test_cli_success_prints_a_summary(tmp_path, capsys):
    dirs = three(tmp_path, {1: {"A": ("TP", 0.9)}, 2: {"A": ("TP", 0.9)}, 3: {"A": ("FP", 0.1)}})
    assert cli.vote_main([str(d) for d in dirs] + ["-o", str(tmp_path / "v")]) == 0
    out = capsys.readouterr()
    assert "1 of 1 windows called" in out.out and "outputs in" in out.out and out.err == ""
    with pytest.raises(SystemExit):
        cli.vote_main(["-o", str(tmp_path / "w")])


def test_api_exposes_the_vote(tmp_path):
    dirs = three(tmp_path, {1: {"A": ("TP", 0.9)}, 2: {"A": ("TP", 0.9)}, 3: {"A": ("FP", 0.1)}})
    res = api.vote_runs(dirs, tmp_path / "v", vote_min=3)
    assert res.n_called == 0 and res.vote_min == 3


def test_a_vote_over_real_runs_made_at_three_seeds(small_maf, tmp_path, fake_bin):
    dirs = []
    for seed in (3, 1, 2):
        d = tmp_path / f"s{seed}"
        run_mod.run(small_maf, d, cfg.make_config(seed=seed, threads=1, threshold=0.5))
        dirs.append(d)
    res = vote.vote_runs(dirs, tmp_path / "v")
    preds = {}
    for i, seed in enumerate((1, 2, 3)):
        with open(tmp_path / f"s{seed}" / "predictions.csv", newline="") as fh:
            for r in csv.DictReader(fh):
                preds.setdefault((r["chrom"], int(r["start"]), int(r["end"]), r["strand"]), {})[i] = \
                    r["Predicted_Class"]
    assert res.n_windows == len(preds)
    for w in res.windows:
        calls = preds[(w.chrom, w.start, w.end, w.strand)]
        assert w.votes == sum(c == "TP" for c in calls.values())
    beds = [l for l in lines(tmp_path / "v" / "ecs.bed")[1:]]
    assert len(beds) == res.n_called


def test_vote_is_the_same_whatever_the_worker_counts_of_its_runs(small_maf, tmp_path, fake_bin):
    """Runs of the same inputs number their blocks alike, so a
    vote over runs made with one worker equals a vote over runs made with three."""
    for seed in (11, 12, 13):
        run_mod.run(small_maf, tmp_path / f"one_{seed}", cfg.make_config(threads=1, seed=seed, threshold=0.2))
        run_mod.run(small_maf, tmp_path / f"three_{seed}", cfg.make_config(threads=3, seed=seed, threshold=0.2))
    a = vote.vote_runs([tmp_path / f"one_{s}" for s in (11, 12, 13)], tmp_path / "vote_one")
    b = vote.vote_runs([tmp_path / f"three_{s}" for s in (11, 12, 13)], tmp_path / "vote_three")
    for name in ("votes.tsv", "ecs.bed", "tp_summary.tsv"):
        assert (a.out_dir / name).read_bytes() == (b.out_dir / name).read_bytes(), name
