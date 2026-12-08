"""Whole runs on a synthetic alignment with fake tools.

The fake tools (tests/fakes/fake_tool.py) are deterministic, so these runs test the
pipeline's own guarantees: every candidate accounted for, fresh outputs,
both strands, coordinates, seeds and repeatability.
"""

import csv
import json

import pytest

from pyecsfinder import config as cfg, coords, legacy, outputs, run, seeds


def go(small_maf, out, **params):
    params.setdefault("threads", 1)
    return run.run(small_maf, out, cfg.make_config(**params))


def go_legacy(small_maf, out, seed=1234, **params):
    params.setdefault("threads", 1)
    c = legacy.apply_legacy(cfg.make_config(**params), reference_seed=seed)
    return run.run(small_maf, out, c)


def table(path, delim=","):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter=delim))


def test_basic_run_writes_every_output(small_maf, tmp_path, fake_bin):
    """Contract: pyecsfinder.run.RunResult: counts add up; record carries what produced it."""
    res = go(small_maf, tmp_path / "out", threshold=0.0)
    out = tmp_path / "out"
    for name in ("output.maf", "final.csv", "predictions.csv", "ecs.bed", "drops.tsv", "run.json"):
        assert (out / name).exists(), name
    assert res.n_blocks == 3 and res.n_blocks_skipped == 1           # block 3 has 3 species
    assert res.n_windows == 6 and res.n_candidates == 12
    assert res.n_kept + res.n_dropped == res.n_candidates and res.n_kept > 0
    rec = json.loads((out / "run.json").read_text())
    assert rec["rscape_seed"] == 42 and rec["run_seed"] == cfg.DEFAULT_SEED
    assert rec["model_backend"] == "python" and rec["repeatable"] is True
    assert set(rec["tool_versions"]) == {"RNALalifold", "RNAalifold", "SISSIz", "R-scape"}
    assert rec["versions_validated"] is False and rec["warnings"]
    assert "6 windows, 12 candidates" in res.summary()


def test_every_candidate_is_in_exactly_one_place(small_maf, tmp_path, fake_bin):
    """Each candidate is in final.csv or drops.tsv, once, with a reason when dropped."""
    res = go(small_maf, tmp_path / "out")
    kept = [r["candidate_id"] for r in table(tmp_path / "out" / "final.csv")]
    drops = [r for r in table(tmp_path / "out" / "drops.tsv", "\t") if r["level"] == "candidate"]
    ids = kept + [d["id"] for d in drops]
    assert sorted(ids) == sorted(o.candidate_id for o in res.outcomes)
    assert len(ids) == len(set(ids)) == res.n_candidates
    assert all(d["reason"] in run.drop_reasons() for d in drops)
    windows = [r for r in table(tmp_path / "out" / "drops.tsv", "\t") if r["level"] == "window"]
    assert {w["reason"] for w in windows} <= set(run.drop_reasons())


def test_reverse_strand_scored_when_sense_fails(small_maf, tmp_path, fake_bin, monkeypatch):
    """The antisense candidate is scored even when the sense one fails."""
    monkeypatch.setenv("FAKE_SENSE_FAIL", "1")
    res = go(small_maf, tmp_path / "new")
    sense = [o for o in res.outcomes if o.sense]
    anti = [o for o in res.outcomes if not o.sense]
    assert all(o.status == "dropped" and o.reason == "z-score cut" for o in sense)
    assert all(o.status == "kept" for o in anti)


def test_legacy_skips_the_reverse_strand_like_java(small_maf, tmp_path, fake_bin, monkeypatch):
    """--legacy reverses both_strands: Java never scores the reverse strand after a failure."""
    monkeypatch.setenv("FAKE_SENSE_FAIL", "1")
    res = go_legacy(small_maf, tmp_path / "old")
    assert res.n_kept == 0
    anti = [o for o in res.outcomes if not o.sense]
    assert all(o.reason == "z-score cut" and "not scored" in o.detail for o in anti)


def test_strands_differ_within_each_window(small_maf, tmp_path, fake_bin):
    """Contract: pyecsfinder.run.score_window: two outcomes, opposite strands."""
    res = go(small_maf, tmp_path / "out")
    by_window = {}
    for o in res.outcomes:
        by_window.setdefault(o.candidate_id.rsplit(":", 1)[0], []).append(o.strand)
    assert all(sorted(s) == ["+", "-"] for s in by_window.values())


def test_fresh_outputs_refuses_an_old_run(small_maf, tmp_path, fake_bin):
    """A directory holding an earlier run's outputs is refused, never appended to."""
    go(small_maf, tmp_path / "out")
    with pytest.raises(FileExistsError, match="never appends"):
        go(small_maf, tmp_path / "out")
    (tmp_path / "afile").write_text("x")
    with pytest.raises(FileExistsError):
        go(small_maf, tmp_path / "afile")


def test_legacy_appends_like_java(small_maf, tmp_path, fake_bin):
    """--legacy reverses fresh_outputs: Java appends rows, with one header."""
    go_legacy(small_maf, tmp_path / "out")
    first = (tmp_path / "out" / "final.csv").read_text().splitlines()
    go_legacy(small_maf, tmp_path / "out")
    second = (tmp_path / "out" / "final.csv").read_text().splitlines()
    assert second[0] == first[0] and second.count(first[0]) == 1
    assert len(second) - 1 == 2 * (len(first) - 1)


def test_repeatable_whatever_the_worker_count(small_maf, tmp_path, fake_bin):
    """One worker and three give byte-identical results."""
    go(small_maf, tmp_path / "one", threads=1, threshold=0.2)
    go(small_maf, tmp_path / "three", threads=3, threshold=0.2)
    for name in ("final.csv", "predictions.csv", "ecs.bed", "drops.tsv"):
        assert (tmp_path / "one" / name).read_bytes() == (tmp_path / "three" / name).read_bytes(), name
    assert sorted(p.name for p in (tmp_path / "one" / "aln").iterdir()) == \
        sorted(p.name for p in (tmp_path / "three" / "aln").iterdir())


def _sissiz_seeds(log):
    seen = []
    for line in log.read_text().splitlines():
        parts = line.split("\t")
        if parts[0] == "SISSIz" and "-V" not in parts and "sissiz_check.aln" not in parts:
            seen.append(int(next(p for p in parts if p.startswith("--read_seeds=")).split("=")[1]))
    return seen


def test_each_candidate_gets_its_derived_seed(small_maf, tmp_path, fake_bin):
    """SISSIz gets derive_seed(run seed, candidate id), different per candidate."""
    res = go(small_maf, tmp_path / "out", seed=4242)
    got = _sissiz_seeds(fake_bin)
    scored = [o for o in res.outcomes if o.reason not in ("gap filter", "MPI filter",
                                                          "no reference row", "too few sequences")]
    assert sorted(got) == sorted(seeds.derive_seed(4242, o.candidate_id) for o in scored)
    assert len(set(got)) == len(got)


def test_legacy_passes_one_constant_seed(small_maf, tmp_path, fake_bin):
    """In legacy mode every SISSIz call gets the reference seed."""
    go_legacy(small_maf, tmp_path / "out", seed=77)
    assert set(_sissiz_seeds(fake_bin)) == {77}


def test_timeouts_make_a_run_not_repeatable(small_maf, tmp_path, fake_bin, monkeypatch, capsys):
    """A run with timeout drops says it is not guaranteed repeatable."""
    monkeypatch.setenv("FAKE_SISSIZ_SLEEP", "3")
    res = go(small_maf, tmp_path / "out", timeout_s=1, threads=4)
    assert res.n_timeouts == res.n_candidates and not res.repeatable
    assert "not guaranteed repeatable" in capsys.readouterr().err
    assert json.loads((tmp_path / "out" / "run.json").read_text())["repeatable"] is False


@pytest.mark.parametrize("env", ["FAKE_SISSIZ_NOLINE", "FAKE_SISSIZ_NAN", "FAKE_RSCAPE_FATAL"])
def test_tool_failures_are_recorded_drops(small_maf, tmp_path, fake_bin, monkeypatch, env):
    """A failing tool drops the candidate as a tool error, never silently."""
    monkeypatch.setenv(env, "1")
    res = go(small_maf, tmp_path / "out")
    scored = [o for o in res.outcomes if o.reason not in ("gap filter", "MPI filter")]
    assert scored and all(o.reason == "tool error" for o in scored)


def test_minus_strand_block_uses_the_reference_row(small_maf, tmp_path, fake_bin):
    """Block 2 lists the reference last and lies on the minus strand."""
    res = go(small_maf, tmp_path / "out")
    b2 = [o for o in res.outcomes if o.candidate_id.startswith("b2.") and o.status == "kept"]
    assert b2
    lo, hi = 1_000_000 - 20_000 - 110, 1_000_000 - 20_000   # forward span of the block
    for o in b2:
        assert o.interval.chrom == "chr7" and lo <= o.interval.start < o.interval.end <= hi
        assert o.strand == ("-" if o.sense else "+")


def test_bed_is_zero_based_sorted_and_matches_names(small_maf, tmp_path, fake_bin):
    """Ecs.bed 0-based half-open; name_file 1-based closed."""
    go(small_maf, tmp_path / "out", threshold=0.0)
    lines = [l.split("\t") for l in (tmp_path / "out" / "ecs.bed").read_text().splitlines()[1:]]
    assert lines
    keys = [(c, int(s), int(e)) for c, s, e, *_ in lines]
    assert keys == sorted(keys)
    for c, s, e, name, score, strand in lines:
        n_start, n_end = map(int, name.split("_")[1:3])
        assert (n_start - 1, n_end) == (int(s), int(e)) and 0 <= int(score) <= 1000


def test_merge_overlaps_keeps_one_per_group(small_maf, tmp_path, fake_bin):
    """Paper preset: overlapping hits on one strand merge to the best-scoring one."""
    go(small_maf, tmp_path / "plain", threshold=0.0)
    go(small_maf, tmp_path / "merged", threshold=0.0, merge_overlaps=True)
    plain = (tmp_path / "plain" / "ecs.bed").read_text().splitlines()[1:]
    merged = [l.split("\t") for l in (tmp_path / "merged" / "ecs.bed").read_text().splitlines()[1:]]
    assert 0 < len(merged) < len(plain)
    for a in merged:
        for b in merged:
            if a is not b and a[0] == b[0] and a[5] == b[5]:
                assert int(a[2]) <= int(b[1]) or int(b[2]) <= int(a[1])


def test_realign_path_with_fake_mafft(small_maf, tmp_path, fake_bin):
    """-mafft: blocks are split, realigned and folded per part."""
    res = go(small_maf, tmp_path / "out", realign=True, max_block=80, overlap=20)
    assert res.n_windows > 0
    assert any(".p2." in o.candidate_id for o in res.outcomes)
    assert "mafft-ginsi" in fake_bin.read_text()


def test_thresholds_bound_the_calls(small_maf, tmp_path, fake_bin):
    every = go(small_maf, tmp_path / "zero", threshold=0.0)
    none = go(small_maf, tmp_path / "one", threshold=1.0)
    assert every.n_tp == every.n_kept and none.n_tp <= sum(p.probability == 1.0 for _, p in none.predictions)


def test_input_files_errors(tmp_path):
    from pyecsfinder.errors import InputError
    (tmp_path / "x.txt").write_text("")
    with pytest.raises(InputError, match=".maf"):
        run.input_files(tmp_path / "x.txt")
    with pytest.raises(InputError, match="does not exist"):
        run.input_files(tmp_path / "missing.maf")
    (tmp_path / "d").mkdir()
    with pytest.raises(InputError, match="no .maf"):
        run.input_files(tmp_path / "d")
    (tmp_path / "d" / "b.maf").write_text("")
    (tmp_path / "d" / "a.maf.gz").write_text("")
    (tmp_path / "d" / "c.txt").write_text("")
    assert [p.name for p in run.input_files(tmp_path / "d")] == ["a.maf.gz", "b.maf"]


def test_safe_file_names():
    """Security: a hostile MAF source name cannot write outside aln/."""
    assert outputs.safe_file_name("../../etc/passwd") == "_.._.._etc_passwd"
    assert "/" not in outputs.safe_file_name("chr1/../../x_1_2.aln")
    assert outputs.safe_file_name("..") == "_.."


def test_hostile_source_names_stay_inside_the_output(tmp_path, fake_bin):
    """Security: a MAF whose contig name contains ../ writes nothing outside the run directory."""
    from conftest import synthetic_maf
    maf_path = synthetic_maf(tmp_path / "h.maf")
    maf_path.write_text(maf_path.read_text().replace(".chr7", ".chr7/../../../escape"))
    go(maf_path, tmp_path / "out", threshold=0.0)
    assert not list(tmp_path.glob("escape*")) and not list(tmp_path.parent.glob("escape*"))
    assert all(p.parent == tmp_path / "out" / "aln" for p in (tmp_path / "out" / "aln").iterdir())
