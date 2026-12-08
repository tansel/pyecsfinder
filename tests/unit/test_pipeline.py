"""The streamed, sharded run."""

import ast
import gzip
import json
import os
import shutil
import sys
import time
import tomllib

import pytest

from conftest import ROOT, synthetic_maf
from pyecsfinder import cli, config as cfg, pipeline, run, tools
from pyecsfinder.errors import OutputDirError

RESULT_FILES = ("final.csv", "predictions.csv", "drops.tsv", "ecs.bed", "ecs.bed9", "ecs.gff3",
                "tp_summary.tsv")


def go(maf_path, out, resume=False, **params):
    params.setdefault("threads", 1)
    return run.run(maf_path, out, cfg.make_config(**params), resume=resume)


def same_outputs(a, b, files=RESULT_FILES):
    for name in files:
        assert (a / name).read_bytes() == (b / name).read_bytes(), name
    assert sorted(p.name for p in (a / "aln").iterdir()) == sorted(p.name for p in (b / "aln").iterdir())


# --- Shards and resume ----------------------------------------------------------

def test_one_shard_per_block_and_no_temporary_files(small_maf, tmp_path, fake_bin):
    go(small_maf, tmp_path / "o", threshold=0.0)
    parts = tmp_path / "o" / "parts"
    assert sorted(p.name for p in parts.glob("b*.json")) == ["b000000001.json", "b000000002.json",
                                                              "b000000003.json"]
    assert not list(parts.glob("*.tmp"))
    man = json.loads((parts / "manifest.json").read_text())
    assert "threads" not in man["parameters"] and man["run_seed"] == cfg.DEFAULT_SEED


def test_resume_after_an_interruption_equals_a_fresh_run(small_maf, tmp_path, fake_bin, monkeypatch):
    """Interrupt after the first block, resume, and get the fresh run's outputs."""
    go(small_maf, tmp_path / "fresh", threshold=0.0)
    real_finish = pipeline._finish
    calls = {"n": 0}

    def finish_then_stop(*a, **k):
        real_finish(*a, **k)
        calls["n"] += 1
        if calls["n"] == 1:
            raise KeyboardInterrupt

    monkeypatch.setattr(pipeline, "_finish", finish_then_stop)
    with pytest.raises(KeyboardInterrupt):
        go(small_maf, tmp_path / "cut", threshold=0.0)
    assert len(list((tmp_path / "cut" / "parts").glob("b*.json"))) == 1
    monkeypatch.setattr(pipeline, "_finish", real_finish)
    res = go(small_maf, tmp_path / "cut", resume=True, threshold=0.0)
    assert res.record["blocks_resumed"] == 1
    same_outputs(tmp_path / "fresh", tmp_path / "cut")


def test_resume_refuses_other_settings_and_missing_manifests(small_maf, tmp_path, fake_bin):
    go(small_maf, tmp_path / "o", threshold=0.0)
    with pytest.raises(OutputDirError, match="different parameters"):
        go(small_maf, tmp_path / "o", resume=True, threshold=0.5)
    with pytest.raises(OutputDirError, match="run_seed"):
        go(small_maf, tmp_path / "o", resume=True, threshold=0.0, seed=99)
    (tmp_path / "empty").mkdir()
    with pytest.raises(OutputDirError, match="nothing to resume"):
        go(small_maf, tmp_path / "empty", resume=True)


def test_resume_ignores_half_written_shards(small_maf, tmp_path, fake_bin):
    go(small_maf, tmp_path / "o", threshold=0.0)
    parts = tmp_path / "o" / "parts"
    before = (tmp_path / "o" / "final.csv").read_bytes()
    (parts / "b000000002.json").unlink()
    (parts / "b000000002.json.tmp").write_text("{half")
    go(small_maf, tmp_path / "o", resume=True, threshold=0.0)
    assert not list(parts.glob("*.tmp"))
    assert (tmp_path / "o" / "final.csv").read_bytes() == before


def test_shard_names_sort_in_block_order():
    names = [pipeline.shard_path(ROOT, n).name for n in (2, 10, 1)]
    assert sorted(names) == [pipeline.shard_path(ROOT, n).name for n in (1, 2, 10)]


# --- Failures contained -----------------------------------------------------------

def test_an_unexpected_error_in_a_window_is_a_drop(small_maf, tmp_path, fake_bin, monkeypatch):
    from pyecsfinder import candidate
    monkeypatch.setattr(candidate, "window_stats", lambda *a, **k: 1 / 0)
    res = go(small_maf, tmp_path / "o")
    assert res.n_candidates > 0 and res.n_kept == 0
    assert all(o.reason == "tool error" and "ZeroDivisionError" in o.detail for o in res.outcomes)


def test_an_unexpected_error_while_folding_is_a_block_drop(small_maf, tmp_path, fake_bin, monkeypatch):
    from pyecsfinder import fold
    monkeypatch.setattr(fold, "run_rnalalifold", lambda *a, **k: [][1])
    res = go(small_maf, tmp_path / "o")
    assert res.n_windows == 0
    assert (tmp_path / "o" / "drops.tsv").read_text().count("unexpected error: IndexError") == 2


# --- Every tool timed, process groups stopped ---------------------------------------

def test_folding_times_out_and_the_run_says_so(small_maf, tmp_path, fake_bin, monkeypatch):
    monkeypatch.setenv("FAKE_SLEEP", "RNALalifold:3")
    res = go(small_maf, tmp_path / "o", timeout_s=1, threads=3)
    drops = (tmp_path / "o" / "drops.tsv").read_text()
    assert drops.count("timeout\tRNALalifold") == 2 and not res.repeatable
    assert json.loads((tmp_path / "o" / "run.json").read_text())["repeatable"] is False


def test_legacy_folding_is_untimed_like_java(small_maf, tmp_path, fake_bin, monkeypatch):
    monkeypatch.setenv("FAKE_SLEEP", "RNALalifold:2")
    res = go(small_maf, tmp_path / "o", timeout_s=1, legacy=True)
    assert res.n_windows > 0 and "timeout\tRNALalifold" not in (tmp_path / "o" / "drops.tsv").read_text()


def test_a_timeout_stops_the_whole_process_group(tmp_path):
    """A wrapper's children die with it (the mafft-ginsi case)."""
    pidfile = tmp_path / "child.pid"
    script = tmp_path / "wrapper.sh"
    script.write_text(f"#!/bin/sh\nsleep 30 &\necho $! > {pidfile}\nwait\n")
    script.chmod(0o755)
    r = tools.run_tool([str(script)], 1)
    assert r.status == "timeout"
    child = int(pidfile.read_text())
    time.sleep(0.3)
    with pytest.raises(ProcessLookupError):
        os.kill(child, 0)


# --- Standard library only --------------------------------------------------------

def test_no_runtime_dependencies():
    meta = tomllib.loads((ROOT / "pyproject.toml").read_text())
    assert meta["project"]["dependencies"] == []
    allowed = set(sys.stdlib_module_names) | {"pyecsfinder"}
    for path in (ROOT / "src" / "pyecsfinder").glob("*.py"):
        for node in ast.walk(ast.parse(path.read_text())):
            names = []
            if isinstance(node, ast.Import):
                names = [a.name for a in node.names]
            elif isinstance(node, ast.ImportFrom) and node.level == 0:
                names = [node.module]
            for n in names:
                assert n.split(".")[0] in allowed, f"{path.name} imports {n}"


# --- Regions and shards -------------------------------------------------------------

def test_shards_merged_equal_the_full_run(small_maf, tmp_path, fake_bin, capsys):
    go(small_maf, tmp_path / "full", threshold=0.0)
    go(small_maf, tmp_path / "s1", threshold=0.0, shard=(1, 2))
    go(small_maf, tmp_path / "s2", threshold=0.0, shard=(2, 2))
    assert cli.merge_main([str(tmp_path / "s1"), str(tmp_path / "s2"), "-o", str(tmp_path / "m")]) == 0
    same_outputs(tmp_path / "full", tmp_path / "m")


def test_merge_refuses_incomplete_or_mismatched_shards(small_maf, tmp_path, fake_bin, capsys):
    go(small_maf, tmp_path / "s1", threshold=0.0, shard=(1, 2))
    assert cli.merge_main([str(tmp_path / "s1"), "-o", str(tmp_path / "m")]) == 2
    assert "shards 1/N to N/N" in capsys.readouterr().err
    go(small_maf, tmp_path / "s2", threshold=0.5, shard=(2, 2))
    with pytest.raises(OutputDirError, match="different settings"):
        run.merge_runs([tmp_path / "s1", tmp_path / "s2"], tmp_path / "m2", cfg.make_config())


def test_region_run_equals_the_full_run_for_its_blocks(small_maf, tmp_path, fake_bin):
    full = go(small_maf, tmp_path / "full", threshold=0.0)
    bed = tmp_path / "r.bed"
    bed.write_text("track name=x\nchr7\t10000\t10050\n")          # block 1 only (+ strand, 10000..)
    part = go(small_maf, tmp_path / "part", threshold=0.0, regions=str(bed))
    want = [o for o in full.outcomes if o.candidate_id.startswith("b1.")]
    assert [(o.candidate_id, o.features) for o in part.outcomes] == \
        [(o.candidate_id, o.features) for o in want]
    chrom = go(small_maf, tmp_path / "chrom", threshold=0.0, chroms=("chrX",))
    assert chrom.n_candidates == 0


def test_bad_region_file(small_maf, tmp_path, fake_bin):
    from pyecsfinder.errors import InputError
    bed = tmp_path / "bad.bed"
    bed.write_text("chr7 ten 20\n")
    with pytest.raises(InputError, match="bad.bed:1"):
        go(small_maf, tmp_path / "o", regions=str(bed))


# --- The pre-filter -------------------------------------------------------------------

def test_prefilter_is_opt_in_recorded_and_never_legacy(small_maf, tmp_path, fake_bin, monkeypatch):
    monkeypatch.setenv("FAKE_NEAR_DUP", "1")
    plain = go(small_maf, tmp_path / "plain")
    pre = go(small_maf, tmp_path / "pre", prefilter=True)
    assert pre.n_windows == plain.n_windows - 2         # one near-duplicate per scored block
    assert "pre-filter" in (tmp_path / "pre" / "drops.tsv").read_text()
    assert json.loads((tmp_path / "pre" / "run.json").read_text())["prefilter"] is True
    assert json.loads((tmp_path / "plain" / "run.json").read_text())["prefilter"] is False
    leg = cfg.make_config(prefilter=True, legacy=True)
    assert leg.prefilter is False


# --- Gzip input, progress, outputs -------------------------------------------------------

def test_gzip_input_gives_the_same_results(small_maf, tmp_path, fake_bin):
    gz = tmp_path / "small.maf.gz"
    gz.write_bytes(gzip.compress(small_maf.read_bytes()))
    go(small_maf, tmp_path / "plain", threshold=0.0)
    go(gz, tmp_path / "gz", threshold=0.0)
    same_outputs(tmp_path / "plain", tmp_path / "gz")


def test_progress_file_and_tool_timings(small_maf, tmp_path, fake_bin, capsys):
    go(small_maf, tmp_path / "o", verbose=True)
    prog = json.loads((tmp_path / "o" / "progress.json").read_text())
    assert prog["blocks_done"] == 3 and prog["windows_done"] == 6
    assert "blocks 3/3 done" in capsys.readouterr().err
    rec = json.loads((tmp_path / "o" / "run.json").read_text())
    assert set(rec["tool_seconds"]) >= {"SISSIz", "RNAalifold", "R-scape"}


def test_richer_outputs(small_maf, tmp_path, fake_bin):
    go(small_maf, tmp_path / "o", threshold=0.0)
    o = tmp_path / "o"
    bed = [l.split("\t") for l in (o / "ecs.bed").read_text().splitlines()[1:]]
    bed9 = [l.split("\t") for l in (o / "ecs.bed9").read_text().splitlines()[1:]]
    gff = [l.split("\t") for l in (o / "ecs.gff3").read_text().splitlines()[1:]]
    summ = (o / "tp_summary.tsv").read_text().splitlines()
    assert bed and len(bed) == len(bed9) == len(gff) == len(summ) - 1
    for b6, b9, g in zip(bed, bed9, gff):
        assert b9[:6] == b6[:6] and b9[6:8] == b6[1:3] and len(b9[8].split(",")) == 3
        assert (int(g[3]), int(g[4])) == (int(b6[1]) + 1, int(b6[2]))     # GFF is 1-based
        assert "structure=" in g[8]
    assert all(row.split("\t")[6] for row in summ[1:])                    # a structure per TP


def test_cli_interrupt_points_to_resume(small_maf, tmp_path, fake_bin, monkeypatch, capsys):
    def stop(*a, **k):
        raise KeyboardInterrupt
    monkeypatch.setattr(run, "run", stop)
    assert cli.main(["-i", str(small_maf), "-o", str(tmp_path / "o")]) == 130
    assert "--resume" in capsys.readouterr().err


def test_cli_new_flags(tmp_path):
    ns = cli.parser().parse_args(["-i", "x.maf", "-o", "o", "--shard", "2/5", "--chrom", "chr1",
                                  "--chrom", "chr2", "--prefilter", "--regions", "r.bed"])
    c = cli.config_from_args(ns)
    assert c.shard == (2, 5) and c.chroms == ("chr1", "chr2") and c.prefilter and c.regions == "r.bed"
    with pytest.raises(cfg.ConfigError, match="k/N"):
        cli.config_from_args(cli.parser().parse_args(["-i", "x", "-o", "o", "--shard", "two"]))
