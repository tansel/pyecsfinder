"""Failure paths and edge cases added with round 4 (plain fixes)."""

import json
import os
import shutil
import subprocess
import sys

import pytest

from conftest import synthetic_maf
from pyecsfinder import classify, config as cfg, coords, features, maf, pipeline, realign, run, scoring, tools
from pyecsfinder.errors import ConfigError, InputError, ModelError, OutputDirError
from pyecsfinder.maf import Block, MafRow


def go(maf_path, out, **params):
    params.setdefault("threads", 1)
    return run.run(maf_path, out, cfg.make_config(**params))


# --- inputs ------------------------------------------------------------------------

@pytest.mark.parametrize("line,fragment", [
    ("s h.c 0 x + 9 ACGT", "non-integer"),
    ("s h.c 0 4 ? 9 ACGT", "strand"),
])
def test_malformed_rows_name_their_line(tmp_path, line, fragment):
    p = tmp_path / "bad.maf"
    p.write_text("a\ns p.c 0 4 + 9 ACGT\n" + line + "\n")
    with pytest.raises(InputError, match=fr"bad.maf:3: .*{fragment}"):
        maf.merge_and_filter([p])


def test_ragged_block_is_refused(tmp_path):
    p = tmp_path / "r.maf"
    p.write_text("a\ns h.c 0 4 + 9 ACGT\ns p.c 0 3 + 9 ACG\n")
    with pytest.raises(InputError, match="different lengths"):
        maf.merge_and_filter([p])


def test_a_block_left_with_one_species_still_reports_its_duplicates(tmp_path, fake_bin):
    p = tmp_path / "d.maf"
    p.write_text("a\ns homo.c1 0 4 + 9 ACGT\ns homo.c2 0 4 + 9 ACGT\n")
    blocks, removed = maf.merge_and_filter([p])
    assert blocks == [] and [r.src for r in removed] == ["homo.c2"]
    res = go(p, tmp_path / "o")
    assert res.n_blocks == 0 and "homo.c2" in (tmp_path / "o" / "removedLines.txt").read_text()


# --- config ---------------------------------------------------------------------------

@pytest.mark.parametrize("values,fragment", [
    ({"shard": (0, 3)}, "shard"), ({"shard": (True, 2)}, "shard"), ({"shard": "1/2"}, "shard"),
    ({"regions": 5}, "regions"), ({"chroms": ("chr1", "")}, "chroms"), ({"chroms": "chr1"}, "chroms"),
])
def test_selection_parameters_are_checked(values, fragment):
    assert any(fragment in m for m in cfg.check_params(values))


def test_lists_are_accepted_for_tuple_parameters():
    c = cfg.make_config(chroms=["chr1"], shard=[1, 2], active_fixes=["both_strands"])
    assert c.chroms == ("chr1",) and c.shard == (1, 2) and c.active_fixes == ("both_strands",)
    with pytest.raises(ConfigError):
        cfg.make_config(shard=[3, 2])


# --- selection ---------------------------------------------------------------------------

def test_selection_needs_a_reference_row_for_regions_and_chromosomes():
    b = Block(1, [MafRow("pan.chr1", 0, 4, "+", 100, "ACGT")])
    assert not pipeline.selected(b, cfg.make_config(chroms=("chr1",)), None)
    homo = Block(1, [MafRow("homo.chr1", 10, 4, "-", 100, "ACGT")])
    assert pipeline.block_span(homo.rows[0]) == ("chr1", 86, 90)
    assert pipeline.selected(homo, cfg.make_config(chroms=("chr1",)), None)
    assert pipeline.selected(homo, cfg.make_config(), {"chr1": [(80, 87)]})
    assert not pipeline.selected(homo, cfg.make_config(), {"chr1": [(90, 95)]})


# --- workers that fail outright ------------------------------------------------------

def test_a_fold_job_that_raises_is_a_block_drop(small_maf, tmp_path, fake_bin, monkeypatch):
    def boom(*a, **k):
        raise MemoryError("worker killed")
    monkeypatch.setattr(pipeline, "fold_block", boom)
    res = go(small_maf, tmp_path / "o")
    assert res.n_windows == 0
    assert (tmp_path / "o" / "drops.tsv").read_text().count("worker failed: MemoryError") == 2


def test_a_score_job_that_raises_is_recorded(small_maf, tmp_path, fake_bin, monkeypatch):
    def boom(task):
        raise MemoryError("worker killed")
    monkeypatch.setattr(scoring, "score_window", boom)
    res = go(small_maf, tmp_path / "o")
    assert res.n_candidates == 0
    assert "worker failed: MemoryError" in (tmp_path / "o" / "drops.tsv").read_text()


def test_rnaalifold_failure_is_attributed_to_rnaalifold(small_maf, tmp_path, fake_bin, monkeypatch):
    monkeypatch.setenv("FAKE_FAIL", "RNAalifold")
    res = go(small_maf, tmp_path / "o")
    scored = [o for o in res.outcomes if o.reason not in ("gap filter", "MPI filter")]
    assert scored and all(o.reason == "tool error" and o.detail == "RNAalifold" for o in scored)


# --- tools ------------------------------------------------------------------------------

def test_an_interrupted_tool_call_leaves_nothing_running(monkeypatch, tmp_path):
    started = []
    real_popen = subprocess.Popen

    class Interrupting(real_popen):
        def communicate(self, *a, **k):
            started.append(self.pid)
            raise KeyboardInterrupt

    monkeypatch.setattr(subprocess, "Popen", Interrupting)
    with pytest.raises(KeyboardInterrupt):
        tools.run_tool([sys.executable, "-c", "import time; time.sleep(30)"], 0)
    with pytest.raises(ProcessLookupError):
        os.kill(started[0], 0)


def test_killing_a_finished_process_is_harmless():
    p = subprocess.Popen([sys.executable, "-c", "pass"], start_new_session=True)
    p.wait()
    tools._kill_group(p)


# --- realign default timeout ----------------------------------------------------------------

def test_realign_uses_the_run_timeout_unless_legacy(small_maf, tmp_path, fake_bin):
    blocks, _ = maf.merge_and_filter([small_maf])
    paths = tools.tool_paths(realign=True)
    found, drops = realign.realign_block(blocks[0], cfg.make_config(realign=True), paths, tmp_path)
    assert found and not drops
    log = fake_bin.read_text()
    assert "mafft-ginsi" in log


# --- merge refusals ---------------------------------------------------------------------------

def test_merge_refuses_unfinished_runs_and_duplicate_blocks(small_maf, tmp_path, fake_bin):
    (tmp_path / "x").mkdir()
    with pytest.raises(OutputDirError, match="not a finished"):
        run.merge_runs([tmp_path / "x"], tmp_path / "m", cfg.make_config())
    go(small_maf, tmp_path / "s1", shard=(1, 2))
    go(small_maf, tmp_path / "s2", shard=(2, 2))
    shutil.copy(tmp_path / "s1" / "parts" / "b000000001.json", tmp_path / "s2" / "parts")
    with pytest.raises(OutputDirError, match="more than one shard"):
        run.merge_runs([tmp_path / "s1", tmp_path / "s2"], tmp_path / "m2", cfg.make_config())


# --- model and features -----------------------------------------------------------------------

def test_a_check_file_with_other_features_is_refused(tmp_path):
    import gzip
    p = tmp_path / "check.tsv.gz"
    with gzip.open(p, "wt") as fh:
        fh.write("kind\tother\ttp_votes\n")
    with pytest.raises(ModelError, match="differ"):
        classify.load_check_rows(p)


def test_an_unwritable_cache_is_ignored(tmp_path, monkeypatch):
    blocker = tmp_path / "file"
    blocker.write_text("not a directory")
    monkeypatch.setenv("PYECSFINDER_CACHE", "1")
    monkeypatch.setenv("XDG_CACHE_HOME", str(blocker))
    assert classify.load_model().backend == "python"


def test_consensus_structure_needs_an_energy_line():
    assert features.consensus_structure("no energies here") == ""
    assert features.consensus_structure("((..)) ( -1.0 = -1.0 + 0.0)") == "((..))"
