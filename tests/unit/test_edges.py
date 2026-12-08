"""Failure paths and edge cases that the main tests do not reach."""

import os
import stat
import sys

import pytest

from conftest import synthetic_maf
from pyecsfinder import cli, classify, config as cfg, coords, legacy, maf, outputs, realign, run
from pyecsfinder.fold import Window
from pyecsfinder.maf import Block, MafRow


def go(maf_path, out, **params):
    params.setdefault("threads", 1)
    return run.run(maf_path, out, cfg.make_config(**params))


def reasons(res):
    return {o.reason for o in res.outcomes if o.status == "dropped"}


# --- tool failures inside score_strand -------------------------------------------

@pytest.mark.parametrize("tool,detail", [("RNAalifold", "RNAalifold"), ("R-scape", "R-scape")])
def test_late_tool_timeouts(small_maf, tmp_path, fake_bin, monkeypatch, tool, detail):
    monkeypatch.setenv("FAKE_SLEEP", f"{tool}:3")
    res = go(small_maf, tmp_path / "o", timeout_s=1, threads=4)
    timed = [o for o in res.outcomes if o.reason == "timeout"]
    assert timed and all(o.detail == detail for o in timed) and not res.repeatable


def test_rscape_nonzero_exit_is_a_tool_error(small_maf, tmp_path, fake_bin, monkeypatch):
    monkeypatch.setenv("FAKE_FAIL", "R-scape")
    assert reasons(go(small_maf, tmp_path / "o")) <= {"tool error", "gap filter", "MPI filter"}


def test_unparseable_rnaalifold_energy_is_a_tool_error(small_maf, tmp_path, fake_bin, monkeypatch):
    monkeypatch.setenv("FAKE_RNAALIFOLD_BAD", "1")
    res = go(small_maf, tmp_path / "o")
    assert res.n_kept == 0 and "tool error" in reasons(res)


def test_rnalalifold_failure_drops_the_block(small_maf, tmp_path, fake_bin, monkeypatch):
    monkeypatch.setenv("FAKE_FAIL", "RNALalifold")
    res = go(small_maf, tmp_path / "o")
    assert res.n_windows == 0
    drops = (tmp_path / "o" / "drops.tsv").read_text()
    assert drops.count("tool error\tRNALalifold") == 2


def test_block_without_the_reference_species(tmp_path, fake_bin):
    """With no -ref row, every window is dropped as "no reference row"."""
    m = synthetic_maf(tmp_path / "x.maf")
    m.write_text(m.read_text().replace("homo_sapiens", "hylobates_lar"))
    res = go(m, tmp_path / "o")
    assert res.n_windows == 0
    assert "no reference row" in (tmp_path / "o" / "drops.tsv").read_text()


def test_gappy_window_dropped_for_both_strands():
    """Contract: pyecsfinder.run.score_window: a failed window drops both strands with one reason."""
    rows = [("homo_s.c", "A" * 10 + "-" * 50)] + [(f"sp{i}_x.c", "-" * 55 + "ACGTA") for i in range(4)]
    w = Window(block=1, record=1, part=1, col_start=1, col_end=60, rows=rows, rf="", ss_cons="")
    task = run.WindowTask(window=w, stats_rows=rows, coords=(1, 60), interval=None, chrom="c",
                          block_strand="+", config=cfg.java_defaults(), paths={})
    out = run.score_window(task)
    assert [o.reason for o in out] == ["gap filter", "gap filter"]


# --- realignment ------------------------------------------------------------------

def test_realign_failures(small_maf, tmp_path, fake_bin, monkeypatch):
    monkeypatch.setenv("FAKE_FAIL", "mafft-ginsi")
    res = go(small_maf, tmp_path / "a", realign=True)
    assert res.n_windows == 0 and "mafft-ginsi" in (tmp_path / "a" / "drops.tsv").read_text()
    monkeypatch.delenv("FAKE_FAIL")
    monkeypatch.setenv("FAKE_MAFFT_RENAME", "1")
    res = go(small_maf, tmp_path / "b", realign=True)
    assert res.n_windows == 0 and "after MAFFT" in (tmp_path / "b" / "drops.tsv").read_text()
    monkeypatch.delenv("FAKE_MAFFT_RENAME")
    monkeypatch.setenv("FAKE_FAIL", "RNALalifold")
    go(small_maf, tmp_path / "c", realign=True)
    assert "RNALalifold" in (tmp_path / "c" / "drops.tsv").read_text()


def test_realign_timeout_and_missing_reference(small_maf, tmp_path, fake_bin, monkeypatch):
    monkeypatch.setenv("FAKE_SLEEP", "mafft-ginsi:3")
    go(small_maf, tmp_path / "a", realign=True, timeout_s=1, threads=4)
    assert "timeout\tmafft-ginsi" in (tmp_path / "a" / "drops.tsv").read_text()
    m = synthetic_maf(tmp_path / "x.maf")
    m.write_text(m.read_text().replace("homo_sapiens", "hylobates_lar"))
    monkeypatch.delenv("FAKE_SLEEP")
    go(m, tmp_path / "b", realign=True)
    assert "needed to realign" in (tmp_path / "b" / "drops.tsv").read_text()


def test_split_block_parts_and_spans():
    """Java splitAndWriteBlocks: parts step by max_block - overlap; minus strand from the end."""
    plus = MafRow("homo.c", 100, 10, "+", 1000, "AC-GTACGTAC-")
    minus = MafRow("homo.c", 100, 10, "-", 1000, "AC-GTACGTAC-")
    b = Block(1, [plus])
    parts = realign.split_block(b, plus, 6, 2)
    assert [(p, c.start, c.stop) for p, c, _, _ in parts] == [(1, 0, 6), (2, 4, 10), (3, 8, 12)]
    assert parts[0][2:] == (101, 105)
    _, _, s, e = realign.split_block(Block(1, [minus]), minus, 6, 2)[0]
    assert (s, e) == (1000 - 100 - 5 + 1, 1000 - 100)


def _part(strand, ref_aligned="AC-GTACGT"):
    return realign.Part(block=1, part=1, start=101, end=108, strand=strand, ref_aligned=ref_aligned)


def test_realign_window_coords_branches():
    ref = MafRow("homo.c1", 100, 8, "+", 1000, "ACGTACGT")
    other = MafRow("pan.c1", 0, 8, "+", 1000, "ACGTACGT")
    b = Block(1, [other, ref])
    w = Window(1, 1, 1, 4, 7, [("pan.c1", "GTAC"), ("homo.c1", "GTAC")], "", "")
    on = cfg.java_defaults()
    off = legacy.apply_legacy(on, 1)
    (s1, e1), iv, row = realign.window_coords(b, w, _part("+"), on)
    assert (s1, e1) == (103, 106) and row is ref and iv.start == 102
    assert realign.window_coords(b, w, _part("+"), off)[2] is other
    (s1, e1), _, _ = realign.window_coords(b, w, _part("-"), on)
    assert (s1, e1) == (108 - 2 - 3, 108 - 2)
    w_missing = Window(1, 1, 1, 4, 7, [("pan.c1", "GTAC")], "", "")
    assert realign.window_coords(b, w_missing, _part("+"), on) == "no reference row"
    w_far = Window(1, 1, 1, 99, 120, [("homo.c1", "GTAC")], "", "")
    assert realign.window_coords(b, w_far, _part("+"), on) == "no reference row"
    w_empty = Window(1, 1, 1, 3, 3, [("homo.c1", "-")], "", "")
    got = realign.window_coords(b, w_empty, _part("+"), on)
    assert got[1] is None and got[0][0] <= got[0][1]


def test_parse_fasta():
    assert realign.parse_fasta(">a\nAC\nGT\n>b\n\nTT\n") == [("a", "ACGT"), ("b", "TT")]
    assert realign.parse_fasta("") == []


# --- outputs -----------------------------------------------------------------------

def test_java_number_spellings():
    assert outputs._java_number(float("nan")) == "NaN"
    assert outputs._java_number(float("inf")) == "Infinity"
    assert outputs._java_number(float("-inf")) == "-Infinity"
    assert outputs._java_number(0.25) == "0.25" and outputs._java_number(3) == "3"


def test_name_collisions_get_java_suffixes(tmp_path, fake_bin):
    """Two TPs with one name_file get .aln and .aln_1, as Java names them.

    A repeated block gives identical names only with one constant seed (legacy mode);
    with derived seeds the block number changes the z-score and so the name.
    """
    m = synthetic_maf(tmp_path / "x.maf")
    block1 = m.read_text().split("\n\n")[1]
    m.write_text(m.read_text() + "\n" + block1 + "\n")
    conf = legacy.apply_legacy(cfg.make_config(threads=1, threshold=0.0), reference_seed=5)
    run.run(m, tmp_path / "o", conf)
    names = sorted(p.name for p in (tmp_path / "o" / "aln").glob("*.aln*"))
    assert any(n.endswith(".aln_1") for n in names)
    base = [n for n in names if n.endswith(".aln")]
    assert all(n + "_1" in names for n in base if n.startswith("chr7_10"))


def test_duplicate_species_rows_go_to_removed_lines(tmp_path, fake_bin):
    m = synthetic_maf(tmp_path / "x.maf")
    lines = m.read_text().splitlines()
    i = next(k for k, l in enumerate(lines) if l.startswith("s homo_sapiens"))
    lines.insert(i + 1, lines[i].replace("homo_sapiens.chr7", "homo_sapiens.chr8"))
    m.write_text("\n".join(lines) + "\n")
    go(m, tmp_path / "o")
    assert "homo_sapiens.chr8" in (tmp_path / "o" / "removedLines.txt").read_text()


# --- smaller branches -----------------------------------------------------------------

def test_maf_last_block_without_a_trailing_blank_line(tmp_path):
    p = tmp_path / "x.maf"
    p.write_text("a\ns h.c 0 4 + 9 ACGT\ns p.c 0 4 + 9 ACGT")
    blocks, _ = maf.merge_and_filter([p])
    assert len(blocks) == 1


def test_java_name_coords_out_of_range():
    r = MafRow("h.c", 0, 4, "+", 100, "ACGT")
    assert coords.java_name_coords(r, 9, "ACGT") is None
    cfg_off = legacy.apply_legacy(cfg.java_defaults(), 1)
    assert coords.window_coords(Block(1, [r]), 9, 9, [("h.c", "A")], cfg_off) == "no reference row"


def test_window_stats_with_no_rows():
    from pyecsfinder import candidate
    assert candidate.window_stats([], coords.ref_pattern("homo")) == (None, "too few sequences")


def test_forcing_the_python_backend_fails_loudly_on_a_mismatch(monkeypatch):
    monkeypatch.setattr(classify, "choose_backend", lambda forest, check: "rscript")
    with pytest.raises(ValueError, match="disagree with R"):
        classify.load_model(backend="python")


def test_rscript_backend_failure_is_reported(tmp_path, monkeypatch):
    fake = tmp_path / "Rscript"
    fake.write_text("#!/bin/sh\necho 'Error: no caret' >&2\nexit 1\n")
    fake.chmod(fake.stat().st_mode | stat.S_IEXEC)
    monkeypatch.setenv("PATH", f"{tmp_path}{os.pathsep}{os.environ['PATH']}")
    m = classify.load_model(backend="rscript")
    from pyecsfinder.features import FEATURES
    with pytest.raises(RuntimeError, match="no caret"):
        classify.predict(m, [dict.fromkeys(FEATURES, 0.0)], 0.5)


def test_cli_reports_an_existing_output_directory(small_maf, tmp_path, fake_bin, capsys):
    (tmp_path / "o").mkdir()
    (tmp_path / "o" / "old.csv").write_text("x")
    assert cli.main(["-i", str(small_maf), "-o", str(tmp_path / "o"), "-c", "1"]) == 2
    assert "never appends" in capsys.readouterr().err
