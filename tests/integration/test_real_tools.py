"""Against the real tools: RNALalifold, SISSIz, RNAalifold, R-scape.

Skipped unless all four are on PATH. The full-run test is marked slow (about a
minute and a half on four cores for the example alignment).
"""

import shutil
import subprocess

import pytest

from conftest import FIXTURES
from pyecsfinder import candidate, config as cfg, fold, maf, run, tools

REAL = all(shutil.which(t) for t in tools.TOOLS)
pytestmark = [pytest.mark.realtools,
              pytest.mark.skipif(not REAL, reason="real tools not on PATH")]


def one_window_alignment(tmp_path):
    """The first RNALalifold window of the example, as SISSIz receives it."""
    blocks, _ = maf.merge_and_filter([FIXTURES / "example.maf"])
    windows = fold.parse_stockholm((FIXTURES / "example_block1.stk").read_text(), 1)
    st, _ = candidate.window_stats(windows[0].rows, __import__("re").compile("homo", 2))
    aln = tmp_path / "w.aln"
    aln.write_text(candidate.clustal(st.names, st.forward))
    return aln


def test_rnalalifold_reproduces_the_example_windows(tmp_path):
    blocks, _ = maf.merge_and_filter([FIXTURES / "example.maf"])
    b = blocks[0]
    windows, res = fold.run_rnalalifold(shutil.which("RNALalifold"), [(r.src, r.seq) for r in b.rows],
                                        1, tmp_path, 300, 0)
    expected = fold.parse_stockholm((FIXTURES / "example_block1.stk").read_text(), 1)
    assert res.status == "ok"
    assert [(w.col_start, w.col_end) for w in windows] == [(w.col_start, w.col_end) for w in expected]


def test_sissiz_is_repeatable_once_seeded(tmp_path):
    """The same seed gives the same SISSIz features; another seed differs.

    Only the columns the pipeline reads (SCI 7, mean 10, sd 11, z 12) repeat: the GC
    column comes from an uninitialised variable and can change between runs with the
    same seed (the SCI defect).
    """
    aln = one_window_alignment(tmp_path)
    sz = shutil.which("SISSIz")
    outs = [tools.run_tool(tools.sissiz_command(sz, aln.name, s), 120, cwd=tmp_path).stdout
            for s in (11, 11, 12)]
    def used(o):
        f = next(l for l in o.splitlines() if l.startswith("TREE")).split(";")[1].split()
        return [f[7], f[10], f[11], f[12]]
    assert used(outs[0]) == used(outs[1]) and used(outs[0]) != used(outs[2])


def test_rscape_is_repeatable_with_its_explicit_seed(tmp_path):
    """R-scape with --seed 42, twice, gives identical files."""
    text = (FIXTURES / "example_block1.stk").read_text().split("//\n")[0] + "//\n"
    for d in ("a", "b"):
        (tmp_path / d).mkdir()
        (tmp_path / d / "one.stk").write_text(text)
        r = tools.run_tool(tools.rscape_command(shutil.which("R-scape"), "one.stk"), 120, cwd=tmp_path / d)
        assert r.status == "ok"
    for f in (tmp_path / "a").iterdir():
        assert f.read_bytes() == (tmp_path / "b" / f.name).read_bytes(), f.name


@pytest.mark.slow
def test_full_run_is_repeatable_across_worker_counts(tmp_path):
    """The example gives identical outputs with 2 and 4 workers."""
    for name, threads in (("two", 2), ("four", 4)):
        run.run(FIXTURES / "example.maf", tmp_path / name, cfg.make_config(threads=threads))
    for f in ("final.csv", "predictions.csv", "ecs.bed", "drops.tsv"):
        assert (tmp_path / "two" / f).read_bytes() == (tmp_path / "four" / f).read_bytes(), f


def test_sissiz_on_path_passes_the_sci_check():
    """The SISSIz used for real runs must be the patched build."""
    c = tools.check_sissiz_sci(shutil.which("SISSIz"))
    assert c.passed, (f"{c.detail}: apply patches/sissiz-3.0-sci-init.patch "
                      "to SISSIz 3.0 and rebuild")


@pytest.mark.skipif(not __import__("os").environ.get("PYECSFINDER_TEST_UNPATCHED_SISSIZ"),
                    reason="set PYECSFINDER_TEST_UNPATCHED_SISSIZ to an unpatched SISSIz 3.0")
def test_unpatched_sissiz_fails_the_sci_check():
    """The bundled, unpatched SISSIz 3.0 is caught."""
    c = tools.check_sissiz_sci(__import__("os").environ["PYECSFINDER_TEST_UNPATCHED_SISSIZ"])
    assert not c.passed and "differs between seeds" in c.detail
