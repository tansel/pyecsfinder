"""MAF merging (Java MergeNFilter) and Stockholm parsing (Java processStockholmFile)."""

import pytest

from conftest import FIXTURES
from pyecsfinder import fold, maf


def write(tmp_path, text, name="x.maf"):
    p = tmp_path / name
    p.write_text(text)
    return p


S = "s {src} 0 4 + 100 ACGT\n"


def test_species_and_contig_names():
    r = maf.parse_row("s homo_sapiens.chr1.part 10 4 + 100 ACGT")
    assert r.species == "homo_sapiens" and r.contig == "chr1.part"
    assert maf.parse_row("s mouse 0 4 + 100 ACGT").contig == "mouse"
    assert maf.parse_row("s .weird 0 4 + 100 ACGT").species == ".weird"
    with pytest.raises(ValueError):
        maf.parse_row("s too few fields")


def test_merge_drops_ancestral_and_duplicate_species(tmp_path):
    text = ("a\n" + S.format(src="homo.chr1") + S.format(src="ancestral_sequences.x")
            + S.format(src="homo.chr2") + S.format(src="pan.chr1") + "\n")
    blocks, removed = maf.merge_and_filter([write(tmp_path, text)])
    assert [r.src for r in blocks[0].rows] == ["homo.chr1", "pan.chr1"]
    assert [r.src for r in removed] == ["homo.chr2"]


def test_single_species_blocks_are_dropped_and_numbering_follows(tmp_path):
    text = ("a\n" + S.format(src="homo.c") + "\n"
            "a\n" + S.format(src="homo.c") + S.format(src="pan.c") + "\n")
    blocks, _ = maf.merge_and_filter([write(tmp_path, text)])
    assert len(blocks) == 1 and blocks[0].number == 1


def test_legacy_any_non_s_line_ends_a_block(tmp_path):
    """--legacy: Java reads a block as consecutive s lines, so an i line splits it."""
    text = ("a\n" + S.format(src="homo.c") + S.format(src="pan.c")
            + "i pan.c N 0 C 0\n" + S.format(src="gor.c") + S.format(src="pon.c") + "\n")
    blocks, _ = maf.merge_and_filter([write(tmp_path, text)], proper_blocks=False)
    assert [[r.species for r in b.rows] for b in blocks] == [["homo", "pan"], ["gor", "pon"]]


UCSC = """##maf version=1 scoring=roast.v3.3
a score=23262.0
s hg38.chr1     10917 479 + 248956422 ACGTACGTAC
s panTro4.chr1   7891 479 + 228333871 ACGTACGTAC
i panTro4.chr1   C 0 C 0
s rheMac3.chr1   2000 479 + 229000000 ACGTACGTAC
i rheMac3.chr1   C 0 I 1
e mm10.chr3      3000 400 - 160000000 I
q rheMac3.chr1                        9999999999

s gorGor3.chr1   5000 479 + 229000000 ACGTACGTAC

a score=5.0
s hg38.chr1     11396 10 + 248956422 ACGTACGTAC
s panTro4.chr1   8370 10 + 228333871 ACGTACGTAC
"""


def test_ucsc_maf_blocks_are_read_whole(tmp_path):
    """I, e and q lines and blank lines never end a block."""
    blocks, _ = maf.merge_and_filter([write(tmp_path, UCSC)])
    assert [[r.species for r in b.rows] for b in blocks] == [
        ["hg38", "panTro4", "rheMac3", "gorGor3"], ["hg38", "panTro4"]]
    plain = "\n".join(l for l in UCSC.splitlines() if not l.startswith(("i ", "e ", "q ")))
    again, _ = maf.merge_and_filter([write(tmp_path, plain, "plain.maf")])
    assert [b.rows for b in again] == [b.rows for b in blocks]


def test_java_reading_loses_ucsc_blocks(tmp_path):
    """Why this matters: Java's reading cuts the UCSC block after its first i line."""
    blocks, _ = maf.merge_and_filter([write(tmp_path, UCSC)], proper_blocks=False)
    assert [len(b.rows) for b in blocks] == [2, 2]


def test_several_files_merge_in_order(tmp_path):
    a = write(tmp_path, "a\n" + S.format(src="h.c") + S.format(src="p.c") + "\n", "a.maf")
    b = write(tmp_path, "a\n" + S.format(src="g.c") + S.format(src="o.c") + "\n", "b.maf")
    blocks, _ = maf.merge_and_filter([a, b])
    assert [b.number for b in blocks] == [1, 2] and blocks[1].rows[0].src == "g.c"


def test_write_maf_round_trips(tmp_path, example_maf):
    blocks, _ = maf.merge_and_filter([example_maf])
    out = tmp_path / "output.maf"
    maf.write_maf(blocks, out)
    again, _ = maf.merge_and_filter([out])
    assert [[r for r in b.rows] for b in again] == [[r for r in b.rows] for b in blocks]


def test_gfid_parsing_takes_the_last_two_integers():
    assert fold._gfid_start_end("#=GF ID alifold_1_0001_aln_391_441") == (391, 441)
    assert fold._gfid_start_end("#=GF ID alifold_12_0003_aln_5_99") == (5, 99)
    assert fold._gfid_start_end("#=GF ID nothing") is None
    assert fold._gfid_start_end("#=GF ID x_7") == (7, 7)


def test_parse_stockholm_reads_every_record():
    windows = fold.parse_stockholm((FIXTURES / "example_block1.stk").read_text(), block=1)
    assert len(windows) == 30
    w = windows[0]
    assert (w.col_start, w.col_end, w.record, w.part) == (391, 441, 1, 1)
    assert len(w.rows) == 5 and all(len(s) == 51 for _, s in w.rows)
    assert w.ss_cons.startswith(".((.((") and w.rf.startswith("CGC_")
    assert w.window_id == "b1.p1.r1.c391-441"
    assert len({x.window_id for x in windows}) == 30


def test_parse_stockholm_ignores_a_record_with_no_rows():
    assert fold.parse_stockholm("#=GF ID a_1_0001_aln_1_9\n//\n", block=1) == []


def test_run_rnalalifold_with_fake_tool(tmp_path, fake_bin):
    rows = [(f"sp{i}.c", "ACGU" * 30) for i in range(5)]
    windows, res = fold.run_rnalalifold("RNALalifold", rows, 3, tmp_path / "w", 150, 0)
    assert res.status == "ok" and len(windows) == 4
    assert all(w.block == 3 for w in windows)
    assert not list((tmp_path / "w").glob("*.stk"))   # cleaned up
    assert "--maxBPspan=150" in fake_bin.read_text()


def test_run_rnalalifold_failure_is_reported(tmp_path):
    windows, res = fold.run_rnalalifold("/nonexistent/RNALalifold", [("a", "ACGT")], 1, tmp_path, 300, 0)
    assert windows == [] and res.status == "error"


def test_s_lines_before_any_a_line_still_form_a_block(tmp_path):
    """A file that starts with s lines (no "a" line yet) is not lost."""
    p = write(tmp_path, S.format(src="homo.c") + S.format(src="pan.c") + "a\n"
              + S.format(src="gor.c") + S.format(src="pon.c"))
    blocks, _ = maf.merge_and_filter([p])
    assert [[r.species for r in b.rows] for b in blocks] == [["homo", "pan"], ["gor", "pon"]]
