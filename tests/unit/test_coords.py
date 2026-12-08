"""Coordinates and the three coordinate fixes."""

import random

import pytest

from conftest import FIXTURES
from pyecsfinder import config as cfg, coords, fold, legacy, maf
from pyecsfinder.maf import Block, MafRow

ALL_OFF = legacy.apply_legacy(cfg.java_defaults(), reference_seed=1)
ALL_ON = cfg.java_defaults()


def row(seq, start=100, strand="+", src="homo_sapiens.chr1", src_size=10_000):
    n = len(seq) - seq.count("-")
    return MafRow(src=src, start=start, size=n, strand=strand, src_size=src_size, seq=seq)


def only(*names):
    return cfg.make_config(active_fixes=tuple(names))


def test_ref_pattern_substring_and_regex():
    """-ref: a substring, case-insensitive, or /regex/ (Java setRefSpecies)."""
    assert coords.ref_pattern("HOMO").search("homo_sapiens.chr1")
    assert not coords.ref_pattern("hg38").search("homo_sapiens.chr1")
    assert coords.ref_pattern("/^mm10\\./").search("mm10.chr2")
    assert not coords.ref_pattern("/^mm10\\./").search("xmm10.chr2")
    assert coords.ref_pattern("a.b").search("a.b") and not coords.ref_pattern("a.b").search("axb")


def test_reference_row_finds_first_match_or_none():
    """Contract: pyecsfinder.coords.reference_row."""
    b = Block(1, [row("ACGT", src="pan.chr1"), row("ACGT", src="homo.chr1"), row("ACGT", src="homo.chr2")])
    assert coords.reference_row(b, "homo").src == "homo.chr1"
    assert coords.reference_row(b, "mouse") is None
    assert coords.reference_row(Block(2, []), "homo") is None


def test_columns_to_interval_plus_strand():
    """Contract: pyecsfinder.coords.columns_to_interval: gaps before the motif not counted."""
    r = row("AC-GTAC--GT", start=100)
    iv = coords.columns_to_interval(r, 4, 6)          # columns G T A
    assert (iv.start, iv.end, iv.strand, iv.chrom) == (102, 105, "+", "chr1")
    assert coords.columns_to_interval(r, 8, 9) is None  # all gaps


def test_columns_to_interval_minus_strand_counts_from_the_right():
    """Contract: pyecsfinder.coords.columns_to_interval: minus strand measured from the right end."""
    # 8 bases, block occupies minus-strand 100..107, i.e. forward [10000-108, 10000-100)
    r = row("ACGTACGT", start=100, strand="-")
    iv = coords.columns_to_interval(r, 1, 2)
    assert (iv.start, iv.end) == (10000 - 100 - 2, 10000 - 100)
    iv = coords.columns_to_interval(r, 7, 8)
    assert (iv.start, iv.end) == (10000 - 108, 10000 - 106)


def test_name_file_coords_are_one_based_closed():
    """Contract: pyecsfinder.coords.name_file_coords."""
    assert coords.name_file_coords(coords.Interval("chr1", 9, 20, "+")) == (10, 20)


def _stk(seq_first, seq_ref=None):
    rows = [("first.chr1", seq_first)]
    if seq_ref is not None:
        rows.append(("homo_sapiens.chr1", seq_ref))
    return rows


def test_all_fixes_off_is_java_arithmetic():
    """The legacy formula equals a literal transcription of oldMafBasedCoordinates."""
    rng = random.Random(3)
    for _ in range(300):
        L = rng.randint(5, 60)
        seq = "".join(rng.choice("ACGT--") for _ in range(L))
        if len(seq) - seq.count("-") == 0:
            continue
        r = row(seq, start=rng.randint(0, 500), strand=rng.choice("+-"))
        b = Block(1, [r])
        c0 = rng.randint(1, L)
        c1 = rng.randint(c0, L)
        motif = seq[c0 - 1:c1]
        got = coords.window_coords(b, c0, c1, [(r.src, motif)], ALL_OFF)
        assert got[0] == coords.java_name_coords(r, c0, motif)


def test_all_fixes_on_equals_columns_to_interval():
    """With every fix on, window_coords is columns_to_interval on the reference row."""
    rng = random.Random(4)
    for _ in range(300):
        L = rng.randint(5, 60)
        seq = "".join(rng.choice("ACGT-") for _ in range(L))
        r = row(seq, start=rng.randint(0, 500), strand=rng.choice("+-"))
        c0 = rng.randint(1, L)
        c1 = rng.randint(c0, L)
        got = coords.window_coords(Block(1, [r]), c0, c1, [(r.src, seq[c0 - 1:c1])], ALL_ON)
        iv = coords.columns_to_interval(r, c0, c1)
        assert got[1] == iv
        if iv is not None:
            assert got[0] == coords.name_file_coords(iv)


def test_gap_first_start_fix():
    """Fix gap_first_start: Java's start is one too low when the motif starts on a gap."""
    r = row("ACG-TACGT", start=100)
    b = Block(1, [r])
    motif = r.seq[3:9]          # starts on the gap
    java = coords.window_coords(b, 4, 9, [(r.src, motif)], ALL_OFF)[0]
    fixed = coords.window_coords(b, 4, 9, [(r.src, motif)], only("gap_first_start"))[0]
    assert fixed == (104, 108)  # bases T A C G T are 1-based 104..108
    assert java == (103, 107)
    motif2 = r.seq[4:9]         # starts on a base: both agree
    assert coords.window_coords(b, 5, 9, [(r.src, motif2)], ALL_OFF)[0] == \
        coords.window_coords(b, 5, 9, [(r.src, motif2)], only("gap_first_start"))[0]


def test_minus_strand_offset_fix():
    """Fix minus_strand_offset: Java mirrors the motif inside a minus-strand block."""
    r = row("ACGTACGTAC", start=100, strand="-")
    b = Block(1, [r])
    motif = r.seq[0:3]
    java = coords.window_coords(b, 1, 3, [(r.src, motif)], ALL_OFF)[0]
    fixed = coords.window_coords(b, 1, 3, [(r.src, motif)], only("minus_strand_offset", "gap_first_start"))
    block_left = 10000 - 110 + 1      # forward 1-based start of the block
    assert java == (block_left, block_left + 2)         # left end: the mirror image
    assert fixed[0] == (10000 - 100 - 2, 10000 - 100)   # right end of the block, correct
    assert fixed[1] == coords.columns_to_interval(r, 1, 3)


def test_reference_row_fix():
    """Fix reference_row: coordinates and length from the -ref row, not the first row."""
    first = row("AAAAAAAAAA", start=500, src="pan_troglodytes.chr9")
    ref = row("CC--CCCCCC", start=100, src="homo_sapiens.chr1")
    b = Block(1, [first, ref])
    stk = [(first.src, first.seq[0:6]), (ref.src, ref.seq[0:6])]
    java = coords.window_coords(b, 1, 6, stk, ALL_OFF)
    fixed = coords.window_coords(b, 1, 6, stk, ALL_ON)
    assert java[2] is first and java[0] == (501, 506)
    assert fixed[2] is ref and fixed[0] == (101, 104)
    assert coords.window_coords(Block(1, [first]), 1, 6, stk[:1], ALL_ON) == "no reference row"


def test_example_block_hits_match_the_review_measurement():
    """The 30 real RNALalifold hits of example block 1: Java names are 1-based except one
    gap-first hit, which the fix corrects (review, 2026-10-17)."""
    blocks, _ = maf.merge_and_filter([FIXTURES / "example.maf"])
    b = blocks[0]
    windows = fold.parse_stockholm((FIXTURES / "example_block1.stk").read_text(), block=1)
    assert len(windows) == 30
    differ = 0
    for w in windows:
        java = coords.window_coords(b, w.col_start, w.col_end, w.rows, ALL_OFF)[0]
        fixed = coords.window_coords(b, w.col_start, w.col_end, w.rows, ALL_ON)
        if java != fixed[0]:
            differ += 1
            assert java[0] == fixed[0][0] - 1      # the off-by-one start
        assert fixed[1].start == fixed[0][0] - 1  # BED start = name start - 1
    assert differ == 1
