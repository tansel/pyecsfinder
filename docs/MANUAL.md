# PyECSFinder manual

PyECSFinder finds evolutionarily conserved RNA secondary structures in multiple
genome alignments. It is a Python reimplementation of ECSFinder (Gaonac'h-Lovejoy
et al., *Nucleic Acids Research* 2025, gkaf780) and uses the same trained random
forest. This manual covers installing it, running it, reading its outputs and
running it at genome scale.

Version 0.1.0.

Contents

1. [What it does](#1-what-it-does)
2. [Installing](#2-installing)
3. [Quick start with the sample alignment](#3-quick-start-with-the-sample-alignment)
4. [Input](#4-input)
5. [Command reference](#5-command-reference)
6. [Outputs](#6-outputs)
7. [Run modes: default, --paper and --legacy](#7-run-modes-default---paper-and---legacy)
8. [Genome-scale runs](#8-genome-scale-runs)
9. [A vote across seeds](#9-a-vote-across-seeds)
10. [The GPU SISSIz](#10-the-gpu-sissiz)
11. [The Python API](#11-the-python-api)
12. [Reproducibility](#12-reproducibility)
13. [How results compare with Java ECSFinder](#13-how-results-compare-with-java-ecsfinder)
14. [Troubleshooting](#14-troubleshooting)

Where the excerpts come from: every output excerpt below comes from a real
run. Excerpts from the sample alignment come from `examples/run_examples.sh`,
run on a Linux machine (Intel i7-7800X) on 9 December 2026 with ViennaRNA
2.7.2, the patched CPU SISSIz 3.0, R-scape 2.6.4 and MAFFT, two workers. Those
marked *benchmark run* come from a run over 54 of the ECSFinder benchmark's alignments on
the same machine on 23 October 2026 (seed 1234, 12 workers, patched SISSIz). Paths printed as `OUT/...` stand for the example
output directory.

## 1. What it does

For each alignment block, PyECSFinder:

1. reads the block from a MAF file, keeping one row per species;
2. finds candidate structured windows with RNALalifold (local folding of the
   alignment, base pairs up to `-maxbp` apart);
3. drops windows that are too short (under 50 nt), too gappy (`-g`), too
   divergent (mean pairwise identity under `-mpi`), or that lack the reference
   species (`-ref`);
4. scores each remaining window on both strands: SISSIz gives the z-score and
   SCI against shuffled alignments, RNAalifold the consensus structure and
   energies, R-scape the covarying base pairs;
5. keeps candidates whose SISSIz z-score is at or below `-sszr`;
6. classifies each kept candidate with the published random forest: TP when the
   probability is at least `-threshold` (default 0.679, the paper's 5% false
   positive rate), else FP.

Each candidate has nine features: `min_energy`, `pseudo_energy`,
`log_min_evalue`, `covarying_bp`, `MPI`, `average_MFE_sample`, `sd_sample`,
`zscore` and `sci`.

## 2. Installing

### The Python package

```bash
git clone <repository URL> pyecsfinder && cd pyecsfinder
python3 -m venv .venv && source .venv/bin/activate
pip install -e .
pyecsfinder --version          # pyecsfinder 0.1.0
```

Python 3.10 or newer. The package has no Python dependencies. It installs three
commands: `pyecsfinder`, `pyecsfinder-merge` and `pyecsfinder-vote`.

### External tools

| Tool | Needed for | Notes |
| --- | --- | --- |
| RNALalifold, RNAalifold | every run | ViennaRNA. The benchmarks used 2.7.2 (`conda install -c bioconda viennarna`). |
| SISSIz 3.0, patched | every run | See below. |
| R-scape | every run | The benchmarks used 2.6.4 built from source. The bioconda 2.0.4.a package lacks R-scape's power tables and fails on many windows. |
| mafft-ginsi | `-mafft` and `--paper` | MAFFT. |
| Rscript with caret and randomForest | only if the Python forest check fails | See [R fallback](#the-classifier-fell-back-to-rscript). |

PyECSFinder looks for each tool on `PATH`. To use a different build, set
`PYECSFINDER_<TOOL>` to its path, with the name upper-cased and `-` written as
`_`:

```bash
export PYECSFINDER_SISSIZ=/opt/sissiz-patched/bin/SISSIz
export PYECSFINDER_R_SCAPE=/opt/rscape/bin/R-scape
export PYECSFINDER_MAFFT_GINSI=/opt/mafft/bin/mafft-ginsi
```

### SISSIz must be patched

SISSIz 3.0, as bundled with ECSFinder (`3_0_SISSIz/` in the ECSFinder
repository), adds the single-sequence energies of the SCI to a variable that is
never set to zero. The SCI then depends on the compiler and the stack: on the
benchmark, a macOS build gave 139 of 326 candidates an SCI outside the range
the model was trained on, and a Linux build gave none. The fix is two lines,
in `patches/sissiz-3.0-sci-init.patch`:

```diff
-    float e_mean;
+    float e_mean = 0.0;
 ...
     float gaps_temp=0;
+    gc_content = 0.0;
```

Apply it to a copy of the SISSIz source and build:

```bash
cp -r ECSFinder/3_0_SISSIz sissiz-patched && cd sissiz-patched
patch -p1 < ../pyecsfinder/patches/sissiz-3.0-sci-init.patch
./configure && make
export PYECSFINDER_SISSIZ=$PWD/src/SISSIz
```

At start-up PyECSFinder runs SISSIz on a fixed window with twelve seeds and
refuses a build whose SCI changes with the seed or is not positive. See
[troubleshooting](#error-unpatched-sissiz).

## 3. Quick start with the sample alignment

`examples/data/mir21.hg38.multiz30way.maf` holds five consecutive blocks of the
UCSC hg38 30-way alignment around the human microRNA gene MIR21
(chr17:59841194-59841698). Provenance is in `examples/README.md`.

```bash
pyecsfinder -i examples/data/mir21.hg38.multiz30way.maf -o results/mir21 -ref hg38 -c 2
```

`-ref hg38` is needed because UCSC names rows `hg38.chr17`; the default
reference, `homo`, matches Ensembl EPO names such as `homo_sapiens.17`.

It takes about three minutes on two cores (170 s on an i7-7800X,
nearly all of it in SISSIz) and prints (the example script's output folder
shown as `OUT/quick`):

```
5 blocks, 12 windows, 24 candidates: 1 scored, 23 dropped, 0 TP
outputs in OUT/quick
```

A window gives two candidates, one per strand. RNALalifold found 27 windows;
15 were under 50 nt and appear in `drops.tsv` as `too short`, which leaves 12.
Of their 24 candidates, 23 failed the default z-score cut of -3 (`z-score
cut`, with z between -2.2 and -0.18), and the one scored was called FP:

```
name_file,Predicted_Probabilities,Predicted_Class,chrom,start,end,strand
chr17_59841250_59841362_30_99.2_0.0_0.01_46.7_0.0_323_+.aln,0.546,FP,chr17,59841249,59841362,+
```

The MIR21 precursor is almost identical across these 30 mammals, most of them
primates (mean pairwise identity 99.2%), so there is no covariation for R-scape
to find (`covarying_bp` is 0) and little for SISSIz's shuffles to beat. Under
the paper's training conditions the same region gives a call:

```bash
pyecsfinder -i examples/data/mir21.hg38.multiz30way.maf -o results/mir21-paper -ref hg38 -c 2 --paper
```

```
5 blocks, 17 windows, 34 candidates: 33 scored, 1 dropped, 1 TP
outputs in OUT/paper
```

```
#chrom	start	end	name	score	strand	(0-based half-open)
chr17	59841260	59841345	chr17_59841261_59841345_30_98.9_0.0_0.02_46.8_0.0_430_+.aln	692	+
```

That window, chr17:59841261-59841345 (1-based), covers the annotated
hsa-mir-21 hairpin (chr17:59841266-59841337) on the forward strand, with
probability 0.692. This run took 247 s. With `-sszr 0` far more candidates
reach the classifier, and with MAFFT realignment the windows differ slightly;
[section 7](#7-run-modes-default---paper-and---legacy) says when to use which.

To run every example in this manual on the sample:

```bash
bash examples/run_examples.sh             # all of them, outputs in examples/out
bash examples/run_examples.sh quick vote  # just these
```

## 4. Input

- **Formats.** MAF files (`.maf`) or gzip-compressed MAF (`.maf.gz`). Ensembl
  EPO and UCSC multiz MAFs both work. A block runs from one `a` line to the
  next; `i`, `e` and `q` lines are read past.
- **Several inputs.** `-i` may be repeated, and may name a directory, in which
  case every `.maf` and `.maf.gz` in it is read in name order. Blocks are
  numbered across all files in that order.
- **Rows.** Each `s` line's source is `species.contig`. Only the first row of
  each species in a block is kept; later rows of the same species go to
  `removedLines.txt`. Rows named `ancestral_sequences` are dropped.
- **Blocks.** A block needs at least 5 species to be scanned; smaller blocks
  appear in `drops.tsv` as `too few sequences`.
- **The reference species** (`-ref`) gives the coordinates of every output.
  Give a substring of the row name (`homo`, `hg38`) or a regular expression in
  slashes (`/^hg38/`). Matching ignores case. A window without a reference row is dropped as
  `no reference row`.

## 5. Command reference

### pyecsfinder

```
pyecsfinder [options] -o output/directory -i input.maf_or_dir
```

The single-dash options are Java ECSFinder's, with the same defaults.

| Option | Default | Meaning |
| --- | --- | --- |
| `-i PATH` | required | Input `.maf` or `.maf.gz` file, or a directory of them. Repeatable. |
| `-o DIR` | required | Output directory. Must be new or empty, unless `--resume`. |
| `-c N` | 4 | Worker processes. |
| `-g N` | 50 | Maximum gap percentage of a window. |
| `-sszr Z` | -3.0 | Keep candidates with a SISSIz z-score at or below Z. |
| `-mpi N` | 50 | Minimum mean pairwise identity, in percent. |
| `-mafft` | off | Realign each block with mafft-ginsi before scanning. |
| `-maxblock N` | 5000 | With `-mafft`: largest number of columns realigned at once. |
| `-overlap N` | 300 | With `-mafft`: overlap between realigned parts; smaller than `-maxblock`. |
| `-ref NAME` | `homo` | Reference species: a substring of the row name, or `/regex/`. |
| `-maxbp N` | 300 | RNALalifold's `--maxBPspan`. |
| `-threshold P` | 0.679 | Probability at or above which a candidate is TP, 0 to 1. |
| `-v` | off | Verbose output; progress every 5 s instead of 30 s. |
| `--paper` | off | The paper's training conditions: `-sszr 0`, MAFFT realignment, overlapping TP windows merged. |
| `--legacy` | off | Behave as Java ECSFinder 4fe5ac7, known defects included. For parity checks. |
| `--seed N` | 1234 | Run seed (1 to 2147483647), or `random`. Every SISSIz seed derives from it. |
| `--timeout S` | 300 | Seconds allowed for each tool call; 0 for no limit. |
| `--allow-unpatched-sissiz` | off | Run with a SISSIz that fails the start-up SCI check. Recorded in `run.json`. |
| `--resume` | off | Finish an interrupted run in the same output directory. Settings must match. |
| `--regions BED` | none | Only blocks whose reference row overlaps a region in this BED file. |
| `--chrom NAME` | all | Only blocks whose reference row is on this contig. Repeatable. |
| `--shard k/N` | none | Only block numbers k, k+N, k+2N, and so on. For array jobs. |
| `--prefilter` | off | Skip a window that overlaps an earlier window of its block by 90% or more. Changes results; see below. |
| `--version` | | Print the version. |

Invalid values are refused before anything runs, with every problem listed at
once, for example `error: threshold must be between 0 and 1, got 1.5`. The exit
status is 0 on success, 2 on an error, 130 when interrupted.

`--prefilter` saves SISSIz time on blocks with many near-identical windows. On
the benchmark it scored 325 candidates instead of 411 and found the same 33 of
54 embedded structures, but made 82 correct calls instead of 105. Its results
are not comparable with the paper's operating point, so it is off by default
and never applies with `--legacy`.

### pyecsfinder-merge

```
pyecsfinder-merge RUN_1 ... RUN_N -o merged/
```

Combines the output directories of `--shard 1/N` to `--shard N/N` runs into
one. The runs must share inputs, settings, tools and model, and every shard
must be there exactly once. The merged outputs equal those of a single run.

### pyecsfinder-vote

```
pyecsfinder-vote RUN_1 ... RUN_k -o vote/ [--vote-min M]
```

Combines finished runs that differ only in `--seed`. See
[section 9](#9-a-vote-across-seeds).

## 6. Outputs

| File | Content |
| --- | --- |
| `final.csv` | The nine features of each scored candidate, with coordinates |
| `predictions.csv` | Probability and TP/FP call of each scored candidate |
| `ecs.bed` | TP candidates, BED6 |
| `ecs.bed9` | The same, BED9 coloured by probability, for genome browsers |
| `ecs.gff3` | The same, GFF3, with the consensus structure |
| `tp_summary.tsv` | One row per TP: coordinates, probability, consensus structure |
| `drops.tsv` | Every block, window or candidate not scored, with its reason |
| `aln/` | Clustal alignment (`.aln`) and Stockholm file (`.stk`) of each TP |
| `output.maf` | The blocks as read, one row per species |
| `removedLines.txt` | Rows removed as repeats of a species (only when there are any) |
| `run.json` | The run record: tools, versions, seeds, model, parameters, counts, time per tool |
| `progress.json` | Progress while running |
| `parts/` | One file per finished block, and the manifest `--resume` checks |

**Coordinates.** `chrom`, `start`, `end` and `strand` in every table, and the
BED files, are 0-based half-open on the reference species' forward strand.
`ecs.gff3` is 1-based closed, as GFF requires. `name_file` keeps Java's form:
1-based closed.

**Order.** Rows follow block order, then window, then strand. They never depend
on the number of workers or the order in which work finished.

### name_file

Each candidate's name joins, with underscores: reference contig, start and end
(1-based closed), number of sequences, mean pairwise identity, its standard
deviation, Shannon entropy, GC percentage, gap percentage, minus 100 times the
SISSIz z-score, and the strand. So
`1_262_461_10_54.7_0.2_1.02_41.4_14.4_1077_+.aln` is contig 1, bases 262 to 461,
10 sequences, MPI 54.7, z-score -10.77, forward strand.

### predictions.csv

*Benchmark run*, alignment `RF00002_file_8.maf` (all six scored candidates):

```
name_file,Predicted_Probabilities,Predicted_Class,chrom,start,end,strand
1_282_450_10_51.4_0.2_1.1_41.3_15.2_1437_+.aln,0.634,FP,1,281,450,+
1_282_450_10_51.4_0.2_1.1_41.3_15.2_1122_-.aln,0.684,TP,1,281,450,-
1_277_474_10_54.0_0.2_1.03_40.9_14.9_1151_+.aln,0.724,TP,1,276,474,+
1_277_474_10_54.0_0.2_1.03_40.9_14.9_974_-.aln,0.766,TP,1,276,474,-
1_262_461_10_54.7_0.2_1.02_41.4_14.4_1077_+.aln,0.718,TP,1,261,461,+
1_262_461_10_54.7_0.2_1.02_41.4_14.4_835_-.aln,0.702,TP,1,261,461,-
```

Probabilities are the share of the forest's 500 trees voting TP.

### final.csv

Columns: `name_file`, the nine features, `chrom`, `start`, `end`, `strand`,
`candidate_id`. The features of the fifth candidate above (*benchmark run*):

| Feature | Value |
| --- | --- |
| min_energy | -0.1807035175879397 |
| pseudo_energy | -0.25351758793969853 |
| log_min_evalue | -15.269876122786979 |
| covarying_bp | 11.0 |
| MPI | 54.7 |
| average_MFE_sample | -0.10301507537688442 |
| sd_sample | 6.15 |
| zscore | -10.77 |
| sci | 1.5536 |

`candidate_id` names the candidate within the run, for example
`b1.p1.r2.c3-70:sense`: block 1, realignment part 1 (always 1 without
`-mafft`), RNALalifold hit 2, alignment columns 3 to 70, on the block's own
strand. `antisense` is the reverse strand.

### ecs.bed, ecs.bed9, ecs.gff3, tp_summary.tsv

`ecs.bed` (*benchmark run*, the TP calls above, sorted by position):

```
#chrom	start	end	name	score	strand	(0-based half-open)
1	261	461	1_262_461_10_54.7_0.2_1.02_41.4_14.4_1077_+.aln	718	+
1	261	461	1_262_461_10_54.7_0.2_1.02_41.4_14.4_835_-.aln	702	-
1	276	474	1_277_474_10_54.0_0.2_1.03_40.9_14.9_1151_+.aln	724	+
1	276	474	1_277_474_10_54.0_0.2_1.03_40.9_14.9_974_-.aln	766	-
```

The score is the probability times 1000. `ecs.bed9` adds thickStart, thickEnd
and a colour from light red (low probability) to dark red under a `track` line,
so it loads straight into the UCSC browser or IGV. From the sample's `--paper`
run (section 3):

```
track name="ECSFinder" description="Conserved RNA structures (probability)" itemRgb="On"
chr17	59841260	59841345	chr17_59841261_59841345_30_98.9_0.0_0.02_46.8_0.0_430_+.aln	692	+	59841260	59841345	189,75,75
```

`ecs.gff3` has one `ncRNA` feature per TP, 1-based closed, with `ID`, `Name`,
`probability` and the RNAalifold consensus `structure` as attributes:

```
##gff-version 3
chr17	PyECSFinder	ncRNA	59841261	59841345	0.692	+	.	ID=b1.p1.r28.c72-156_sense;Name=chr17_59841261_59841345_30_98.9_0.0_0.02_46.8_0.0_430_+.aln;probability=0.692;structure=.(((.((((((((((((((((.(((((.(((((.((((.((...))))))))))).)))))))))))))))))))))....))).
```

`tp_summary.tsv` gives the same calls as a table:

```
name_file	chrom	start	end	strand	probability	structure	candidate_id
chr17_59841261_59841345_30_98.9_0.0_0.02_46.8_0.0_430_+.aln	chr17	59841260	59841345	+	0.692	.(((.((((((((((((((((.(((((.(((((.((((.((...))))))))))).)))))))))))))))))))))....))).	b1.p1.r28.c72-156:sense
```

`aln/` holds each TP's Clustal alignment (`.aln`) and the Stockholm file
(`.stk`) RNAalifold wrote, with the consensus structure in `SS_cons`:

```
# STOCKHOLM 1.0
#=GF ID chr17_59841261_59841345_30_98.9_0.0_0.02_46.8_0.0_430_+_0001
#=GF SS RNAalifold prediction
hg38          CACCTTGTCGGGTAGCTTATCAGACTGATGTTGACTGTTGAATCTCATGGCAACACCAGTCGATGGGCTGTCTGACATTTTGGTA
panTro5       CACCTTGTCGGGTAGCTTATCAGACTGATGTTGACTGTTGAATCTCATGGCAACACCAGTCGATGGGCTGTCTGACATTTTGGTA
panPan2       CACCTTGTCGGGTAGCTTATCAGACTGATGTTGACTGTTGAATCTCATGGCAACACCAGTCGATGGGCTGTCTGACATTTTGGTA
gorGor5       CACCTTGTCGGGTAGCTTATCAGACTGATGTTGACTGTTGAATCTCATGGCAACACCAGTCGATGGGCTGTCTGACATTTTGGTA
...
dasNov3       CATCTTGTCGGGTAGCTTATCAGACTGATGTTGACTGTTGAATCTCATGGCAACAGCAGTCGATGGGCTGTCTGACATTTTGGTA
#=GC RF       CACCUUGUCGGGUAGCUUAUCAGACUGAUGUUGACUGUUGAAUCUCAUGGCAACACCAGUCGAUGGGCUGUCUGACAUUUUGGUA
#=GC SS_cons  .(((.((((((((((((((((.(((((.(((((.((((.((...))))))))))).)))))))))))))))))))))....))).
//
```

With `--paper`, overlapping TP windows on the same contig and strand are merged
into the one with the highest probability before these four files are written;
`final.csv` and `predictions.csv` keep every candidate.

### drops.tsv

Columns `level`, `id`, `strand`, `reason`, `detail`. The level is `block`,
`window` or `candidate`. The reasons:

| Reason | Meaning |
| --- | --- |
| too few sequences | A block with fewer than 5 species, or a window with no usable row |
| too short | A window under 50 nt on the reference |
| gap filter | Window gaps over `-g`, or 3 or fewer rows left after removing gappy rows |
| MPI filter | Mean pairwise identity under `-mpi` |
| no reference row | No row matches `-ref` |
| pre-filter | Skipped by `--prefilter` |
| z-score cut | SISSIz z-score above `-sszr`; the detail gives it |
| timeout | A tool ran past `--timeout`; the detail names it |
| tool error | A tool failed or printed nothing usable; the detail names it |

From the sample's default run (section 3):

```
level	id	strand	reason	detail
window	b1.p1.r1.c258-310		too short	38 nt
window	b1.p1.r2.c256-267		too short	12 nt
...
candidate	b1.p1.r4.c248-325:sense	+	z-score cut	z=-2.01
candidate	b1.p1.r4.c248-325:antisense	-	z-score cut	z=-1.77
```

### run.json

The run record (*benchmark run*, abridged):

```json
{
  "pyecsfinder": "0.1.0",
  "counts": {"blocks_scored": 54, "blocks_skipped": 0, "windows": 1980,
             "candidates": 3960, "kept": 411, "dropped": 3549, "tp": 189,
             "timeouts": 0, "block_timeouts": 0},
  "model_backend": "python",
  "model_sha256": "e0c6b945219232e54828113c8ed2219a2f35b96ce78b071bb22d7d92772dc071",
  "parameters": {"seed": 1234, "threads": 12, "sszr": -3.0, "threshold": 0.679,
                 "ref": "homo", "legacy": false, "prefilter": false,
                 "active_fixes": ["both_strands", "gap_first_start", "minus_strand_offset",
                                  "reference_row", "fresh_outputs",
                                  "reverse_strand_columns", "maf_blocks"]},
  "repeatable": true,
  "rscape_seed": 42,
  "run_seed": 1234,
  "sissiz_sci_check": "passed",
  "tool_seconds": {"R-scape": 193.129, "RNAalifold": 17.23, "SISSIz": 66757.741},
  "tool_versions": {"R-scape": "R-scape 2.6.4", "RNALalifold": "RNALalifold 2.7.2",
                    "RNAalifold": "RNAalifold 2.7.2", "SISSIz": "SISSIz 3.0"},
  "versions_validated": false,
  "warnings": ["SISSIz: SISSIz 3.0 has not passed the hybrid-block validation", "..."]
}
```

`tool_seconds` sums every call over every worker. Here SISSIz took 99.7% of the
tool time. `repeatable` is false when any tool timed out, because a timeout
depends on the machine's load. The `versions_validated` warnings say only that
no tool version has yet been through the paired hybrid-block validation; they
do not mean anything went wrong.

## 7. Run modes: default, --paper and --legacy

**Default.** Java ECSFinder's flags and defaults, with seven Java defects fixed.
`pyecsfinder.legacy.fixes()` lists them:

| Fix | What changes |
| --- | --- |
| `both_strands` | The reverse strand is scored even when the forward strand fails |
| `gap_first_start` | The start is no longer one base off when a window starts on a gap |
| `minus_strand_offset` | Coordinates of minus-strand reference rows are measured from the right end |
| `reference_row` | Coordinates come from the `-ref` row, not the block's first row |
| `fresh_outputs` | Never appends to an earlier run's outputs |
| `reverse_strand_columns` | The reverse strand loses its own all-gap columns, not the forward strand's |
| `maf_blocks` | A MAF block runs from one `a` line to the next, so UCSC files are read correctly |

On the benchmark the fixes left every forward-strand call unchanged and added
only reverse-strand calls (166 TP calls against 145 without them).

**`--paper`.** The conditions the published model was trained under:
`-sszr 0`, MAFFT realignment, and overlapping TP windows merged. Use it to
match the paper's operating point. It needs `mafft-ginsi`.

**`--legacy`.** Java ECSFinder 4fe5ac7 exactly, defects included: every fix
off, and SISSIz given the run seed itself for every window, as the Java
reference runs were. Use it to compare with Java. Because Java reads a block
as a run of consecutive `s` lines, a UCSC file, where `i` lines sit between the
`s` lines, splits into blocks of one or two rows and nothing is scored. On
the sample alignment (`run_examples.sh legacy`, 0.4 s):

```
5 blocks, 0 windows, 0 candidates: 0 scored, 0 dropped, 0 TP
```

and every block is in `drops.tsv` as `too few sequences`, `2 sequences, need 5`.
The same file without `--legacy` is read correctly (section 3).

## 8. Genome-scale runs

Memory stays flat however large the input: blocks are streamed, and each
finished block is written at once to `parts/`.

**Interrupt and resume.** Ctrl-C, or a killed job, loses only the blocks in
progress. Run the same command again with `--resume`:

```bash
pyecsfinder -i genome/ -o run1/ -c 12             # interrupted
pyecsfinder -i genome/ -o run1/ -c 12 --resume    # finishes it
```

`--resume` refuses if the inputs, settings, tool versions or model differ from
the first attempt, naming what changed. On the benchmark, a run stopped after
696 s with 42 of 54 blocks done and then resumed gave a `final.csv`,
`predictions.csv`, `drops.tsv`, `ecs.bed`, `ecs.gff3` and `tp_summary.tsv`
byte-identical to an uninterrupted run.

On the sample (`run_examples.sh resume`), a run stopped by SIGINT after 20 s
prints

```
interrupted: finished blocks are kept in OUT/resume/parts; run the same command with --resume to finish
```

and exits with status 130 (the example's `timeout` wrapper reports its own
124). Its `parts/` then held `manifest.json` and `b000000002.json`: blocks
finish in any order, and only finished ones are kept. The `--resume` run
finished the rest, and its `final.csv` was identical to the uninterrupted run's.

**Array jobs.** Give each job one shard and its own output directory, then
merge:

```bash
# job k of 50, for k = 1..50
pyecsfinder -i genome/ -o shards/s$k -c 8 --shard $k/50
# afterwards
pyecsfinder-merge shards/s* -o merged/
```

On the sample (`run_examples.sh shards`, one worker each, 240 s in all), shard
1/2 takes blocks 1, 3 and 5 and shard 2/2 blocks 2 and 4:

```
5 blocks, 11 windows, 22 candidates: 1 scored, 21 dropped, 0 TP
outputs in OUT/shard1
5 blocks, 1 windows, 2 candidates: 0 scored, 2 dropped, 0 TP
outputs in OUT/shard2
5 blocks, 12 windows, 24 candidates: 1 scored, 23 dropped, 0 TP
outputs in OUT/merged
final.csv identical to the whole run
predictions.csv identical to the whole run
ecs.bed identical to the whole run
tp_summary.tsv identical to the whole run
```

Each shard still reads every block (the "5 blocks"), so block numbers match the
whole run; it scans only its own.

**Part of a genome.** `--chrom chr17` keeps blocks whose reference row is on
chr17. `--regions file.bed` keeps blocks whose reference row overlaps any
region in the file (BED, 0-based half-open; header and `#` lines are skipped).
The two can be combined with each other and with `--shard`. Block numbers stay
those of the full input, so outputs of regional runs line up with a whole run.
On the sample, `--regions examples/data/mir21.bed` (the MIR21 hairpin) keeps
block 1 only, and `--chrom chr17` keeps all five:

```
5 blocks, 11 windows, 22 candidates: 1 scored, 21 dropped, 0 TP
5 blocks, 12 windows, 24 candidates: 1 scored, 23 dropped, 0 TP
```

**Progress.** `progress.json` is rewritten every 30 s (5 s with `-v`) with the
elapsed time, blocks read and done, windows done, candidates, and drops by
reason. The same line goes to the terminal when there is one.

**Workers.** `-c` sets worker processes. On a 5-alignment test on the i7-7800X, 1
worker took 423 s and 2 workers 218 s, with identical outputs. SISSIz takes
nearly all the time, so add workers up to the number of cores.

## 9. A vote across seeds

SISSIz compares each alignment with shuffled versions of itself, and the
shuffles depend on the seed. Two runs that differ only in `--seed` therefore
disagree on some calls: on the benchmark, two single runs shared on average 70%
of their TP calls (66% to 74% over 45 pairs).

`pyecsfinder-vote` combines several such runs. A window is called when more
than half the runs call it TP:

```bash
for s in 1234 1001 1002 1003 999; do
  pyecsfinder -i input/ -o runs/seed$s --seed $s
done
pyecsfinder-vote runs/seed* -o vote/
```

- `--vote-min M` calls a window when at least M runs call it TP. With an even
  number of runs and no `--vote-min`, a tie is not called, and the command
  warns.
- Windows are matched by reference contig, start, end and strand within the
  same alignment block. A window a run did not score counts as not called in
  that run.
- The runs must be identical apart from the seed (inputs, parameters, legacy
  setting, fixes, model checksum, tool versions). The command names any
  difference and stops. Runs made with the CPU and the GPU SISSIz may be mixed.
- Nothing is averaged: no feature and no probability.

It writes `ecs.bed`, `ecs.bed9`, `ecs.gff3` and `tp_summary.tsv` for the
called windows, with the vote in place of the probability (BED score
round(1000 x votes / k), `votes=v/k` in the names and GFF3 attributes);
`votes.tsv`, with each window's call and probability in every run; and
`vote.json`, the record. The `votes.tsv` columns are `chrom`, `start`, `end`,
`strand`, `block`, `candidate_id`, then `call_seedS` and `probability_seedS`
for each seed, then `votes`, `runs` and `called`.

On the sample (`run_examples.sh vote`: three `--paper` runs with seeds 1234,
1001 and 1002, 744 s in all), each run called the MIR21 hairpin window and
nothing else, so the vote called it 3 of 3:

```
3 runs (seeds 1001, 1002, 1234), more than half the runs call the window TP (at least 2 of 3): 1 of 33 windows called
```

`ecs.bed`:

```
#chrom	start	end	name	score	strand	(0-based half-open)
chr17	59841260	59841345	chr17_59841261_59841345_30_98.9_0.0_0.02_46.8_0.0_530_+.aln|votes=3/3	1000	+
```

and its row of `votes.tsv`, with a probability from each run:

```
chrom	start	end	strand	block	candidate_id	call_seed1001	probability_seed1001	call_seed1002	probability_seed1002	call_seed1234	probability_seed1234	votes	runs	called
chr17	59841260	59841345	+	b1	b1.p1.r28.c72-156:sense	TP	0.704	TP	0.708	TP	0.692	3	3	yes
```

The three runs gave the window z-scores of -5.30, -4.74 and -4.30, which is why
its `name_file` differs between runs (the vote names it after one run); the
call is matched on block, contig, start, end and strand, not on the name.

What a vote does and does not buy, from the benchmark: two votes of five
seeds each, from disjoint seed sets, shared 84% of their calls against 70% for
two single runs. Their in-sample precision (0.54 and 0.55) matched a single
run's (mean 0.55). A vote makes the calls steadier between repeats; it does not
make them more accurate.

## 10. The GPU SISSIz

SISSIz takes nearly all of a run's time. [SISSIz-GPU](https://github.com/tansel/sissiz-gpu) builds a
SISSIz that does its folding on an NVIDIA GPU and prints exactly what the
patched CPU build prints. Nothing in PyECSFinder changes: point
`PYECSFINDER_SISSIZ` at that build. The start-up SCI check applies to it as to
any build.

On the 54-alignment benchmark (RTX 3090 Ti, 12 workers), it gave
the same 411 scored candidates with identical features and calls, and the run
took 155 s against 5,600 s with the CPU build.

## 11. The Python API

```python
import pyecsfinder

if __name__ == "__main__":
    res = pyecsfinder.scan(["examples/data/mir21.hg38.multiz30way.maf"], "results/api",
                           ref="hg38", threads=2)
    print(res.summary())
    for outcome, pred in res.predictions:
        print(outcome.name_file, outcome.interval, pred.probability, pred.label)
```

`examples/api_example.py` does this and then rescores the scored candidate's
features with `score()`. On the sample (170 s):

```
5 blocks, 12 windows, 24 candidates: 1 scored, 23 dropped, 0 TP
repeatable: True
chr17_59841250_59841362_30_99.2_0.0_0.01_46.7_0.0_323_+.aln Interval(chrom='chr17', start=59841249, end=59841362, strand='+') 0.546 FP
rescored: 0.546 FP
```

- `scan(inputs, out_dir, config=None, **params)` runs the whole pipeline and
  returns a `RunResult`. Parameters use the option names in `run.json`
  (`threads`, `max_gaps`, `sszr`, `min_mpi`, `realign`, `ref`, `max_bp_span`,
  `threshold`, `seed`, `timeout_s`, `regions`, `chroms`, `shard`, `prefilter`,
  `legacy`). `RunResult` has the counts (`n_blocks`, `n_windows`,
  `n_candidates`, `n_kept`, `n_dropped`, `n_tp`, `n_timeouts`), `repeatable`,
  `record` (the contents of `run.json`), `warnings`, `outcomes` (every
  candidate) and `predictions` (each scored candidate with its prediction).
- `score(feature_rows, threshold=0.679)` classifies rows of the nine features,
  given as dicts keyed by feature name, without running any tool.
- `load_model()` loads the published forest.
- `vote_runs(run_dirs, out_dir, vote_min=None)` is `pyecsfinder-vote`.

PyECSFinder runs workers as separate processes. On macOS and Windows a script
that calls `scan()` must do so under `if __name__ == "__main__":`, or the
workers fail to start. `examples/api_example.py` is a complete script.

## 12. Reproducibility

- **Same inputs, same outputs.** The same input, parameters, seed and tool
  versions give byte-identical outputs whatever the number of workers. On the
  benchmark, runs with 12 and 5 workers matched in all 411 candidates.
- **Seeds.** Every SISSIz seed derives from the run seed and the candidate's
  identifier by SHA-256, so it does not depend on the process, machine or
  Python version. R-scape always gets seed 42. Both are in `run.json`.
- **Resumed, sharded and regional runs** give the same outputs as one
  uninterrupted run.
- **Timeouts** depend on machine load, so a run with any timeout says so: a
  warning at the end, `repeatable: false` in `run.json`, and the timeouts in
  `drops.tsv`.
- **Across platforms.** The same seed gives slightly different values for
  some features on Linux and macOS (`average_MFE_sample`, `sd_sample`,
  `zscore`, `log_min_evalue`; at most 20% apart), but on the benchmark all
  1,548 candidates compared got the same call on both.
- **The classifier.** The forest runs in Python only after it gives R's exact
  votes on 4,236 check rows; on the benchmark machines it did.

## 13. How results compare with Java ECSFinder

All figures are from the 54-alignment benchmark (the ECSFinder hybrid blocks),
same tools, SISSIz build and seed.

| | Java 4fe5ac7 | PyECSFinder |
| --- | --- | --- |
| `--legacy` against Java | | identical: same 330 candidates on Linux and 326 on macOS, every feature equal, every call equal |
| Default against Java, file by file | 330 scored, 145 TP | 397 scored, 166 TP; the extra calls are all reverse-strand |
| Total time, file by file | 3,813 s | 3,668 s |
| Largest process | 394.5 MB | 95 MB |
| UCSC MAF input | fails, nothing scored | read correctly; same output as the EPO form |
| Repeat run, same settings | differs unless SISSIz is seeded | identical |
| Interrupted run | no resume | `--resume` finishes it |

The model was trained on candidates from these alignments, so the precision
figures compare the programs with each other; they are not estimates of
accuracy on new data.

## 14. Troubleshooting

### error: unpatched SISSIz

```
error: /path/SISSIz: SCI differs between seeds: [...]. This is the unpatched
SISSIz 3.0, whose SCI reads uninitialised memory; apply
patches/sissiz-3.0-sci-init.patch from the PyECSFinder repository and rebuild, or pass --allow-unpatched-sissiz to run anyway.
```

Patch and rebuild SISSIz ([section 2](#sissiz-must-be-patched)). On Linux with
gcc an unpatched build often happens to give correct values, but nothing
guarantees it. `--allow-unpatched-sissiz` runs anyway and records that in
`run.json`. `--legacy` skips the check, as Java has none.

### error: cannot find SISSIz on PATH

Put the tool on `PATH` or set `PYECSFINDER_SISSIZ` (likewise
`PYECSFINDER_RNALALIFOLD`, `PYECSFINDER_RNAALIFOLD`, `PYECSFINDER_R_SCAPE`,
`PYECSFINDER_MAFFT_GINSI`).

### Nothing is scored on a UCSC file

Check `drops.tsv`. If every window says `no reference row`, set `-ref` to the
UCSC assembly name, for example `-ref hg38`. If every block says
`too few sequences` and the run used `--legacy`, that is Java's reading of
UCSC files ([section 7](#7-run-modes-default---paper-and---legacy)).

### error: OUT is not empty

PyECSFinder never writes over or appends to an earlier run. Use a new
directory, or `--resume` to finish an interrupted run there.

### Timeouts

A tool call that runs past `--timeout` (default 300 s) is stopped with all its
child processes, and the candidate or block is dropped as `timeout`. Long
windows with many sequences are the usual cause. Raise `--timeout`, or set 0
for no limit. A run with timeouts is marked not repeatable.

### The classifier fell back to Rscript

At first use the Python forest is checked against R's votes on 4,236 rows, and
the result is remembered. If any row differs, PyECSFinder uses Rscript with the
published `.rds` model instead, which needs R with the caret and randomForest
packages. `run.json` says which was used under `model_backend`. If neither
works, the run stops with `the Rscript backend is needed but Rscript is not on
PATH`.

### R-scape fails on many windows

Use R-scape built from source (2.6.4 was tested). The bioconda 2.0.4.a package
lacks its power tables. The failures appear in `drops.tsv` as `tool error`,
`R-scape`.

### A script calling scan() fails with BrokenProcessPool

Call `scan()` under `if __name__ == "__main__":` ([section 11](#11-the-python-api)).
