# PyECSFinder benchmarks: plan

Written before any benchmark run, against the matched-comparison checklist.
Every comparison names the one thing that differs between its arms; every number
in the paper comes from a record in `bench/results/`, never from a log.

## Data

- **Hybrid blocks** (`hybrid_blocks/` in the ECSFinder repo, 538 files): shuffled
  Ensembl EPO backgrounds with an Rfam alignment inserted, in 9 categories (MPI
  50 to 65, 65 to 80, 80 to 95; 5, 10 or 20 species). Labels: the inserted Rfam
  sequence is located in the ungapped human row (found for 529 of 538 files); a
  candidate is true if at least 60% of it lies in the insert and it is on the
  sense strand, the paper's rule.
- **Subset:** 6 files per category, the first 6 by name among those with a label
  (54 files). Fixed in `bench/data/subset.json` before any run.
- **Caveat carried into every labelled number:** the published model was trained
  on candidates from these alignments, so labelled figures compare arms with each
  other; they are not estimates of accuracy on new data.
- **Example alignment** (`example/test.maf`, 2 blocks) for the format benchmark.

## Fixed in every arm unless named as the variable

Input files, run seed 1234, 12 workers, `-sszr -3`, threshold 0.679, the same
RNALalifold and RNAalifold (ViennaRNA 2.7.2), R-scape 2.6.4 built from source
(the bioconda 2.0.4.a package lacks R-scape's power tables and fails on many
windows), and SISSIz 3.0 in one of two builds: bundled (unpatched) or patched
(two-line initialisation fix). Each record stores tool paths and SHA-256 of the
SISSIz binary.

## Arms

| Arm | Program | SISSIz | Seeding | Mode | Run as |
| --- | --- | --- | --- | --- | --- |
| J-u1, J-u2 | Java 4fe5ac7 | bundled | none (as shipped) | | per file |
| J-s1, J-s2 | Java 4fe5ac7 | bundled | constant 1234 through a SISSIz wrapper | | per file |
| P-leg | PyECSFinder | bundled | constant 1234 | --legacy | per file |
| P-unp | PyECSFinder | bundled | derived from 1234 | default, --allow-unpatched-sissiz | directory |
| P-def | PyECSFinder | patched | derived from 1234 | default | directory |
| P-def-c5 | PyECSFinder | patched | derived from 1234 | default, 5 workers | directory |
| P-seed2 | PyECSFinder | patched | derived from 999 | default | directory |
| P-legp | PyECSFinder | patched | constant 1234 | legacy (no fixes) | directory |
| P-fixp | PyECSFinder | patched | constant 1234 | legacy seeding, all fixes on | directory |
| P-pre | PyECSFinder | patched | derived from 1234 | default, --prefilter | directory |

Java runs use `-v`, which changes no result but avoids the Java Rscript hang on
large runs; this is stated wherever Java timings appear.

## Comparisons (one variable each)

| # | Question | Arms | The one difference | Control |
| --- | --- | --- | --- | --- |
| B1 | Does --legacy reproduce Java? | J-s1 vs P-leg | the implementation | positive: P-fixp vs J-s1 must differ |
| B2a | Is shipped Java repeatable? | J-u1 vs J-u2 | nothing (two runs) | |
| B2b | Does fixing the seed make Java repeatable? | J-s1 vs J-s2 | nothing (two runs) | |
| B2c | Is the port repeatable across worker counts? | P-def vs P-def-c5 | worker count | positive: P-def vs P-seed2 must differ |
| B3 | What does the SISSIz SCI defect change? | P-unp vs P-def | SISSIz build | |
| B4 | What do the seven fixes change? | P-legp vs P-fixp | the fixes | per-fix attribution from the records |
| B5 | Are UCSC-format MAFs read? | Java, P-leg, P-def on the example with i/e lines added; P-def on the plain example | MAF dialect | the plain example is the reference |
| B6 | Speed and memory | J-s1 vs P-leg (same tools, same files, both per file) | the implementation | |
| B7 | Worker scaling | P-def on 5 files at 1, 2, 4, 8, 12 workers | worker count | |
| B8 | Interrupt and resume | P-def stopped at about half, resumed, vs P-def | the interruption | |
| B9 | What does the pre-filter cost and save? | P-def vs P-pre | the pre-filter | |
| B10 | Python forest against R | 4,236 check rows | the evaluator | |

## Metrics

- Scored candidates (passed the z-score cut and all tools), TP calls.
- Repeatability between two runs: Jaccard index of TP-call sets and of scored
  sets (key: file, name_file), and the share of shared candidates whose nine
  features are identical.
- Labelled: precision of TP calls, and the share of inserts with at least one
  true TP call; with the in-sample caveat.
- Wall time, summed tool seconds, peak resident memory of the largest single
  process (`/usr/bin/time -l`, which reports that and not the sum over workers).
