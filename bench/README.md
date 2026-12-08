# Benchmarks

The benchmark behind the PyECSFinder application note: the plan, the harness, the
analysis and every run record. Every number in the note is computed from these
records by `analyse.py`.

## What is here

| Path | What it holds |
| --- | --- |
| `PLAN.md` | the plan, written before any run: arms, what each comparison varies, what stays fixed |
| `data/subset.json` | the 54 benchmark files (6 per category) and their labels |
| `bench.py` | runs the arms and the special benchmarks; one JSON record per run |
| `analyse.py` | every comparison, read from the records only |
| `results-gpubox1/` | records from a Linux machine (Intel i7-7800X, RTX 3090 Ti), with `summary.json` and `SUMMARY.md` |
| `results-mac/` | records from an Apple M4 Pro running macOS |

The alignments are not copied here. They are the `hybrid_blocks/` folder of the
[ECSFinder repository](https://github.com/VandaLovejoy/ECSFinder) (commit
`4fe5ac7`); `data/subset.json` names the files and the inserted Rfam region of each.

The labelled figures are in-sample: the ECSFinder model was trained on candidates
from these alignments. They compare one arm with another and do not measure
accuracy on new data.

## Reproduce the analysis

From the repository root, with the package on the path:

```sh
PYTHONPATH=src BENCH_RESULTS=bench/results-gpubox1 BENCH_MACHINE=gpubox1 \
  BENCH_RESULTS_EXTRA=mac=bench/results-mac python3 bench/bench.py analyse
```

This rewrites `results-gpubox1/summary.json` and `SUMMARY.md`. The output matches
the committed files except for one figure, the Python classifier's time per row,
which is timed on the machine running the analysis.

## Run the arms again

`bench.py` reads the tool locations from environment variables, listed at the top
of the file: `BENCH_BIN` (ViennaRNA and R-scape), `BENCH_SISSIZ_BUNDLED` and
`BENCH_SISSIZ_PATCHED` (SISSIz 3.0 without and with `patches/sissiz-3.0-sci-init.patch`),
`BENCH_JAVA_SRC` (ECSFinder at `4fe5ac7`, for the Java arms), `BENCH_HYBRID` (its
`hybrid_blocks/`), `BENCH_WORK` (scratch) and `R_LIBS_USER` (caret and
randomForest, for the Java arms). Then, for example:

```sh
python3 bench/bench.py run P-def P-seed2
```

A full arm with the CPU SISSIz took about 93 minutes on the Linux machine's 12
threads; with SISSIz-GPU, about 3 minutes.

## Reading the records

Each record stores the arm, its options, the seed, the SHA-256 of the SISSIz
binary, the real paths of the tools, per-file timings and every scored candidate.
Two fields point outside this repository:

- `port_commit` is a commit of the development repository the runs were made
  from, before this repository's public history began. The records name six such
  commits, from 19 to 25 October 2026. Since the last of them the pipeline code
  has changed in two ways: the seed vote (`pyecsfinder-vote`) was added, which
  leaves the output of a single run as it was, and one consistency check in
  `legacy.version_bar` moved into the function. To check a figure against the
  released code, run its arm again.
- Tool paths are the absolute paths on the machine that ran the arm.
