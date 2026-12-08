# PyECSFinder

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24985947.svg)](https://doi.org/10.5281/zenodo.24985947)

A Python reimplementation of [ECSFinder](https://github.com/VandaLovejoy/ECSFinder)
(Gaonac'h-Lovejoy et al., *Nucleic Acids Research* 2025,
[gkaf780](https://doi.org/10.1093/nar/gkaf780)). It scans multiple genome
alignments for evolutionarily conserved RNA secondary structures with RNALalifold,
SISSIz and R-scape, and scores each candidate with ECSFinder's published random
forest. It keeps the trained classifier, and it fixes strand, coordinate and
reproducibility problems found in a review of the Java version.

**Read the [manual](docs/MANUAL.md)** for installation, every option, every output
file and worked examples on a real alignment.

## Status

Version 0.1.1.

- **Same results as Java when asked.** With `--legacy` it reproduces Java ECSFinder
  at commit 4fe5ac7 exactly (same candidates, every feature identical, same calls)
  on ECSFinder's example alignment and on 54 of its benchmark alignments, on Linux
  and on macOS.
- **Fixes by default.** Without `--legacy` it fixes seven Java defects, listed by
  `pyecsfinder.legacy.fixes()`. On the benchmark the fixes change no sense-strand
  call; every call they add is on the reverse strand.
- **Less memory.** It used 95 MB at peak against Java's 394 MB on the benchmark, at
  about the same speed. SISSIz takes nearly all the time in both.
- **Built for genome-scale runs.** It streams blocks, resumes interrupted runs,
  splits work into shards for cluster arrays, reads `.maf.gz` and both Ensembl EPO
  and UCSC MAF, and records everything a run needs to be repeated.
- **No R needed.** The random forest runs in Python after checking, at load time,
  that it gives R's exact votes on 4,236 check rows. R is only a fallback.

## SISSIz must be patched

SISSIz 3.0, as ECSFinder bundles it, computes the SCI feature from a sum that is
never set to zero, so the SCI depends on the compiler. On the benchmark a macOS
build gave 139 of 326 candidates an SCI outside the model's training range; a Linux
build gave none. Apply `patches/sissiz-3.0-sci-init.patch` (two lines) and rebuild.
PyECSFinder checks this at start-up and refuses an unpatched build unless given
`--allow-unpatched-sissiz`. `--legacy` skips the check.

For speed, [SISSIz-GPU](https://github.com/tansel/sissiz-gpu) folds on an NVIDIA
GPU and prints exactly what the patched CPU build prints. On the benchmark,
PyECSFinder with it took 155 s instead of 5,596 s, with byte-identical outputs.

## Install and run

```bash
pip install .                      # Python 3.10+, no Python dependencies
pyecsfinder -i alignments/ -o results/            # Java flags and defaults; .maf or .maf.gz
pyecsfinder -i input.maf -o results/ --paper      # the paper's training conditions
pyecsfinder -i input.maf -o results/ --legacy     # Java 4fe5ac7 behaviour, for parity checks
pyecsfinder -i input.maf -o results/ --resume     # finish an interrupted run
pyecsfinder-merge RUN_1 ... RUN_N -o merged/      # combine --shard k/N runs
pyecsfinder-vote RUN_1 ... RUN_k -o vote/         # vote across runs made with different seeds
```

It needs RNALalifold and RNAalifold (ViennaRNA), a patched SISSIz 3.0 and R-scape on
`PATH`, plus `mafft-ginsi` for `-mafft` or `--paper`. `examples/run_examples.sh`
runs every example of the manual. From Python: `pyecsfinder.scan()`,
`pyecsfinder.score()`, `pyecsfinder.vote_runs()`.

## Benchmarks

`bench/` holds the benchmark behind the application note: the plan, the harness,
the analysis and every run record. See [bench/README.md](bench/README.md).

## Tests

```bash
pip install -e '.[test]'
python -m pytest
```

Unit tests use stand-in tools and need nothing else. Integration tests (`-m
realtools`, `-m java`) need the real tools, and for the Java parity test a JDK, R
and ECSFinder's source at commit 4fe5ac7 in `source/ECSFinder`; they skip otherwise.

## Licence

Apache License 2.0 (`LICENSE`), except `patches/sissiz-3.0-sci-init.patch`, which
changes SISSIz and is GPL-2.0-or-later. `NOTICE` lists where every outside file
comes from.

## Acknowledgements

PyECSFinder exists because of ECSFinder. We thank **Vanda Gaonac'h-Lovejoy** for
ECSFinder itself, whose design, model and tests this work follows closely, and for
permitting us to use and release ECSFinder's trained random forest and example
alignment under the Apache License 2.0.

We also thank the authors of SISSIz (Tanja Gesell, Stefan Washietl, Lorenz
Perschy), ViennaRNA (Ivo L. Hofacker and the ViennaRNA team), R-scape (Elena Rivas)
and MAFFT (Kazutaka Katoh), on whose tools the pipeline runs.

If you use PyECSFinder, please cite ECSFinder:

> Gaonac'h-Lovejoy V, Mattick JS, Sauvageau M, Smith MA. ECSFinder: optimized prediction
> of evolutionarily conserved RNA secondary structures from genome sequences.
> *Nucleic Acids Research* 2025, 53, gkaf780. https://doi.org/10.1093/nar/gkaf780
