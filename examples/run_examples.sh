#!/usr/bin/env bash
# Run every example in docs/MANUAL.md on the sample alignment in examples/data.
#
#   bash examples/run_examples.sh            # all examples, outputs in examples/out
#   bash examples/run_examples.sh quick      # one example by name
#
# Needs pyecsfinder installed (pip install -e .) and RNALalifold, RNAalifold, a
# patched SISSIz 3.0 and R-scape on PATH, or named by PYECSFINDER_<TOOL>
# variables. The "paper" example also needs mafft-ginsi. On one modern core the
# whole set takes a few minutes; SISSIz takes nearly all of it.
set -euo pipefail

HERE="$(cd "$(dirname "$0")" && pwd)"
DATA="$HERE/data"
OUT="${OUT:-$HERE/out}"
MAF="$DATA/mir21.hg38.multiz30way.maf"
REF=(-ref hg38)          # UCSC names rows hg38.chr17, so "homo" (the default) would not match
mkdir -p "$OUT"

say() { printf '\n== %s\n' "$*"; }
fresh() { rm -rf "$OUT/$1"; }

quick() {
  say "quick start: default settings, Java defaults plus the seven fixes"
  fresh quick
  pyecsfinder -i "$MAF" -o "$OUT/quick" "${REF[@]}" -c 2
  ls "$OUT/quick"
  head -5 "$OUT/quick/predictions.csv"
  cat "$OUT/quick/ecs.bed"
}

gz() {
  say "gzip input gives the same results"
  fresh gz
  mkdir -p "$OUT/gz-in"
  gzip -c "$MAF" > "$OUT/gz-in/mir21.maf.gz"
  pyecsfinder -i "$OUT/gz-in/mir21.maf.gz" -o "$OUT/gz" "${REF[@]}" -c 2
  cmp "$OUT/quick/final.csv" "$OUT/gz/final.csv" && echo "final.csv identical to the plain run"
}

legacy() {
  say "legacy: Java ECSFinder 4fe5ac7 behaviour, for parity checks"
  fresh legacy
  pyecsfinder -i "$MAF" -o "$OUT/legacy" "${REF[@]}" -c 2 --legacy || true
  cat "$OUT/legacy/run.json" | python3 -c 'import json,sys; r=json.load(sys.stdin); print(r["counts"]); print(r["parameters"]["active_fixes"])'
}

paper() {
  say "paper: the training conditions (-sszr 0, MAFFT realignment, overlaps merged)"
  fresh paper
  pyecsfinder -i "$MAF" -o "$OUT/paper" "${REF[@]}" -c 2 --paper
  cat "$OUT/paper/ecs.bed"
}

regions() {
  say "regions and contigs: only blocks overlapping the BED file, or on chr17"
  fresh regions; fresh chrom
  pyecsfinder -i "$MAF" -o "$OUT/regions" "${REF[@]}" -c 2 --regions "$DATA/mir21.bed"
  pyecsfinder -i "$MAF" -o "$OUT/chrom" "${REF[@]}" -c 2 --chrom chr17
}

shards() {
  say "shards: two array jobs, then merge; the merge equals the whole run"
  fresh shard1; fresh shard2; fresh merged
  pyecsfinder -i "$MAF" -o "$OUT/shard1" "${REF[@]}" -c 1 --shard 1/2
  pyecsfinder -i "$MAF" -o "$OUT/shard2" "${REF[@]}" -c 1 --shard 2/2
  pyecsfinder-merge "$OUT/shard1" "$OUT/shard2" -o "$OUT/merged"
  for f in final.csv predictions.csv ecs.bed tp_summary.tsv; do
    cmp "$OUT/quick/$f" "$OUT/merged/$f" && echo "$f identical to the whole run"
  done
}

resume() {
  say "resume: stop a run part way (Ctrl-C), then finish it"
  fresh resume
  # SIGINT after 20 seconds is what Ctrl-C sends; exit status 130 is expected.
  timeout -s INT 20 pyecsfinder -i "$MAF" -o "$OUT/resume" "${REF[@]}" -c 1 || echo "exit $?"
  ls "$OUT/resume/parts"
  pyecsfinder -i "$MAF" -o "$OUT/resume" "${REF[@]}" -c 1 --resume
  cmp "$OUT/quick/final.csv" "$OUT/resume/final.csv" && echo "final.csv identical to the uninterrupted run"
}

vote() {
  say "vote: three --paper runs that differ only in --seed, then a vote"
  for s in 1234 1001 1002; do
    fresh "seed$s"
    pyecsfinder -i "$MAF" -o "$OUT/seed$s" "${REF[@]}" -c 2 --paper --seed "$s"
  done
  fresh vote
  pyecsfinder-vote "$OUT/seed1234" "$OUT/seed1001" "$OUT/seed1002" -o "$OUT/vote"
  cat "$OUT/vote/ecs.bed"
  head -5 "$OUT/vote/votes.tsv"
}

api() {
  say "Python API"
  fresh api
  python3 "$HERE/api_example.py" "$OUT/api"
}

ALL=(quick gz legacy paper regions shards resume vote api)
for name in "${@:-${ALL[@]}}"; do "$name"; done
