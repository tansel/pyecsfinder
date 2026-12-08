"""The command line. Java ECSFinder's flags are kept, with the same defaults."""

from __future__ import annotations

import argparse
import sys

from . import __version__, config as cfg
from .errors import ConfigError, PyEcsfinderError

USAGE = "pyecsfinder [options] -o output/directory -i input.maf_or_dir"


def parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(prog="pyecsfinder", usage=USAGE, description=(
        "Scan multiple genome alignments for evolutionarily conserved RNA structures "
        "(Python ECSFinder)."))
    a = p.add_argument
    a("-i", dest="inputs", action="append", required=True, metavar="PATH",
      help="input .maf or .maf.gz file, or a directory of them (repeatable)")
    a("-o", dest="out", required=True, metavar="DIR", help="output directory (must be new or empty)")
    a("-c", dest="threads", type=int, default=4, help="worker processes (default 4)")
    a("-g", dest="max_gaps", type=int, default=50, help="max gap percentage (default 50)")
    a("-sszr", dest="sszr", type=float, default=-3.0,
      help="keep candidates with a SISSIz z-score at or below this (default -3.0)")
    a("-mpi", dest="min_mpi", type=int, default=50, help="minimum mean pairwise identity (default 50)")
    a("-mafft", dest="realign", action="store_true", help="realign blocks with mafft-ginsi")
    a("-ref", dest="ref", default="homo", help='reference species: substring or /regex/ (default "homo")')
    a("-maxbp", dest="max_bp_span", type=int, default=300, help="RNALalifold --maxBPspan (default 300)")
    a("-maxblock", dest="max_block", type=int, default=None,
      help="with -mafft: max columns per realigned part (default 5000)")
    a("-overlap", dest="overlap", type=int, default=None,
      help="with -mafft: overlap between parts, smaller than -maxblock (default 300)")
    a("-threshold", dest="threshold", type=float, default=0.679,
      help="random forest probability threshold, 0 to 1 (default 0.679, 5%% FPR)")
    a("-v", dest="verbose", action="store_true", help="verbose output and frequent progress lines")
    a("--paper", action="store_true",
      help="the paper's training conditions: -sszr 0, MAFFT realignment, overlapping hits merged")
    a("--legacy", action="store_true",
      help="reproduce Java ECSFinder 4fe5ac7, known defects included, for parity checks")
    a("--seed", default=str(cfg.DEFAULT_SEED),
      help=f'run seed, or "random" (default {cfg.DEFAULT_SEED})')
    a("--timeout", dest="timeout_s", type=int, default=300,
      help="per tool call, in seconds; 0 for none (default 300)")
    a("--allow-unpatched-sissiz", dest="allow_unpatched_sissiz", action="store_true",
      help="run even if SISSIz's SCI depends on the seed (unpatched 3.0); recorded in run.json")
    a("--resume", action="store_true",
      help="finish an interrupted run in the same output directory (same settings required)")
    a("--regions", metavar="BED", help="only blocks overlapping these regions (reference contigs)")
    a("--chrom", dest="chroms", action="append", default=[], metavar="NAME",
      help="only blocks on this reference contig (repeatable)")
    a("--shard", metavar="k/N", help="only block numbers k, k+N, k+2N, ... (for array jobs)")
    a("--prefilter", action="store_true",
      help="skip windows overlapping an earlier window of the block by 90%% or more (changes results)")
    a("--version", action="version", version=f"pyecsfinder {__version__}")
    return p


def _shard(text):
    if text is None:
        return None
    try:
        k, n = text.split("/")
        return int(k), int(n)
    except ValueError:
        raise ConfigError(f"--shard must look like k/N, got {text!r}") from None


def config_from_args(ns) -> cfg.RunConfig:
    import secrets
    seed = secrets.randbelow(cfg.SEED_MAX) + 1 if ns.seed == "random" else ns.seed
    try:
        seed = int(seed)
    except ValueError:
        raise ConfigError(f'--seed must be an integer or "random", got {ns.seed!r}') from None
    values = {k: getattr(ns, k) for k in ("threads", "max_gaps", "sszr", "min_mpi", "realign", "ref",
                                          "max_bp_span", "threshold", "verbose", "timeout_s",
                                          "allow_unpatched_sissiz", "regions", "prefilter")}
    for k in ("max_block", "overlap"):
        if getattr(ns, k) is not None:
            values[k] = getattr(ns, k)
    values.update(seed=seed, chroms=tuple(ns.chroms), shard=_shard(ns.shard), legacy=ns.legacy)
    return cfg.make_config(paper=ns.paper, **values)


def main(argv=None) -> int:
    ns = parser().parse_args(argv)
    try:
        conf = config_from_args(ns)
    except PyEcsfinderError as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    if not conf.realign and (ns.max_block is not None or ns.overlap is not None):
        print("warning: -maxblock and -overlap only apply with -mafft", file=sys.stderr)
    from .run import run
    try:
        result = run(ns.inputs, ns.out, conf, resume=ns.resume)
    except PyEcsfinderError as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    except KeyboardInterrupt:
        print(f"\ninterrupted: finished blocks are kept in {ns.out}/parts; "
              "run the same command with --resume to finish", file=sys.stderr)
        return 130
    print(result.summary())
    print(f"outputs in {result.out_dir}")
    return 0


def merge_main(argv=None) -> int:
    """pyecsfinder-merge: combine the outputs of --shard k/N runs."""
    import json
    from pathlib import Path
    from .run import merge_runs
    p = argparse.ArgumentParser(prog="pyecsfinder-merge",
                                description="Merge the outputs of pyecsfinder --shard runs.")
    p.add_argument("runs", nargs="+", metavar="RUN_DIR", help="output directories of shards 1..N")
    p.add_argument("-o", dest="out", required=True, metavar="DIR", help="new output directory")
    ns = p.parse_args(argv)
    try:
        params = json.loads((Path(ns.runs[0]) / "run.json").read_text())["parameters"]
        keep = {k: params[k] for k in ("threshold", "merge_overlaps") if k in params}
        conf = cfg.make_config(legacy=bool(params.get("legacy")), **keep)
        result = merge_runs(ns.runs, Path(ns.out), conf)
    except (PyEcsfinderError, OSError, KeyError, ValueError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    print(result.summary())
    print(f"outputs in {result.out_dir}")
    return 0


def vote_main(argv=None) -> int:
    """pyecsfinder-vote: combine runs made with different --seed values by a vote."""
    from pathlib import Path
    from .vote import vote_runs
    p = argparse.ArgumentParser(prog="pyecsfinder-vote", description=(
        "Combine ordinary PyECSFinder runs that differ only in --seed: a window is called when "
        "more than half the runs call it TP. Nothing is averaged."))
    p.add_argument("runs", nargs="+", metavar="RUN_DIR", help="output directories of the seeded runs")
    p.add_argument("-o", dest="out", required=True, metavar="DIR", help="new output directory")
    p.add_argument("--vote-min", dest="vote_min", type=int, default=None, metavar="M",
                   help="call a window when at least M runs call it TP (default: more than half)")
    ns = p.parse_args(argv)
    try:
        result = vote_runs(ns.runs, Path(ns.out), vote_min=ns.vote_min)
    except (PyEcsfinderError, OSError, ValueError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    for w in result.warnings:
        print(f"warning: {w}", file=sys.stderr)
    print(result.summary())
    print(f"outputs in {result.out_dir}")
    return 0


if __name__ == "__main__":  # pragma: no cover
    sys.exit(main())
