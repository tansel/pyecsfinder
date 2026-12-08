#!/usr/bin/env python3
"""Deterministic stand-ins for RNALalifold, RNAalifold, SISSIz, R-scape and mafft-ginsi.

The tool is chosen by the name it is called under. Outputs have the same shape
as the real tools' (the parts the pipeline reads), and environment variables
switch on the failure modes the tests need:

  FAKE_SENSE_FAIL=1     SISSIz gives z=+0.5 for sense alignments (name without "rc.aln")
  FAKE_SISSIZ_SLEEP=s   SISSIz sleeps s seconds first (timeouts)
  FAKE_SISSIZ_NOLINE=1  SISSIz prints no result line
  FAKE_SISSIZ_NAN=1     SISSIz prints "nan" as the SCI
  FAKE_SCI_FOLLOWS_SEED=1  SISSIz's SCI depends on the seed (the unpatched 3.0 bug)
  FAKE_NEAR_DUP=1       RNALalifold adds a window nearly identical to its first one
  FAKE_FAULTS_IN_CHECK=1   apply the SISSIz faults to the start-up check window too
                           (by default they apply to candidate windows only)
  FAKE_RSCAPE_FATAL=1   R-scape prints "Fatal exception"
  FAKE_LOG=path         every call appends its argv to this file
  FAKE_FAIL=tool        that tool exits with status 1
  FAKE_SLEEP=tool:s     that tool sleeps s seconds first
  FAKE_RNAALIFOLD_BAD=1 RNAalifold prints an energy Java cannot parse
  FAKE_MAFFT_RENAME=1   mafft-ginsi renames every sequence (reference lost)
"""

import hashlib
import os
import re
import sys
import time
from pathlib import Path

name = os.environ.get("FAKE_TOOL_NAME") or Path(sys.argv[0]).name
args = sys.argv[1:]

if os.environ.get("FAKE_LOG"):
    with open(os.environ["FAKE_LOG"], "a") as fh:
        fh.write(name + "\t" + "\t".join(args) + "\n")


def h(text, mod):
    return int(hashlib.sha256(text.encode()).hexdigest(), 16) % mod


def versions():
    if name == "SISSIz" and args == ["-V"]:
        print("SISSIz v 3.0"); sys.exit(0)
    if name == "R-scape" and args == ["-h"]:
        print("# R-scape 2.0.4.a (Dec 2023)"); sys.exit(0)
    if args == ["--version"]:
        print(f"{name} 2.7.2"); sys.exit(0)


def read_fasta(path):
    rows, cur = [], None
    for line in Path(path).read_text().splitlines():
        if line.startswith(">"):
            cur = [line[1:].strip(), ""]
            rows.append(cur)
        elif cur is not None:
            cur[1] += line.strip()
    return rows


def rnalalifold():
    prefix = next(a.split("=", 1)[1] for a in args if a.startswith("--id-prefix="))
    start = next((int(a.split("=", 1)[1]) for a in args if a.startswith("--id-start=")), 1)
    rows = read_fasta(args[-1])
    width = len(rows[0][1])
    spans = [(1, min(width, 80)), (3, min(width, 70)), (10, min(width, 40)), (5, min(width, 120))]
    if os.environ.get("FAKE_NEAR_DUP"):
        spans.append((2, min(width, 80)))       # overlaps (1, 80) by more than 90%
    out = [f"# STOCKHOLM 1.0\n"]
    for s, e in spans:
        if e - s < 1:
            continue
        out.append(f"#=GF ID {prefix}_{start:04d}_aln_{s}_{e}\n")
        for n, seq in rows:
            out.append(f"{n:<38} {seq[s - 1:e]}\n")
        out.append(f"#=GC RF{'':<32} {'N' * (e - s + 1)}\n")
        out.append(f"#=GC SS_cons{'':<27} {'.' * (e - s + 1)}\n")
        out.append("//\n")
    Path(f"{prefix}_{start:04d}.stk").write_text("".join(out))
    print("fake RNALalifold done")


def sissiz():
    check = Path(args[-1]).name == "sissiz_check.aln"
    if check and not os.environ.get("FAKE_FAULTS_IN_CHECK"):
        for var in ("FAKE_SISSIZ_SLEEP", "FAKE_SISSIZ_NOLINE", "FAKE_SISSIZ_NAN"):
            os.environ.pop(var, None)
    if os.environ.get("FAKE_SISSIZ_SLEEP"):
        time.sleep(float(os.environ["FAKE_SISSIZ_SLEEP"]))
    aln = args[-1]
    seed = next((a.split("=", 1)[1] for a in args if a.startswith("--read_seeds=")), "none")
    text = Path(aln).read_text()
    if os.environ.get("FAKE_SISSIZ_NOLINE"):
        print("nothing useful"); return
    z = -3.5 - h(text + seed, 400) / 100.0
    if os.environ.get("FAKE_SENSE_FAIL") and "rc.aln" not in aln:
        z = 0.5
    sci = "nan" if os.environ.get("FAKE_SISSIZ_NAN") else f"{0.5 + h(text, 50) / 100:.4f}"
    if os.environ.get("FAKE_SCI_FOLLOWS_SEED"):
        sci = f"{h(seed, 3) * 0.3:.4f}"
    mean, sd = -10.0 - h(seed, 300) / 100.0, 2.0 + h(text, 200) / 100.0
    print(f"TREE: (a:0.1,b:0.2);sissiz-di\t{aln}\t5\t60\t0.59\t0.60\t0.03\t{sci}\t0.55\t-9.79\t"
          f"{mean:.2f}\t{sd:.2f}\t{z:.2f}")


def rnaalifold():
    prefix = next(a.split("=", 1)[1] for a in args if a.startswith("--aln-stk="))
    rows = [ln.split() for ln in Path(args[-1]).read_text().splitlines()[2:] if ln.strip()]
    stk = ["# STOCKHOLM 1.0\n", f"#=GF ID {prefix}_0001\n"]
    stk += [f"{n:<25} {s}\n" for n, s in rows]
    stk.append("//\n")
    Path(f"{prefix}.stk").write_text("".join(stk))
    seq = rows[0][1]
    e = -(h(seq, 2000) / 100.0)
    print(seq.replace("-", "_"))
    if os.environ.get("FAKE_RNAALIFOLD_BAD"):
        print(f"{'.' * len(seq)} ( -1.00 = nan + 1.00)")
        return
    print(f"{'.' * len(seq)} ({e - 1.5:6.2f} = {e:6.2f} +  -1.50)")


def rscape():
    stk = Path(args[-1])
    if os.environ.get("FAKE_RSCAPE_FATAL"):
        print("Fatal exception (source file x.c, line 1)"); return
    if not stk.exists():
        print("cannot open", stk, file=sys.stderr); sys.exit(1)
    m = re.search(r"#=GF ID (\S+)", stk.read_text())
    clean = m.group(1).replace(".", "_")
    Path(f"{clean}.helixcov").write_text(
        f"# aggregated LANCASTER        E-value: {0.001 + h(clean, 100) / 1000:.6f} P-value: 0.01\n"
        f"# aggregated LANCASTER        E-value: 0.5 P-value: 0.3\n")
    Path(f"{clean}.power").write_text(
        f"# BPAIRS 9\n# BPAIRS observed to covary {h(clean, 5)}\n")
    print("# R-scape fake done")


def mafft():
    rows = read_fasta(args[-1])
    seqs = [s.replace("-", "").lower() for _, s in rows]
    width = max(len(s) for s in seqs)
    for (n, _), s in zip(rows, seqs):
        if os.environ.get("FAKE_MAFFT_RENAME"):
            n = "renamed_" + n
        print(f">{n}\n{s + '-' * (width - len(s))}")


versions()
if os.environ.get("FAKE_SLEEP", "").split(":")[0] == name:
    time.sleep(float(os.environ["FAKE_SLEEP"].split(":")[1]))
if os.environ.get("FAKE_FAIL") == name:
    print(f"{name}: forced failure", file=sys.stderr)
    sys.exit(1)
{"RNALalifold": rnalalifold, "SISSIz": sissiz, "RNAalifold": rnaalifold,
 "R-scape": rscape, "mafft-ginsi": mafft}[name]()
