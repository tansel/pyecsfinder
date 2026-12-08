"""The Python API on the sample alignment (docs/MANUAL.md, "The Python API").

    python examples/api_example.py OUT_DIR

PyECSFinder runs its workers in separate processes, so a script that calls
scan() must start from an `if __name__ == "__main__":` block (macOS and Windows
start workers by re-importing the script).
"""

import sys
from pathlib import Path

import pyecsfinder

MAF = Path(__file__).resolve().parent / "data" / "mir21.hg38.multiz30way.maf"


def main(out_dir: str) -> None:
    res = pyecsfinder.scan([MAF], out_dir, ref="hg38", threads=2)
    print(res.summary())
    print("repeatable:", res.repeatable)
    for outcome, pred in res.predictions[:3]:
        print(outcome.name_file, outcome.interval, pred.probability, pred.label)

    # Score feature rows directly, without running the tools (the nine features of final.csv).
    rows = [outcome.features for outcome, _ in res.predictions[:2]]
    for p in pyecsfinder.score(rows):
        print("rescored:", p.probability, p.label)


if __name__ == "__main__":
    main(sys.argv[1])
