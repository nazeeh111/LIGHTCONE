"""Run four new designs, using the same full-field checks as the first experiment."""

import argparse
from pathlib import Path

from tools.pair_challenge import resume
from tools.score_transfer import check_input, read

if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("grid", choices=("nominal", "seven"))
    p.add_argument("--save", type=Path, required=True)
    args = p.parse_args()
    doc = check_input(
        *[
            read(f"results/{name}.json")
            for name in ("pairs", "transfer-anchor", "transfer-forecast")
        ]
    )
    resume(doc, args.grid, args.save)
