"""Discriminating control. A competitor with a zero lower endpoint must stop acceptance."""

import os
import subprocess
from pathlib import Path

from decisions import cases, generate


def run():
    task = list(cases())[1]
    name, rows, best, gap = task
    rows[0] = (0, rows[0][1])
    doc = "import Decision\nopen Lightcone.Decision\n" + generate(name, rows, best, gap)
    path = Path("build/proofs/Control.lean")
    path.write_text(doc)
    result = subprocess.run(
        [os.environ.get("LEAN", "lean"), str(path)],
        env=dict(os.environ, LEAN_PATH="build/proofs"),
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
    )
    if (
        result.returncode == 0
        or "decide" not in result.stdout
        or "false" not in result.stdout.lower()
    ):
        raise ArithmeticError(result.stdout[:700] or "unexpected success")
    print("Kernel rejected the altered lower endpoint.")
    path.unlink()


if __name__ == "__main__":
    run()
