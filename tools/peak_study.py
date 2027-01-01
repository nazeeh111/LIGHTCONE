"""Stream frequency envelopes, compare each reported value, and rerun selected complete rows."""

import argparse
import json
from fractions import Fraction as Q
from pathlib import Path

import numpy as np

from lightcone import CosineSurface, PortPencil
from lightcone.meter import Meter
from tools.verify_robust import digest
from tools.verify_surface import exact_query


def run(study, doc, n):
    if (
        not 101 <= n <= 1048576
        or doc["binding"] != study["binding"]
        or doc["band_ghz"] != ["25", "35"]
    ):
        raise ValueError("invalid range or study")
    timer = Meter()
    s = CosineSurface(doc)
    pencil = PortPencil.read(study["model"])
    g, t = np.linspace(25, 35, n), np.linspace(0, 1, n)
    prepare = timer.read()
    timer.reset()
    peaks, columns = s.peaks(g, t)
    scan = timer.read()
    print("scan", n, n * n, scan, flush=True)
    timer.reset()
    winner = int(peaks.argmin())
    if columns.min() < 0 or columns.max() >= n or not np.isfinite(peaks).all():
        raise ArithmeticError("invalid frequency reduction")
    cross = s.power(g[columns], t)
    discrepancy = float(np.max(abs(cross - peaks)))
    if discrepancy > 1e-11:
        raise ArithmeticError("peak at claimed position differs from separate evaluation")
    rows = np.unique(
        np.r_[
            np.linspace(0, n - 1, 11, dtype=int), max(winner - 1, 0), winner, min(winner + 1, n - 1)
        ]
    )
    dense = np.concatenate(
        [s.sweep(x, t[rows]) for x in np.array_split(g, (n + 8191) // 8192)], axis=1
    )
    if np.max(abs(dense.max(axis=1) - peaks[rows])) > 1e-11:
        raise ArithmeticError("independent dense rows have a larger maximum")
    records = []
    for j in rows:
        i = int(columns[j])
        ghz = 25 + Q(i * 10, n - 1)
        strength = Q(int(j), n - 1)
        interval = exact_query(doc, str(ghz), str(strength))["power"]
        lo, hi = map(Q, interval)
        bare = float(pencil.power(float(ghz), float(strength)))
        if not float(lo) - 1e-10 <= bare <= float(hi) + 1e-10:
            raise ArithmeticError("disagreement with direct pencil evaluation")
        records.append(
            dict(
                index=int(j),
                column=i,
                ghz=str(ghz),
                strength=str(strength),
                peak=float(peaks[j]),
                pencil=bare,
                projected_interval=interval,
            )
        )
    return dict(
        schema="lightcone.sampled-envelope/1",
        grid=doc["grid"],
        surface_sha256=digest(doc),
        binding=doc["binding"],
        count=n,
        pairs=n * n,
        hypothetical_binary64_bytes=8 * n * n,
        returned_bytes=peaks.nbytes + columns.nbytes,
        sampled_best=winner,
        controls=records,
        direct_values=n,
        full_rows=len(rows),
        maximum_point_discrepancy=discrepancy,
        prepare=prepare,
        scan=scan,
        control_cost=timer.read(),
    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("study", type=Path)
    p.add_argument("surface", type=Path)
    p.add_argument("--save", type=Path, required=True)
    p.add_argument("--count", type=int, default=100001)
    args = p.parse_args()
    if args.save.exists():
        p.error("choose a fresh output")
    item = run(json.loads(args.study.read_text()), json.loads(args.surface.read_text()), args.count)
    with args.save.open("x") as out:
        out.write(json.dumps(item, indent=2, allow_nan=False) + "\n")
    print(next(row for row in item["controls"] if row["index"] == item["sampled_best"]))


if __name__ == "__main__":
    main()
