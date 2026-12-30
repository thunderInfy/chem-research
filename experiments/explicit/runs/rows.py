#!/usr/bin/env python3
"""Writes rows.csv of a run from its log, and tests the log on the way: one row per orbit of the certificate, one key (the one in output.txt),
every checksum right.

    python3 rows.py fcc-14 LOG         # the logs are not in git; their sizes and sha256 are in README.md

Only Python's standard library and no code of the checker. The floats are ROUNDED to nearest, so they are no bounds. The exact fractions and
the density of each cell are in the log. The energies and norms are those of (8) in notes/explicit-trial-state.md, of one spin and one k_0:
level + second + fourth is above the mean of Tr H P over the cell of k_0, rest is 2 c_w theta."""
import csv
import hashlib
import json
import math
import re
import sys
from fractions import Fraction as Fr
from pathlib import Path

A2 = {"fcc-helium": 7.4**2, "hcp-helium": 27.38}                             # a^2 in bohr^2; one scaled unit is 4 pi^2 / a^2 Ry
HEAD = ["orbit", "k_0 (steps of the grid)", "size", "waves", "level [Ry, rounded]", "2nd order [Ry, rounded]", "4th order [Ry, rounded]", "rest of the density, scaled [rounded]",
        "CPU s"]


def seal(row):
    return hashlib.sha256(json.dumps(row, sort_keys=True).encode()).hexdigest()[:16]


def need(condition, message):
    if not condition:
        raise SystemExit(message)


def main(folder, log):
    folder = Path(folder)
    certificate = json.loads((folder / "certificate.json").read_text())
    keys = set(re.findall(r"^key ([0-9a-f]{64})$", (folder / "output.txt").read_text(), re.M))
    unit, rows = 4 * math.pi**2 / A2[certificate["model"]], {}
    for line in Path(log).read_text().splitlines():
        row = json.loads(line)
        need(row.pop("seal") == seal(row), "a checksum is wrong")
        need({row["key"]} == keys, "another key than in output.txt")
        need(row["task"] not in rows, "two rows for one orbit")
        rows[row["task"]] = row
    need(sorted(rows) == list(range(len(certificate["orbits"]))), "not one row per orbit")
    with open(folder / "rows.csv", "w", newline="") as f:
        out = csv.writer(f, lineterminator="\n")
        out.writerow(HEAD)
        for i, orbit in enumerate(certificate["orbits"]):
            x = rows[i]["out"]
            need(x["n"] == orbit["n"], "a row of another orbit")
            value = {name: float(Fr(x[name])) for name in ("level", "second", "fourth", "rest")}
            out.writerow([i, " ".join(map(str, x["n"])), orbit["size"], x["waves"], f"{value['level'] * unit:.12f}", f"{value['second'] * unit:.6e}",
                          f"{value['fourth'] * unit:.6e}", f"{value['rest']:.6e}", f"{rows[i]['cpu_ms'] / 1000:.1f}"])
    print(f"{len(rows)} rows, one key, checksums right; CPU {sum(r['cpu_ms'] for r in rows.values()) / 1000:.0f} s, peak memory {max(r['memory_mb'] for r in rows.values())} MB")


if __name__ == "__main__":
    main(*sys.argv[1:])
