#!/usr/bin/env python3
"""Writes rows.csv from the log of the run, and tests the log on the way: 338 rows, one per task, one key, every checksum right.

    python3 rows.py run.log        # the log is not in git; its sha256 and size are below and in README.md

Only Python's standard library and no code of the checker. The floats in rows.csv are ROUNDED to nearest (l and ubar 12 decimals,
ubar - l three digits), so they are no bounds. The exact fractions are in the log."""
import csv
import hashlib
import json
import math
import sys
from collections import Counter
from fractions import Fraction as Fr
from pathlib import Path

HERE = Path(__file__).resolve().parent
LOG_SHA256, LOG_BYTES = "56cf5842ad65c3bcc5f9285d8caab4d6ea58b9be654b2ea6a8dfdde8cea38ddc", 28274335
KEY = "f1bc6a74106459260a148da32c7229d57d903b419bc145283881967dcba2a8df"
UNIT = 4 * math.pi**2 / 27.38                    # one scaled unit in Ry, a^2 = 27.38 bohr^2
HEAD = ["task", "k (units of 1/21 1/21 1/13)", "weight", "l [Ry, rounded]", "ubar [Ry, rounded]", "ubar - l [Ry, rounded]", "CPU s"]


def seal(row):
    return hashlib.sha256(json.dumps(row, sort_keys=True).encode()).hexdigest()[:16]


def need(condition, message):
    if not condition:
        raise SystemExit(message)


def read(path):
    """{task: row} and the orbits of the certificate, after the tests of the log."""
    data = Path(path).read_bytes()
    need((hashlib.sha256(data).hexdigest(), len(data)) == (LOG_SHA256, LOG_BYTES), "not the log of this run")
    rows = [json.loads(line) for line in data.splitlines()]
    for row in rows:
        need(row.pop("seal") == seal(row) and row["key"] == KEY, f"checksum or key of {row['task']}")
    orbits = json.loads((HERE / "hcp.json").read_text())["orbits"]
    count = Counter(tuple(row["task"]) for row in rows)
    wanted = {("pair", "low"), ("pair", "high")} | {("k", i) for i in range(len(orbits))}
    need(len(rows) == 338 and set(count) == wanted and set(count.values()) == {1}, "not one row per task")
    return {tuple(row["task"]): row for row in rows}, orbits


def main(path):
    rows, orbits = read(path)
    with open(HERE / "rows.csv", "w", newline="") as file:
        out = csv.writer(file, lineterminator="\n")
        out.writerow(HEAD)
        for name in ("low", "high"):
            cpu = rows["pair", name]["cpu_ms"] / 1000
            out.writerow([f"pair {name}", "", "", "", "", "", f"{cpu:.3f}"])
        for i, (n, weight) in enumerate(orbits):
            row = rows["k", i]
            l, ubar, cpu = Fr(row["out"]["l"]), Fr(row["out"]["ubar"]), row["cpu_ms"] / 1000
            need(row["out"]["n"] == n and l <= ubar, f"row k {i}")
            out.writerow([f"k {i}", " ".join(map(str, n)), weight, f"{float(l) * UNIT:.12f}", f"{float(ubar) * UNIT:.12f}",
                          f"{float(ubar - l) * UNIT:.2e}", f"{cpu:.3f}"])
    total = sum(row["cpu_ms"] for row in rows.values()) / 1000
    print(f"{len(rows)} rows, one per task, one key, all checksums right; {total:.3f} CPU s")


if __name__ == "__main__":
    main(sys.argv[1])
