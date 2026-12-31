#!/usr/bin/env python3
"""Writes rows.csv from the log of the run in one go, and tests the log on the way: 338 rows, one per task, one key, every checksum right.
With the log of the older run in ../hcp-21-21-13 as well, it also compares the result of every task, exactly.

    python3 rows.py run.log [older.log]     # the logs are not in git; their sha256 and sizes are below and in the README files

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
CERTIFICATE = HERE.parent / "hcp-21-21-13" / "hcp.json"
THIS = {"sha256": "615a03dde7b78203d5e4676e44a4d74380da965becc19e24b1c9cf8dbb128a93", "bytes": 28274504, "key": "3f03a1022e1b00669350d7cc61ebdcbb63ceb792cda5e464df31dcfabba1cc4b"}
OLDER = {"sha256": "56cf5842ad65c3bcc5f9285d8caab4d6ea58b9be654b2ea6a8dfdde8cea38ddc", "bytes": 28274335,
         "key": "f1bc6a74106459260a148da32c7229d57d903b419bc145283881967dcba2a8df"}
UNIT = 4 * math.pi**2 / 27.38                    # one scaled unit in Ry, a^2 = 27.38 bohr^2
HEAD = ["task", "k (units of 1/21 1/21 1/13)", "weight", "l [Ry, rounded]", "ubar [Ry, rounded]", "ubar - l [Ry, rounded]", "CPU s"]


def seal(row):
    return hashlib.sha256(json.dumps(row, sort_keys=True).encode()).hexdigest()[:16]


def need(condition, message):
    if not condition:
        raise SystemExit(message)


def read(path, known, orbits):
    """{task: row}, after the tests of the log."""
    data = Path(path).read_bytes()
    need((hashlib.sha256(data).hexdigest(), len(data)) == (known["sha256"], known["bytes"]), f"{path} is not the log of that run")
    rows = [json.loads(line) for line in data.splitlines()]
    for row in rows:
        need(row.pop("seal") == seal(row) and row["key"] == known["key"], f"checksum or key of {row['task']}")
    count = Counter(tuple(row["task"]) for row in rows)
    wanted = {("pair", "low"), ("pair", "high")} | {("k", i) for i in range(len(orbits))}
    need(len(rows) == 338 and set(count) == wanted and set(count.values()) == {1}, "not one row per task")
    print(f"{len(rows)} rows, one per task, one key, all checksums right; {sum(row['cpu_ms'] for row in rows) / 1000:.3f} CPU s")
    return {tuple(row["task"]): row for row in rows}


def write(rows, orbits):
    with open(HERE / "rows.csv", "w", newline="") as file:
        out = csv.writer(file, lineterminator="\n")
        out.writerow(HEAD)
        for name in ("low", "high"):
            out.writerow([f"pair {name}", "", "", "", "", "", f"{rows['pair', name]['cpu_ms'] / 1000:.3f}"])
        for i, (n, weight) in enumerate(orbits):
            row = rows["k", i]
            l, ubar = Fr(row["out"]["l"]), Fr(row["out"]["ubar"])
            need(row["out"]["n"] == n and l <= ubar, f"row k {i}")
            out.writerow([f"k {i}", " ".join(map(str, n)), weight, f"{float(l) * UNIT:.12f}", f"{float(ubar) * UNIT:.12f}",
                          f"{float(ubar - l) * UNIT:.2e}", f"{row['cpu_ms'] / 1000:.3f}"])


def main(path, older=None):
    orbits = json.loads(CERTIFICATE.read_text())["orbits"]
    rows = read(path, THIS, orbits)
    write(rows, orbits)
    if older:
        before = read(older, OLDER, orbits)
        different = [task for task in rows if rows[task]["out"] != before[task]["out"]]
        need(not different, f"other results than in the older run: {different}")
        print(f"the same result, exactly, for {len(rows)} of {len(rows)} tasks in both logs")


if __name__ == "__main__":
    main(*sys.argv[1:])
