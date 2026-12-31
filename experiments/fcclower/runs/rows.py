#!/usr/bin/env python3
"""Writes rows.csv of a run from its log, and tests the log on the way: one row per orbit of the certificate with the parameters in it, the two
rows of (3)', one key, every checksum right.

    python3 rows.py ../certificates/helium-26.json LOG helium-26       # the log is not in git; its size and sha256 are in README.md

Only Python's standard library and no code of the checker. l is rounded DOWN and Lambda UP to 15 decimals, so 2<l> of this table is still a lower
bound, given the log. The exact fractions and the density of each orbit are in the log."""
import csv
import hashlib
import json
import sys
from fractions import Fraction as Fr
from pathlib import Path

HEAD = ["orbit", "26 k", "size", "l [Ry, down]", "Lambda [Ry, up]", "slack of (S) at eta^2", "slack at 0", "slack at 0, common mu", "CPU s"]


def seal(row):
    return hashlib.sha256(json.dumps(row, sort_keys=True).encode()).hexdigest()[:16]


def need(condition, message):
    if not condition:
        raise SystemExit(message)


def decimal(x, up=False, n=15):
    """x with n decimals, rounded down or up."""
    y = x * 10**n
    y = -(-y.numerator // y.denominator) if up else y.numerator // y.denominator
    return f"{'-' * (y < 0)}{abs(y) // 10**n}.{abs(y) % 10**n:0{n}d}"


def main(certificate, log, folder):
    proof = json.loads(Path(certificate).read_text())["proof"]
    exact = lambda d: {name: str(Fr(x)) for name, x in d.items()}
    tasks = [["kinetic", str(Fr(row["a"]))] for row in proof["kinetic"]]
    tasks += [["k", {"j": o["j"], "strip": exact(o["strip"]), "energy": {"mu": str(Fr(proof["mu"])), **exact(o["energy"])}}] for o in proof["orbits"]]
    rows, keys = {}, set()
    for line in Path(log).read_text().splitlines():
        row = json.loads(line)
        need(row.pop("seal") == seal(row), "a checksum is wrong")
        name = json.dumps(row["task"], sort_keys=True)
        need(name not in rows, "two rows for one task")
        rows[name] = row
        keys.add(row["key"])
    names = [json.dumps(t, sort_keys=True) for t in tasks]
    need(set(rows) == set(names) and len(names) == len(set(names)), "the rows are not those of the certificate")
    need(len(keys) == 1, "more than one key")
    with open(Path(folder) / "rows.csv", "w", newline="") as f:
        out = csv.writer(f, lineterminator="\n")
        out.writerow(HEAD)
        for i, (orbit, name) in enumerate(zip(proof["orbits"], names[len(proof["kinetic"]):])):
            x = rows[name]["out"]
            out.writerow([i, " ".join(map(str, orbit["j"])), orbit["size"], decimal(Fr(x["l"])), decimal(Fr(x["top"]), up=True), *x["slack"],
                          f"{rows[name]['cpu_s']:.2f}"])
    print(f"key {keys.pop()}\n{len(rows)} rows, one key, checksums right; CPU {sum(r['cpu_s'] for r in rows.values()):.0f} s, "
          f"peak memory {max(r['memory_gb'] for r in rows.values())} GB; {', '.join({r['versions'] for r in rows.values()})}")


if __name__ == "__main__":
    main(*sys.argv[1:])
