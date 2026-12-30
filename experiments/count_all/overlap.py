"""python experiments/count_all/overlap.py

What needs no search: how many tested entries of iso-octane are in n-heptane too, and that the 25 suspect lines of n-heptane are 25
entries of one line each. The definitions are in README.md."""
import json
import sys
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from run import SUSPECT, options, paths  # noqa: E402

from chemcert.balance_check import load  # noqa: E402


def problem(key):
    reading = options(key)
    return load(*paths(key)[:2], reading.get("duplicates"), reading.get("repair_columns", False))


def lines_of(entry):
    return [int(line) for line in entry.name.split(":")[0].split("+")]


def printed(rate):
    return None if rate is None else tuple((x.value, x.unit) for x in (rate.a, rate.n, rate.e))


def keys(p):
    """For each tested entry: its equations, and its equations with the printed parameters; one item per line of the file."""
    lines, equations, full = {r.line: r for r in p.mechanism.reactions}, [], []
    for entry in p.entries:
        members = [lines[k] for k in lines_of(entry)]
        written = [(tuple(sorted(r.left.items())), tuple(sorted(r.right.items())), r.collider) for r in members]
        rates = [(equation, printed(r.forward), printed(r.reverse)) for equation, r in zip(written, members)]
        equations.append(frozenset(Counter(written).items()))
        full.append(frozenset(Counter(rates).items()))
    return equations, full


def overlap():
    small, large = problem("heptane"), problem("isooctane")
    if small.mechanism.energy_unit != large.mechanism.energy_unit:
        raise SystemExit("the files give E in different units")
    (equations, full), (large_equations, large_full) = keys(small), keys(large)
    equations, full = set(equations), set(full)
    return {"isooctane_entries": len(large.entries), "heptane_entries": len(small.entries),
            "same_equation": sum(k in equations for k in large_equations),
            "same_equation_and_parameters": sum(k in full for k in large_full)}


def suspect():
    entries = [lines_of(entry) for entry in problem("heptane").entries]
    return {"lines": SUSPECT, "entries_of_one_line": sum([line] in entries for line in SUSPECT)}


if __name__ == "__main__":
    print(json.dumps({"overlap": overlap(), "suspect": suspect()}, indent=1))
