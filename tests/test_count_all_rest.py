"""The iso-octane entries that experiments/count_all/rest.py counts on are the full file without the equations tested in n-heptane.
Runs on the files of tools/fetch.py; skipped when they are not in cache/."""
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).parents[1]
CODE = """
import sys
sys.path.insert(0, "experiments/count_all")
import rest
from overlap import lines_of, options, paths, problem
from chemcert.balance_check import LEFT_OUT, load

small, full = problem("heptane"), problem("isooctane")
rest.add()
key, temperatures, lines = rest.run.RUNS[rest.REST]
assert (key, temperatures) == ("isooctane", (1000,))
reading = options(key)
left = load(*paths(key)[:2], reading.get("duplicates"), reading.get("repair_columns", False), lines)

# The comparison is written again here, on the lines and not by overlap.keys().
def equations(p):
    side = lambda d: tuple(sorted(d.items()))
    printed = {r.line: (side(r.left), side(r.right), r.collider) for r in p.mechanism.reactions}
    return {e.name: tuple(sorted((printed[k] for k in lines_of(e)), key=repr)) for e in p.entries}

known = set(equations(small).values())
wanted = [name for name, written in equations(full).items() if written not in known]
assert len(wanted) == 1793 and len(full.entries) - len(wanted) == 1270
assert [e.name for e in left.entries] == wanted

def ends(p, name):  # the numbers that the count uses, in both modes
    return [[(f.p.str(60), f.q, f.r, f.sums) for f in modes[p.index[name]]] for modes in p.ends.values()]

for name in wanted:
    a, b = full.entries[full.index[name]], left.entries[left.index[name]]
    assert a.nu == b.nu and ends(full, name) == ends(left, name), name

# Nothing else is excluded, and every other exclusion is the same.
assert [x for x in left.excluded if x[2] != LEFT_OUT] == full.excluded
assert sorted(x[0] for x in left.excluded if x[2] == LEFT_OUT) == lines

# No reaction is in both sets, not reversed and not with other multiples either: the lower bounds add.
def direction(nu):
    first = nu[min(nu)]
    return frozenset((name, value / first) for name, value in nu.items())

assert not {direction(e.nu) for e in small.entries} & {direction(e.nu) for e in left.entries}
"""


def test_what_is_left_is_the_full_file_without_the_shared_equations():
    needed = "heptane", "isooctane"
    sys.path.insert(0, str(ROOT / "experiments" / "survey1"))
    try:
        from mechanisms import paths
        missing = [path.name for key in needed for path in paths(key)[:2] if not path.is_file()]
    finally:
        sys.path.pop(0)
    if missing:
        pytest.skip(f"cache/ lacks {', '.join(missing)}")
    done = subprocess.run([sys.executable, "-c", CODE], cwd=ROOT, capture_output=True, text=True, timeout=600)
    assert done.returncode == 0, done.stderr
