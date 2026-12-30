"""The tables of notes/count-survey.md are what experiments/count_all/table.py makes from results.json, and the values copied from
notes/detailed-balance.md are those of its table."""
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).parents[1]
CODE = """
import json, sys
sys.path.insert(0, "experiments/count_all")
import table  # first: collect puts experiments/survey1 on the path, which has another table.py
import collect
text = table.NOTE.read_text(encoding="utf-8")
assert table.filled(text) == text, "a table differs from results.json"
results = json.loads((table.HERE / "results.json").read_text(encoding="utf-8"))
mechanisms = results["mechanisms"]
for key, bounds in collect.earlier().items():
    assert mechanisms[key]["bounds"] == bounds, f"{key} differs from detailed-balance.md"
for key, m in mechanisms.items():
    assert m["lines"] - m["lines_tested"] == sum(m["not_tested"].values()), key
    for mode in collect.MODES:
        assert len(m["bounds"][mode]) == 12
        for case, bounds in m["bounds"][mode].items():
            assert bounds is None or 0 <= bounds[0] <= bounds[1] <= m["entries"], (key, mode, case)
rest, full, small = results["isooctane_rest"], mechanisms["isooctane"], mechanisms["heptane"]
assert rest["entries"] == full["entries"] - results["overlap"]["same_equation"] == 1793
for mode in collect.MODES:
    assert set(rest["bounds"][mode]) == {"1000 2", "1000 10", "1000 1000"}
    for case, (lower, upper) in rest["bounds"][mode].items():
        assert 0 <= lower <= upper and lower <= full["bounds"][mode][case][1], (mode, case)  # leaving out entries never raises N
        assert rest["lower_with_heptane"][mode][case] == lower + small["bounds"][mode][case][0], (mode, case)
"""


def test_the_note_has_the_numbers_of_the_results():
    done = subprocess.run([sys.executable, "-c", CODE], cwd=ROOT, capture_output=True, text=True, timeout=60)
    assert done.returncode == 0, done.stderr
