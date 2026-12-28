"""The tables of notes/survey.md and the CSV files are what experiments/survey1/table.py makes from the stored results."""
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).parents[1]
CODE = """
import sys
sys.path.insert(0, "experiments/survey1")
import table
text = table.NOTE.read_text(encoding="utf-8")
assert all(text.count(f"<!-- table {name} -->") == 1 for name in table.tables()), "a table is missing"
assert table.filled(text) == text, "a table differs from the results"
assert (table.RESULTS / "survey.csv").read_text(encoding="utf-8") == table.survey_csv()
assert (table.RESULTS / "unbalanced.csv").read_text(encoding="utf-8") == table.unbalanced_csv()
results, balance, cantera = table.load()
assert set(results) == set(cantera) == set(table.MECHANISMS)
for key, result in results.items():
    # two separate counts: ours from the thermo cards as we read them, the other from Cantera's species
    assert len(result["elements"]["unbalanced"]) == len(cantera[key]["unbalanced"]), key
"""
BOUNDS = """
import sys
from fractions import Fraction
sys.path.insert(0, "experiments/survey1")
import table
from chemcert import outward

def rows(text):
    return [[cell.strip() for cell in line.split("|")[1:-1]] for line in text.splitlines()[2:]]

results, balance, _ = table.load()
wrong, compared = [], 0
def compare(printed, low, *where):
    global compared
    compared += 1
    if Fraction(printed) > low:
        wrong.append((*where, printed))

for name in table.RANGES:
    lows = {(r["name"], f"`{e['direction']}`", " + ".join(e["channels"]), e["class"] == "PLOG"): Fraction(e["low"])
            for r in results.values() for e in r["collision"][name]["exceeding"]}
    for cell, *row, size, T, P in rows(table.plog_findings_table(results, name)):
        compare(size, lows[cell.split(" [")[0], *row, True], cell, *row)
    for cell, *row, _, size, T in rows(table.findings_table(results, name)):
        if size:
            compare(size, lows[cell.split(" [")[0], *row, False], cell, *row)
ranges = {(r["name"], name): c["total"]["REFUTED only as a sum"] for r in results.values() for name, c in r["collision"].items()}
for name, T_range, pair, kind, _, factors, low, high, *_ in rows(table.only_total_table(results)):
    for f in factors.split(", "):
        [e] = [e for e in ranges[name, T_range][f] if (e["direction"], e["class"]) == (pair, kind)]
        compare(low, Fraction(e["low"]), name, pair)
        assert Fraction(high) >= Fraction(e["largest single, at most"]), (name, pair, high)
        assert Fraction(low) > int(f) >= Fraction(high), (name, pair, f)
for row, r in zip(rows(table.thermo_table(results)), results.values(), strict=True):
    compare(row[-1].split()[0], Fraction(str(r["thermo"]["largest g/RT jumps"][0][1])), row[0], "g/RT")
for row, b in zip(rows(table.balance_table(results, balance)), balance.values(), strict=True):
    for cell, w in zip(row[-4:], b["whole range"].values(), strict=True):
        compare(cell.split(", ")[1], Fraction(outward.below(outward.exp(w["size"][0]), ".15g")), row[0], "kf/kr")
assert compared > 100, compared
assert not wrong, wrong
"""


def test_the_note_shows_the_stored_results():
    done = subprocess.run([sys.executable, "-c", CODE], cwd=ROOT, capture_output=True, text=True)
    assert done.returncode == 0, done.stderr


def test_no_printed_bound_is_above_the_stored_one():
    done = subprocess.run([sys.executable, "-c", BOUNDS], cwd=ROOT, capture_output=True, text=True)
    assert done.returncode == 0, done.stderr
