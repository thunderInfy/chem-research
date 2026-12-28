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


def test_the_note_shows_the_stored_results():
    done = subprocess.run([sys.executable, "-c", CODE], cwd=ROOT, capture_output=True, text=True)
    assert done.returncode == 0, done.stderr
