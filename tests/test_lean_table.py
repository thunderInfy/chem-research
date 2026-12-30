"""The table of notes/h2-well-depth.md, section 2, and its copy in lean/H2Depth/Table.lean: the same distances, bounds and constant.
No Lean is needed. Whether the Lean files build is tested by .github/workflows/lean.yml."""
import re
from fractions import Fraction as F
from pathlib import Path

import pytest

ROOT = Path(__file__).parents[1]
NOTE = (ROOT / "notes" / "h2-well-depth.md").read_text()
LEAN = (ROOT / "lean" / "H2Depth" / "Table.lean").read_text()
ROWS = 21                                                                     # a new distance changes this number, on purpose


def number(text):
    return F(text.replace("−", "-"))


def distance(cell):
    """R in the first column: a plain decimal, with or without the remark "(new)"."""
    return F(re.fullmatch(r"(\d+(?:\.\d+)?)(?: \(new\))?", cell)[1])


def from_note(text):
    """(rows, constant) of section 2: the only bold number in the last column is the smallest chord."""
    section = text.split("\n## 2. ")[1].split("\n## ")[0]
    table = section.split("| E₀(R) ≥ |")[1].split("\n\n")[0].splitlines()[2:]
    cells = [[cell.strip() for cell in line.strip("|").split("|")] for line in table]
    bold, = [row[5].strip("*") for row in cells if row[5].startswith("**")]
    chords = [number(row[5].strip("*")) for row in cells if row[5]]
    assert len(chords) == len(cells) - 1 and number(bold) == min(chords)
    return [(distance(row[0]), number(row[4])) for row in cells], number(bold)


def from_lean(text):
    """(rows, constant) of `table` and `table_chordsAbove`. The theorems must state the same constant and the two end rows."""
    text = re.sub(r"--.*", "", re.sub(r"/-.*?-/", "", text, flags=re.S))
    body = re.search(r"^def table : List \(ℚ × ℚ\) :=\s*\[(.*?)\]", text, re.M | re.S)[1]
    pair = r"\((\d+(?:/\d+)?), (-\d+)/10\^9\)"
    assert re.fullmatch(rf"\s*{pair}(?:,\s*{pair})*\s*", body), "something in `table` is not a row"
    rows = [(F(R), F(int(L), 10**9)) for R, L in re.findall(pair, body)]
    constant = F(int(re.search(r"theorem table_chordsAbove : ChordsAbove \((-\d+)/10\^9\) table\b", text)[1]), 10**9)
    for name in ("lower_bound_of_table", "lower_bound_of_energy"):
        statement = re.search(rf"theorem {name}\b(.*?):= by", text, re.S)[1]
        assert F(re.search(r"0 < R → (-[\d.]+) ≤ \S+(?: t v)? R\s*$", statement)[1]) == constant, name
    statement = re.search(r"theorem lower_bound_of_table\b(.*?):= by", text, re.S)[1]
    left = re.search(r"R ≤ (\d+/\d+) → (-[\d.]+) ≤ E R", statement).groups()
    right = re.search(r"(\d+) ≤ R → (-[\d.]+) ≤ E R", statement).groups()
    assert (tuple(map(F, left)), tuple(map(F, right))) == (rows[0], rows[-1])
    assert F(re.search(r"theorem depth_le\b.*?≤ (0\.\d+) := by", text, re.S)[1]) == -1 - constant
    return rows, constant


def compare(note, lean):
    (rows, constant), (lean_rows, lean_constant) = from_note(note), from_lean(lean)
    assert len(rows) == ROWS and len(lean_rows) == ROWS
    assert rows == lean_rows
    assert constant == lean_constant


def test_the_two_tables_agree():
    compare(NOTE, LEAN)
    assert f"≤ D_e ≤ {float(-1 - from_note(NOTE)[1]):.9f} hartree" in NOTE


def swap(text, old, new):
    assert text.count(old) >= 1, old
    return text.replace(old, new, 1)


ROW = "| 5 | P5 | 0.28 | 186 | −1.163376296 | −1.173163686 |\n"


@pytest.mark.parametrize("note, lean", [
    (NOTE, swap(LEAN, "(5, -1163376296/10^9)", "(5, -1163376295/10^9)")),
    (NOTE, swap(LEAN, "(27/20, ", "(28/20, ")),
    (NOTE, swap(LEAN, "ChordsAbove (-1174564753/10^9)", "ChordsAbove (-1174564754/10^9)")),
    (NOTE, swap(LEAN, "0 < R → -1.174564753 ≤ E R", "0 < R → -1.174564754 ≤ E R")),
    (NOTE, swap(LEAN, "≤ 0.174564753", "≤ 0.174564754")),
    (NOTE, swap(LEAN, "(5, -1163376296/10^9),", "")),
    (NOTE, swap(LEAN, "(5, -1163376296/10^9),", "-- (5, -1163376296/10^9),\n")),
    (NOTE, swap(LEAN, "def table :", "def tables :")),
    (swap(NOTE, "| −1.163376296 |", "| −1.163376297 |"), LEAN),
    (swap(NOTE, "**−1.174564753**", "**−1.174564752**"), LEAN),
    (swap(NOTE, "| 1.375 (new) |", "| 1.376 (new) |"), LEAN),
    (swap(NOTE, "| 1.375 (new) |", "| 1.375 (old 1.37) |"), LEAN),
    (swap(NOTE, ROW, ""), LEAN),
    (swap(NOTE, ROW, ROW + "| 5.5 | P5 | 0.2 | 186 | −1.163 | −1.172 |\n"), LEAN),
    (swap(NOTE, "| E₀(R) ≥ |", "| energy ≥ |"), LEAN),
    (swap(NOTE, ROW, ""), swap(LEAN, "(5, -1163376296/10^9),", "")),
], ids=["lean bound", "lean distance", "lean constant", "lean theorem", "lean depth", "lean row missing", "lean row in a comment",
        "no lean table", "note bound", "note constant", "note distance", "note remark", "note row missing", "note row added", "no note table", "row missing in both"])
def test_a_difference_is_noticed(note, lean):
    with pytest.raises((AssertionError, IndexError, TypeError, ValueError)):
        compare(note, lean)
