"""The comparison of standard methods with the proven two-electron intervals, experiments/twoel_methods. No PySCF needed.

`compare.py` is not trusted here where it matters: the errors and verdicts of tables.md are recomputed below with integers in nHa."""
import importlib.util
import json
import re
from fractions import Fraction
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
DIR = ROOT / "experiments" / "twoel_methods"
SPEC = importlib.util.spec_from_file_location("twoel_methods_compare", DIR / "compare.py")
compare = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(compare)

RESULTS, EXACT = compare.load()
ENERGIES = compare.printed(RESULTS)
TABLES = (DIR / "tables.md").read_text(encoding="utf-8")
# the list fixed before the run, written out again
SYSTEMS = ["H", "He", "Li+", "H2"]
METHODS = ["HF", "MP2", "FCI", "SVWN5", "PBE", "BLYP", "B3LYP", "PBE0", "r2SCAN"]
BASES = ["cc-pVDZ", "cc-pVTZ", "cc-pVQZ", "cc-pV5Z", "aug-cc-pVDZ", "aug-cc-pVTZ", "aug-cc-pVQZ", "aug-cc-pV5Z"]
MISSING = {("Li+", method, "aug-cc-pV5Z") for method in METHODS}


def nano(text):
    """A decimal string with 9 places as an integer."""
    assert re.fullmatch(r"-?\d+\.\d{9}", text), text
    return int(text.replace(".", ""))


ENDS = {system: tuple(map(nano, pair)) for system, pair in json.loads((DIR / "intervals.json").read_text()).items()}


def judged(number, low, high):
    """The error interval in nHa and the verdict, without compare.py."""
    worst, best = number - high, number - low
    if -1_600_000 <= worst and best <= 1_600_000:
        return worst, best, "VERIFIED"
    return worst, best, "REFUTED" if best < -1_600_000 or worst > 1_600_000 else "UNKNOWN"


def cells(heading):
    """The rows of one table of tables.md."""
    part = TABLES.split(f"\n## {heading}\n")[1].split("\n## ")[0]
    return [[cell.strip() for cell in line.strip("|").split("|")] for line in part.splitlines() if line.startswith("| ")][1:]


def ends(cell):
    return [int(Fraction(x) * 1_000_000) for x in cell.strip("[]").split(", ")]


@pytest.mark.parametrize("system", ["He", "Li+", "H2"])
def test_ends_are_those_of_the_checkers(system):
    assert compare.run_checker(system) == json.loads((DIR / "intervals.json").read_text())[system]


def test_every_combination_has_a_row():
    keys = [(c["system"], method, c["basis"]) for c in RESULTS["combinations"] for method in c["rows"]]
    assert sorted(keys) == sorted((s, m, b) for s in SYSTEMS for m in METHODS for b in BASES) and len(keys) == 288
    failed = {key for key, text in ENERGIES.items() if text is None}
    assert failed == MISSING
    assert all("BasisNotFound" in c["rows"][m]["failed"] for c in RESULTS["combinations"] for m in METHODS
               if (c["system"], m, c["basis"]) in MISSING)


@pytest.mark.parametrize("system", ["He", "Li+", "H2"])
def test_errors_and_verdicts(system):
    rows = cells(system)
    assert [(row[0], row[1]) for row in rows] == [(m, b) for m in METHODS for b in BASES]
    for method, basis, text, wrong, verdict, _ in rows:
        if (system, method, basis) in MISSING:
            assert text == "failed"
            continue
        assert text == ENERGIES[system, method, basis]
        worst, best, expected = judged(nano(text), *ENDS[system])
        assert verdict == expected
        low, high = ends(wrong)
        assert low <= worst < low + 1000 and high - 1000 < best <= high  # rounded outwards to 0.001 mHa


def test_binding_energies():
    rows = cells("D = 2 E(H) − E(H2)")
    assert [(row[0], row[1]) for row in rows] == [(m, b) for m in METHODS for b in BASES]
    low, high = ENDS["H2"]
    for method, basis, D, wrong, verdict, *_ in rows:
        number = 2 * nano(ENERGIES["H", method, basis]) - nano(ENERGIES["H2", method, basis])
        assert nano(D) == number
        worst, best, expected = judged(number, -1_000_000_000 - high, -1_000_000_000 - low)
        assert verdict == expected
        assert ends(wrong)[0] <= worst and best <= ends(wrong)[1]


def test_fci_is_not_below_the_lower_bound():
    """Variational, so also a test of our intervals. The theorem is about exact integrals and a converged calculation, and PySCF has
    neither. We allow 1 microhartree for both errors and the rounding to nine decimals: a chosen margin, not a proven error bound."""
    seen = [(system, basis) for system in ENDS for basis in BASES if ENERGIES[system, "FCI", basis] is not None]
    assert len(seen) == 23
    assert all(nano(ENERGIES[system, "FCI", basis]) >= ENDS[system][0] - 1000 for system, basis in seen)
    assert compare.below_the_bound(ENERGIES, EXACT) == []
    for energy, found in (("-2.903760580", []), ("-2.903760581", [("He", "FCI", "cc-pV5Z")])):       # the bound is -2.903759580
        assert compare.below_the_bound({**ENERGIES, ("He", "FCI", "cc-pV5Z"): energy}, EXACT) == found


def test_fci_is_ccsd_and_below_hf():
    seen = 0
    for c in RESULTS["combinations"]:
        rows = c["rows"]
        if "raw" not in rows["FCI"]:
            continue
        assert rows["FCI"]["raw"] <= rows["HF"]["raw"] + 1e-9
        if "ccsd" in rows["FCI"]:
            assert abs(rows["FCI"]["raw"] - rows["FCI"]["ccsd"]) < 1e-8
            seen += 1
    assert seen == 22                                          # all of He, Li+ and H2 but the largest basis of H2
    by = {(c["system"], c["basis"]) for c in RESULTS["combinations"] if c["rows"]["FCI"].get("by") == "CCSD"}
    assert by == {("H2", "aug-cc-pV5Z")}


def test_printed_is_the_rounded_raw_number():
    for c in RESULTS["combinations"]:
        for row in c["rows"].values():
            assert "failed" in row or row["energy"] == f"{row['raw']:.9f}"


def test_tables_are_up_to_date():
    assert TABLES == compare.tables(RESULTS, EXACT)


def test_note_has_the_summary():
    note = (ROOT / "notes" / "two-electron-methods.md").read_text(encoding="utf-8")
    assert "\n".join(compare.summary_table(ENERGIES, EXACT)) in note


def test_note_has_the_counts_and_the_cancellations():
    """The counts and the second table of the note, from the printed energies and intervals.json, without compare.py's verdicts."""
    note = (ROOT / "notes" / "two-electron-methods.md").read_text(encoding="utf-8").replace("−", "-")
    low, high = ENDS["H2"]
    found = {system: [] for system in ("He", "Li+", "H2", "D")}
    for (system, method, basis), text in ENERGIES.items():
        if system == "H":
            number = 2 * nano(text) - nano(ENERGIES["H2", method, basis])
            found["D"].append(judged(number, -1_000_000_000 - high, -1_000_000_000 - low)[2])
        else:
            found[system].append("failed" if text is None else judged(nano(text), *ENDS[system])[2])
    for system, verdicts in found.items():
        counts = [verdicts.count(word) for word in ("VERIFIED", "REFUTED", "UNKNOWN", "failed")]
        assert sum(counts) == 72 and f"| {system} | {' | '.join(map(str, counts))} |" in note
    rows = {(row[0], row[1]): row for row in cells("D = 2 E(H) − E(H2)")}
    quoted = re.findall(r"^\| (\w+)/(\S+) \| (.*?) \| (.*?) \| (.*?) \|$", note, re.M)
    assert len(quoted) == 5
    for method, basis, *numbers in quoted:
        row = rows[method, basis]
        assert numbers == [row[3], row[5], row[6]] and row[4] == "VERIFIED"
