"""The comparison of standard methods with the proven interval for He + H+ -> HeH+, experiments/hehp_methods. No PySCF needed.

`judge.py` is not trusted here where it matters: the errors and verdicts of tables.md are recomputed below with integers in nHa."""
import importlib.util
import json
import re
from fractions import Fraction
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
DIR = ROOT / "experiments" / "hehp_methods"
SPEC = importlib.util.spec_from_file_location("hehp_methods_judge", DIR / "judge.py")
judge = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(judge)

RESULTS, EXACT = judge.load()
ENERGIES = judge.earlier.printed(RESULTS)
TABLES = (DIR / "tables.md").read_text(encoding="utf-8")
STORED = json.loads((DIR / "intervals.json").read_text())
# the list fixed before the run, written out again
SYSTEMS = ["HeH+", "He", "He+gH"]
METHODS = ["HF", "MP2", "FCI", "SVWN5", "PBE", "BLYP", "B3LYP", "PBE0", "r2SCAN"]
BASES = ["cc-pVDZ", "cc-pVTZ", "cc-pVQZ", "cc-pV5Z", "aug-cc-pVDZ", "aug-cc-pVTZ", "aug-cc-pVQZ", "aug-cc-pV5Z"]
DIFFERENCES = {"He": "dE, He own basis", "He+gH": "dE, He with ghost H"}


def nano(text):
    """A decimal string with 9 places as an integer."""
    assert re.fullmatch(r"-?\d+\.\d{9}", text), text
    return int(text.replace(".", ""))


ENDS = {name: tuple(map(nano, pair)) for name, pair in STORED.items()}
ENDS["He+gH"] = ENDS["He"]


def judged(number, low, high):
    """The error interval in nHa and the verdict, without judge.py."""
    worst, best = number - high, number - low
    if -1_600_000 <= worst and best <= 1_600_000:
        return worst, best, "VERIFIED"
    return worst, best, "REFUTED" if best < -1_600_000 or worst > 1_600_000 else "UNKNOWN"


def cells(heading):
    """The rows of one table of tables.md."""
    part = TABLES.split(f"\n## {heading}\n")[1].split("\n## ")[0]
    return [[cell.strip() for cell in line.strip("|").split("|")] for line in part.splitlines() if line.startswith("| ")][1:]


def agrees(cell, worst, best):
    """The error in the table, in mHa with 3 decimals, is the interval in nHa rounded outwards."""
    low, high = (int(Fraction(x) * 1_000_000) for x in cell.strip("[]").split(", "))
    return low <= worst < low + 1000 and high - 1000 < best <= high


def test_ends_are_those_of_the_checker():
    """hehp_check.py takes about 32 s, and test_hehp_check.py::test_certificate already runs it on these two files and compares its output
    with numbers written there. Here: the stored ends are those numbers, so a change of the output fails there and a changed store here."""
    source = (ROOT / "tests" / "test_hehp_check.py").read_text(encoding="utf-8")
    body = source.split("def test_certificate():")[1].split("\ndef ")[0]
    assert "hehp-R1.46.json" in source and "he-2.json" in source
    assert all(f'Fraction("{end}")' in body for name in ("HeH+", "dE") for end in STORED[name])
    assert STORED["He"] == json.loads((DIR.parent / "twoel_methods" / "intervals.json").read_text())["He"]      # run in test_twoel_methods.py
    assert ENDS["dE"] == (ENDS["HeH+"][0] - ENDS["He"][1], ENDS["HeH+"][1] - ENDS["He"][0])


def test_reading_the_output_of_the_checker():
    text = ("PROVEN for two electrons\n  -2.979001498 <= E0 <= -2.978704196\n  -2.97870419657465775812 <= E <= -2.97870419657465775811\n"
            "  -2.903759580 <= E(A) <= -2.903724105\n  -0.075277393 <= E0 - E(A) <= -0.074944616\n")
    assert judge.ends_in(text) == STORED
    for wrong in (text.replace("PROVEN", "UNKNOWN"), text.replace("<= E(A)", "<= E(B)")):
        with pytest.raises(SystemExit):
            judge.ends_in(wrong)


def test_every_combination_has_a_row():
    keys = [(c["system"], method, c["basis"]) for c in RESULTS["combinations"] for method in c["rows"]]
    assert sorted(keys) == sorted((s, m, b) for s in SYSTEMS for m in METHODS for b in BASES) and len(keys) == 216
    assert [key for key, text in ENERGIES.items() if text is None] == []
    finer = [(c["system"], c["basis"], sorted(c["finer_grid"])) for c in RESULTS["combinations"] if "finer_grid" in c]
    assert finer == [(system, "aug-cc-pVTZ", sorted(METHODS[3:])) for system in SYSTEMS]
    assert all("energy" in row for c in RESULTS["combinations"] for row in c.get("finer_grid", {}).values())


def test_same_versions_settings_and_geometry():
    before = json.loads((DIR.parent / "twoel_methods" / "results.json").read_text())
    assert RESULTS["versions"] == before["versions"] and RESULTS["functionals"] == before["functionals"]
    assert {**RESULTS["settings"], "date": 0} == {**before["settings"], "date": 0} and RESULTS["settings"]["unit"] == "bohr, hartree"
    assert RESULTS["systems"] == {"HeH+": {"atoms": "He 0 0 0; H 0 0 1.46", "charge": 1, "unpaired": 0}, "He": before["systems"]["He"],
                                  "He+gH": {"atoms": "He 0 0 0; GHOST-H 0 0 1.46", "charge": 0, "unpaired": 0}}
    orbitals = {(c["system"], c["basis"]): c["orbitals"] for c in RESULTS["combinations"]}
    assert all(orbitals["He+gH", b] == orbitals["HeH+", b] > orbitals["He", b] for b in BASES)                  # the ghost has functions


@pytest.mark.parametrize("system", SYSTEMS)
def test_errors_and_verdicts(system):
    rows = cells(system)
    assert [(row[0], row[1]) for row in rows] == [(m, b) for m in METHODS for b in BASES]
    for method, basis, text, wrong, verdict, _ in rows:
        assert text == ENERGIES[system, method, basis]
        worst, best, expected = judged(nano(text), *ENDS[system])
        assert verdict == expected and agrees(wrong, worst, best)


@pytest.mark.parametrize("atom", DIFFERENCES)
def test_reaction_energies(atom):
    rows = cells(DIFFERENCES[atom])
    assert [(row[0], row[1]) for row in rows] == [(m, b) for m in METHODS for b in BASES]
    for method, basis, dE, wrong, verdict, *parts, why in rows:
        molecule, helium = nano(ENERGIES["HeH+", method, basis]), nano(ENERGIES[atom, method, basis])
        worst, best, expected = judged(molecule - helium, *ENDS["dE"])
        assert nano(dE) == molecule - helium and verdict == expected and agrees(wrong, worst, best)
        first, second = judged(molecule, *ENDS["HeH+"]), judged(helium, *ENDS["He"])
        assert agrees(parts[0], *first[:2]) and agrees(parts[2], *second[:2]) and [parts[1], parts[3]] == [first[2], second[2]]
        assert (why != "") == (verdict == "VERIFIED")
        assert (why == "both small") == (verdict == first[2] == second[2] == "VERIFIED")
        assert (why == "cancels") == (verdict == "VERIFIED" and "REFUTED" in (first[2], second[2]))


def test_fci_is_not_below_the_lower_bound():
    """Variational, so also a test of our intervals. The margin of 1 microhartree, for integrals, convergence and rounding, is chosen and
    not proven, as in test_twoel_methods.py. For dE there is no such test: a difference of two upper bounds bounds nothing."""
    assert all(nano(ENERGIES[system, "FCI", basis]) >= ENDS[system][0] - 1000 for system in SYSTEMS for basis in BASES)
    assert judge.earlier.below_the_bound(ENERGIES, EXACT) == []
    for energy, found in (("-2.979002498", []), ("-2.979002499", [("HeH+", "FCI", "cc-pV5Z")])):       # the bound is -2.979001498
        assert judge.earlier.below_the_bound({**ENERGIES, ("HeH+", "FCI", "cc-pV5Z"): energy}, EXACT) == found


def test_fci_is_ccsd_and_below_hf():
    by = {}
    for c in RESULTS["combinations"]:
        rows = c["rows"]
        assert rows["FCI"]["raw"] <= rows["HF"]["raw"] + 1e-9
        by[c["system"], c["basis"]] = rows["FCI"]["by"]
        assert "ccsd" not in rows["FCI"] or abs(rows["FCI"]["raw"] - rows["FCI"]["ccsd"]) < 1e-8
    assert {key for key, how in by.items() if how == "CCSD"} == {("HeH+", "aug-cc-pV5Z"), ("He+gH", "aug-cc-pV5Z")}


def test_helium_agrees_with_the_earlier_run():
    change, count = judge.largest_change(ENERGIES)
    assert count == 72 and change <= Fraction(1, 10**8)


def test_printed_is_the_rounded_raw_number():
    assert all(row["energy"] == f"{row['raw']:.9f}" for c in RESULTS["combinations"] for row in c["rows"].values())


def test_tables_are_up_to_date():
    assert TABLES == judge.tables(RESULTS, EXACT)


def test_note_has_the_summary():
    note = (ROOT / "notes" / "hehp-methods.md").read_text(encoding="utf-8")
    assert "\n".join(judge.summary_table(ENERGIES, EXACT)) in note
