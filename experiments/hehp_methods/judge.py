"""Compares the printed energies in results.json with the proven intervals, in fractions, and writes tables.md. No PySCF.

    uv run python experiments/hehp_methods/judge.py            # uses the ends stored in intervals.json
    uv run python experiments/hehp_methods/judge.py --checker  # runs hehp_check.py first (about 32 s) and stores its ends

dE = E(HeH+) - E(He), and the bare proton has energy 0. The dE of a method is the exact difference of two printed numbers, with He in its
own basis or with the hydrogen functions in addition ("He+gH"). Errors, verdicts and the float estimate of the basis limit are those of
../twoel_methods/compare.py, imported.
"""
import importlib.util
import json
import re
import subprocess
import sys
from fractions import Fraction
from pathlib import Path

from chemcert.claim import REFUTED, VERIFIED

HERE = Path(__file__).resolve().parent
EARLIER = HERE.parent / "twoel_methods"
SPEC = importlib.util.spec_from_file_location("twoel_methods_compare_for_hehp", EARLIER / "compare.py")
earlier = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(earlier)
METHODS, BASES, LETTER = earlier.METHODS, earlier.BASES, earlier.LETTER

SYSTEMS = ("HeH+", "He", "He+gH")
ATOMS = {"He": "own basis", "He+gH": "with ghost H"}
NUMBER = r"(-\d+\.\d{9})"
ENDS = {"HeH+": rf"^  {NUMBER} <= E0 <= {NUMBER}$", "He": rf"^  {NUMBER} <= E\(A\) <= {NUMBER}$", "dE": rf"^  {NUMBER} <= E0 - E\(A\) <= {NUMBER}$"}


def ends_in(text):
    """The three intervals in the output of hehp_check.py, as text."""
    found = {name: re.findall(pattern, text, re.M) for name, pattern in ENDS.items()}
    if not text.startswith("PROVEN") or any(len(x) != 1 for x in found.values()):
        raise SystemExit("hehp_check.py proved nothing, or prints something else than expected")
    return {name: list(x[0]) for name, x in found.items()}


def run_checker():
    certificates = earlier.TWOEL / "certificates"
    run = subprocess.run([sys.executable, "-m", "chemcert.twoel.hehp_check", certificates / "hehp-R1.46.json", certificates / "he-2.json"],
                         capture_output=True, text=True)
    if run.returncode:
        raise SystemExit(f"hehp_check.py proved nothing: exit code {run.returncode}")
    return ends_in(run.stdout)


def load():
    ends = json.loads((HERE / "intervals.json").read_text())
    exact = {name: tuple(map(Fraction, pair)) for name, pair in ends.items()}
    exact["He+gH"] = exact["He"]  # functions without a charge do not change the exact energy
    return json.loads((HERE / "results.json").read_text()), exact


def difference(energies, atom, method, basis):
    """dE of the printed numbers, or None."""
    molecule, helium = energies["HeH+", method, basis], energies[atom, method, basis]
    return None if molecule is None or helium is None else Fraction(molecule) - Fraction(helium)


def kind(whole, parts):
    """Where a dE within the tolerance comes from."""
    if whole != VERIFIED:
        return ""
    if REFUTED in parts:
        return "cancels"
    return "both small" if set(parts) == {VERIFIED} else "open"


def difference_rows(energies, exact, atom):
    """method, basis, dE, its error and verdict, error and verdict of E(HeH+), error and verdict of E(He), kind"""
    for method in METHODS:
        for basis in BASES:
            dE = difference(energies, atom, method, basis)
            if dE is None:
                yield method, basis, None
                continue
            whole = earlier.verdict(dE, exact["dE"])
            parts = [(earlier.error(x, exact[s]), earlier.verdict(x, exact[s]))
                     for s in ("HeH+", atom) for x in [Fraction(energies[s, method, basis])]]
            yield method, basis, dE, earlier.error(dE, exact["dE"]), whole, *parts[0], *parts[1], kind(whole, [p[1] for p in parts])


def difference_table(energies, exact, atom, only_good=False):
    yield "| method | basis | dE (Ha) | error of dE (mHa) | dE within 1.6 mHa | error of E(HeH+) (mHa) | within | error of E(He) (mHa) | within | a good dE: why |"
    yield "|---|---|---|---|---|---|---|---|---|---|"
    for method, basis, dE, *rest in difference_rows(energies, exact, atom):
        if dE is None:
            yield f"| {method} | {basis} | failed | | | | | | | |"
        elif not only_good or rest[-1]:
            wrong, whole, molecule, first, helium, second, why = rest
            yield (f"| {method} | {basis} | {float(dE):.9f} | {earlier.mha(wrong)} | {whole} | {earlier.mha(molecule)} | {first} | "
                   f"{earlier.mha(helium)} | {second} | {why} |")


def summary_table(energies, exact):
    """One line per method for E(HeH+) and for dE with both choices of He: the verdicts over the bases, and the error in the largest basis."""
    yield "| | method | cc-pV D T Q 5 | aug-cc-pV D T Q 5 | error in the largest basis (mHa) | basis limit − middle (mHa) [float] |"
    yield "|---|---|---|---|---|---|"
    for name, atom in (("HeH+", None), ("dE", "He"), ("dE, ghost", "He+gH")):
        for method in METHODS:
            def of(basis):
                if atom:
                    return difference(energies, atom, method, basis)
                text = energies["HeH+", method, basis]
                return None if text is None else Fraction(text)
            target = exact["dE" if atom else "HeH+"]
            letters = ["–" if of(b) is None else LETTER[earlier.verdict(of(b), target)] for b in BASES]
            largest = [b for b in BASES if of(b) is not None][-1]
            parts = [earlier.limit(energies, s, method, "aug-") for s in ("HeH+", *([atom] if atom else []))]
            guess = "none" if None in parts else earlier.signed(parts[0] - sum(parts[1:]) - float(sum(target)) / 2)
            yield (f"| {name} | {method} | {' '.join(letters[:4])} | {' '.join(letters[4:])} | "
                   f"{earlier.mha(earlier.error(of(largest), target))} | {guess} |")


def ghost_table(energies):
    """E(He) - E(He+gH), which is also dE with the ghost minus dE without."""
    yield "| method | " + " | ".join(BASES) + " |"
    yield "|---|" + "---|" * len(BASES)
    for method in METHODS:
        pairs = [(energies["He", method, b], energies["He+gH", method, b]) for b in BASES]
        yield f"| {method} | " + " | ".join("failed" if None in p else f"{float(1000 * (Fraction(p[0]) - Fraction(p[1]))):.3f}" for p in pairs) + " |"


def largest_change(energies):
    """The largest difference between E(He) here and in the earlier run, in hartree, and the number of energies compared."""
    before = earlier.printed(json.loads((EARLIER / "results.json").read_text()))
    changes = [abs(Fraction(text) - Fraction(before[key])) for key, text in energies.items() if key[0] == "He" and None not in (text, before[key])]
    return max(changes), len(changes)


def tables(results, exact):
    energies = earlier.printed(results)
    out = ["# All rows", "", "Written by `judge.py` from `results.json` and `intervals.json`; do not edit.",
           "The errors are proven for the printed numbers, rounded outwards. The columns marked [float] are estimates.", "",
           "## Summary", "", "V = VERIFIED, R = REFUTED, U = UNKNOWN, – = failed.", "", *summary_table(energies, exact)]
    for atom, words in ATOMS.items():
        out += ["", f"## dE, He {words}", "", *difference_table(energies, exact, atom)]
    for system in SYSTEMS:
        out += ["", f"## {system}", "", *earlier.energy_table(energies, exact, system)]
    out += ["", "## E(He) in its own basis minus E(He) with ghost H (mHa)", "", *ghost_table(energies)]
    out += ["", "## Finer grid minus usual grid, aug-cc-pVTZ", "", "| system | functional | change (µHa) |", "|---|---|---|",
            *(f"| {system} | {method} | {1e6 * change:+.4f} |" for system, method, change in earlier.grid_changes(results))]
    return "\n".join(out) + "\n"


def main():
    if sys.argv[1:] == ["--checker"]:
        (HERE / "intervals.json").write_text(json.dumps(run_checker(), indent=1) + "\n")
    results, exact = load()
    energies = earlier.printed(results)
    if found := earlier.below_the_bound(energies, exact):
        raise SystemExit(f"FCI below the proven lower bound: {found}")
    (HERE / "tables.md").write_text(tables(results, exact), encoding="utf-8")
    print("no FCI energy is below the proven lower bound; tables.md written")
    change, count = largest_change(energies)
    print(f"E(He) differs from the earlier run by at most {float(change):.1e} Ha in {count} energies")
    for atom, words in ATOMS.items():
        print(f"\ngood dE, He {words}:", *difference_table(energies, exact, atom, only_good=True), sep="\n")


if __name__ == "__main__":
    main()
