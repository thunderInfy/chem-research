"""Compares the printed energies in results.json with the proven intervals, in fractions, and writes tables.md.

    uv run python experiments/twoel_methods/compare.py            # uses the ends stored in intervals.json
    uv run python experiments/twoel_methods/compare.py --checkers # runs the three checkers first and stores their ends

An exact energy in [L, U] and a printed number E give an error E - exact in [E - U, E - L]. "within 1.6 mHa" is VERIFIED if this whole
interval is within, REFUTED if all of it is outside, otherwise UNKNOWN. D = 2 E(H) - E(H2), and E(H) = -1/2 exactly.
The basis limits are float estimates. They are in columns of their own and decide nothing.
"""
import json
import re
import subprocess
import sys
from fractions import Fraction
from pathlib import Path

from chemcert.energy_claim import REFUTED, VERIFIED, decide
from chemcert.outward import above, below

HERE = Path(__file__).resolve().parent
TWOEL = HERE.parents[1] / "src" / "chemcert" / "twoel"
TOLERANCE = Fraction(16, 10000)
HYDROGEN = Fraction(-1, 2)
MARGIN = Fraction(1, 10**6)  # hartree, for the integrals and the convergence of PySCF: our choice, not a proven error bound
CHECKERS = {"He": ("he_check.py", "he-2.json"), "Li+": ("he_check.py", "he-3.json"), "H2": ("h2_check.py", "h2-R1.4.json")}
ENDS = re.compile(r"^  (?:ground state energy  )?(-\d+\.\d+) <= E0? <= (-\d+\.\d+)$", re.M)
SYSTEMS = ("H", "He", "Li+", "H2")
METHODS = ("HF", "MP2", "FCI", "SVWN5", "PBE", "BLYP", "B3LYP", "PBE0", "r2SCAN")
BASES = tuple(aug + f"cc-pV{x}Z" for aug in ("", "aug-") for x in "DTQ5")


def run_checker(system):
    """The two ends as the checker prints them. The exit code must be 0."""
    script, certificate = CHECKERS[system]
    run = subprocess.run([sys.executable, TWOEL / script, TWOEL / "certificates" / certificate], capture_output=True, text=True)
    found = ENDS.findall(run.stdout)
    if run.returncode or not run.stdout.startswith("PROVEN") or not found:
        raise SystemExit(f"{script} {certificate} proved nothing: exit code {run.returncode}")
    return list(found[0])  # H2 prints the variational energy with more digits in the same form, further down


def load():
    ends = json.loads((HERE / "intervals.json").read_text())
    exact = {system: tuple(map(Fraction, pair)) for system, pair in ends.items()} | {"H": (HYDROGEN, HYDROGEN)}
    return json.loads((HERE / "results.json").read_text()), exact


def printed(results):
    """{(system, method, basis): the printed energy as text, or None if the calculation failed}"""
    return {(c["system"], method, c["basis"]): row.get("energy") for c in results["combinations"] for method, row in c["rows"].items()}


def error(number, exact):
    return number - exact[1], number - exact[0]


def verdict(number, exact):
    return decide(exact, (number - TOLERANCE, number + TOLERANCE))


def binding(energies, method, basis):
    """D of the printed numbers, or None."""
    atom, molecule = energies["H", method, basis], energies["H2", method, basis]
    return None if atom is None or molecule is None else 2 * Fraction(atom) - Fraction(molecule)


def exact_binding(exact):
    low, high = exact["H2"]
    return 2 * HYDROGEN - high, 2 * HYDROGEN - low


def below_the_bound(energies, exact):
    """FCI energies below the proven lower bound by more than MARGIN. There must be none."""
    return [key for key, text in energies.items() if key[1] == "FCI" and text is not None and Fraction(text) < exact[key[0]][0] - MARGIN]


# ---- the estimate of the basis limit, floats ----

def exponential(d, t, q):
    """The limit of a + b c^X through three points, or None if they do not converge like that."""
    first, second = t - d, q - t
    if first == 0 or not 0 < second / first < 0.8:
        return None
    return q + second**2 / (first - second)


def limit(energies, system, method, family):
    """[float] From the three largest bases of a family. HF and the functionals: exponential. MP2, FCI: that for HF, and X^-3 for the rest."""
    def values(m):
        return [energies[system, m, family + f"cc-pV{x}Z"] for x in "DTQ5"]
    def last(m):
        return [float(x) for x in values(m) if x is not None][-3:]
    if method not in ("MP2", "FCI"):
        return exponential(*last(method))
    hf, total = last("HF"), last(method)
    start = exponential(*hf)
    top = 5 if values(method)[-1] is not None else 4
    if start is None:
        return None
    low, high = (e - h for e, h in zip(total[-2:], hf[-2:]))
    return start + (top**3 * high - (top - 1)**3 * low) / (top**3 - (top - 1)**3)


# ---- the tables ----

def mha(pair):
    return f"[{below(1000 * pair[0], '.3f')}, {above(1000 * pair[1], '.3f')}]"


def signed(x):
    return f"{1000 * x:+.2f}"


def estimate(energies, system, method, basis, reference):
    """The float column: the distance of the estimated basis limit from the middle of the interval, only in the row of the largest basis."""
    family = "aug-" if basis.startswith("aug-") else ""
    present = [f"{family}cc-pV{x}Z" for x in "DTQ5" if energies[system, method, f"{family}cc-pV{x}Z"] is not None]
    if basis != present[-1]:
        return ""
    value = limit(energies, system, method, family)
    return "none" if value is None else signed(value - float(sum(reference)) / 2)


def energy_table(energies, exact, system):
    yield "| method | basis | printed energy (Ha) | error (mHa) | within 1.6 mHa | basis limit − middle of interval (mHa) [float] |"
    yield "|---|---|---|---|---|---|"
    for method in METHODS:
        for basis in BASES:
            text = energies[system, method, basis]
            if text is None:
                yield f"| {method} | {basis} | failed | | | |"
                continue
            number = Fraction(text)
            yield (f"| {method} | {basis} | {text} | {mha(error(number, exact[system]))} | {verdict(number, exact[system])} | "
                   f"{estimate(energies, system, method, basis, exact[system])} |")


def binding_rows(energies, exact, bases=BASES):
    """method, basis, D, error of D, verdict on D, twice the error of E(H), minus the error of E(H2), verdict on E(H2)"""
    for method in METHODS:
        for basis in bases:
            D = binding(energies, method, basis)
            if D is None:
                yield method, basis, None
                continue
            atom, molecule = Fraction(energies["H", method, basis]), Fraction(energies["H2", method, basis])
            low, high = error(molecule, exact["H2"])
            yield (method, basis, D, error(D, exact_binding(exact)), verdict(D, exact_binding(exact)), 2 * (atom - HYDROGEN),
                   (-high, -low), verdict(molecule, exact["H2"]))


def binding_table(energies, exact, bases=BASES):
    yield "| method | basis | D (Ha) | error of D (mHa) | D within 1.6 mHa | 2 × error of E(H) (mHa) | −error of E(H2) (mHa) | E(H2) within 1.6 mHa |"
    yield "|---|---|---|---|---|---|---|---|"
    for method, basis, D, *rest in binding_rows(energies, exact, bases):
        if D is None:
            yield f"| {method} | {basis} | failed | | | | | |"
            continue
        wrong, good, atom, molecule, total = rest
        yield f"| {method} | {basis} | {float(D):.9f} | {mha(wrong)} | {good} | {float(1000 * atom):.3f} | {mha(molecule)} | {total} |"


def cancelling(energies, exact):
    """(method, basis) where D is within the tolerance and E(H2) is not."""
    return [(method, basis) for method, basis, D, *rest in binding_rows(energies, exact)
            if D is not None and rest[1] == VERIFIED and rest[-1] == REFUTED]


LETTER = {VERIFIED: "V", REFUTED: "R", "UNKNOWN": "U"}


def summary_table(energies, exact):
    """One line per method and system: the verdicts over the bases, and the error in the largest basis."""
    yield "| | method | cc-pV D T Q 5 | aug-cc-pV D T Q 5 | error in the largest basis (mHa) | basis limit − middle (mHa) [float] |"
    yield "|---|---|---|---|---|---|"
    for system in SYSTEMS[1:] + ("D",):
        for method in METHODS:
            def of(basis):
                if system == "D":
                    return binding(energies, method, basis), exact_binding(exact)
                text = energies[system, method, basis]
                return None if text is None else Fraction(text), exact[system]
            letters = ["–" if of(b)[0] is None else LETTER[verdict(*of(b))] for b in BASES]
            largest = [b for b in BASES if of(b)[0] is not None][-1]
            if system == "D":
                parts = [limit(energies, s, method, "aug-") for s in ("H", "H2")]
                guess = "none" if None in parts else signed(2 * parts[0] - parts[1] - float(sum(exact_binding(exact))) / 2)
            else:
                guess = estimate(energies, system, method, largest, exact[system])
            yield (f"| {system} | {method} | {' '.join(letters[:4])} | {' '.join(letters[4:])} | {mha(error(*of(largest)))} | {guess} |")


def grid_changes(results):
    """(system, functional, energy with the finer grid minus the energy with the usual one), in Ha"""
    for c in results["combinations"]:
        for method, row in c.get("finer_grid", {}).items():
            yield c["system"], method, row["raw"] - c["rows"][method]["raw"]


def tables(results, exact):
    energies = printed(results)
    out = ["# All rows", "", "Written by `compare.py` from `results.json` and `intervals.json`; do not edit.",
           "The errors are proven for the printed numbers, rounded outwards. The columns marked [float] are estimates.", "",
           "## Summary", "", "V = VERIFIED, R = REFUTED, U = UNKNOWN, – = failed.", "", *summary_table(energies, exact)]
    for system in SYSTEMS:
        out += ["", f"## {system}", "", *energy_table(energies, exact, system)]
    out += ["", "## D = 2 E(H) − E(H2)", "", *binding_table(energies, exact)]
    out += ["", "## Finer grid minus usual grid, aug-cc-pVTZ", "", "| system | functional | change (µHa) |", "|---|---|---|",
            *(f"| {system} | {method} | {1e6 * change:+.4f} |" for system, method, change in grid_changes(results))]
    return "\n".join(out) + "\n"


def main():
    if sys.argv[1:] == ["--checkers"]:
        (HERE / "intervals.json").write_text(json.dumps({system: run_checker(system) for system in CHECKERS}, indent=1) + "\n")
    results, exact = load()
    if found := below_the_bound(printed(results), exact):
        raise SystemExit(f"FCI below the proven lower bound: {found}")
    (HERE / "tables.md").write_text(tables(results, exact), encoding="utf-8")
    print("no FCI energy is below the proven lower bound; tables.md written")
    print("good D from errors that cancel:", ", ".join(f"{m}/{b}" for m, b in cancelling(printed(results), exact)) or "none")


if __name__ == "__main__":
    main()
