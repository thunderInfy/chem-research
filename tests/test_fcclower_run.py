"""The certified lower bound of notes/fcc-lower-strip.md: do the certificate, the printed output, the table of the orbits and the note agree?

There are two records of the same certificate: the first run, with the checker before its repairs, which took 8 results from the log of our pilot,
and a run with the repaired checker that computed everything itself.

Each term of L is computed again in plain floats from the certificate and rows.csv, with the formulas written out here and no code of the checker.
It needs no log and takes seconds. It does not run the checker, and it cannot see whether a level l in the table is right."""
import csv
import hashlib
import itertools
import json
import math
import re
from fractions import Fraction as Fr
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent
HERE = ROOT / "experiments" / "fcclower"
RUNS = {name: HERE / "runs" / name for name in ("helium-26", "helium-26-fresh")}
CERTIFICATE = HERE / "certificates" / "helium-26.json"
PROOF = json.loads(CERTIFICATE.read_text())["proof"]
MODEL = json.loads(CERTIFICATE.read_text())["model"]
A, GRID, ETA = float(MODEL["a_bohr"]), PROOF["grid"], float(Fr(PROOF["eta"]))
UNIT = (2 * math.pi / A) ** 2                                                  # Ry: |G|^2 for |n| = 1
TARGET, REFERENCE = Fr("-1.4058238"), Fr("-1.4058218")

FIRST_CHECKER = "59ec1422370014d556e32b485e6fb99167903ce52d30726437d9b9be56199c60"     # experiments/fcclower/check.py before the repairs


class Record:
    def __init__(self, name):
        self.name, folder = name, RUNS[name]
        self.output, self.provenance = (folder / "output.txt").read_text(), (folder / "provenance.txt").read_text()
        with open(folder / "rows.csv", newline="") as file:
            self.rows = list(csv.DictReader(file))
        self.low = Fr(re.search(r"^PROVEN   E_inf >= (-\d\.\d{10}) Ry per cell   \(26\^3 k-grid, 511 orbits", self.output, re.M)[1])

    def printed(self, name):
        return float(re.search(rf"(?:^|; ){re.escape(name)} (-?[\d.]+(?:e[-+]?\d+)?)", self.output, re.M)[1])

    def levels(self, column):
        return 2 * sum(int(r["size"]) * Fr(r[column]) for r in self.rows) / GRID**3

    def progress(self):
        """The number of results that this run computed, by its progress lines."""
        return len(re.findall(r": [\d.]+ CPU s, \d+ s(?:, slack|$)", self.output, re.M))


@pytest.fixture(params=RUNS)
def run(request):
    return Record(request.param)


def images(n):
    """The number of different vectors that the 48 operations of the cube make of n."""
    return len({tuple(s * x for s, x in zip(signs, p)) for p in itertools.permutations(n) for signs in itertools.product((1, -1), repeat=3)})


def test_provenance_has_the_files_that_ran(run):
    """The certificate is the committed one. The checker is today's for the fresh run, and the one before the repairs for the first."""
    now = lambda path: hashlib.sha256(path.read_bytes()).hexdigest()
    checker = now(HERE / "check.py") if run.name == "helium-26-fresh" else FIRST_CHECKER
    for digest, path in ((now(CERTIFICATE), CERTIFICATE), (checker, HERE / "check.py")):
        assert f"{digest}  {path.relative_to(ROOT)}\n" in run.provenance
    assert now(HERE / "check.py") != FIRST_CHECKER


def test_which_results_each_run_computed():
    """511 orbits and 2 pairs (a, b). The first run took 6 orbits and both pairs from the log of the pilot; the fresh one took nothing."""
    first, fresh = Record("helium-26"), Record("helium-26-fresh")
    assert first.progress() == 505 and "already had the 8 rows of the pilot (2 kinetic tasks, 6 orbits)" in first.provenance
    assert fresh.progress() == 513 and "results from an existing log, not computed again: 0; computed in this run: 513\n" in fresh.output
    assert "exit 0" in fresh.provenance


def test_both_runs_give_the_same_bound():
    assert Record("helium-26").low == Record("helium-26-fresh").low == Fr("-1.4058228752")


def test_one_row_for_each_orbit(run):
    assert [(int(r["orbit"]), r["26 k"], int(r["size"])) for r in run.rows] == [
        (i, " ".join(map(str, o["j"])), o["size"]) for i, o in enumerate(PROOF["orbits"])]
    assert sum(int(r["size"]) for r in run.rows) == GRID**3 and len(run.rows) == 511
    assert "NOT PROVEN" not in run.output


def test_slacks_are_positive_and_the_smallest_is_the_printed_one(run):
    smallest = re.search(r"smallest slack in \(S\)[^\d]* ([\d.]+), ([\d.]+), ([\d.]+)", run.output).groups()
    for name, value in zip(("slack of (S) at eta^2", "slack at 0", "slack at 0, common mu"), smallest):
        assert min(float(r[name]) for r in run.rows) == pytest.approx(float(value), abs=6e-5) and float(value) > 0


def hartree():
    """D(rho, rho)/2 = (kappa/2) sum over G != 0 of rho_G^2 / |n|^2, kappa = 8/(pi a)."""
    total = 0.0
    for name, x in PROOF["rho"]["coefficients"].items():
        n = tuple(map(int, name.split()))
        total += images(n) * (x / 2 ** PROOF["rho"]["bits"]) ** 2 / sum(i * i for i in n)
    return 4 / (math.pi * A) * total


def aliasing():
    """2 A_f = 2 R_box times the sum of exp(-eta m |R|) over the fcc vectors R != 0, with R_box from Lemma 2 for the better pair."""
    h = math.sqrt(5) / 2 * math.sqrt(UNIT) / GRID
    mu = float(max([Fr(PROOF["mu"])] + [Fr(o["strip"]["mu"]) for o in PROOF["orbits"]]))
    boxes = []
    for row in PROOF["kinetic"]:
        a, b = float(Fr(row["a"])), float(Fr(row["b"])) + ETA**2
        k = (h + math.sqrt(h * h + a * (mu + b))) / a
        boxes.append(math.hypot((mu + b + h * h / a) / 2, 2 * ETA * (k + h)))
    near = range(-8, 9)
    total = sum(math.exp(-ETA * GRID * A / 2 * math.sqrt(x * x + y * y + z * z)) for x in near for y in near for z in near if (x + y + z) % 2 == 0 and (x or y or z))
    return 2 * min(boxes) * total


def tail():
    """2 tau = 2 sum |V_G| over the reciprocal vectors beyond the cutoff, here up to |n|^2 = 5000."""
    psp = {name: float(x) for name, x in MODEL["pseudopotential"].items()}
    limit, squares, total = 5000, {}, 0.0
    for parity in (0, 1):
        line = [x for x in range(-70, 71) if x % 2 == parity]
        for x, y in itertools.product(line, repeat=2):
            for z in line:
                n2 = x * x + y * y + z * z
                if PROOF["g2"] < n2 <= limit:
                    squares[n2] = squares.get(n2, 0) + 1
    for n2, count in squares.items():
        x2 = UNIT * n2 * psp["r"] ** 2
        v = -4 * math.pi * psp["Z"] / (UNIT * n2) + (2 * math.pi) ** 1.5 * psp["r"] ** 3 * (psp["C1"] + psp["C2"] * (3 - x2))
        total += count * abs(v) * math.exp(-x2 / 2)
    return 2 * total * 2 / (A**3 / 4)


def test_terms_of_the_bound_in_floats(run):
    """Each printed term is on the safe side of the float one, and close to it."""
    printed, levels = run.printed, run.levels
    assert 0 <= float(levels("l [Ry, down]")) - printed("2<l>") < 1.1e-7
    assert -1e-13 <= printed("D/2") - hartree() < 1.1e-7
    assert 1 - 1e-9 <= printed("2A_f") / aliasing() < 1.05
    assert 1 - 1e-9 <= printed("2 tau") / tail() < 1.05
    spread = float(levels("Lambda [Ry, up]") - levels("l [Ry, down]"))
    assert printed("2<Lambda-l>") == pytest.approx(spread, rel=1e-4)
    total = float(levels("l [Ry, down]")) - hartree() - aliasing() - tail()
    assert abs(total - float(run.low)) < 5e-9


def test_note_and_readme_have_the_bound(run):
    low = f"{math.floor(run.low * 10**8) / 10**8:.8f}".replace("-", "−")
    note = (ROOT / "notes" / "fcc-lower-strip.md").read_text()
    assert f"**{low} Ry**" in note and f"E_inf ≥ {low}" in note
    assert low in (ROOT / "README.md").read_text()
    distance = float(REFERENCE - run.low) * 1e6
    assert f"{distance:.2f} µRy below the reference" in note
    assert ("**Target met.**" in note) == (run.low >= TARGET)
