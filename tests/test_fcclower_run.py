"""The certified lower bound of notes/fcc-lower-strip.md: do the certificate, the printed output, the table of the orbits and the note agree?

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
RUN = HERE / "runs" / "helium-26"
CERTIFICATE = HERE / "certificates" / "helium-26.json"
OUTPUT = (RUN / "output.txt").read_text()
PROOF = json.loads(CERTIFICATE.read_text())["proof"]
MODEL = json.loads(CERTIFICATE.read_text())["model"]
A, GRID, ETA = float(MODEL["a_bohr"]), PROOF["grid"], float(Fr(PROOF["eta"]))
UNIT = (2 * math.pi / A) ** 2                                                  # Ry: |G|^2 for |n| = 1
TARGET, REFERENCE = Fr("-1.4058238"), Fr("-1.4058218")

with open(RUN / "rows.csv", newline="") as file:
    ROWS = list(csv.DictReader(file))
LOW = Fr(re.search(r"^PROVEN   E_inf >= (-\d\.\d{10}) Ry per cell   \(26\^3 k-grid, 511 orbits", OUTPUT, re.M)[1])


def printed(name):
    return float(re.search(rf"(?:^|; ){re.escape(name)} (-?[\d.]+(?:e[-+]?\d+)?)", OUTPUT, re.M)[1])


def images(n):
    """The number of different vectors that the 48 operations of the cube make of n."""
    return len({tuple(s * x for s, x in zip(signs, p)) for p in itertools.permutations(n) for signs in itertools.product((1, -1), repeat=3)})


def test_provenance_has_the_committed_files():
    text = (RUN / "provenance.txt").read_text()
    for path in (CERTIFICATE, HERE / "check.py"):
        assert f"{hashlib.sha256(path.read_bytes()).hexdigest()}  {path.relative_to(ROOT)}\n" in text


def test_one_row_for_each_orbit():
    assert [(int(r["orbit"]), r["26 k"], int(r["size"])) for r in ROWS] == [(i, " ".join(map(str, o["j"])), o["size"]) for i, o in enumerate(PROOF["orbits"])]
    assert sum(int(r["size"]) for r in ROWS) == GRID**3 and len(ROWS) == 511
    assert "NOT PROVEN" not in OUTPUT


def test_slacks_are_positive_and_the_smallest_is_the_printed_one():
    smallest = re.search(r"smallest slack in \(S\) ([\d.]+), ([\d.]+), ([\d.]+)", OUTPUT).groups()
    for name, value in zip(("slack of (S) at eta^2", "slack at 0", "slack at 0, common mu"), smallest):
        assert min(float(r[name]) for r in ROWS) == pytest.approx(float(value), abs=6e-5) and float(value) > 0


def levels(column):
    return 2 * sum(int(r["size"]) * Fr(r[column]) for r in ROWS) / GRID**3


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


def test_terms_of_the_bound_in_floats():
    """Each printed term is on the safe side of the float one, and close to it."""
    assert 0 <= float(levels("l [Ry, down]")) - printed("2<l>") < 1.1e-7
    assert -1e-13 <= printed("D/2") - hartree() < 1.1e-7
    assert 1 - 1e-9 <= printed("2A_f") / aliasing() < 1.05
    assert 1 - 1e-9 <= printed("2 tau") / tail() < 1.05
    spread = float(levels("Lambda [Ry, up]") - levels("l [Ry, down]"))
    assert printed("2<Lambda-l>") == pytest.approx(spread, rel=1e-4)
    total = float(levels("l [Ry, down]")) - hartree() - aliasing() - tail()
    assert abs(total - float(LOW)) < 5e-9


def test_note_and_readme_have_the_bound():
    low = f"{math.floor(LOW * 10**8) / 10**8:.8f}".replace("-", "−")
    note = (ROOT / "notes" / "fcc-lower-strip.md").read_text()
    assert f"**{low} Ry**" in note and f"E_inf ≥ {low}" in note
    assert low in (ROOT / "README.md").read_text()
    distance = float(REFERENCE - LOW) * 1e6
    assert f"{distance:.2f} µRy below the reference" in note
    assert ("**Target met.**" in note) == (LOW >= TARGET)
