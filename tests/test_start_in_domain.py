"""The initial states of K4 and K5 lie in the domain D of notes/theorems-kinetics.md: H = sum of cv_k c_k > 0 there.

    uv run python tests/test_start_in_domain.py    prints the rows of the table in that note

The checkers prove that H is not 0 on every box, and reactor.py tests H > 0 at t = 0. With H continuous along the solution, H > 0 follows
on all of [0, b]. Here, as a second computation of the start, H(x(0))/R is computed with fractions from the published files and from the table of the cases in the note.
Nothing of reactor.py is used, except in the test that compares with it."""
import re
from decimal import Decimal
from fractions import Fraction as Fr

import pytest
from test_ignition_model import CACHE, CASES, GRI, H2, needs_files, reactor
from test_theorems import outward, text

from chemcert.reader import thermo_of
from chemcert.source import Source

NOTE = text("notes/theorems-kinetics.md")
GAS = Fr("8.31446261815324")
FILES = {"LLNL hydrogen 1b": H2, "GRI-Mech 3.0": GRI}
DIGITS = 6  # significant digits of H/R in the note


def cases():
    """The three rows in the note that define the cases: name -> (files, T0, p, amounts)."""
    rows = re.findall(r"^\| ([^|]+) \| (LLNL hydrogen 1b|GRI-Mech 3\.0) \| (\d+) K \| (\d+) Pa \| ([^|]+) \|", NOTE, re.M)
    return {name: (FILES[file], Fr(t0), Fr(p), {n: Fr(v) for n, v in (pair.split() for pair in amounts.split(", "))})
            for name, file, t0, p, amounts in rows}


def start(files, t0, p, amounts):
    """For each species that is present: cv_k(T0)/R and c_k(0) in mol/cm3, exact. The range is chosen as the note says."""
    species = {n.upper(): s for n, s in thermo_of(Source.read(CACHE / files[1])).species.items()}
    total, out = sum(amounts.values()), {}
    for n, amount in amounts.items():
        s = species[n]
        a = [Fr(v.value) for v in (s.high if Fr(s.tmid.value) <= t0 else s.low)[:5]]
        out[n] = sum(v * t0**k for k, v in enumerate(a)) - 1, amount / total * p / (GAS * t0 * 10**6)
    return out


def heat(state):
    return sum(cv * c for cv, c in state.values())


def decimal(x):
    """A fraction that is a finite decimal, without rounding."""
    places = next(k for k in range(60) if (x * 10**k).denominator == 1)
    return format(Decimal(int(x * 10**places)).scaleb(-places), "f")


def row(name, state):
    """The row of the note: cv_k/R exact, H/R rounded down."""
    h = heat(state)
    exponent = next(e for e in range(30) if h * 10**e >= 1)
    low, _ = outward(h, h, exponent + DIGITS - 1)
    values = ", ".join(n + " " + decimal(cv) for n, (cv, _) in state.items())
    return f"| {name} | {values} | {decimal(low * 10**exponent)}e-{exponent:02d} |"


def test_the_note_defines_three_cases():
    assert {n: (t, p, amounts) for n, (_, t, p, amounts) in cases().items()} == \
        {n: (Fr(t), Fr(p), {k.upper(): Fr(v) for k, v in amounts.items()}) for n, (_, t, p, amounts, _) in CASES.items()}


@needs_files
@pytest.mark.parametrize("name", CASES)
def test_positive_heat_capacity_at_the_start(name):
    state = start(*cases()[name])
    assert all(cv > 0 and c > 0 for cv, c in state.values())  # every other species has c_k(0) = 0
    assert heat(state) > 0
    assert row(name, state) in NOTE.splitlines()


@needs_files
@pytest.mark.parametrize("name", CASES)
def test_the_program_starts_there(name):
    """The initial state of reactor.py is this one, and no other species is present."""
    made, state = reactor(name), start(*cases()[name])
    assert {n.upper(): c for n, c in made.start.items() if c} == {n: c for n, (_, c) in state.items()}


@needs_files
def test_a_negative_heat_capacity_is_noticed():
    """With cv/R of N2 lowered by 6 the sum is negative: that it is positive comes from the numbers in the file."""
    state = start(*cases()["hydrogen"])
    cv, c = state["N2"]
    assert heat({**state, "N2": (cv - 6, c)}) < 0


if __name__ == "__main__":
    for name, case in cases().items():
        print(row(name, start(*case)))
