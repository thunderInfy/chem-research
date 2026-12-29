"""The estimate of Finf in experiments/survey1/finf.py, at numbers where floats underflow, overflow or cancel."""
import sys
from fractions import Fraction as F
from math import exp, log
from pathlib import Path
from types import SimpleNamespace

import pytest
from made_up import thermo_text
from test_collision import problem

SURVEY = str(Path(__file__).resolve().parents[1] / "experiments" / "survey1")
sys.path.insert(0, SURVEY)
import finf  # noqa: E402

sys.path.remove(SURVEY)

POWER = 1 / (1 + 1 / 0.14**2)


def line(auxiliary):
    """A falloff line with an auxiliary line such as "SRI/1 2 3/"."""
    keyword, _, data = auxiliary.rstrip("/").partition("/")
    return SimpleNamespace(keywords=("LOW", keyword), data=("1 0 0", data))


@pytest.mark.parametrize("auxiliary, expected", [
    # The four inputs of the fifth attack (notes/attack-moving-frame.md): Fcent = exp(-800); the same with a third term
    # exp(-1000); d T^e with both factors outside or near the end of the floats; and a bracket that is 0
    ("TROE/.5 1 1/", 2.0949209411e-7), ("TROE/.5 1 1 800000/", 2.0949209411e-7),
    ("SRI/1 100 300 1e300 -120/", 4.2579598400e-49), ("SRI/-1 800 800/", 0),
    # Similar ones: Fcent = exp(1000), d = 0, exponentials that underflow in the bracket, a negative d
    ("TROE/.5 1 1 -800000/", exp(1000 * POWER)), ("SRI/1 100 300 0 5/", 0), ("SRI/1 1e6 1 2 0/", 2),
    ("SRI/1 100 300 -2 0/", -2), ("SRI/-1 800 800 3 1/", 0),
    # Ordinary ones, and T** = 0 as no third term
    ("TROE/.6 100 1000 2000/", (0.4 * exp(-8) + 0.6 * exp(-0.8) + exp(-2.5))**POWER),
    ("TROE/.6 100 1000 0/", (0.4 * exp(-8) + 0.6 * exp(-0.8))**POWER),
    ("SRI/0.5 100 300/", 1), ("SRI/0.5 100 300 1.5D0 0.25/", 1.5 * 800**0.25)])
def test_finf_at_800_kelvin(auxiliary, expected):
    found = finf.factor(line(auxiliary), F(800))
    assert float(found) == pytest.approx(expected, rel=1e-9, abs=0)


@pytest.mark.parametrize("auxiliary", [
    "TROE/.5 0 0 0/", "TROE/.5 100 0/", "SRI/1 100 0/",  # a division by zero
    "SRI/-1 799 800/", "SRI/-2 1 1/",  # a negative bracket, once by 1 part in 1000
    "TROE/2 800 400/", "TROE/2 1 1e-3/",  # Fcent < 0, once with both exponentials below the floats
    "SRI/-1 799.9999999999999999999 800/"])  # a bracket of about -5e-23
def test_finf_is_not_defined(auxiliary):
    assert finf.factor(line(auxiliary), F(800)) is None


def test_the_sign_of_a_sum_that_cancels_is_decided():
    """1 - exp(-1e-40) is lost in floats, and in balls of 64 bits."""
    small = F(1, 10**40)
    assert float(finf.exponentials([(F(1), F(0)), (F(-1), -small)])) == pytest.approx(1e-40)
    assert float(finf.exponentials([(F(-1), F(0)), (F(1), -small)])) == pytest.approx(-1e-40)
    assert finf.exponentials([(F(1), F(-1)), (F(-1), F(-1))]) == 0
    assert float(finf.exponentials([(F(1), F(-5000))]).log()) == pytest.approx(-5000)


@pytest.mark.parametrize("auxiliary, share", [("TROE/.5 1 1/", exp(-800 * POWER)), ("SRI/-1 800 800/", 0), ("TROE/.5 0 0/", 1)])
def test_the_largest_ratio_uses_finf_or_1_where_it_is_not_defined(auxiliary, share):
    p = problem(f"A+B(+M)=>D2(+M) 1E13 0E0 0E0\nLOW/1E16 0E0 0E0/\n{auxiliary}", 700, 900)
    (direction,) = p.directions.values()
    factors = {}
    of_line = {str(r.line): r for r in p.mechanism.reactions}
    (printed, _), (formula, _) = finf.largest(direction, p, of_line, [F(800)], factors)
    assert printed > 0 and formula == pytest.approx(share * printed, rel=1e-9, abs=0)
    assert ([f for f in factors.values() if f is None] != []) == (share == 1)
