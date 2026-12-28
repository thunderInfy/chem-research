"""Printed bounds lie on the safe side of the exact ones: a lower bound is printed rounded down, an upper bound rounded up."""
import importlib.util
import itertools
import json
import random
import re
from fractions import Fraction as F
from pathlib import Path

import pytest
from flint import arb, ctx
from made_up import mechanism_text, thermo_text
from test_balance import TRIANGLE, run
from test_collision import TRANSPORT, k_lim

from chemcert.__main__ import cell
from chemcert.balance import bracket
from chemcert.balance_check import AT, CLAIMS, COMPATIBLE, EVERY, OWN, PRINTED, SOME
from chemcert.collision_check import load
from chemcert.collision_search import certify
from chemcert.outward import above, below, exp


# --- The helper ---

@pytest.mark.parametrize("x, spec, down, up", [
    ("9.99996", "#.5g", "9.9999", "10.000"),  # the carry
    ("9.99996", ".5g", "9.9999", "10"),
    ("-9.99996", "#.5g", "-10.000", "-9.9999"),
    ("999.6", ".3g", "999", "1e+03"),
    ("0.99999", ".0e", "9e-01", "1e+00"),
    ("0.99999996", ".6f", "0.999999", "1.000000"),
    ("1.25", ".3g", "1.25", "1.25"),  # exact
    ("-1.25", ".6f", "-1.250000", "-1.250000"),
    ("0", ".6g", "0", "0"),
    ("0", ".6f", "0.000000", "0.000000"),
    ("0", ".2e", "0.00e+00", "0.00e+00"),
    ("0.0000001", ".6f", "0.000000", "0.000001"),
    ("-0.0000001", ".6f", "-0.000001", "0.000000"),
    ("1/3", ".2e", "3.33e-01", "3.34e-01"),
    ("-1/3", ".2e", "-3.34e-01", "-3.33e-01"),
    ("2/3", ".5g", "0.66666", "0.66667"),
    ("123456789", ".5g", "1.2345e+08", "1.2346e+08"),
    ("0.00001234567", ".3g", "1.23e-05", "1.24e-05"),
    ("0.0001234567", ".3g", "0.000123", "0.000124"),
    ("123456789012345678.123456789", ".6f", "123456789012345678.123456", "123456789012345678.123457")])
def test_exact_cases(x, spec, down, up):
    assert (below(x, spec), above(x, spec)) == (down, up)


def test_random_fractions():
    """On the right side, one unit of the last digit apart, and in the layout of the float format."""
    rng = random.Random(1)
    for _ in range(5000):
        x = F(rng.randint(-10**9, 10**9), rng.randint(1, 10**9)) * F(10)**rng.randint(-12, 12)
        digits, kind = rng.randint(1, 9), rng.choice("efg")
        spec = f".{digits}{kind}"
        down, up = below(x, spec), above(x, spec)
        assert F(down) <= x <= F(up), (x, spec)
        unit = F(1, 10**digits)
        if kind != "f" and x:
            unit = F(10)**(int(f"{float(x):.17e}".split("e")[1]) - digits + (kind == "g"))
        assert F(up) - F(down) == (0 if F(down) == x else unit), (x, spec)
        if kind != "f" or abs(x) < 10**5:
            for text in (down, up):
                assert text == format(float(F(text)), spec), (x, spec)


def test_the_ends_of_a_ball():
    x = arb(1, 0.01)
    assert (below(x, ".3g"), above(x, ".3g")) == ("0.989", "1.02")  # the radius is a little more than 0.01
    assert (below(arb(2), ".3g"), above(arb(2), ".3g")) == ("2", "2")
    assert (below(exp("0"), ".3g"), below(exp("1"), ".6g"), above(exp("1"), ".6g")) == ("1", "2.71828", "2.71829")
    with pytest.raises(ValueError):
        above(arb("nan"), ".3g")


def test_refuses_more_digits_than_it_can_print():
    with pytest.raises(ValueError, match="cannot print"):
        below("1/3", ".25g")


# --- The reports ---

def numbers(pattern, text):
    found = re.search(pattern, text)
    assert found, (pattern, text)
    return [F(x) for x in found.groups()]


def wrong_to_nearest(value, spec, up=False):
    nearest = F(format(float(F(value)), spec))
    return nearest < F(value) if up else nearest > F(value)


@pytest.mark.parametrize("lower, upper", [("0.6931477", "0.6931484"), ("12.3456789", "12.3456712"),
                                          ("29.979997867799", "30.0000041"), ("0", "0.00000012345678")])
def test_bracket_and_its_factors(lower, upper):
    def compare(factor, x):
        """The sign of factor - exp(x)."""
        with ctx.workprec(200):
            difference = arb(factor.numerator) / factor.denominator - arb(x).exp()
        return 1 if difference > 0 else -1 if difference < 0 else 0

    low, high, factor_low, factor_high = numbers(r"between (\S+) and (\S+) \(factor (\S+) to (\S+)\)",
                                                 bracket({"lower": lower, "upper": upper}))
    assert low <= F(lower) and F(upper) <= high
    assert compare(factor_low, lower) <= 0 <= compare(factor_high, upper)
    low, factor_low = numbers(r"at least (\S+) \(factor (\S+)\), no", bracket({"lower": lower, "upper": None}))
    assert low <= F(lower) and compare(factor_low, lower) <= 0


def test_depth_below_a_bound():
    certificate = {"verdict": "REFUTED", "witness": {"T": "300", "below_bound_by": "0.0012399"}}
    assert cell(certificate) == "REFUTED by 1.23e-03 at 300 K"


def cells(text, start):
    """The rows below the head that starts with this, up to a line that is not indented."""
    lines = text[text.index(start):].splitlines()[1:]
    return [line.split() for line in itertools.takewhile(lambda line: line.startswith("  "), lines)]


@pytest.fixture
def folder(tmp_path):
    (tmp_path / "therm.txt").write_text(thermo_text())
    (tmp_path / "tran.txt").write_text(TRANSPORT)
    return tmp_path


def test_balance_report(folder):
    (folder / "mech.txt").write_text(mechanism_text(TRIANGLE))
    done = run("chemcert.balance", folder / "mech.txt", folder / "therm.txt", "--range", 300, 1000, "--factor", 2,
               "--nodes", 6, "--out", folder / "out.json")
    assert done.returncode == 0, done.stderr
    stored = {}
    for c in json.loads((folder / "out.json").read_text()):
        stored.setdefault(CLAIMS[c["claim"]], []).append(c)
    printed = cells(done.stdout, "T/K  size as printed")
    assert len(printed) == 6
    wrong = 0
    for column, key in ((1, (AT, PRINTED)), (4, (OWN, PRINTED)), (5, (AT, COMPATIBLE)), (6, (OWN, COMPATIBLE))):
        for row, c in zip(printed, stored[key], strict=True):
            assert 0 <= F(c["lower"]) - F(row[column]) < F(1, 10**6), (row, c["lower"])
            wrong += wrong_to_nearest(c["lower"], ".6f")
    assert wrong
    for row, c in zip(printed, stored[AT, PRINTED], strict=True):
        assert F(row[2]) >= F(c["upper"]) - F(c["lower"])
    for kind in (EVERY, SOME):
        for mode in (PRINTED, COMPATIBLE):
            assert bracket(stored[kind, mode][0]) in done.stdout
    # The table for the file's own thermo has signed values. None is farther from 0 than its enclosure.
    ends = {(name, float(F(c["T"]))): [F(x) for x in pair] for c in stored[OWN, PRINTED]
            for name, pair in c["witness"]["ln(kf/kr) - ln Kc"].items()}
    own = cells(done.stdout, "as printed  T/K")
    assert len(own) == 3
    for value, t, *_, line, equation in own:
        low, high = ends[f"{line} {equation}", float(t)]
        assert abs(F(value)) <= max(low, -high, 0), (value, low, high)


def test_collision_report(folder):
    shares = {"A+B": 1.234567, "A+A": 1.98765, "B+B": 0.777777, "A+C": 0.33335}
    (folder / "mech.txt").write_text(mechanism_text("\n".join(
        f"{pair}=>D2 {share * k_lim(1000):.12E} 0E0 0E0" for pair, share in shares.items())))
    done = run("chemcert", "collision", folder / "mech.txt", folder / "therm.txt", folder / "tran.txt",
               "--range", 900, 1100, "--factor", 1, "--out", folder / "out.json")
    assert done.returncode == 0, done.stderr
    items = {i["channels"][0]: i for i in json.loads((folder / "out.json").read_text())["items"]}
    printed = cells(done.stdout, "at least")
    assert len(printed) == 4
    down = up = 0
    for row in printed:
        item = items[next(text for text in row if text in items)]
        assert F(row[0]) <= F(item["low"]) and F(item["high"]) <= F(row[1])
        assert row[4] == "-" if item["within_digits"] is None else F(row[4]) <= F(item["within_digits"]["low"])
        down += wrong_to_nearest(item["low"], ".5g")
        up += wrong_to_nearest(item["high"], ".5g", up=True)
    assert down and up


def test_collision_total_report(folder):
    a, b = (f"{share * k_lim(1000):.12E} 0E0 0E0" for share in (0.712377, 0.7))
    (folder / "mech.txt").write_text(mechanism_text(f"A+B=>D2 {a}\nB+A=>C+C {b}\nA+A=>D2 {b}"))
    files = [folder / name for name in ("mech.txt", "therm.txt", "tran.txt")]
    done = run("chemcert", "collision", *files, "--range", 900, 1100, "--factor", 1, "--total", "--out", folder / "out.json")
    assert done.returncode == 0, done.stderr
    items = {i["direction"]: i for i in json.loads((folder / "out.json").read_text())["items"]}
    printed = cells(done.stdout, "at least  at most")
    assert len(printed) == 2
    for row in printed:
        item = items[" ".join(row[-3:])]
        assert F(row[0]) <= F(item["low"]) and F(item["high"]) <= F(row[1])
    item = items["A + B"]
    low, digits, single = numbers(r"at least (\S+) at .* within digits (\S+); no single direction above (\S+)\n", done.stdout)
    assert low <= F(item["low"]) and digits <= F(item["within_digits"]["low"])
    problem = load(*files, F(900), F(1100))
    exact = max(F(certify(d, problem, [F(1)])["high"]) for d in problem.directions.values() if d.name != "10f")
    assert single >= exact
    assert any(wrong_to_nearest(i["low"], ".5g") for i in items.values())
    assert any(wrong_to_nearest(i["high"], ".5g", up=True) for i in items.values())


@pytest.mark.parametrize("path, name, digits", [("rhf1/check.py", "decimal", 6), ("rhf3/check.py", "decimal", 4), ("rhfpsp/kpoint.py", "show", 3)])
def test_widths_of_the_experiments_round_up(path, name, digits):
    spec = importlib.util.spec_from_file_location("experiment", Path(__file__).parents[1] / "experiments" / path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    width = arb(1) / 3
    printed = F(getattr(module, name)(width))
    assert F(1, 3) < printed < F(1, 3) + F(1, 10**digits)
