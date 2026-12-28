"""The informational residual report on made-up mechanisms with residuals known by hand."""
import subprocess
import sys
from fractions import Fraction as F
from math import log

import pytest
from made_up import mechanism_text, problem, thermo_text

from chemcert.balance_residuals import LABELS, histogram, is_round, residuals, traits, within
from chemcert.mechanism import read_mechanism


def test_residuals_histogram_and_counts():
    # kf/kr = 1, 100 and 1e-4; with a7(B) = ln 5 the ln Kc of A=B is ln 5, of A=C 0, of B=C -ln 5
    p = problem("""
        A=B 1E0 0E0 0E0
        REV/1E0 0E0 0E0/
        A=C 1E2 0E0 0E0
        REV/1E0 0E0 0E0/
        B=C 1E0 0E0 0E0
        REV/1E4 0E0 0E0/""", B=("H   1", 0, 1.6094379))
    values = residuals(p, F(1000))
    assert values == pytest.approx([-log(5), log(100), log(5) - log(1e4)], abs=1e-6)
    counts = {LABELS[k] if k else "": n for k, n in enumerate(histogram(values)) if n}
    assert [k for k, n in enumerate(histogram(values)) if n] == [1, 3, 8]
    assert list(counts) == ["1e3 to 1e12", "2 to 10", "10 to 1e3"] and set(counts.values()) == {1}
    assert [within(values, f) for f in (1.1, 2, 10, 1000)] == [0, 0, 1, 2]


@pytest.mark.parametrize("rate, expected", [
    ("2.0E10 0 0", True), ("1.500E+11 0 15000", True), ("1.0E-10 0 0", True), ("0.15 0 0", True), ("1.5 0 0", True),
    ("2.13E10 0 0", False), ("1.234 0 0", False), ("2.0E10 0.5 0", False), ("0.0 0 0", False)])
def test_round_rates(rate, expected):
    (line,) = read_mechanism(mechanism_text(f"A=B 3E0 0E0 0E0\nREV/{rate}/")).reactions
    assert is_round(line.reverse) is expected


def test_traits():
    same = ["A=C", "B=C", "A+A=D2", "B+B=D2", "C+C=D2"]
    p = problem("\n".join(["A=B 3E0 0E0 0E0\nREV/1.23E1 1E0 0E0/\nDUP"] * 2
                          + ["A+B+C=A+D2 3E0 0E0 0E0\nREV/1.23E2 1E0 0E0/"]
                          + [f"{pair} 3E0 0E0 0E0\nREV/7.77E2 1E0 0E0/" for pair in same]
                          + ["A+B=D2 3E0 0E0 0E0\nREV/4E2 0E0 0E0/", "A+C=D2 3E0 0E0 0E0\nREV/4.44E2 1E0 0E0/"]))
    found = {name: sorted(p.entries[i].name.split(": ")[1] for i in indices) for name, indices in traits(p).items()}
    assert found == {
        "three or more molecules on one side": ["A+B+C=A+D2"],
        "REV has n = 0 and A of 1 or 2 digits": ["A+B=D2"],
        "the same REV on 5 or more lines": sorted(same),
        "the same REV on 10 or more lines": [],
        "none of these": ["A+C=D2"],
        "a sum of several lines": ["A=B"]}


def test_command(tmp_path):
    (tmp_path / "mech.inp").write_text(mechanism_text("A=B 5E1 0E0 0E0\nREV/1E0 0E0 0E0/"))
    (tmp_path / "thermo.dat").write_text(thermo_text())
    result = subprocess.run([sys.executable, "-m", "chemcert.balance_residuals", tmp_path / "mech.inp",
                             tmp_path / "thermo.dat", "--temperatures", "500", "1000"], capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    assert "0 within a factor 10 at all of them, 1 at none, 0 at some" in result.stdout
