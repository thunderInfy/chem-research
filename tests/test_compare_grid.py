"""experiments/survey1/compare_grid.py: a peak that both grids miss, the data at a Tmid, and the printed pressures of a PLOG line."""
import math
import sys
from fractions import Fraction as F
from pathlib import Path

import pytest
from test_collision import FLAT, items, problem

ROOT = Path(__file__).parents[1]
sys.path.insert(0, str(ROOT / "experiments" / "survey1"))
import compare_grid as grids  # noqa: E402

THREE, FIFTY = (ranges["500-2000"] for ranges in grids.GRIDS.values())
JUMP = "H   1", [2.5, 0, 0, 0, 0, 0, 2.5], FLAT  # g/RT of this species changes by 2.5 at 1000 K


def test_the_grids():
    assert THREE == (500, 1000, 2000) and FIFTY[:2] == (500, 550) and FIFTY[-1] == 2000 and len(FIFTY) == 31
    assert [ranges["300-2500"][::len(ranges["300-2500"]) - 1] for ranges in grids.GRIDS.values()] == [(300, 2500)] * 2


def test_a_peak_between_the_samples_is_missed():
    """k = A T^-13 exp(-13865 cal/mol/RT) with A such that k/k_lim is 1.005 at 525 K. The certificate refutes it, no sample is above 1."""
    line = "A+B=>C+C {} -13 13865"
    p = problem(line.format("1e40"), 500, 2000, units="CAL/MOLE")
    [direction] = p.directions.values()
    scale = 1.005 / math.exp(float(grids.single.Ratio(direction, p).at(F(525))))
    p = problem(line.format(f"{1e40 * scale:.10e}"), 500, 2000, units="CAL/MOLE")
    [(name, direction)], found = p.directions.items(), items(p, 1, 2, 10, 100)
    assert found[name]["verdicts"]["1"] == "REFUTED" and 1.0049 < F(found[name]["low"]) < 1.0051
    value, t, pressure = grids.largest(direction, p, FIFTY)
    assert (t, pressure) == (500, None) and math.exp(value) == pytest.approx(0.989935, abs=2e-6)
    for grid in (THREE, FIFTY):
        at = grids.compared(p.directions, found, p, grid)
        assert (at["1"]["certified"], at["1"]["found"], [e["channels"] for e in at["1"]["missed"]]) == (1, 0, [name])
        assert not any(n["only the grid"] for n in at.values()) and at["2"]["certified"] == 0
    assert grids.compared(p.directions, found, p, (500, 525, 2000))["1"]["found"] == 1
    assert [e["channels"] for e in grids.compared(p.directions, {}, p, (525,))["1"]["only the grid"]] == [name]


def test_at_tmid_the_data_below_it_count():
    p = problem("A+B=C+C 1e14 0 0", 500, 2000, C=JUMP)
    ratio = {t: grids.largest(p.directions["8r"], p, (t,))[0] for t in (999, 1000, 1001)}
    assert abs(ratio[999] - ratio[1000]) < 0.01 and abs(ratio[1001] - ratio[1000]) == pytest.approx(5, abs=0.01)
    for t, value in ratio.items():
        assert value == pytest.approx(float(grids.single.Ratio(p.directions["8r"], p).at(F(t))), abs=1e-9)
    p = problem("A+B=C+C 1e14 0 0", 1000, 2000, C=JUMP)  # also where the range starts at it
    assert grids.largest(p.directions["8r"], p, (1000,))[0] == pytest.approx(ratio[1000], abs=1e-9)


def test_a_plog_line_counts_at_its_printed_pressures():
    p = problem("A+B=>C+C 1e10 0 0\nPLOG/1 1e10 0 0/\nPLOG/10 1e16 0 0/\nPLOG/100 1e12 0 0/", 500, 2000)
    [direction] = p.directions.values()
    value, t, pressure = grids.largest(direction, p, THREE)
    assert (t, pressure) == (500, "10") and value == pytest.approx(
        float(grids.single.Ratio(direction.at_pressure(F(10))[0], p).at(F(500))), abs=1e-9)
