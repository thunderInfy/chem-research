"""The rule of experiments/rhfpsp/dftk/PLAN-levels.md applied to the stored levels of DFTK. Julia is not run here."""
import tomllib
from pathlib import Path

import pytest

RESULTS = tomllib.loads((Path(__file__).parents[1] / "experiments" / "rhfpsp" / "dftk" / "levels.toml").read_text())
POINTS = ["at_1_half_0", "at_L"]
OURS = ["A_E300", "A_E350"]
CONTROLS = ["control_W0", "control_hartree"]


def holds(run, i):
    """l - s <= lambda <= u + s + c for one run and one point."""
    point, (low, high) = POINTS[i], RESULTS["intervals"][POINTS[i]]
    d = max(RESULTS[name]["W"]["sum_of_differences"] for name in OURS)
    s = 2 * RESULTS[run]["residuals_Ha"][i] + 1e-11 + d
    c = abs(RESULTS["A_E350"][point] - RESULTS["A_E300"][point])
    return low - s <= RESULTS[run][point] <= high + s + c


def test_the_runs_are_what_the_plan_asks_for():
    runs = [r for r in RESULTS.values() if "residuals_Ha" in r]
    assert len(runs) == 8
    for r in runs:
        assert r["converged"] and max(r["residuals_Ha"]) <= 1e-10
        assert 2 * r["largest_index_difference"] < min(r["fft_size"])          # W times a wave is exact on the grid
    assert RESULTS["scf"]["converged"] and RESULTS["scf"]["density_change"] < 1e-10


@pytest.mark.parametrize("run", OURS)
def test_same_operator(run):
    W = RESULTS[run]["W"]
    assert W["coefficients"] == 45910                                          # all of kpoint.py's lie on DFTK's grid
    assert W["sum_of_differences"] <= 1e-9
    assert abs(W["at_G_0"]) < 1e-14


@pytest.mark.parametrize("i", [0, 1])
def test_verdict_of_the_plan(i):
    assert all(holds(run, i) for run in OURS)
    assert not any(holds(run, i) for run in CONTROLS)
    assert not holds("D_E350", i)                                              # the discrepancy that started this
