"""The float delays of experiments/meas1: the tangent on a known curve, and Cantera against a second model code and integrator."""
import json
import sys
from pathlib import Path

import numpy as np
import pytest

HERE = Path(__file__).resolve().parents[1] / "experiments" / "meas1"
sys.path.insert(0, str(HERE))
import delay  # noqa: E402

sys.path.remove(str(HERE))


def test_tangent_of_a_known_curve():
    """y = 1 + s t + tanh((t - 5)/w) - tanh(-5/w): the steepest tangent meets the line 1 + s t at 5 - w tanh(5/w)."""
    t, w, s = np.sort(np.random.default_rng(1).uniform(0, 9, 3000)), 0.4, 0.02
    y = 1 + s * t + np.tanh((t - 5) / w) + np.tanh(5 / w)
    slope = s + 1 / np.cosh((t - 5) / w) ** 2 / w
    star, start = delay.tangent(t, y, slope, (1, s))
    assert star == pytest.approx(5, abs=1e-4)
    assert start == pytest.approx(5 - w * np.tanh(5 / w), abs=1e-6)
    assert delay.crossing(t, y, 1 + s * 5 + np.tanh(5 / w)) == pytest.approx(5, abs=1e-6)


def test_chosen_delay_agrees_with_the_second_integrator(tmp_path):
    """cost.json holds the delay from our own right-hand side and scipy's BDF; here it comes from Cantera."""
    missing = [f.name for f in delay.FILES if not f.exists()]
    if missing:
        pytest.skip(f"{', '.join(missing)} not in cache/, run tools/fetch.py")
    stored = json.loads((HERE / "cost.json").read_text())["second"]
    row = delay.points()["pryor-1770"]
    found = delay.simulate(delay.mechanism(tmp_path / "gri30.yaml"), *delay.conditions(row), rtol=1e-9, atol=1e-18, end=5e-4)
    for name in ("tangent", "max_dpdt"):
        assert found[name] == pytest.approx(stored[name], rel=1e-6), name
