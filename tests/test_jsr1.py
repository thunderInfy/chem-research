"""The float steady states of experiments/jsr1: a one-reaction reactor with a known answer, and Cantera against the second code."""
import json
import sys
from pathlib import Path

import cantera as ct
import numpy as np
import pytest

HERE = Path(__file__).resolve().parents[1] / "experiments" / "jsr1"
before = list(sys.path)
sys.path.insert(0, str(HERE))
import jsr  # noqa: E402

sys.path[:] = before

ONE = """
phases:
- {name: gas, thermo: ideal-gas, elements: [H, Ar], species: [{h2o2.yaml/species: [H2, H, AR]}], kinetics: gas}
reactions:
- {equation: H2 => H + H, rate-constant: {A: 2.0, b: 0, Ea: 0}}
"""


@pytest.mark.parametrize("burnt", [False, True])
def test_one_reaction_with_a_known_steady_state(burnt):
    """H2 => 2 H, k = 2/s: (c0 - c)/tau - k c - (c/C) k c = 0, where the last term is the extra outflow (tau = V/Q_in)."""
    k, tau, x0 = 2.0, 1.5, 0.3
    x, settled, _ = jsr.cantera_steady(ct.Solution(yaml=ONE), 1000.0, dict(H2=x0, AR=1 - x0), burnt, tau=tau)
    b = 1 / tau + k
    want = (-b + np.sqrt(b * b + 4 * k * x0 / tau)) / (2 * k)
    assert settled and x[0] == pytest.approx(want, rel=1e-7)
    assert abs(want - x0 / (1 + k * tau)) > 1e-3 * want  # the outflow term is visible


@pytest.fixture(scope="module")
def tank():
    missing = [f.name for f in jsr.FILES if not f.exists()]
    if missing:
        pytest.skip(f"{', '.join(missing)} not in cache/, run tools/fetch.py")
    return jsr.Tank()


def test_main_point_agrees_with_the_second_code(tank, tmp_path):
    """Cantera's steady state solves the algebraic equations of the second code, and is the stored one."""
    phi, t = jsr.MAIN
    stored = next(r for r in json.loads((HERE / "states.json").read_text()) if (r["phi"], r["T"]) == jsr.MAIN)
    gas = jsr.mechanism(tmp_path / "gri30.yaml")
    x, settled, _ = jsr.cantera_steady(gas, t, jsr.feed(phi))
    x = jsr.pick(gas, x, tank)
    root = tank.newton(t, jsr.feed(phi), x)[0]
    big = x > 1e-12
    assert settled and np.abs(root[big] / x[big] - 1).max() < 1e-6
    for name in jsr.SHOWN:
        assert root[tank.names.index(name)] == pytest.approx(stored["fresh"]["x"][name], rel=1e-6), name


def test_shift_of_the_ignition_temperature(tank, tmp_path):
    """The slope from the null vector against the end of the branch recomputed with H + O2 = O + OH faster by 1 %."""
    stored = json.loads((HERE / "effects.json").read_text())["ignition"]
    name, mix = "H+O2<=>O+OH", jsr.feed(jsr.MAIN[0])
    start = jsr.fresh(jsr.mechanism(tmp_path / "gri30.yaml"), tank, 1165.0, mix)
    t, x = jsr.fold(tank, mix, start, 1165.0)
    assert t == pytest.approx(stored["T"], abs=0.01)
    tank.scale({name: 1.01})
    moved = jsr.fold(tank, mix, x, t)[0]
    tank.scale({})
    assert (moved - t) / np.log(1.01) == pytest.approx(stored["slopes"][name], rel=0.03)
