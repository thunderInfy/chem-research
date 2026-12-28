"""The path of collocation.py: a stiff problem with a known solution, exact joints, and a defect bound that contains the defect."""
import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest
from flint import arb, ctx
from scipy.linalg import expm

HERE = Path(__file__).resolve().parents[1] / "experiments" / "vign1"
NAMES = ("check", "check_frame", "search", "reactor", "growth", "scaling", "frames", "enclose", "collocation", "closing")

# Other experiments also have a module `check`: import ours, then put back what was there.
saved = {name: sys.modules.pop(name, None) for name in NAMES}
sys.path.insert(0, str(HERE))
try:
    import closing
    import collocation
    from check import Model
finally:
    sys.path.remove(str(HERE))
    for name in NAMES:
        sys.modules.pop(name, None)
        if saved[name] is not None:
            sys.modules[name] = saved[name]

FAST = 10**8


def stiff(x):
    """Solution exp(-2 t), exp(-t) from (1, 1); the other rate is -FAST. For floats, arbs and arb_series."""
    a, b = x
    return [(b * b - a) * FAST - 2 * a, a - b - b * b]


def floats(points):
    a, b = points.T
    one = np.ones(len(a))
    return np.array(stiff([a, b])).T, np.moveaxis(np.array([[-(FAST + 2) * one, 2 * FAST * b], [one, -1 - 2 * b]]), -1, 0)


@pytest.fixture(scope="module", params=[(8, 1e-14), (14, 1e-22)])
def solved(request):
    degree, tolerance = request.param
    path = collocation.solve(stiff, floats, [arb(1), arb(1)], lambda t: np.array([np.exp(-2 * t), np.exp(-t)]) * (1 + 1e-7),
                             np.ones(2), np.ones(2), "stiff", degree, tolerance, first=1e-6, end=1.0)
    ctx.prec = 160
    return path, tolerance


def test_stiff_solution(solved):
    path, tolerance = solved
    ctx.prec = 160
    assert path.times()[-1] == 1.0
    end = [p(arb(1)) for p in path.of(len(path) - 1)]
    errors = [float(abs(v - (-k * arb(1)).exp())) for v, k in zip(end, (2, 1))]
    assert max(errors) < 10 * len(path) * tolerance


def test_no_jumps(solved):
    path, _ = solved
    assert len(path) > 3 and max(path.jumps()) == 0
    for k in range(len(path) - 1):
        for p, q in zip(path.of(k), path.of(k + 1)):
            assert p(arb(1)) == q(arb(0))  # equality of balls: both are exact
    assert [p(arb(0)) for p in path.of(0)] == [1, 1]


def test_defect_bound_contains_the_defect(solved):
    path, tolerance = solved
    model = Model.__new__(Model)
    model.at = SimpleNamespace(f=stiff)
    for k in (0, len(path) // 2, len(path) - 1):
        width, largest = path.width(k), np.zeros(2)
        for j in range(4):
            bound = path.defect(model, k, j, 4, len(path.pieces[0]["p"][0]) + 1)
            ctx.prec = 160
            for s in np.linspace(j / 4, (j + 1) / 4, 40):
                x = [p(arb(float(s))) for p in path.of(k)]
                d = np.array([float(abs(p.derivative()(arb(float(s))) / width - f)) for p, f in zip(path.of(k), stiff(x))])
                assert (d <= bound).all()
                largest = np.maximum(largest, d)
            assert (bound * float(width) < 100 * tolerance).all()
        if k == len(path) // 2:  # the first step is far shorter than it could be
            assert largest.max() * float(width) > 1e-3 * tolerance  # the defect is not zero between the nodes
    nodes = collocation.radau(len(path.pieces[0]["p"][0]) - 1)
    x = [p(arb(float(nodes[2]))) for p in path.of(0)]
    at_node = max(float(abs(p.derivative()(arb(float(nodes[2]))) / path.width(0) - f)) for p, f in zip(path.of(0), stiff(x)))
    assert at_node * float(path.width(0)) < tolerance / 50  # and says nothing at the nodes


def test_restriction(solved):
    path, _ = solved
    row = path.part(1, 3, 4)
    for s in (-1, 0.3, 1):
        whole = [float(p((arb(7) + arb(float(s))) / 8)) for p in path.of(1)]
        assert np.allclose(row @ float(s) ** np.arange(row.shape[1]), whole, rtol=1e-14, atol=0)


def test_growth_with_a_source():
    m, g, h = np.array([[-1e4, 3.0], [2.0, 1.5]]), np.array([5.0, 1e-3]), 0.7
    end, top = closing.along(m, g, h, np.array([1.0, 1e-6]))
    whole = np.block([[m, g[:, None]], [np.zeros((1, 3))]])
    values = np.array([(expm(whole * t) @ [1.0, 1e-6, 1.0])[:2] for t in h * np.append(np.linspace(0, 1, 97), 2.0 ** -np.arange(5, 40))])
    assert np.allclose(end, values[96], rtol=1e-10)
    assert (top * (1 + 1e-10) >= values).all() and np.allclose(top, values.max(0), rtol=0.05)
