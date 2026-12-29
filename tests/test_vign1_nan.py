"""NaN and balls without bounds in the float search of experiments/vign1: a comparison with NaN is false and max() of Python depends on
its position, so each place that decides something must refuse them itself."""
import math
import sys
from types import SimpleNamespace

import numpy as np
import pytest
from flint import arb, ctx
from test_vign1_unknown import B4, B7, is_unknown, ours, toy  # noqa: F401 (toy is a fixture)

from chemcert.check import Rejected

closing, collocation, search = (ours[name] for name in ("closing", "collocation", "search"))
NAN, WIDE = arb("nan"), arb(0, "inf")  # the middle of WIDE is 0


def decay(bad, monkeypatch):
    """solve() for x' = -x, y' = -2 y on [0, 1]. bad(place, f) may change f; place: "node" inside collocate, then "slope" for f at the
    start of a piece, and "between" for the two f between the nodes."""
    inside, calls, real, places = [], [], collocation.collocate, []

    seen = set()

    def collocate(*arguments):
        inside.append(1)
        try:
            result = real(*arguments)
            places[:] = ["between", "between"] if "slope" in seen else ["slope", "between", "between"]
            return result
        finally:
            inside.pop()

    def exact(x):
        calls.append(1)
        assert len(calls) < 5000, "the solver goes on with tiny steps"
        place = "node" if inside else places.pop(0) if places else "slope"  # after the two between: the start of the next piece
        seen.add(place)
        return bad(place, [-x[0], -2 * x[1]])

    def floats(points):
        return points * [-1.0, -2.0], np.tile(np.diag([-1.0, -2.0]), (len(points), 1, 1))
    monkeypatch.setattr(collocation, "collocate", collocate)
    saved = ctx.prec
    try:
        return collocation.solve(exact, floats, [arb(1), arb(1)], lambda t: np.array([np.exp(-t), np.exp(-2 * t)]), np.ones(2), np.ones(2),
                                 "decay", 8, 1e-14, first=1e-3, end=1.0)
    finally:
        ctx.prec = saved


@pytest.mark.parametrize("value", [NAN, WIDE], ids=["nan", "wide"])
@pytest.mark.parametrize("place, i", [("slope", 0), ("slope", 1), ("between", 0), ("between", 1)])  # the first is the first term of all
def test_estimate_that_is_not_finite(monkeypatch, place, i, value):
    def bad(where, f):
        return [value if where == place and k == i else v for k, v in enumerate(f)]
    with pytest.raises(Rejected, match=r"decay: the step became too short at t = 0.*last cause: .*estimate of the defect is not finite"):
        decay(bad, monkeypatch)


@pytest.mark.parametrize("value", [NAN, WIDE], ids=["nan", "wide"])
@pytest.mark.parametrize("place", ["node", "between"])
def test_step_is_halved(monkeypatch, place, value):
    """One bad value at the first try only: the step is halved and the path is as good as any."""
    left = [1]

    def bad(where, f):
        return [f[0], value] if where == place and left and not left.clear() else f
    path = decay(bad, monkeypatch)
    assert path.times()[1] == pytest.approx(5e-4) and path.times()[-1] == 1.0
    end = [float(p(arb(1))) for p in path.of(len(path) - 1)]
    assert np.abs(np.array(end) - np.exp([-1, -2])).max() < 1e-12
    assert all(math.isfinite(piece["error"]) for piece in path.pieces)


@pytest.mark.parametrize("i, k", [(0, 3), (0, 4), (1, 1), (1, 3), (1, 4)])
def test_taylor_step(i, k):
    rows = [[arb(1000), arb(1), arb(1), arb(1), arb(1)], [arb(1), arb(1), arb(1), arb(1), arb(1)]]
    assert 0 < search.step(rows, 1e-8, 1e-2)[0] < 1
    rows[i][k] = NAN
    with pytest.raises(Rejected, match="no step length in floats at T = 1000.00 K: a term is not a number"):
        search.step(rows, 1e-8, 1e-2)


def test_taylor_coefficient_without_bounds():
    model = SimpleNamespace(at=SimpleNamespace(f=lambda x: [[WIDE]]))
    assert not search.taylor(model, [arb(1)], 1)[0][1].is_finite()


@pytest.mark.parametrize("side", [0, 1])
def test_bounds_that_are_not_finite(toy, monkeypatch, side):  # noqa: F811
    def euler(a, d, left, h):
        return tuple(np.full(len(left), np.nan if k == side else 0.0) for k in range(2))
    monkeypatch.setattr(search, "euler", euler)
    toy(B4)
    code, printed, out = toy.run("search")
    assert is_unknown(code, printed, "the bounds are not finite at T = 1100") and not out.exists()


@pytest.mark.parametrize("i", [0, 1])
def test_defect_that_is_not_finite_is_split(i):
    def defect(model, piece, j, parts, order):
        return np.where(np.arange(2) == i, np.nan if parts == 1 else 0.0, 0.0)
    path = SimpleNamespace(defect=defect, width=lambda piece: 1.0, part=lambda *_: np.ones((2, 1)))
    problem = SimpleNamespace(where=[(0, 0, 1)], path=path, setting=SimpleNamespace(model=None, floor=np.ones(2)))
    found = closing.OnPath.defect(problem, 0, 4, 1e-14)
    assert found["used"] == 2 and (found["defect"] == 0).all()


def test_bound_of_the_delay_that_is_not_finite(toy, monkeypatch):  # noqa: F811
    """f = -0.0 in floats at the end (B7), so the bound over the slope of T is infinite. The stages before are left out: they take 20 s."""
    toy(B7)
    certify = sys.modules["certify"]
    slope = SimpleNamespace(f=lambda x: [-0.0])
    problem = type("Problem", (), {"__len__": lambda self: 1, "x": np.array([[[1500.0]]])})()
    monkeypatch.setattr(certify, "Setting", lambda case: SimpleNamespace(path=lambda *_: None, floats=slope))
    for name, value in dict(OnPath=problem, defects={"defect": None}, enclosed=({0: dict(found=[0, 0])},), Frames=None).items():
        monkeypatch.setattr(closing, name, lambda *_, value=value: value)
    for end in (1e-10, np.nan):
        monkeypatch.setattr(closing, "recursion", lambda *_, end=end: (None, np.array([end])))
        code, printed, out = toy.run("certify")
        assert is_unknown(code, printed, "no bound on the error of the delay") and not out.exists()
