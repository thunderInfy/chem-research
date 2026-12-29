"""The enclosure of the moving-frame bound contains what it should: a turning frame with a known answer, and a small reactor."""
import sys
from fractions import Fraction
from math import comb
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest
from flint import arb, arb_mat, ctx
from made_up import mechanism_text, sources, thermo_text

HERE = Path(__file__).resolve().parents[1] / "experiments" / "vign1"
NAMES = ("check", "check_frame", "search", "reactor", "growth", "scaling", "frames", "enclose")

# Other experiments also have a module `check`: import ours, then put back what was there.
saved = {name: sys.modules.pop(name, None) for name in NAMES}
sys.path.insert(0, str(HERE))
try:
    import check_frame as checker
    import enclose
    from check import ball, reactor_of
    from search import problem_of
finally:
    sys.path.remove(str(HERE))
    for name in NAMES:
        sys.modules.pop(name, None)
        if saved[name] is not None:
            sys.modules[name] = saved[name]

FAST, SPEED = 1e3, 0.3


@pytest.fixture(scope="module")
def reactor(tmp_path_factory):
    """A + B => B + B and A + B => C + B, with a frame and a path that are only smooth, not a solution: x and P are data here."""
    folder = tmp_path_factory.mktemp("small")
    files = folder / "mech.txt", folder / "therm.txt"
    files[0].write_text(mechanism_text("A+B=>B+B 1.0E13 0 3000\nA+B=>C+B 2.5E12 0 3000"))
    files[1].write_text(thermo_text(B=("H   1", -20000, 0), C=("H   1", -12000, 0)))
    r = reactor_of(problem_of(sources(files), 1100, 101325, {"A": "1", "B": "0.01"}, ["A", "C"]), *sources(files))
    b = float(r.start["B"])
    x = np.array([[1200.0, 6.0, 0.9, 0.2], [40 * b, 1.5 * b, 0.3 * b, -0.1 * b]])
    angles = 0.7 + 0.2 * np.linspace(-1, 1, 5) ** 2
    c, s = np.cos(angles), np.sin(angles)
    p = enclose.frame_polynomial(np.moveaxis(np.array([[c, -s], [s, c]]), -1, 0))
    exact, floats = r.at(ball), r.at(float)
    size = np.array([400.0, 50 * b])
    return (lambda v: exact.f(v, True)[1]), (lambda v: floats.f(v, True)[1]), (x, p, 1e-7, size, np.array([0.0, b]))


def cases(reactor):
    turn = enclose.turning(FAST, SPEED)
    yield turn, turn, enclose.turn_case(FAST, SPEED, 0.5, 1.0)
    yield reactor


def excess(found, exact):
    """Smallest amount by which an entry is above, over the largest entry."""
    return (found - exact).min() / np.abs(exact).max()


def test_the_exact_answer_of_the_turn():
    arguments = enclose.turn_case(FAST, 0.05, 0.5, 1.0)
    (found,), sizes = enclose.enclose(enclose.turning(FAST, 0.05), *arguments, widths=(0,))
    assert np.allclose(found, np.diag([1.0, -FAST]), atol=1e-6)
    assert sizes["error"] < 1e-9


def in_box(jacobian, x, p, half, size, floor, width, s, move):
    """A sampled at time s with x moved by `move` (in -1 .. 1) times the width of the tube."""
    grid = np.linspace(-1, 1, 201)
    reach = width * np.maximum(np.abs(x @ np.vander(grid, x.shape[1], increasing=True).T).max(1), floor)
    moved = x.copy()
    moved[:, 0] += reach * move
    return enclose.sampled(jacobian, moved, p, half, size, [s])[0]


def test_random_times_and_points_of_the_tube_lie_inside(reactor):
    rng = np.random.default_rng(5)
    widths = 0, 1e-4, 1e-2
    for balls, floats, arguments in cases(reactor):
        found, _ = enclose.enclose(balls, *arguments, widths=widths)
        largest = [np.full_like(found[0], -np.inf) for _ in widths]
        for s in (-1.0, 1.0, *rng.uniform(-1, 1, 300)):
            corner = rng.choice([-1.0, 1.0], len(found[0]))
            for i, w in enumerate(widths):
                for move in (corner, corner * rng.uniform(0, 1, len(corner))):
                    largest[i] = np.maximum(largest[i], in_box(floats, *arguments, w, s, move))
        for m, at in zip(found, largest):
            assert excess(m, at) > -1e-12
        # not far above either, and the tube is seen: its corners would not fit in M for r = 0
        assert np.abs(found[0] - largest[0]).max() < 0.05 * np.abs(largest[0]).max()
        assert excess(found[0], largest[2]) < -1e-4


def test_the_remainder_is_needed(reactor, monkeypatch):
    """What the kept terms miss is in the remainder: without it the enclosure misses sampled values."""
    def cube(x):  # with order 3 every kept term of the first entry is 0
        return [[x[0] * x[0] * x[0], 0 * x[0]], [0 * x[0], 0 * x[0] - 1]]
    line = np.array([[0.0, 1.0], [1.0, 0.0]]), np.eye(2)[None], 1.0, np.ones(2), np.ones(2)
    points = np.linspace(-1, 1, 41)
    for balls, floats, arguments, order in ((cube, cube, line, 3), (*reactor, 1)):
        at = enclose.sampled(floats, *arguments[:4], points).max(0)
        (found,), _ = enclose.enclose(balls, *arguments, widths=(0,), order=order)
        assert excess(found, at) > -1e-12
        with monkeypatch.context() as patch:
            patch.setattr(checker, "remainder", lambda jacobian, x, size, order: arb_mat(len(x), len(x)))
            (found,), _ = enclose.enclose(balls, *arguments, widths=(0,), order=order)
        assert excess(found, at) < -1e-3


def test_a_poor_inverse_is_paid_for_or_refused():
    turn, arguments = enclose.turning(FAST, SPEED), enclose.turn_case(FAST, SPEED, 0.5, 1.0)
    at = enclose.sampled(turn, *arguments[:4], np.linspace(-1, 1, 41)).max(0)
    (good,), _ = enclose.enclose(turn, *arguments, widths=(0,))
    (poor,), sizes = enclose.enclose(turn, *arguments, widths=(0,), degree=1)
    assert sizes["error"] > 1e-2
    assert excess(poor, at) > 0 and np.all(poor >= good - 1e-9)
    with pytest.raises(enclose.Rejected):
        enclose.enclose(enclose.turning(FAST, 3.0), *enclose.turn_case(FAST, 3.0, 0.5, 1.0), widths=(0,), degree=0)


def test_splitting_keeps_the_enclosure():
    turn, (x, p, half, size, floor) = enclose.turning(FAST, SPEED), enclose.turn_case(FAST, SPEED, 0.5, 1.0)
    whole = enclose.sampled(turn, x, p, half, size, np.linspace(-1, 1, 41)).max(0)
    parts = [enclose.enclose(turn, a, b, half / 4, size, floor, widths=(0,))[0][0] for a, b in enclose.split(x, p, 4)]
    assert excess(np.max(parts, axis=0), whole) > -1e-12


def test_the_parts_cover_the_subinterval_and_its_tube(reactor):
    """Points of the tube around the unsplit x(t), at random times and at the ends of the parts, are inside the largest over the parts."""
    rng = np.random.default_rng(6)
    for balls, floats, (x, p, half, size, floor) in cases(reactor):
        parts = enclose.split(x, p, 4)
        found = np.max([enclose.enclose(balls, a, b, half / 4, size, floor, widths=(1e-4,))[0][0] for a, b in parts], axis=0)
        for i, (a, b) in enumerate(parts):
            for s in (*np.linspace(-1, 1, 3), *rng.uniform(-1, 1, 40)):
                whole = (2 * i + 1 + s) / 4 - 1
                # the tube of a part is measured by |x| on the part, so take the same reach around the unsplit x(t)
                reach = 1e-4 * np.maximum(np.abs(a @ np.vander(np.linspace(-1, 1, 201), a.shape[1], increasing=True).T).max(1), floor)
                moved = x.copy()
                moved[:, 0] += reach * rng.choice([-1.0, 1.0], len(x))
                assert excess(found, enclose.sampled(floats, moved, p, half, size, [whole])[0]) > -1e-12
        for (a, b), (c, d) in zip(parts, parts[1:]):  # the join is only as good as the rounding, but not worse
            sign = (-1.0) ** np.arange(max(c.shape[1], len(d)))
            assert np.allclose(a.sum(1), c @ sign[:c.shape[1]], rtol=1e-14, atol=1e-14 * np.abs(x).max())
            assert np.allclose(b.sum(0), np.tensordot(sign[:len(d)], d, 1), rtol=0, atol=1e-14)


def test_the_chebyshev_weights_are_exact():
    """Up to the degree of V (J~ P - P') and beyond: s^k = 2^(1 - k) sum of C(k, j) T_(k - 2j), with half of the term of T_0."""
    top = enclose.INVERSE + enclose.ORDER - 1 + 4
    for k in range(1, top + 5):
        weights = np.polynomial.chebyshev.poly2cheb([0] * k + [1])
        exact = [Fraction(0)] * (k + 1)
        for j in range(k // 2 + 1):
            exact[k - 2 * j] = Fraction(comb(k, j), 2 ** (k - 1)) / (2 if 2 * j == k else 1)
        assert [Fraction(float(w)) for w in weights] == exact


def test_the_shares_add_up_to_the_change_of_the_growth():
    rng = np.random.default_rng(3)
    turns = np.array([np.linalg.qr(m)[0] for m in rng.normal(size=(33, 3, 3))])
    data = SimpleNamespace(frames={"fixed": turns}, first=np.array([1.0, 0.1, 2.0]), last=np.array([3.0, 1.0, 0.5]))
    problem = SimpleNamespace(data=data, edges=np.array([0, 0.5, 0.7, 1.5, 2.0]), size=np.array([1.0, 2.0, 0.5]))
    before = rng.uniform(0, 1, (4, 3, 3)) - np.eye(3)
    after = before + 1e-6 * rng.uniform(0, 1, (4, 3, 3))
    change = np.log(10) * (enclose.growth(problem, after) - enclose.growth(problem, before))
    assert enclose.shares(problem, before, after).sum() == pytest.approx(change, rel=0.1)
    # with M a multiple of 1 the first order is exact in each subinterval
    scalar, more = np.array([-np.eye(3)] * 4), np.array([(d - 1) * np.eye(3) for d in (1e-4, 0, 3e-4, 0)])
    assert np.allclose(enclose.shares(problem, scalar, more), [0.5e-4, 0, 2.4e-4, 0], rtol=1e-9, atol=1e-15)


def test_ranges_and_the_precision_is_put_back():
    before = ctx.prec, ctx.cap
    middle, spread = enclose.ranges([arb_mat([[arb(c)]]) for c in (1, 0, 2, 0, -1)])  # 1 + 2 s^2 - s^4 is in [1, 2]
    assert middle[0] - spread[0] <= 1 and middle[0] + spread[0] >= 2 and spread[0] < 0.63
    enclose.enclose(enclose.turning(FAST, SPEED), *enclose.turn_case(FAST, SPEED, 0.5, 1.0), widths=(0,))
    assert (ctx.prec, ctx.cap) == before


def test_an_unbounded_jacobian_is_refused():
    def pole(x):
        return [[1 / x[0], arb(0)], [arb(0), arb(1)]]
    x = np.array([[0.5, 1.0], [1.0, 0.0]])  # x_0 passes 0
    with pytest.raises(enclose.Rejected):
        enclose.enclose(pole, x, np.eye(2)[None], 1.0, np.ones(2), np.ones(2), widths=(0,))


def test_the_rate_scale_is_the_length():
    """The same x and P run through in half the time: P' doubles, J does not."""
    x, p, half, size, floor = enclose.turn_case(FAST, SPEED, 0.5, 1.0)
    (found,), _ = enclose.enclose(enclose.turning(FAST, 2 * SPEED), x, p, half / 2, size, floor, widths=(0,))
    assert excess(found, enclose.sampled(enclose.turning(FAST, 2 * SPEED), x, p, half / 2, size, np.linspace(-1, 1, 41)).max(0)) > -1e-12
    assert found[1, 0] < 1


def test_the_followed_frame_is_halved_where_it_turns_fast(monkeypatch):
    """Two subintervals of length 1: the angle rests in the first and swings in the second."""
    x = np.zeros((2, 2, enclose.FIT + 1))
    x[:, 1, 0] = 1
    x[1, 0, :6] = 0.6 * np.array([1, 5, 0, -20, 0, 16])  # 0.6 (1 + T_5), 0 at the start
    jacobian = enclose.turning(100.0, 0.0)

    def small(self, case, limit):
        self.degree, self.sources, self.x, self.edges = 4, [], x, np.array([0.0, 1.0, 2.0])
        self.floats = SimpleNamespace(f=lambda v, both: (None, jacobian(v)))
        self.data = SimpleNamespace(logs={"fixed": np.zeros((1, 2))}, first=np.ones(2), last=np.ones(2))
    monkeypatch.setattr(enclose.Problem, "__init__", small)
    monkeypatch.setattr(enclose.frames, "kept", lambda name, sources, make: make())
    found = enclose.Followed("made up", 1.2, 64)
    lengths = np.diff(found.edges)
    assert lengths[0] == 1 and len(found) > 3 and lengths.sum() == 2 and lengths.min() >= 1 / 8
    assert len(found.data.times) == 8 * len(found) + 1 and len(found.x) == len(found)
    for k, h in enumerate(lengths):
        gain = h * enclose.rate(found.data.inside(8 * k, 8 * k + 8, "fixed", 4))
        assert gain <= 1.2 or h == 1 / 8
        for s in (-1, 0.3, 1):  # the same x(t) as before
            t = found.edges[k] + h * (s + 1) / 2
            old = min(int(found.edges[k]), 1)
            assert np.allclose(np.polynomial.polynomial.polyval(s, found.x[k].T),
                               np.polynomial.polynomial.polyval(2 * (t - old) - 1, x[old].T), atol=1e-12)
        # Q belongs to J of x(t): what is left below the diagonal is the speed of the turn, up to a lag of its change / fast rate
        q, j = found.data.frames["fixed"][8 * k + 8], found.data.js[8 * k + 8]
        assert np.allclose(j, jacobian(found.x[k].sum(1)))
        speed = found.x[k][0] @ np.arange(enclose.FIT + 1) * 2 / h
        assert abs(abs((q.T @ j @ q)[1, 0]) - abs(speed)) < 480 / 100 + 0.5  # the largest |x_0''| is 480, at the end
