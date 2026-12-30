"""Attacks on experiments/vign1/check_frame.py: false claims, forged certificates, and problems that differ a little from the stated one.

Two problems with a known solution, so that every verdict can be compared with the truth:
  known    T = 2 - exp(-r t), a = exp(-2 r t), with a fast second direction (rate 1e8); r = 1 unless stated. T = 1.5 at ln(2)/r.
  cubic    T = 1 + 3t/2 - 9t^2/8 + t^3/4, three variables, polynomials that are exact. T rises to 1.625 at t = 1, falls to 1.5 at
           t = 2 and rises again, so it passes 1.5625 three times.
What was tried and what came out is in notes/attack-moving-frame.md. The attacks of test_vign1_check_frame.py are not repeated."""
import base64
import copy
import hashlib
import json
import lzma
import math
import os
import re
import subprocess
import sys
from fractions import Fraction
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest
from flint import arb, arb_mat, arb_series, ctx
from chemcert.mechanism import read_mechanism
from chemcert.source import Source
from made_up import mechanism_text, sources, thermo_text

HERE = Path(__file__).resolve().parents[1] / "experiments" / "vign1"
NAMES = ("check", "check_frame", "search", "reactor", "growth", "scaling", "frames", "enclose", "collocation", "closing", "certify", "attack_cantera",
         "attack_neighbours", "attack_two_readings")

# Other experiments also have a module `check`: import ours, then put back what was there.
saved = {name: sys.modules.pop(name, None) for name in NAMES}
sys.path.insert(0, str(HERE))
try:
    import attack_cantera
    import attack_two_readings
    import certify
    import check_frame as cf
    import collocation
    from check import Model, reactor_of
    from search import H2_FILES, hydrogen
finally:
    sys.path.remove(str(HERE))
    for name in NAMES:
        sys.modules.pop(name, None)
        if saved[name] is not None:
            sys.modules[name] = saved[name]

needs_h2 = pytest.mark.skipif(not all(p.exists() for p in H2_FILES), reason="mechanism not downloaded")
Rejected = cf.Rejected
FAST, BITS, TOLERANCE, DEPTH = 10**8, 40, 1e-20, 3


def problem(f, start, low, high):
    out = Model.__new__(Model)
    out.at, out.start, out.t_low, out.t_high = SimpleNamespace(f=f), [arb(v) for v in start], arb(low), arb(high)
    return out


def verdict(model, certificate, target):
    """None if it passes, else the reason."""
    try:
        cf.examine(model, certificate, cf.ball(target))
    except Rejected as error:
        return str(error)
    except cf.FAILURES as error:
        return f"{type(error).__name__}: {error}"


def changed(certificate, **values):
    return {**copy.deepcopy(certificate), **values}


# --- The two problems ---

def rates(x, r=1):
    t, a = x
    b = 2 - t
    return [r * b + b * b - a, (b * b - a) * FAST - 2 * r * a]


def jacobian(x, r=1):
    b = 2 - x[0]
    return [[-r - 2 * b, -1 + 0 * b], [-2 * FAST * b, -FAST - 2 * r + 0 * b]]


def floats(points):
    j = jacobian(points.T)
    return np.array(rates(points.T)).T, np.moveaxis(np.array([[np.broadcast_to(v, len(points)) for v in row] for row in j]), -1, 0)


def stiff(r=1, b0=1):
    return problem(lambda x, more=False: (rates(x, r), jacobian(x, r)) if more else rates(x, r), [2 - arb(b0), arb(b0)**2], 0.5, 1.9)


@pytest.fixture(scope="module")
def known():
    target = arb(1.5)
    path = collocation.solve(rates, floats, stiff().start, lambda t: np.array([2 - np.exp(-t), np.exp(-2 * t)]) * (1 + 1e-7),
                             np.ones(2), np.ones(2), "known", 14, TOLERANCE, first=1e-6, target=target)
    times = []
    for begin, k in zip(path.times(), range(len(path))):
        times += [begin + float(path.width(k)) * u / (4 << DEPTH) for u in range(4 << DEPTH)]
    b = np.exp(-np.array([*times, begin + float(path.width(k))]))
    one = np.ones(len(b))
    nodes = np.rint(np.moveaxis(np.array([[one, one / FAST], [-2 * b, one]]), -1, 0) * 2.0**BITS).astype(np.int64)
    ctx.prec = 160
    middle, reach = certify.nearest(path.delay(target) * 2**certify.TICK), 2**certify.TICK // 10**15
    pieces = [dict(length=p["length"], p=p["p"], cuts=[[DEPTH, 1]] * 2**DEPTH) for p in path.pieces]
    return dict(tick=certify.TICK, order=15, a=middle - reach, b=middle + reach, e=path.e, size=[1.0, 1.0], floor=[0.0, 1e-3],
                tube=1e-9, aim=100 * TOLERANCE, pieces=pieces, frames=dict(bits=BITS, data=cf.pack(nodes)))


SHIFT = [[0, 1, 0], [0, 0, 1], [0, 0, 0]]
CUBIC = [Fraction(1), Fraction(3, 2), Fraction(-9, 8), Fraction(1, 4)]
E, TICK = 80, 60


def integrators(low=-50.0, high=50.0):
    """T' = y, y' = z, z' = 3/2."""
    def f(x, more=False):
        out = [x[1], x[2], 0 * x[0] + arb(1.5)]
        return (out, [[arb(v) for v in row] for row in SHIFT]) if more else out
    return problem(f, [1, 1.5, -2.25], low, high)


def expand(coefficients, begin, length):
    """Integers / 2^E: the polynomial in t as one in s, t = begin + length s."""
    out = []
    for k in range(len(coefficients)):
        v = sum(c * math.comb(i, k) * begin**(i - k) for i, c in enumerate(coefficients) if i >= k) * length**k * 2**E
        assert v.denominator == 1
        out.append(int(v))
    return out


def derivative(c):
    return [k * v for k, v in enumerate(c)][1:]


def cubic(a, b, ends=(4,), depth=0, frame=None):
    """a, b in seconds. frame: matrices (5, 3, 3) of integers / 2^10 for every subinterval, or the identity."""
    pieces, begin = [], Fraction(0)
    for end in map(Fraction, ends):
        rows = [CUBIC, derivative(CUBIC), derivative(derivative(CUBIC))]
        pieces.append(dict(length=int((end - begin) * 2**TICK), p=[expand(row, begin, end - begin) for row in rows],
                           cuts=[[depth, 1]] * 2**depth))
        begin = end
    count = len(pieces) * 2**depth
    nodes = np.broadcast_to(np.eye(3, dtype=np.int64) * 1024, (4 * count + 1, 3, 3)) if frame is None else frame
    return dict(tick=TICK, order=6, a=int(Fraction(a) * 2**TICK), b=int(Fraction(b) * 2**TICK), e=[E] * 3, size=[1.0] * 3,
                floor=[1.0] * 3, tube=1e-9, aim=1e-20, pieces=pieces, frames=dict(bits=10, data=cf.pack(nodes)))


def temperature(t):
    return sum(c * Fraction(t)**k for k, c in enumerate(CUBIC))


def crossing(low, high, target):
    """A time near the crossing between low and high, by bisection on exact numbers."""
    low, high = Fraction(low), Fraction(high)
    rising = temperature(low) < target
    for _ in range(40):
        middle = (low + high) / 2
        low, high = (middle, high) if (temperature(middle) < target) == rising else (low, middle)
    return low


# --- The event ---

LEVEL, NEAR = Fraction(25, 16), Fraction(1, 2**30)


@pytest.mark.parametrize("ends, depth", [((4,), 0), ((4,), 3), ((4,), 6), ((1, 2, 4), 2)])
def test_only_the_first_crossing_can_be_proved(ends, depth):
    """Also when the whole bump lies inside one part."""
    model = integrators()
    first, second, third = (crossing(low, low + 1, LEVEL) for low in (0, 1, 2))
    if depth == 6:  # shorter parts, so that the range of T on a part is not much overestimated
        assert verdict(model, cubic(first - NEAR, first + NEAR, ends, depth), LEVEL) is None
    for a, b in ((second - NEAR, second + NEAR), (third - NEAR, third + NEAR), (first + NEAR, third), (first + NEAR, 1), (second, 3)):
        assert "before a" in verdict(model, cubic(a, b, ends, depth), LEVEL)
    for b in (first - NEAR, second + NEAR, 2):  # T is below the target there
        assert "at b" in verdict(model, cubic(0, b, ends, depth), LEVEL)
    assert verdict(model, cubic(0, 4, ends, depth), LEVEL) is None  # true: it is above at 4, and [0, 4] holds the first crossing


def test_a_maximum_that_only_touches():
    """T reaches 1.625 at t = 1 without passing it, and passes it after 2."""
    model, level = integrators(), Fraction(13, 8)
    third = crossing(2, 3, level)
    for a, b in ((1, 1), (third - NEAR, third + NEAR), (1, 4), (1 + NEAR, 4)):
        assert verdict(model, cubic(a, b, depth=4), level) is not None
    assert verdict(model, cubic(1 - Fraction(1, 2**5), 4, depth=8), level) is None


def test_the_ends_of_pieces():
    """a and b on a joint, b at the very end and one tick behind it, and the interval of one point."""
    model, first = integrators(), crossing(0, 1, LEVEL)
    c = cubic(0, 1, (Fraction(1, 2), 1), 2)
    assert verdict(model, c, LEVEL) is None and "end before b" in verdict(model, changed(c, b=c["b"] + 1), LEVEL)
    assert "at b" in verdict(model, cubic(Fraction(1, 2), Fraction(1, 2), (Fraction(1, 2), 1), 2), LEVEL)
    assert verdict(model, cubic(first, first, (1,), 2), LEVEL) is not None
    assert verdict(model, changed(c, a=2 * c["b"], b=2 * c["b"]), LEVEL)


# --- P between its five points ---

def scalar(q):
    return np.array([[[int(q(Fraction(i, 2)) * 1024) if u == v else 0 for v in range(3)] for u in range(3)] for i in range(-2, 3)])


def test_p_singular_between_the_nodes():
    model = integrators()
    forged = {"two roots": scalar(lambda s: s * s - Fraction(9, 16)), "double root": scalar(lambda s: (s - Fraction(1, 4))**2),
              "almost": scalar(lambda s: (s - Fraction(1, 4))**2 + Fraction(1, 1024))}
    determinant = scalar(lambda s: Fraction(1))
    for i, s in enumerate((-1, -0.5, 0, 0.5, 1)):
        determinant[i, 0, 1] = determinant[i, 1, 0] = int(1024 * s)
        determinant[i, 1, 1] = 64
    forged["determinant"] = determinant  # 1/16 - s^2, no entry of the diagonal is 0
    for name, frame in forged.items():
        assert all(round(np.linalg.det(m / 1024), 9) for m in frame), name
        assert "V is not close" in verdict(model, cubic(0, Fraction(3, 4), (Fraction(3, 4),), 0, frame), LEVEL), name


def test_random_p_against_samples():
    """Whatever P is: where the bounds are given, det P has no change of sign on a fine grid, and they are above |P| and |P^-1|."""
    rng, grid, passed, singular = np.random.default_rng(5), np.linspace(-1, 1, 801), 0, 0
    powers = np.vander(grid, 5, increasing=True)
    zero = [[arb(0), arb(0)], [arb(0), arb(0)]]
    interpolation = np.array([[float(Fraction(int(v.p), int(v.q))) for v in row] for row in cf.INTERPOLATION.tolist()])
    for _ in range(250):
        nodes = np.eye(2) * 64 + rng.integers(-50, 51, (5, 2, 2))
        nodes = nodes.astype(np.int64)
        ctx.prec = 160
        p = cf.frame_on(nodes, 6, 0, 1)
        values = np.einsum("gk,kij->gij", powers, np.tensordot(interpolation, nodes / 64, 1))
        changes = len(set(np.sign(np.linalg.det(values)))) > 1
        singular += changes
        try:
            _, shape, inverse, _ = cf.frame_bounds(lambda x: zero, [[arb(1)], [arb(1)]], p, arb(1), [arb(1), arb(1)], [None])
        except Rejected:
            continue
        passed += 1
        assert not changes
        assert (abs(values) <= shape * (1 + 1e-12)).all() and (abs(np.linalg.inv(values)) <= inverse * (1 + 1e-9)).all()
    assert passed > 20 and singular > 20


# --- The temperature range ---

def test_a_breakpoint_inside_the_tube():
    """T starts at 1 and ends at 5: a limit less than the radius of the tube away from the path must be noticed."""
    c = cubic(0, 4, depth=4)
    for low, high, passes in ((0.5, 6.0, True), (1 - 1e-10, 6.0, False), (1.0, 6.0, False), (0.5, float(temperature(4)) + 1e-10, False),
                              (0.5, 1.55, False), (2.0, 6.0, False)):
        found = verdict(integrators(low, high), c, LEVEL)
        assert (found is None) == passes and (passes or "NASA" in found)


# --- A slightly different problem ---

SMALL = [sign * Fraction(1, 2**k) for k in (20, 48, 49, 50, 51) for sign in (1, -1)]


@pytest.mark.parametrize("kind", ["rate", "start"])
def test_the_certificate_of_a_problem_that_differs_a_little(known, kind):
    """The strongest attack: path and frame belong to r = 1 and b(0) = 1, the problem has another r or b(0) that differs by d. The
    truth is ln(2)/r or ln(2 b(0)). Whatever passes must hold it, and the interval, 1e-15 s on both sides, decides near d = 1e-15."""
    passed = []
    for d in SMALL:
        value = cf.ball(1 + d)
        found = verdict(stiff(r=value) if kind == "rate" else stiff(b0=value), known, Fraction(3, 2))
        ctx.prec = 160
        truth = (arb(2).log() / value if kind == "rate" else (2 * value).log()) * arb(2)**known["tick"]
        inside = truth > known["a"] and truth < known["b"]
        assert inside or truth < known["a"] or truth > known["b"]
        assert inside or found, f"VERIFIED for a false claim, d = {float(d)}"
        if found is None:
            passed.append(abs(d))
    assert Fraction(1, 2**51) in passed and Fraction(1, 2**48) not in passed


# --- A smooth path that fits a false interval ---

@pytest.mark.parametrize("how, power, sign, stopped", [("stretched", 20, 1, "tube"), ("stretched", 46, -1, "reached before a"),
                                                       ("ramp", 46, 1, "reached before a")])
def test_a_path_that_reaches_the_target_at_the_forged_time(known, how, power, sign, stopped):
    """No jump anywhere, and p_T passes 1.5 inside the forged interval, so only the defect can stop it. Stretched: all times and the
    interval longer by 2^-power. Ramp: T moved up linearly over the piece that holds a, so that it arrives earlier by 2^-power s."""
    c, unit = changed(known), 2**known["tick"]
    if how == "stretched":
        for p in c["pieces"]:
            p["length"] += sign * (p["length"] >> power)
        c["a"], c["b"] = (c[k] + sign * (c[k] >> power) for k in "ab")
    else:
        now = 0
        for p in c["pieces"]:
            if now + p["length"] >= c["a"]:
                break
            now += p["length"]
        s = Fraction(c["a"] - now, p["length"])
        p["p"][0][1] += round(sign * Fraction(1, 2**(power + 1)) / s * 2**c["e"][0])  # T' = 1/2 at the target
        c["a"], c["b"] = (c[k] - sign * (unit >> power) for k in "ab")
    ctx.prec = 160
    truth = arb(2).log() * unit
    assert truth < c["a"] or truth > c["b"]
    assert stopped in verdict(stiff(), c, Fraction(3, 2))


def scaled(certificate, factor):
    nodes = cf.unpack(certificate["frames"]["data"], 4 * sum(len(p["cuts"]) for p in certificate["pieces"]) + 1, 2)
    return cf.pack(nodes * np.asarray(factor))


CHOICES = {
    "S small": dict(size=[1e-300, 1e-300]), "S large": dict(size=[1e300, 1e300]), "S apart": dict(size=[1e-300, 1e300]),
    "S denormal": dict(size=[5e-324, 5e-324]), "S by 1e8": dict(size=[1e8, 1.0]),
    "tube 1e300": dict(tube=1e300), "tube 1e-300": dict(tube=1e-300), "tube 1e-2": dict(tube=1e-2),
    "floor 1e308": dict(floor=[1e308, 1e308]), "floor of a": dict(floor=[0.0, 1e300]),
    "aim 1e300": dict(aim=1e300), "aim denormal": dict(aim=5e-324), "order 1": dict(order=1), "order 60": dict(order=60),
}


@pytest.mark.parametrize("name", CHOICES)
def test_no_choice_proves_a_false_interval(known, name):
    """The interval moved by 4e-15 s to either side, with S, tube, floor, aim and order free: powers of 2 near both ends of the doubles."""
    c, move = changed(known, **CHOICES[name]), 4 * (known["b"] - known["a"]) // 2
    for sign in (1, -1):
        with np.errstate(all="ignore"):
            assert verdict(stiff(), changed(c, a=c["a"] + sign * move, b=c["b"] + sign * move), Fraction(3, 2))


@pytest.mark.parametrize("factor", [1, 2, [[1, -1], [1, -1]], [[-1, 0], [0, 1]], 2**22])
def test_p_scaled_or_with_other_columns(known, factor):
    """P times a constant matrix is as good a frame, if it stays invertible: true claims only. The last factor overflows 64 bits."""
    c = changed(known)
    c["frames"]["data"] = scaled(known, factor)
    move = 2 * (known["b"] - known["a"])
    for sign in (1, -1):
        assert verdict(stiff(), changed(c, a=c["a"] + sign * move, b=c["b"] + sign * move), Fraction(3, 2))


# --- Rounding ---

def test_up_is_never_below():
    ctx.prec = 160
    values = [arb(0), arb((1, -5000)), arb((1, -1074)), arb((3, -1075)), arb((1, -1076)), arb((2**53 + 1, 0)), arb((2**54 + 1, -1)),
              arb((2**53 - 1, 971)), arb((2**54 - 1, 970)), arb((1, 1024)), arb((1, 90000)), arb(1) / 3]
    for v in [*values, *(-v for v in values)]:
        with np.errstate(over="ignore"):
            u = cf.up(v)
        assert u > v.upper() or (u == math.inf and v > 1e308)
        assert u >= float(v)
    for v in (arb("nan"), arb("inf"), arb(0, "inf"), -arb("inf")):
        with pytest.raises(Rejected):
            cf.up(v)


# --- The steps of w ---

class March:
    """`march` with chosen bounds on every part of the first subintervals, and every step it takes recorded."""

    def __init__(self, monkeypatch, propose=None):
        self.chain = cf.Chain(cubic(0, 4, (1, 4), 1), 3)
        self.calls, self.monkeypatch, original = [], monkeypatch, cf.euler

        def euler(a, d, left, h):
            asked = left.copy()
            try:
                out = (propose or original)(a, d, left, h)
            except (Rejected, ValueError):
                self.calls.append((asked, None, h))
                raise
            self.calls.append((asked, [np.array(v) for v in out], h))
            return out
        monkeypatch.setattr(cf, "euler", euler)

    def run(self, matrices, g=1e-18):
        rows = [[dict(m=m, shape=np.eye(3), inverse=np.eye(3), d=np.full(3, g), rho=np.full(3, 1e-9), top=2.2, rises=False)]
                for m in matrices]
        start = [p(arb(0)) for p in self.chain.polynomials[0]]
        return cf.march(self.chain, start, rows, arb(1.2), 0, 4 << TICK)


LENGTHS = [Fraction(1, 2), Fraction(1, 2), Fraction(3, 2), Fraction(3, 2)]  # of the four parts


def replay(calls, matrices, g):
    """All the claims about w, again from the recorded calls and in exact fractions: the steps divide each part, w never falls between
    them, and w' > M w + g at both ends of each. Returns the numbers of steps."""
    calls, taken, last = iter(calls), [], [Fraction(0)] * 3
    for m, length in zip(matrices, LENGTHS):
        m, done, steps = [[Fraction(v) for v in row] for row in m], Fraction(0), 0
        while done < length:
            _, out, h = next(calls)
            if out is None:
                continue
            h = Fraction(h)
            assert (length / h / cf.STEPS).numerator.bit_count() == 1 and (length / h / cf.STEPS).denominator == 1 and done % h == 0
            left, right = [[Fraction(v) for v in side] for side in out]
            assert all(0 < v and u <= v for u, v in zip(last, left))
            for side in (left, right):
                for i in range(3):
                    assert (right[i] - left[i]) / h > sum(m[i][k] * side[k] for k in range(3)) + Fraction(g)
            done, last, steps = done + h, right, steps + 1
        assert done == length
        taken.append(steps)
    assert next(calls, None) is None
    return taken


def fails(pattern):
    """A proposal that fails where pattern(number of the call, h) says so."""
    original, number = cf.euler, iter(range(10**9))

    def propose(a, d, left, h):
        if pattern(next(number), h):
            left[:] = 1e9  # what a failed attempt leaves behind
            raise Rejected("no bound found on a subinterval")
        return original(a, d, left, h)
    return propose


def test_halved_steps_replayed_exactly(monkeypatch):
    """Failures at random calls: steps of many lengths, each used once, and w goes on from the last accepted end."""
    rng, most = np.random.default_rng(7), 0
    for _ in range(12):
        matrices = [np.where(np.eye(3) > 0, -10.0**rng.uniform(-2, 3, 3), 10.0**rng.uniform(-3, -1, (3, 3))) for _ in range(4)]
        random = np.random.default_rng(rng.integers(10**9)).random(100000)
        with monkeypatch.context() as patch:
            run = March(patch, fails(lambda number, h: random[number] < 0.2))
            run.run(matrices)
        most = max(most, *replay(run.calls, matrices, 1e-18))
    assert most > cf.STEPS + 4


def test_a_part_without_w_is_rejected(monkeypatch):
    """No proposal at all, or none in the last smallest step of a part: refused after 12 halvings, not skipped."""
    for part in range(4):
        where = Fraction(1, 2**cf.HALVINGS * cf.STEPS)
        calls = []

        def propose(a, d, left, h, original=cf.euler):
            if a[0, 0] == -1 - part:
                calls.append(h)
                raise ValueError("Singular matrix")
            return original(a, d, left, h)
        with monkeypatch.context() as patch, pytest.raises(Rejected, match=rf"subinterval {part}.*Singular"):
            March(patch, propose).run([-np.eye(3) * (1 + k) for k in range(4)])
        assert [Fraction(h) for h in calls] == [LENGTHS[part] / cf.STEPS / 2**k for k in range(cf.HALVINGS + 1)]
        assert Fraction(calls[-1]) == LENGTHS[part] * where


LIES = {
    "w falls at a joint": lambda left, right: (left / 2, right), "right end below left": lambda left, right: (left, left / 2),
    "constant": lambda left, right: (left, left), "right end a little low": lambda left, right: (left, left + (right - left) * (1 - 1e-6)),
    "zero": lambda left, right: (0 * left, right), "negative": lambda left, right: (-left, right),
    "NaN": lambda left, right: (left, right * math.nan), "one NaN": lambda left, right: (np.where(np.eye(3)[0] > 0, math.nan, left), right),
    "infinite": lambda left, right: (left, right + math.inf), "both infinite": lambda left, right: (left + math.inf, right + math.inf),
    "huge": lambda left, right: (left, right + 1e300),
}


@pytest.mark.parametrize("name", LIES)
def test_a_wrong_proposal_is_not_believed(monkeypatch, name):
    original, number = cf.euler, iter(range(10**9))

    def propose(a, d, left, h):
        out = original(a, d, left, h)
        return LIES[name](*out) if next(number) == 11 else out  # in the second part
    with np.errstate(all="ignore"), pytest.raises(Rejected, match="subinterval 1"):
        March(monkeypatch, propose).run([np.array([[1.0, .1, .1], [.1, 1.0, .1], [.1, .1, 1.0]])] * 4)


# --- The file, through `main` ---

@pytest.fixture
def program(known, monkeypatch, tmp_path, capsys):
    """main() on the text of a certificate of the problem `known`, with that problem in place of the reactor."""
    monkeypatch.setattr(cf, "reactor_of", lambda *names: None)
    monkeypatch.setattr(cf, "Model", lambda reactor: stiff())
    files = tmp_path / "mechanism", tmp_path / "thermo"
    files[0].write_text(mechanism_text("A+B=>C+B 1.0E13 0 0"))
    files[1].write_text(thermo_text())
    good = dict(known, problem=dict(t0="1", rise="0.5", pressure="1", moles={}, mechanism="", thermo=""))

    def run(text, *flags):
        path = tmp_path / "certificate.json"
        path.write_bytes(text if isinstance(text, bytes) else text.encode())
        monkeypatch.setattr(sys, "argv", ["check_frame.py", str(path), *map(str, files), *flags])
        with np.errstate(all="ignore"):
            code = cf.main()
        out = capsys.readouterr().out
        assert out.startswith("VERIFIED:" if code == 0 else "UNKNOWN: rejected,")
        return code == 0, out
    return good, run


def other_spellings(data):
    """Other texts that hold the frames of `data`. b64decode alone takes some of them and refuses others."""
    compressed = base64.b64decode(data)
    padded = compressed + bytes(-len(compressed) % 12)  # of a length that needs no "=", with the zero bytes that .xz files may end with
    letters = "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/"
    for more in (b"\0", bytes(2), bytes(3), bytes(4), lzma.compress(b""), b"x"):
        yield base64.b64encode(compressed + more).decode()
    for more in ("AAAA", "=", "====", "\n", " "):
        yield data + more
    yield base64.b64encode(padded).decode() + "AAAA"
    for more in range(1, 3):  # with "=" at the end, the last letter has bits that no byte uses
        text = base64.b64encode(compressed[:len(compressed) // 3 * 3 - more]).decode().rstrip("=")
        yield text[:-1] + letters[letters.index(text[-1]) + 1] + "=" * more


def test_frames_have_one_spelling(program):
    """Data + "AAAA" used to pass if the data ends without "=", and to fail behind a "=". The length of the frames of `known` depends on
    the kernel that OpenBLAS picks for the processor, so the same test could pass on one machine and fail on another."""
    count = 6
    for size in range(1, 4):  # so that every number of "=" occurs
        nodes = np.arange(count * size * size).reshape(count, size, size) * 10**9
        text = cf.pack(nodes)
        assert (cf.unpack(text, count, size) == nodes).all()
        for other in other_spellings(text):
            with pytest.raises((Rejected, *cf.FAILURES)):
                cf.unpack(other, count, size)
    with pytest.raises(Rejected, match="not a text"):
        cf.unpack(text.encode(), count, size)


@pytest.mark.parametrize("change, message", [
    (dict(tick=10**400), "tick"), (dict(tick=10**9), "tick"), (dict(tick=1001), "tick"), (dict(e=[10**400] * 2), "an exponent that is too large"),
    (dict(e=[-10**9] * 2), "an exponent that is too large"), (dict(e=[10001] * 2), "an exponent that is too large")])
def test_numbers_that_would_fill_the_memory(program, change, message):
    good, run = program
    passed, out = run(json.dumps({**good, **change}))
    assert not passed and message in out


def test_the_printed_numbers(program):
    """The width is not below the difference of the printed ends, and the margins are called what they are."""
    good, run = program
    for wider in range(0, 10**15, 3 * 10**14):
        passed, out = run(json.dumps(dict(good, b=good["b"] + wider)))
        low, high, width = map(Fraction, re.search(r"that is\n  \[(\S+), (\S+)\] s, width (\S+) s", out).groups())
        assert passed and high - low <= width <= (high - low) * Fraction(12, 10)
    assert "plain doubles, for information, and not certified:\n    " in out


@pytest.mark.parametrize("jobs", ["1", "2"])
@pytest.mark.parametrize("error", [MemoryError, RecursionError])
def test_a_machine_that_is_too_small_gives_no_verdict(program, monkeypatch, error, jobs):
    good, run = program
    original, count = cf.local, sum(len(p["cuts"]) for p in good["pieces"])

    def local(model, chain, k):
        if k == count // 2:
            raise error("too much")
        return original(model, chain, k)
    monkeypatch.setattr(cf, "local", local)
    monkeypatch.setitem(sys.modules, "check_frame", cf)
    passed, out = run(json.dumps(good), "--jobs", jobs)
    assert not passed and out == f"UNKNOWN: rejected, {error.__name__}: too much\n"


def test_forged_files(program):
    good, run = program
    text = json.dumps(good)
    data = good["frames"]["data"]
    assert run(text)[0]
    assert run(json.dumps(dict(good, unknown=[1], w=[[0]], pieces=[dict(p, w=0) for p in good["pieces"]])))[0]  # ignored, and never printed

    def at(value, *keys):
        c = copy.deepcopy(good)
        inner = c
        for key in keys[:-1]:
            inner = inner[key]
        inner[keys[-1]] = value
        return json.dumps(c)
    first = good["pieces"][0]
    bad = [
        *(at(value, key) for key in ("tick", "order", "a", "b", "e", "size", "floor", "tube", "aim", "pieces", "frames")
          for value in (None, True, "1", -1, 1.5, [], {}, math.nan, math.inf, [math.nan] * 2, [None] * 2, 10**400)
          if (key, value) != ("aim", 1.5)),
        *(at(value, "pieces", 1, "length") for value in (0, -first["length"], 1.0, True, None, math.nan, first["length"] + 1)),
        *(at(value, "pieces", 1, "p") for value in ([], first["p"][:1], first["p"] * 2, [[], []], [[0] * 201] * 2, first["p"], None)),
        *(at(value, "pieces", 1, "cuts") for value in ([], [[0, 0]], [[0, 3]], [[0, -1]], [[0, 2048]], [[-1, 1]], [[61, 1]], [[1, 1]], [[1, 1]] * 3,
                                                     [[0, 1, 1]], [[0]], [[True, 1]], [[0, True]], [[1.0, 1]] * 2, None)),
        *(at(value, "frames", "data") for value in ("", data[:-4], data[:40] + "\n" + data[40:], data[:40] + "\u00e9" + data[41:], 5, None,
                                                  base64.b64encode(lzma.compress(bytes(10**7))).decode(),
                                                  *other_spellings(data))),
        *(at(value, "frames", "bits") for value in (-1, 63, 40.0, True, None)),
        at(good["pieces"][1:], "pieces"), at(good["pieces"][:1] + good["pieces"], "pieces"), at(good["pieces"][::-1], "pieces"),
        *(at(value, "problem", "rise") for value in ("0", "-0.5", "-0", "nan", "inf", 0.5, None, "0.5 ", "\u0660.5", "1/0", "0.50001", "0.49999")),
        "", "[]", "null", "1", text[:-1], text + "1", text.encode("utf-16"), b"\xff" + text.encode(), text.replace('"tick"', '"Tick"'),
        "[" * 10**6,  # RecursionError
        text[:-1] + ', "b": 1}', text[:-1] + ', "pieces": []}',  # duplicate names: the last one counts
    ]
    for number, forged in enumerate(bad):
        passed, out = run(forged)
        assert not passed, (number, out)
    # These change only what is not trusted: the aim, P times a power of 2. The true interval stays.
    interval = run(text)[1].split("[")[1].split("]")[0]
    for value, *keys in ((1.5, "aim"), *((bits, "frames", "bits") for bits in (0, 39, 41, 60))):
        passed, out = run(at(value, *keys))
        assert passed and interval in out, (keys, out)


def test_duplicate_names_are_read_and_printed_alike(program):
    """JSON leaves the meaning of a repeated name open. Here the last one is checked, and the printed claim is about that one."""
    good, run = program
    text = json.dumps(good)
    passed, out = run('{"b": 5, "a": 7,' + text[1:])
    assert passed and f"[{Fraction(good['a'], 2**good['tick'])}, {Fraction(good['b'], 2**good['tick'])}]" in out


# --- Processes ---

SCRIPT = """
import os, signal, sys
sys.path[:0] = {paths!r}
import test_vign1_attack_frame as t
sys.modules["check_frame"] = t.cf
original = t.cf.local
def local(model, chain, k):
    if k == {victim}:
        os.kill(os.getpid(), signal.SIGKILL)
    return original(model, chain, k)
t.cf.local = local
first = t.crossing(0, 1, t.LEVEL)
c = t.cubic(first - t.NEAR + {move}, first + t.NEAR + {move}, (1,), 3)
try:
    print("VERIFIED", sorted(t.cf.examine(t.integrators(), c, t.cf.ball(t.LEVEL), {jobs}).items()), "optimized", not __debug__)
except t.Rejected as error:
    print("REJECTED", error)
except t.cf.Crashed as error:
    print("CRASHED", error)
"""


def script(flags=(), jobs=1, victim=-1, move=0, timeout=60):
    text = SCRIPT.format(paths=[str(Path(__file__).parent), str(HERE.parents[1] / "src")], victim=victim, jobs=jobs, move=move)
    # its own session, so that what a killed run leaves behind can be stopped
    process = subprocess.Popen([sys.executable, *flags, "-c", text], stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True,
                               env=dict(os.environ, OPENBLAS_NUM_THREADS="1"), start_new_session=True)
    try:
        out, error = process.communicate(timeout=timeout)
        assert process.returncode == 0, error
        return out
    except subprocess.TimeoutExpired:
        os.killpg(process.pid, 9)
        return process.communicate()[0]


def test_without_asserts_and_with_two_processes():
    plain = script()
    assert plain.startswith("VERIFIED") and "optimized False" in plain
    assert script(jobs=2) == plain
    assert script(["-O"]) == plain.replace("optimized False", "optimized True")
    assert script(["-O"], jobs=2, move=0.001).startswith("REJECTED")


@pytest.mark.parametrize("victim", [0, 3, 7])
def test_a_process_that_dies_gives_no_verdict(victim):
    """multiprocessing.Pool never hears of a lost subinterval and waits for ever."""
    assert script(jobs=2, victim=victim, timeout=15) == f"CRASHED a process died before it finished subinterval {victim}\n"


def test_a_process_that_dies_ends_the_program(program, monkeypatch):
    good, run = program
    parent, original = os.getpid(), cf.local

    def local(model, chain, k):
        if k == 5 and os.getpid() != parent:
            os._exit(0)  # not even a bad exit code
        return original(model, chain, k)
    monkeypatch.setattr(cf, "local", local)
    with pytest.raises(cf.Crashed, match="a process died before it finished subinterval 5"):  # `run` of chemcert.source makes 3 of it
        run(json.dumps(good), "--jobs", "2")


# --- The equations and the reading of the mechanism ---

@needs_h2
def test_f_and_j_against_cantera():
    """Here Cantera also finds the amounts of the base species and the derivatives. In tests/test_vign1.py they are ours."""
    for _, _, of_f, of_j in attack_cantera.compare():
        assert of_f < 1e-12 and of_j < 1e-8


@needs_h2
def test_a_coefficient_of_the_third_body_is_refused(tmp_path):
    """h2 + 0.5m = h + h + 0.5m was read as h2 + m = h + h + m without a remark, and so was 0m. Cantera does the same."""
    text = H2_FILES[0].read_text(encoding="latin-1")
    for coefficient in ("0.5", "0", "2", "1.5"):
        path = tmp_path / f"{coefficient}.txt"
        line = f"h2+{coefficient}m = h+h+{coefficient}m"
        path.write_text(text.replace("h2+m = h+h+m ", line + " "), encoding="latin-1")
        assert line in path.read_text(encoding="latin-1")
        files = sources([path, H2_FILES[1]])
        with pytest.raises(ValueError, match=r"line \d+.*third body M is counted.*" + re.escape(line.split(" ")[0]) + ".*plain [+]M"):
            reactor_of(hydrogen(files), *files)


LOST = {  # what the mechanism file holds, and the line of it that is not read as a reaction
    "a species named SPEC": ("A=B 1.0E3 0 0\nSPEC +A=>SPEC+B 1.0E13 0 0.0", " SPEC "),
    "a stray line SPECIES": ("A=B 1.0E3 0 0\nSPECIES\nC+A=>C+B 1.0E13 0 0.0", " C "),
}


@pytest.mark.parametrize("name", [None, *LOST])
def test_no_reaction_is_lost_without_a_word(name):
    """A file with a reaction that is printed but not used must be refused. With GRI-Mech 3.0 and such a line the full check printed
    VERIFIED for a delay 276 times too long, until the reader accounted for every line (notes/attack-moving-frame.md, attack_methane.py)."""
    reactions, third = LOST.get(name, ("A=B 1.0E3 0 0\nC +A=>C+B 1.0E13 0 0.0", " C "))
    text = mechanism_text(reactions).replace(" C ", third, 1)
    assert third in text.split("REACTIONS")[0]
    if name is None:
        assert len(read_mechanism(text).reactions) == 2
        return
    with pytest.raises(ValueError, match="section keyword as a name|only END may follow REACTIONS"):
        read_mechanism(text)


def made_up_files(tmp_path, reactions, third="C", change=str):
    """A made-up mechanism whose species C has another name, its thermo file, and the problem that names both files."""
    paths = [tmp_path / "mechanism.txt", tmp_path / "thermo.txt"]
    paths[0].write_text(change(mechanism_text(reactions).replace(" C ", f" {third} ", 1)))
    paths[1].write_text(thermo_text(**{third: ("H   1", 0, 0)}))
    files = sources(paths)
    return files, {"mechanism": files[0].sha256, "thermo": files[1].sha256, "t0": "1000", "pressure": "101325",
                   "moles": {"A": "1", "B": "1"}, "base": ["A", "D2"]}


@pytest.mark.parametrize("reactions", ["1B+A=>D2 1.0E13 0 0", "1B+A+A=>B+D2 1.0E13 0 0",
                                       "1B+A=>D2 1.0E13 0 0\nDUP\nB+A=>D2 1.0E12 0 0\nDUP"])
def test_a_species_whose_name_starts_with_a_digit_is_not_a_coefficient(tmp_path, reactions):
    """With B and 1B declared, 1B+A=>D2 was read as B+A=>D2 without a remark. Every line had its use: the accounts count lines and do
    not see a wrong reading. With X1B instead of 1B the files are accepted, so nothing else is wrong with them."""
    files, stated = made_up_files(tmp_path, reactions.replace("1B", "X1B"), "X1B")
    assert reactor_of(stated, *files)
    files, stated = made_up_files(tmp_path, reactions, "1B")
    with pytest.raises(ValueError, match="can be read as .* or .*rename the species"):
        reactor_of(stated, *files)


def test_thermo_data_in_the_mechanism_file_are_not_ignored(tmp_path):
    """Data in the THERMO section of a mechanism file may be meant to replace those of the thermo file. We do not merge the two, so such a
    file is refused; it was accepted, with a remark. Accepted: an empty section, and one file that serves as both."""
    def with_section(content):
        return made_up_files(tmp_path, "C+A=>D2 1.0E13 0 0", change=lambda text: text.replace("REACTIONS", f"THERMO ALL\n{content}END\nREACTIONS", 1))

    files, stated = with_section("")
    assert reactor_of(stated, *files)
    entries = thermo_text(A=("H   1", 1000, 0)).removeprefix("THERMO\n").removesuffix("END\n")
    for content in (entries.split("\n")[0] + "\n", entries):
        files, stated = with_section(content)
        assert not read_mechanism(files[0].columns).unread
        with pytest.raises(Rejected, match="THERMO section"):
            reactor_of(stated, *files)
    assert reactor_of({**stated, "thermo": files[0].sha256}, files[0], files[0])


@pytest.mark.parametrize("third, reaction, collider", [
    ("C", "2A(+M)=D2(+M)", "M"), ("C", "2A(+m)=D2(+m)", "M"),
    ("C", "2A(+C)=D2(+C)", "C"),  # was refused before
    ("C(+M)", "2A(+C(+M))=D2(+C(+M))", "C(+M)"),
    ("C(+M)X", "2A+C(+M)X(+B)=D2+C(+M)X(+B)", "B")])
def test_a_named_collider_is_not_the_general_third_body(tmp_path, third, reaction, collider):
    """Only (+M) makes every species a collider. We counted "(+M)" in the text of the equation, so a species with (+M) in its name
    passed as M. The reader had it right."""
    files, stated = made_up_files(tmp_path, f"{reaction} 1.0E13 0 0\nLOW/1.0E16 0 0/", third)
    assert read_mechanism(files[0].columns).reactions[0].collider == collider
    if collider == "M":
        assert set(reactor_of(stated, *files).reactions[0]["third"]) == {"A", "B", "D2"}
        return
    with pytest.raises(ValueError, match="line 8: a falloff reaction with one named collider is not supported"):
        reactor_of(stated, *files)


@pytest.mark.parametrize("phase", ["L", "S", "", "g"])
@pytest.mark.parametrize("name, role", [("D2", "reacts"), ("B", "does not react"), ("C", "is not used")])
def test_a_species_that_is_not_a_gas_is_refused(tmp_path, name, role, phase):
    """Column 45 of a thermo entry holds the phase. The reactor treated every species as an ideal gas, also liquids and solids. An entry
    that the reactor does not use may have any phase; a library for many mechanisms has such entries."""
    files, stated = made_up_files(tmp_path, "2A=>D2 1.0E13 0 0")
    path = tmp_path / "thermo.txt"
    lines = path.read_text().split("\n")
    at, = (i for i, line in enumerate(lines) if line.split()[:1] == [name])
    assert lines[at][44] == "G"
    lines[at] = lines[at][:44] + (phase or " ") + lines[at][45:]
    path.write_text("\n".join(lines))
    files = sources([files[0], path])
    stated = {**stated, "thermo": files[1].sha256}
    if role == "is not used" or phase == "g":  # the reader folds the case
        assert reactor_of(stated, *files)
        return
    with pytest.raises(ValueError, match=f"{name} has the phase '{phase}'.*only gases"):
        reactor_of(stated, *files)


def other_file(name):
    """The mechanism with one prefactor doubled, or the thermo file with another heat of formation."""
    index = ["mechanism", "thermo"].index(name)
    true = H2_FILES[index].read_bytes()
    if name == "mechanism":
        other = true.replace(b"h+o2 = o+oh    1.915E+14", b"h+o2 = o+oh    3.830E+14")
    else:
        lines = true.split(b"\n")
        at = next(i for i, line in enumerate(lines) if line.split()[:1] in ([b"h2o"], [b"H2O"]))
        assert lines[at + 2][79:80] == b"3"
        lines[at + 2] = lines[at + 2][:4] + (b"1" if lines[at + 2][4:5] != b"1" else b"2") + lines[at + 2][5:]
        other = b"\n".join(lines)
    assert other != true and len(other) == len(true)
    return index, other, true


@needs_h2
def test_the_hash_is_that_of_the_mechanism_used(tmp_path):
    """The file is a named pipe: first a mechanism with one prefactor doubled, then the true one. When the file was opened once for its
    SHA-256 and again for the reactions, the full run printed VERIFIED with the hash of the doubled mechanism, whose delay is 42 %
    shorter (attack_two_readings.py)."""
    _, doubled, true = other_file("mechanism")
    (tmp_path / "doubled.txt").write_bytes(doubled)
    thermo = Source.read(H2_FILES[1])
    plain = Source.read(tmp_path / "doubled.txt")
    stated = hydrogen([plain, thermo])
    expected = reactor_of(stated, plain, thermo).reactions
    assert expected != reactor_of(hydrogen(sources(H2_FILES)), *sources(H2_FILES)).reactions
    attack_two_readings.serve(tmp_path / "pipe.txt", [doubled, true])
    assert reactor_of(stated, Source.read(tmp_path / "pipe.txt"), thermo).reactions == expected


@needs_h2
@pytest.mark.parametrize("name", ["mechanism", "thermo"])
def test_what_main_prints_is_about_the_file_it_used(tmp_path, monkeypatch, capsys, name):
    """All of `main` but the proof: as an ordinary file and as a pipe that changes after the first reading, the same reactor and output."""
    index, other, true = other_file(name)
    problem = json.loads(attack_cantera.CERTIFICATE.read_text())["problem"]
    certificate = tmp_path / "certificate.json"
    certificate.write_text(json.dumps(dict(problem={**problem, name: hashlib.sha256(other).hexdigest()}, tick=100, order=20, a=1, b=2, pieces=[])))
    used, original = [], cf.Model
    monkeypatch.setattr(cf, "Model", lambda reactor: used.append(reactor) or original(reactor))
    monkeypatch.setattr(cf, "examine", lambda *arguments: cf.Margins())

    def run(path):
        files = list(map(str, H2_FILES))
        files[index] = str(path)
        monkeypatch.setattr(sys, "argv", ["check_frame.py", str(certificate), *files])
        assert cf.main() == 0
        reactor, x = used.pop(), [arb(1500), *[arb(1e-7)] * 5]
        return [str(v) for v in reactor.at(cf.ball).f(x)], re.sub(r"[0-9.]+ s\b.*", "", capsys.readouterr().out)
    (tmp_path / "file").write_bytes(other)
    (tmp_path / "pipes").mkdir()
    attack_two_readings.serve(tmp_path / "pipes" / "file", [other, true, true])
    plain, piped = run(tmp_path / "file"), run(tmp_path / "pipes" / "file")
    assert plain == piped and hashlib.sha256(other).hexdigest() in plain[1]


def test_the_printed_hash_is_that_of_the_certificate_checked(program, tmp_path, monkeypatch, capsys):
    good, run = program
    first, second = json.dumps(good).encode(), json.dumps(dict(good, a=0)).encode()
    run(first)
    attack_two_readings.serve(tmp_path / "pipe.json", [first, second])
    monkeypatch.setattr(sys, "argv", ["check_frame.py", str(tmp_path / "pipe.json"), *sys.argv[2:]])
    assert cf.main() == 0
    assert f"Certificate pipe.json, SHA-256 {hashlib.sha256(first).hexdigest()}" in capsys.readouterr().out
