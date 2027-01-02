"""The weighted conditions of notes/lda-lower-bound.md: exact arithmetic where it is possible, and tests that can fail."""
import importlib.util
import sys
from fractions import Fraction as Fr
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

HERE = Path(__file__).resolve().parents[1] / "experiments" / "lda_weighted"


def load(name):
    spec = importlib.util.spec_from_file_location(f"lda_weighted_{name}_for_test", HERE / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


def times(*factors):
    """Product of polynomials given by their coefficients, constant term first."""
    out = [Fr(1)]
    for p in factors:
        new = [Fr(0)] * (len(out) + len(p) - 1)
        for i, a in enumerate(out):
            for j, b in enumerate(p):
                new[i + j] += a * b
        out = new
    return out


def minus(p, q):
    n = max(len(p), len(q))
    return [a - b for a, b in zip(p + [Fr(0)] * (n - len(p)), q + [Fr(0)] * (n - len(q)))]


def strip(p):
    while p and p[-1] == 0:
        p = p[:-1]
    return p


Z, W = [Fr(1), Fr(1)], [Fr(0), Fr(1)]                                          # z = 1 + w


def scalar_remainder(constant):
    """constant * G^2 - f(y) at the stationary point y = z^3, G = (3/2) w, as a polynomial in w."""
    f = minus(minus(times(Z, Z, Z, Z), [Fr(1)]), times([Fr(4, 3)], minus(times(Z, Z, Z), [Fr(1)])))
    return minus(times([constant * Fr(9, 4)], W, W), f)


def test_lemma_for_the_square_exact():
    # y = 1 + 2G + b with b = w^2 (w + 3) is z^3
    b = times(W, W, [Fr(3), Fr(1)])
    assert strip(minus(times(Z, Z, Z), minus(b, [Fr(-1), Fr(-3)]))) == []
    # (8/9) G^2 - f = -w^2 (w^2 + 8w/3): the w^2 terms cancel exactly for 8/9 and not for less
    assert strip(scalar_remainder(Fr(8, 9))) == [0, 0, 0, Fr(-8, 3), -1]
    assert scalar_remainder(Fr(8, 9) - Fr(1, 1000))[2] < 0
    # what b^(4/3) has to beat: (w+3)^4 - w (w+8/3)^3 has positive coefficients only
    x = [Fr(8, 3), Fr(1)]
    rest = strip(minus(times(*[[Fr(3), Fr(1)]] * 4), times(W, x, x, x)))
    assert rest == [81, Fr(2404, 27), Fr(98, 3), 4]


def test_lemma_for_the_square_on_random_points():
    rng = np.random.default_rng(3)
    a, b = rng.uniform(size=200000) ** 3, 10 ** rng.uniform(-6, 3, 200000)
    G = rng.uniform(-1, 1, 200000) * np.sqrt((1 - a) * b)
    y = np.maximum(1 - a + 2 * G + b, 0)
    f = y ** (4 / 3) - 1 - 4 / 3 * (y - 1)
    up, excess = y >= 1, f - 8 / 9 * G**2
    assert (excess - b ** (4 / 3))[up].max() < 1e-9
    assert (f - 8 / 9 * (a + abs(G) / np.sqrt(1 - a)) ** 2)[~up].max() < 1e-9
    # a wrong constant is seen (constants just below 8/9 fail by too little for random points: that is the exact test above)
    assert (f - 0.6 * G**2 - b ** (4 / 3))[up].max() > 1e-5


def test_counterexample_has_lower_energy_exact():
    ce = load("counterexample")
    X, Y = ce.integrals()
    assert ce.upper_bound() < 0
    # the bounds are on the right side of the float integrals, and close to them
    t = (np.arange(200000) + 0.5) / 200000
    D = np.sin(np.pi * 19 * t) / np.sin(np.pi * t) / 19**0.5
    assert float(X) < (abs(D) ** (8 / 3)).mean() < float(X) * 1.15
    assert float(Y) < ((1 + np.cos(2 * np.pi * t)) ** (4 / 3)).mean() < float(Y) * 1.02
    # with few bins the bound is too rough to decide: the sign is not built in
    assert ce.upper_bound(8) > 0


def test_layer_bound():
    worst, ratio, strong = load("layer").run(600, 5)
    assert worst < 1e-9 and ratio <= 1 + 1e-9
    assert strong > 1.05                                                       # the same bound with N halved is false


def small_problem(w, seed=2):
    """One occupied band and three empty ones on a small random lattice problem, without an SCF."""
    rng = np.random.default_rng(seed)
    shape = (4, 4, 4)
    n = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]])
    index = lambda m: (m[:, 0] % 4 * 4 + m[:, 1] % 4) * 4 + m[:, 2] % 4
    s = object.__new__(w.Problem)
    s.c, s.size, s.maps, s.pairs = SimpleNamespace(shape=shape, omega=1.0, index=index), 64, [np.arange(64)], []
    back = 0
    for k in range(2):
        V = np.linalg.qr(rng.normal(size=(4, 4)) + np.eye(4) * 3)[0]
        box = np.zeros(64)
        box[index(n)] = V[:, 0]
        u2 = abs(np.fft.fftn(box.reshape(shape)).ravel()) ** 2
        back = back + u2
        s.pairs.append({"w": 0.5, "u2": u2, "D": np.array([2.0, 3.0, 5.0]) + k, "e": 0.0, "Q": V[:, 1:], "i": 0,
                        "at": index((n[:, None] - n[None]).reshape(-1, 3))})
    s.rho = back
    s.C = 16 / 9 * w.CX * s.rho ** (-2 / 3)
    return s


def test_weights_gradient_and_dual_bound():
    w = load("weights")
    s = small_problem(w)
    a, rng = s.start("lam = 1").ravel(), np.random.default_rng(4)
    a = a + 0.1 * rng.normal(size=a.size)
    v, step = rng.normal(size=a.size), 1e-5
    slope = (s.value(a + step * v, 10, 10)[0] - s.value(a - step * v, 10, 10)[0]) / (2 * step)
    assert slope == pytest.approx(s.value(a, 10, 10)[1] @ v, rel=1e-5)
    high, low, _ = s.optimise(60, log=False)
    assert low <= high * (1 + 1e-9) and high - low < 0.05 * high                # the two bounds meet
    assert high <= min(s.value(s.start(k), 300, 300, 0.0, False)[0] for k in ("lam = 1", "lam = direct gap")) + 1e-9
    for _ in range(10):                                                        # no random weight beats the dual bound
        trial = s.start("lam = 1") + rng.normal(size=(2, 64))
        assert s.value(trial, 300, 300, 0.0, False)[0] >= low
