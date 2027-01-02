"""The inequalities of notes/lda-lower-bound.md on random states, and that the test can fail."""
import importlib.util
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parents[1] / "experiments" / "lda_modified_gap"


def load(name):
    spec = importlib.util.spec_from_file_location(f"lda_modified_gap_{name}_for_test", HERE / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


iq = load("inequality")


def test_random_states():
    worst = iq.run(300, seed=7)
    assert len(worst) == 6 and max(worst.values()) < 1e-9


def test_a_price_that_is_too_small_is_seen():
    rng = np.random.default_rng(7)
    low_u = max(iq.trial(rng, 1, 0.6, 0.3)["loss of exchange"] for _ in range(300))
    assert low_u > 1e-4


def test_scalar_inequalities():
    t = np.geomspace(1e-4, 1e4, 4000)
    assert (iq.h(1 + t) <= (8 / 9 * t**2 + t ** (8 / 3)) * (1 + 1e-12) + 1e-14).all()          # Lemma 2 (i)
    assert 0.99 < iq.split_constant() <= 1                                                      # and 1 cannot be lowered
    assert abs(iq.v(8 / 9) - 1 / 3) < 1e-6                                                      # Lemma 2 (ii)
    rho, share = np.geomspace(1e-6, 2, 50), 0.2                                                 # U_s against its closed bound
    U, bound = iq.potential(rho, share), 8 / 9 * iq.CX * rho ** (1 / 3) + iq.CX**2 / (4 * share * iq.K_LT)
    assert (U <= bound * (1 + 1e-4)).all() and (U >= 8 / 9 * iq.CX * rho ** (1 / 3)).all()


def test_the_price_with_few_excited_electrons():
    v = load("filling").prices(iq.h)
    a, t = np.random.default_rng(3).uniform(size=(2, 4000))
    for u, top in ((0.9, 0.05), (1.0, 0.2), (1.5, 1.0)):
        s = abs(np.sqrt(1 - top * a) - t)
        price = float(v(np.array([u]), np.array([top]))[0])
        assert price < 1 / 3 + 1e-6 and (iq.h(s) <= u * t**2 + (price + 2e-3) * top * a).all()


def test_exchange_alone_has_the_constant_one():
    c = load("correlation")
    assert abs(c.q(lambda r: -0.75 * (9 / (4 * np.pi**2)) ** (1 / 3) / r, 2.0) - 1) < 1e-5
    grid = np.geomspace(0.01, 10, 50)
    assert 0 < c.q(c.pw, grid).min() and c.q(c.pw, grid).max() < 0.25
    assert all(c.q(c.pw, r) <= c.reach(c.pw, r) < 1 for r in (1.5, 8.5, 100))
    assert abs(c.reach(lambda r: -0.75 * (9 / (4 * np.pi**2)) ** (1 / 3) / r, 2.0) - 1) < 1e-4
