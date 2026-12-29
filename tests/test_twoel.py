"""The float estimates of experiments/twoel: bounds for He, levels of H2+, H on the trial functions of H2, one hard integral."""
import importlib.util
import sys
from pathlib import Path

import numpy as np
import pytest

DIR = Path(__file__).resolve().parents[1] / "experiments" / "twoel"


def load(name):
    spec = importlib.util.spec_from_file_location(name, DIR / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


he, h2plus, h2 = load("he"), load("h2plus"), load("h2")


@pytest.fixture
def integral(monkeypatch):
    monkeypatch.setitem(sys.modules, "h2", h2)          # h2_integral.py imports its neighbour
    return load("h2_integral")


@pytest.fixture(autouse=True)
def precision():
    before = he.ctx.prec
    he.ctx.prec = 400
    yield
    he.ctx.prec = before


def test_helium_one_function():
    # <T>, <V> of exp(-s): 1 and -4 + 5/8 at exponent 1, so E = -(27/16)^2 at the best exponent
    S, H, HH = he.Matrices(0).at(he.arb(27) / 16)
    assert abs(float(H[0, 0] / S[0, 0]) + (27 / 16) ** 2) < 1e-14
    assert float(HH[0, 0] / S[0, 0]) > (27 / 16) ** 4


def test_helium_bounds_enclose_the_literature_value():
    S, H, HH = he.Matrices(2).at(1.815)
    e, var, ((temple, lehmann),) = he.bounds(S, H, HH, (he.RHO_PROVEN,))
    assert temple < lehmann < he.EXACT < e
    assert float(e) == pytest.approx(-2.903425857572, abs=1e-9)
    assert float(var) == pytest.approx(1.22e-2, rel=0.01)


def test_h2plus_against_literature():
    # R = 2, 1 sigma_g: -1.1026342144949 (arXiv:2107.01228)
    e, _, var = h2plus.levels(2.0, 0, 1.4, 6, 4)
    assert h2plus.temple(e, var) < -1.1026342144949 < e < -1.10263421


def test_h2_hamiltonian_against_finite_differences():
    rng = np.random.default_rng(1)
    r1, r2 = rng.normal(size=(2, 6, 3))
    terms = h2.basis(3)

    def f(x, y):
        return h2.evaluate(x, y, 0.9, terms)[0]

    h = 1e-3
    lap = -180 * f(r1, r2)                # fourth-order differences in six directions
    for i in range(3):
        d = np.zeros(3)
        d[i] = h
        for a, b in ((d, 0 * d), (0 * d, d)):
            for k, c in ((1, 16), (2, -1)):
                lap = lap + c * (f(r1 + k * a, r2 + k * b) + f(r1 - k * a, r2 - k * b))
    lap = lap / (12 * h * h)
    v = 1 / np.linalg.norm(r1 - r2, axis=1) + 1 / h2.R
    for r in (r1, r2):
        for A in h2.NUCLEI:
            v = v - 1 / np.linalg.norm(r - A, axis=1)
    value, hf, _ = h2.evaluate(r1, r2, 0.9, terms)
    want = -lap / 2 + v * value
    assert np.abs(hf - want).max() < 1e-6 * max(1, np.abs(want).max())


@pytest.mark.parametrize("seed", range(5))
def test_both_bounds_on_a_matrix(seed):
    # H = e0 + diag(1/x) + (positive), so that H - e0 >= 1/x, with x in the place of r12
    rng = np.random.default_rng(seed)
    n, e0 = 12, -2.0
    x = rng.uniform(0.5, 3, n)
    q = rng.normal(size=(n, n))
    H = e0 * np.eye(n) + np.diag(1 / x) + q @ q.T / 4
    levels, vectors = np.linalg.eigh(H)
    u = vectors[:, 0] + 0.02 * rng.normal(size=n)
    u /= np.linalg.norm(u)
    e = u @ H @ u
    r = H @ u - e * u
    rho = levels[1]
    assert e < rho
    assert h2.temple(e, r @ r, rho) <= levels[0] < e
    assert h2.weighted_bound(e, r @ (x * r), rho, e0) <= levels[0]


@pytest.mark.parametrize("powers", [(0, 0, 0, 0), (2, 2, 1, 2), (3, 3, 2, 3)])
def test_hard_integral_against_sampling(integral, powers):
    value = integral.timed(*powers)[0]
    assert float(value) == pytest.approx(integral.sampled(*powers, 2), rel=5e-3)
