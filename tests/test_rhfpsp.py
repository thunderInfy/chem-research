"""Float tests of the formulas and bounds in experiments/rhfpsp/estimate.py. They prove nothing."""
import importlib.util
from pathlib import Path

import numpy as np
import pytest
from scipy.integrate import quad
from scipy.special import erf, erfc

PATH = Path(__file__).parents[1] / "experiments" / "rhfpsp" / "estimate.py"
spec = importlib.util.spec_from_file_location("rhfpsp_estimate", PATH)
e = importlib.util.module_from_spec(spec)
spec.loader.exec_module(e)


@pytest.mark.parametrize("K", [0.7, 3.0, 9.0])
def test_fourier_coefficient_is_the_transform_of_the_real_space_potential(K):
    """V(r) + Z/r is short-ranged; the Coulomb part has the transform -4 pi Z/K^2. Hartree to Ry is the factor 2."""
    Z, r0, c1, c2 = e.HELIUM

    def short(r):
        return Z / r * erfc(r / (2**0.5 * r0)) + np.exp(-(r / r0)**2 / 2) * (c1 + c2 * (r / r0)**2)

    integral = quad(lambda r: 4 * np.pi * r * np.sin(K * r) / K * short(r), 0, 12 * r0, epsabs=1e-12, limit=200)[0]
    assert 2 * (integral - 4 * np.pi * Z / K**2) == pytest.approx(e.v_loc(K, 1.0, e.HELIUM), abs=1e-9)
    assert short(1.0) == pytest.approx(Z - Z * erf(1 / (2**0.5 * r0)) + np.exp(-12.5) * (c1 + 25 * c2))


@pytest.mark.parametrize("R", [12, 20, 28])
def test_tail_bound_is_above_the_sum(R):
    unit = (2 * np.pi / e.A_HE)**2
    K = (unit * (e.ball(40**2 / unit)**2).sum(1))**0.5
    K = K[K > R]
    direct = abs(e.v_loc(K, e.A_HE**3 / 4, e.HELIUM)).sum()
    assert direct < e.tail_bound(e.HELIUM, e.A_HE, R) < 20 * direct


def test_weighted_bound_is_below_the_lowest_level_and_beats_temple():
    rng = np.random.default_rng(0)
    for _ in range(30):
        n = 40
        T = np.sort(rng.uniform(0, 60, n))
        W = rng.normal(size=(n, n)) * 0.3
        H = np.diag(T) + W + W.T
        ab = [(a, -np.linalg.eigvalsh(H - np.diag(a * T))[0]) for a in (0.3, 0.6, 0.9)]
        level, U = np.linalg.eigh(H)
        v = U[:, 0] + 0.03 * rng.normal(size=n) / (1 + T)
        v /= np.linalg.norm(v)
        rest = np.linalg.svd(v[None])[2][1:]
        nu = np.linalg.eigvalsh(rest @ H @ rest.T)[0]
        rho = v @ H @ v
        r = H @ v - rho * v
        loss = e.weighted(r * r, T, rho, nu, ab)
        assert 0 <= rho - level[0] <= loss + 1e-12
        assert loss <= r @ r / (nu - rho) * 1.05                              # sigma = 0.02 is close to Temple's inequality


def test_exact_products_agree():
    rng = np.random.default_rng(1)
    X = rng.integers(-2**30, 2**30, (30, 50))
    exact = X.astype(object) @ X.T.astype(object)
    assert (e.exact_product(X) == exact).all()
    p, q, r = (x.astype(np.int64).astype(object) for x in e.split_product(X.astype(float)))
    assert (p * 4**15 + q * 2**15 + r == exact).all()


def test_residuals_agree_and_an_indefinite_matrix_is_refused():
    rng = np.random.default_rng(2)
    X = rng.normal(size=(60, 60))
    A = np.rint((X @ X.T + np.eye(60)) * 2.0**40) / 2.0**40
    integers = (A * 2.0**40).astype(np.int64).astype(object) * 2**20
    assert e.split_residual(A) == pytest.approx(e.factor_residual(integers, 30), rel=1e-9)
    assert e.factor_residual(integers, 30) < 1e-6
    for i in range(60):
        integers[i, i] -= 2**60 * 2
    assert e.factor_residual(integers, 30) == np.inf


def test_exact_convolution():
    rng = np.random.default_rng(3)
    G1, G2 = e.ball(12.1), e.ball(8.1)
    x1, x2 = rng.integers(-2**40, 2**40, len(G1)), rng.integers(-2**40, 2**40, len(G2))
    want = {}
    for g, x in zip(G1, x1):
        for h, y in zip(G2, x2):
            key = tuple(map(int, g + h))
            want[key] = want.get(key, 0) + int(x) * int(y)
    G, x = e.convolve(G1, x1, G2, x2)
    assert dict(zip(map(tuple, G.tolist()), x)) == {g: y for g, y in want.items() if y}


def test_exact_convolution_at_the_corners():
    """Full boxes in primitive coordinates, so the sums reach +-(h1 + h2) in all three digits at once, with the extreme 64-bit integers
    at the corners. One less than N = 2(h1 + h2) + 1 as the base would give wrong sums."""
    rng = np.random.default_rng(4)
    lists = []
    for h in (3, 2):
        r = np.arange(-h, h + 1)
        n = np.stack(np.meshgrid(r, r, r, indexing="ij"), -1).reshape(-1, 3)
        x = rng.integers(-2**63, 2**63 - 1, len(n), endpoint=True)
        corner = (abs(n) == h).all(1)
        x[corner] = np.where(n[corner].prod(1) > 0, 2**63 - 1, -2**63)
        lists += [e.triples(n), x]
    want = {}
    for g, x in zip(lists[0].tolist(), lists[1].tolist()):
        for h, y in zip(lists[2].tolist(), lists[3].tolist()):
            key = g[0] + h[0], g[1] + h[1], g[2] + h[2]
            want[key] = want.get(key, 0) + x * y
    G, x = e.convolve(*lists)
    assert len(want) == 11**3 and min(want.values()) < 0
    assert dict(zip(map(tuple, G.tolist()), x)) == {g: y for g, y in want.items() if y}


def test_complement_count_is_below_the_lowest_level_in_a_finite_basis():
    k = (0.5, 0.5, 0.5)
    d = e.moved(e.Crystal(ecut=60).scf(2, tol=1e-5), 120)
    G, T, _, U = d.solve(k, d.real_space(d.W), tol=1e-5)
    v = U[:, 0] / np.linalg.norm(U[:, 0])
    margin, loss, n, _ = e.complement_count(d, k, G, v, e.NU)
    small = T <= 60
    H = np.diag(T[small]) + e.block(d, G[small], G[small]) + 2 * np.outer(v[small], v[small])
    assert 0 < margin < np.linalg.eigvalsh(H)[0] - e.NU
    assert loss < 1e-2
