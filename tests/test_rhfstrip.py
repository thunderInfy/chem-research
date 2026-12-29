"""Fast tests of the strip bound with S = 1 - 2 X X* (notes/direct-strip.md, experiments/rhfstrip/estimate.py) against direct eigenvalues."""
import importlib.util
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).parents[1]
spec = importlib.util.spec_from_file_location("rhfstrip_estimate", ROOT / "experiments" / "rhfstrip" / "estimate.py")
s = importlib.util.module_from_spec(spec)
sys.modules[spec.name] = s
spec.loader.exec_module(s)
nl = s.nl

ECUT = 12.0
A_VALUES = np.array([0.1, 0.3, 0.5, 0.7, 0.9])
HARD = ((0, 0.6, ((-3.0, 2.5), (2.5, 1.0))), (1, 0.7, ((-2.0,),)))                 # indefinite


def pairs(H, T):
    """(3)' for this matrix: the best b for each a."""
    return A_VALUES, np.array([-np.linalg.eigvalsh(H - a * np.diag(T))[0] for a in A_VALUES])


class Case:
    """A matrix family H(zeta), trial vectors that are not eigenvectors, and all the bound asks for, from the matrix itself."""

    def __init__(self, family, K, N, noise, rng, extra=(None, None, None)):
        self.H, self.N, T = family, N, (K**2).sum(1)
        self.H0 = H0 = family(np.zeros(3))
        X = np.linalg.eigh(H0)[1][:, :N]
        X = np.linalg.qr(X + noise * rng.normal(size=X.shape) / (1 + T[:, None]))[0]
        self.S = np.eye(len(K)) - 2 * X @ X.conj().T
        Y = np.linalg.qr(np.concatenate([X, np.eye(len(K))], 1))[0][:, N:]
        self.nu = np.linalg.eigvalsh(Y.conj().T @ H0 @ Y)[0]                       # <y, H y> >= nu |y|^2 for y orthogonal to X
        GX = np.stack([2 * K[:, j:j + 1] * X for j in range(3)])
        VX, d1, r = extra
        self.p = s.Point(T, X, H0 @ X, GX if VX is None else GX + VX(X), d1, r)
        self.ab = pairs(H0, T)
        self.T = T

    def holds(self, zeta, mu, C=0.0, count=True):
        """(smallest value of the form, N levels lie below mu)."""
        M = self.H(zeta) + C - mu * np.eye(len(self.H0))
        F = self.S @ M
        return np.linalg.eigvalsh((F + F.conj().T) / 2)[0], not count or (np.linalg.eigvals(M).real < 0).sum() == self.N


def random_case(seed, n=30, N=3):
    rng = np.random.default_rng(seed)
    K = rng.normal(size=(n, 3)) * np.linspace(0.3, 2.5, n)[:, None]
    W = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
    W = 0.15 * (W + W.conj().T)
    W[np.arange(N), np.arange(N)] -= 3.0
    return Case(lambda z: np.diag(((K + z)**2).sum(1)) + W, K, N, 0.05, rng), rng


def crystal_case(kind, k):
    if kind == "helium":
        A, atoms, N = s.screen.CRYSTALS["he-fcc"]()
        c = s.screen.Crystal(A, atoms, N, ECUT, 4 * ECUT)
    else:
        A, atoms, N = nl.CRYSTALS["ar"][0]()
        c = nl.Crystal(A, atoms, N, ECUT, 4 * ECUT, {nl.AR: nl.AR_NL if kind == "argon" else HARD})
    n, T = c.ball(ECUT, k)
    W = c.W.ravel()[c.index((n[:, None] - n[None]).reshape(-1, 3))].reshape(len(n), -1)
    K, extra = (n + np.array(k)) @ c.B, (None, None, None)

    def H(z):
        M = np.diag(((K + z)**2).sum(1)) + W
        if kind != "helium":
            b, h = c.beta(n, k, z)
            M = M + b @ h @ b.T
        return M

    if kind == "hard" or k == (0, 0, 0) and kind == "argon":                       # the widest gap; at 12 Ry argon has none above level 4 at Gamma
        w = np.linalg.eigvalsh(H(np.zeros(3)))
        N = 1 + int(np.argmax(np.diff(w[:8])))
    if kind != "helium":
        _, d1, r = s.nonlocal_parts(c, n, k, T, np.zeros((len(n), 1)), 6)
        extra = (lambda X: s.nonlocal_parts(c, n, k, T, X, 1, (0.1,))[0], d1, r)
    return Case(H, K, N, 0.05 if kind == "helium" else 0.01, np.random.default_rng(0), extra), np.random.default_rng(1)


def balls(h, eta, rng, number):
    """zeta = x + i y: axes and random directions, on the boundary and inside."""
    axes = [np.array(v) / np.linalg.norm(v) for v in ([1, 0, 0], [0, 1, 0], [0, 0, 1], [1, 1, 0], [1, 1, 1], [1, -1, 0])]
    out = [sign * h * a + 1j * eta * b for a in axes[:3] for sign in (1, -1) for b in axes]
    for _ in range(number):
        x, y = rng.normal(size=(2, 3))
        out.append(h * rng.choice([1, 1, rng.random()]) * x / np.linalg.norm(x) + 1j * eta * rng.choice([1, 1, rng.random()]) * y / np.linalg.norm(y))
    return out


CASES = [("random", seed) for seed in range(4)] + [("helium", (0, 0, 0)), ("helium", (0.5, 0.5, 0)), ("helium", (0.11, 0.23, 0.37)),
                                                   ("argon", (0, 0, 0)), ("argon", (0.11, 0.23, 0.37)), ("hard", (0.11, 0.23, 0.37))]


@pytest.mark.parametrize("kind, which", CASES)
def test_never_above_the_true_strip(kind, which):
    """Inside the strip, real shifts and a density error included, the form is positive (every zeta) and N levels lie below mu (every third for the large matrices)."""
    case, rng = random_case(which) if kind == "random" else crystal_case(kind, which)
    p, h = case.p, 0.02
    for rel, t in ((0.0, 1.0), (0.004, 2.0)):
        eta, x, _ = s.best(p, h, case.nu, case.ab, rel, t, evals=40)
        assert eta > 0.01
        w = (case.T + t)**0.5
        for i, zeta in enumerate(balls(h, 0.9999 * eta, rng, 20)):
            C = rng.normal(size=(len(w),) * 2) + 1j * rng.normal(size=(len(w),) * 2)
            C = C if rng.random() < 0.5 else -case.S / w[:, None] / w                   # the second kind lowers the form as much as it can
            C = C / np.linalg.norm(C, 2) * rel * w[:, None] * w
            form, count = case.holds(zeta, x[0], C, i % 3 == 0 or kind == "random")
            assert form > -1e-9 and count


@pytest.mark.parametrize("kind, which", CASES)
def test_box_of_lemma_2(kind, which):
    """Every eigenvalue with real part at most mu lies in the box, for shifts in the strip and a density error."""
    case, rng = random_case(which) if kind == "random" else crystal_case(kind, which)
    p, h, rel, t = case.p, 0.02, 0.004, 2.0
    q = s.Direct(np.eye(3), case.N, p.top, case.nu, list(zip(*case.ab)), [], [p])
    q.h = h
    eta, x, _ = s.best(p, h, case.nu, case.ab, rel, t, evals=40)
    half, low, im = q.around(eta, x[0], rel, t)
    w = (case.T + t)**0.5
    for zeta in balls(h, 0.9999 * eta, rng, 6)[::2]:
        C = rng.normal(size=(len(w),) * 2) + 1j * rng.normal(size=(len(w),) * 2)
        l = np.linalg.eigvals(case.H(zeta) + C / np.linalg.norm(C, 2) * rel * w[:, None] * w)
        l = l[l.real <= x[0]]
        assert len(l) == case.N and l.real.min() >= low and np.abs(l.imag).max() <= im
    assert half == pytest.approx(np.hypot((x[0] - low) / 2, im))


def test_table_is_never_below_the_true_remainder():
    """Two waves and V_nl = 80 zeta_1^2 P: r(u) = 80 / (4 + u). Interpolated in log u, r is too small at u = 0.71 and the condition held with the level above mu."""
    K, h, mu, sigma = np.array([[2.0, 0, 0], [2.0, 2.0, 0]]), 0.05, 0.402, 0.2
    T, X, us = (K**2).sum(1), np.eye(2)[:, :1], np.array(s.US)
    p = s.Point(T, X, (T - 4)[:, None] * X, np.stack([2 * K[:, j:j + 1] * X for j in range(3)]), 0 * us, 80 / (4 + us))
    assert ((2 + h)**2 - 4 + 80 * h * h) > mu                                      # the first level at x = (h, 0, 0)
    u2 = 0.5**0.5
    for v in (0.0, 1e-6):
        slope = sigma * 0.8 - h - (h * h + v) * s.table(p.r, u2)
        assert s.margin(p, (mu, slope, 0.8, 1.0, 1.0, u2), h, v, 3.0, (np.array([0.8]), np.array([3.2]))) <= 0
    for u in np.geomspace(0.25, 64, 50):
        assert s.table(p.r, u) >= 80 / (4 + u) - 1e-12
    assert s.table(p.r, 2.0) == 80 / 6
    with pytest.raises(ValueError):
        s.table(p.r, 0.2)


@pytest.mark.parametrize("kind, which", CASES)
def test_interval_of_mu_for_real_shifts(kind, which):
    case, rng = random_case(which) if kind == "random" else crystal_case(kind, which)
    lo, hi, _ = s.mu_interval(case.p, 0.02, case.nu, case.ab)
    assert case.p.top < lo < hi < case.nu
    for zeta in balls(0.02, 0.0, rng, 10)[::3]:
        l = np.linalg.eigvalsh(case.H(zeta.real))
        assert l[case.N - 1] < lo and hi < l[case.N]


def test_overlapping_bands_have_no_common_mu():
    """At each k0 the gap is open, but the first level at one lies above the second at the other: a strip at both, no mu for (2)'."""
    K, us = np.array([[0.1, 0, 0], [0.3, 0, 0]]), None
    T, X = (K**2).sum(1), np.eye(2)[:, :1]
    make = lambda low: s.Point(T, X, low * X, np.stack([2 * K[:, j:j + 1] * X for j in range(3)]), us, us)
    points, nus, ab = [make(0.0), make(1.0)], [0.5, 1.5], [(0.5, 0.1), (0.9, 0.2)]
    p = s.Direct(np.eye(3), 1, 1.0, 0.5, ab, [], points, nus)
    p.h = 0.01
    lo, hi = p.common_mu(p.h)
    assert lo > hi and p.etas(p.h)[0] > 0 and p.energy_part() == np.inf
    p = s.Direct(np.eye(3), 1, 0.0, 0.5, ab, [], points[:1] * 2, [0.5, 0.4])
    p.h = 0.01
    lo, hi = p.common_mu(p.h)
    assert 0 < lo < hi < 0.4


def two_levels():
    """Two waves with nearly the same momentum p along z, and one level each side of the gap. The bound is attained for y along the coupling."""
    K = np.array([[0.4, 0, 1.0], [-0.4, 0, 1.0]])
    W = np.array([[0.0, -0.3], [-0.3, 0.0]])
    return Case(lambda z: np.diag(((K + z)**2).sum(1)) + W, K, 1, 0.0, np.random.default_rng(0))


def broken(case, x, h, sign_q=1, sign_p=1, real=True):
    """The condition without (3)' for rel = 0, no V_nl, spelt out again so that single terms can be spoilt; largest eta."""
    p, mu = case.p, x
    loss = 2 * h * np.sqrt((case.K0**2).sum(1)).max() if real else 0.0

    def ok(v):
        q, P0 = case.nu - mu - sign_q * v - loss, mu + sign_p * v - p.L[0, 0].real - h * h - h * np.linalg.norm(p.M[:, 0, 0]) * real
        return q > 0 and P0 > 0 and v * np.linalg.eigvalsh(p.gram.sum(0)[:, 0, :, 0].real)[-1] < q * P0
    lo, hi = 0.0, 1.0
    for _ in range(40):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if ok(mid**2) else (lo, mid)
    return lo


def test_wrong_signs_and_dropped_terms_are_caught():
    case = two_levels()
    case.K0 = np.array([[0.4, 0, 1.0], [-0.4, 0, 1.0]])
    mu = case.p.L[0, 0].real + 0.35 * (case.nu - case.p.L[0, 0].real)
    y = np.array([1.0, 0, 0])                                                      # the direction of the coupling
    right = broken(case, mu, 0.0)
    assert abs(case.holds(1j * right * y, mu)[0]) < 1e-9                           # sharp here, so every error on the bad side shows
    x = (mu, 0.0, 0.5, 50.0, 1.0, 1.0)
    assert s.eta_of(case.p, x, 0.0, case.nu, case.ab, steps=30) == pytest.approx(right, abs=1e-6)       # the same condition in the estimator
    assert 0 < s.eta_of(case.p, (mu, 0.05, 0.5, 1.2, 1.0, 1.0), 0.03, case.nu, case.ab) <= broken(case, mu, 0.03)
    assert case.holds(1j * broken(case, mu, 0.0, sign_q=-1) * y, mu)[0] < -1e-3    # + eta^2 on Q
    h = 0.03
    good, bad = broken(case, mu, h), broken(case, mu, h, real=False)
    down, up = np.array([0, 0, -h]), np.array([0, 0, h])
    assert min(case.holds(z + 1j * good * y, mu)[0] for z in (down, up)) > 0
    assert min(case.holds(z + 1j * bad * y, mu)[0] for z in (down, up)) < -1e-3    # the real shift left out


def test_first_order_part_of_the_projectors_is_antihermitian_for_imaginary_shifts():
    """Also for h indefinite. The rest is second order, and R as used is E - zeta.V'."""
    for kind in ("argon", "hard"):
        case, _ = crystal_case(kind, (0.11, 0.23, 0.37))
        y = np.array([0.6, 0.0, 0.8])
        E = lambda size: case.H(1j * size * y) - case.H0
        herm = [np.abs(M + M.conj().T).max() / 2 for M in (E(1e-2), E(5e-3))]
        assert herm[0] / herm[1] == pytest.approx(4, rel=0.01)
        assert np.abs(E(1e-2)).max() > 20 * herm[0]


def test_polytope_contains_the_ball():
    for level in (1, 2, 3):
        v = s.vertices(level)
        v = np.concatenate([v, -v])
        e = np.random.default_rng(0).normal(size=(4000, 3))
        e /= np.linalg.norm(e, axis=1)[:, None]
        hull = s.ConvexHull(v).equations
        assert (e @ hull[:, :3].T + hull[:, 3] < 1e-12).all()
    assert np.linalg.norm(v, axis=1).max() < 1.02


def test_old_bound_of_helium_as_control():
    """Strip 0.0711 and m = 38, as in the certificate's estimate."""
    c_w = [(t, c) for t, c in zip(s.TS, (0.935, 0.744, 0.638, 0.550, 0.471, 0.400))]
    p = nl.Problem(s.screen.fcc(7.4), 1, 0.625 - 2 * 0.3535, s.lih.base.NU, s.lih.base.A_B, c_w)
    assert p.strip() == pytest.approx(0.0711, abs=3e-4)
    assert s.smallest(p, 5e-7, lambda m: (m,) * 3) in (37, 38, 39)
