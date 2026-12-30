"""Fast tests of the projector formulas, their continuation to complex k, and the bounds that experiments/rhfnonlocal/estimate.py adds."""
import importlib.util
import math
import sys
from pathlib import Path

import numpy as np
import pytest
from scipy.special import spherical_jn

ROOT = Path(__file__).parents[1]
spec = importlib.util.spec_from_file_location("rhfnonlocal_estimate", ROOT / "experiments" / "rhfnonlocal" / "estimate.py")
s = importlib.util.module_from_spec(spec)
sys.modules[spec.name] = s
spec.loader.exec_module(s)

ECUT = 14.0
SOFT = ((0, 0.6, ((1.5, -0.4), (-0.4, 0.8))), (1, 0.7, ((0.9,),)))
HARD = ((0, 0.6, ((-3.0, 2.5), (2.5, 1.0))), (1, 0.7, ((-2.0,),)))                 # indefinite, with a strong off-diagonal element


def crystal(channels=s.AR_NL):
    A, atoms, N = s.CRYSTALS["ar"][0]()
    return s.Crystal(A, atoms, N, ECUT, 4 * ECUT, {s.AR: channels})


class Dense:
    """H(k + zeta) as a matrix on the waves of k, atomic density, not self-consistent."""

    def __init__(self, c, k):
        self.c, self.k = c, np.array(k, float)
        self.n = c.ball(ECUT, self.k)[0]
        self.W = c.W.ravel()[c.index((self.n[:, None] - self.n[None]).reshape(-1, 3))].reshape(len(self.n), -1)
        self.K = (self.n + self.k) @ c.B

    def kinetic(self, zeta=0.0):
        q = self.K + zeta
        return np.diag((q * q).sum(1))

    def nonlocal_(self, zeta=0.0):
        b, h = self.c.beta(self.n, self.k, zeta)
        return b @ h @ b.T

    def __call__(self, zeta=0.0):
        return self.kinetic(zeta) + self.W + self.nonlocal_(zeta)


@pytest.mark.parametrize("l, i", [(0, 0), (0, 1), (1, 0), (1, 1)])
def test_projector_is_the_bessel_transform(l, i):
    r0, r = 0.35, np.linspace(0, 6, 40001)
    p = 2**0.5 * r**(l + 2 * i) * np.exp(-r**2 / (2 * r0**2)) / (r0**(l + (4 * i + 3) / 2) * math.gamma(l + (4 * i + 3) / 2)**0.5)
    assert np.trapezoid(p**2 * r**2, r) == pytest.approx(1)
    for g in (0.3, 2.0, 7.0):
        assert s.radial(l, i, r0, g * g) * g**l == pytest.approx(4 * np.pi * np.trapezoid(p * spherical_jn(l, g * r) * r**2, r), rel=1e-6)


def test_continuation_is_analytic_and_periodic():
    c, zeta = crystal(), np.array([0.2 + 0.3j, -0.1j, 0.15])
    D = Dense(c, (0.1, 0.23, 0.37))
    step = 1e-4
    for v in np.eye(3):                                                            # Cauchy-Riemann: d/dy = i d/dx
        dx = D.nonlocal_(zeta + step * v) - D.nonlocal_(zeta - step * v)
        dy = D.nonlocal_(zeta + 1j * step * v) - D.nonlocal_(zeta - 1j * step * v)
        assert np.abs(dy - 1j * dx).max() < 1e-6 * np.abs(dx).max()
    n, G = D.n, np.array([1, 0, -1])
    a, h = c.beta(n, D.k, zeta)
    b, _ = c.beta(n - G, D.k + G, zeta)
    assert np.abs(a @ h @ a.T - b @ h @ b.T).max() < 1e-12
    wrong = a @ h @ a.conj().T                                                     # the natural slip: conjugating the bra as at real k
    assert np.abs(wrong - D.nonlocal_(zeta)).max() > 1e-3


def test_diamagnetic_step_fails_with_projectors():
    """An attractive p channel puts the lowest level away from k = 0: (3)' at k = 0 does not carry over."""
    c = crystal(((1, 0.7, ((-9.0,),)),))
    low = {k: np.linalg.eigvalsh(Dense(c, k)(0.0) - 0.5 * Dense(c, k).kinetic())[0] for k in ((0, 0, 0), (.5, 0, 0))}
    assert low[.5, 0, 0] < low[0, 0, 0] - 1e-3


@pytest.mark.parametrize("channels", [s.AR_NL, SOFT, HARD])
def test_new_term_norms(channels):
    """The low-rank and the iterated norms against dense matrices, and linear growth: norm / |zeta| at |zeta| = s bounds the smaller ones."""
    c = crystal(channels)
    D = Dense(c, (0.1, 0.23, 0.37))
    w, reach = (np.diag(D.kinetic()) + 2.0)**-0.5, ECUT**0.5
    norm = lambda M: np.linalg.norm(w[:, None] * M * w, 2)
    for z in s.directions(2)[3:]:
        E = lambda x: D.nonlocal_(x * z) - D.nonlocal_()
        J = lambda x: E(x) + np.diag(2 * x * (D.K @ z))
        assert s.shift_norm(c, D.k, 0.3 * z, 2.0, reach) == pytest.approx(norm(E(0.3)), rel=1e-6)
        assert s.joint_norm(c, D.k, 0.3 * z, 2.0, reach) == pytest.approx(norm(J(0.3)), rel=1e-2)
        circle = [0.3 * np.exp(2j * np.pi * j / 16) for j in range(16)]
        for f in (E, J):
            assert norm(f(0.1)) / 0.1 <= max(norm(f(x)) for x in circle) / 0.3 * (1 + 1e-6)


@pytest.mark.parametrize("channels", [s.AR_NL, SOFT, HARD])
@pytest.mark.parametrize("kind", [s.Problem, s.Joint])
def test_strip_and_box_with_projectors(channels, kind):
    """Lemmas 1 and 2 with the extra term: at |zeta| = s, all constants from the same dense matrix, N levels stay left of mu and in the box."""
    c, rng = crystal(channels), np.random.default_rng(3)
    for k in ((0, 0, 0), (0.1, 0.23, 0.37)):
        D = Dense(c, k)
        w, U = np.linalg.eigh(D())
        N = 4 if w[4] - w[3] > 0.05 else int(np.argmax(np.diff(w[:8]))) + 1
        T, a = np.diag(D.kinetic()), 0.4
        b = -np.linalg.eigvalsh(D() - a * np.diag(T))[0]
        ts, zs = (0.5, 2.0, 6.0), s.directions(6)
        joint = kind is s.Joint
        term = lambda x: D.nonlocal_(x) - D.nonlocal_() + (np.diag(2 * D.K @ x) if joint else 0)
        slope = [(t, 1.02 * max(np.linalg.norm(term(0.3 * z) / np.sqrt(np.outer(T + t, T + t)), 2) for z in zs) / 0.3) for t in ts]
        p = kind(c.A, N, w[N - 1], w[N], [(a, b)], [], slope)
        s_, (t, d) = max((p.reach(a, b, d, t), (t, d)) for t, d in slope)
        assert 0 < s_ < 0.3
        S = (U * np.sign(w - p.mu)) @ U.T
        for z in zs:
            z = s_ * z * np.exp(2j * np.pi * rng.integers(4) / 4)
            H = D(z)
            M = S @ (H - p.mu * np.eye(len(H)))
            assert np.linalg.eigvalsh((M + M.conj().T) / 2)[0] > -1e-9
            e = np.linalg.eigvals(H)
            e = e[e.real < p.mu]
            h = np.linalg.norm(z.real)
            half, _ = p.box(min(h, s_ * (1 - 1e-12)), s_, a, b, d, t)
            assert len(e) == N and np.hypot(np.ptp(e.real) / 2, np.abs(e.imag).max()) <= half


@pytest.mark.parametrize("channels", [s.AR_NL, SOFT, HARD])
def test_kinetic_bound_carried_from_a_mesh_point(channels):
    """a' = (a - delta)/(1 + delta), b' = b + u delta (1 + a'): (3)' at k0 + q from (3)' at k0, for random steps and k0."""
    rng = np.random.default_rng(3)
    for k in [(0, 0, 0), (0.5, 0.5, 0), (0.1, 0.23, 0.37)]:
        D = Dense(crystal(channels), k)
        for length in (0.02, 0.06, 0.15):
            q, a, u = rng.normal(size=3), rng.uniform(0.3, 0.8), rng.uniform(0.5, 4)
            q *= length / np.linalg.norm(q)
            b = -np.linalg.eigvalsh(D() - a * D.kinetic())[0]
            T = (np.diag(D.kinetic()) + u)**-0.5
            step = 2 * np.diag(D.K @ q) + D.nonlocal_(q) - D.nonlocal_()
            delta = max(np.linalg.norm(T[:, None] * step * T, 2), length / u**0.5)
            a2 = (a - delta) / (1 + delta)
            assert a2 > 0
            assert np.linalg.eigvalsh(D(q) - a2 * D.kinetic(q))[0] >= -(b + u * delta * (1 + a2))


def test_argon_matrices_are_positive_definite():
    for _, _, h in s.AR_NL:
        assert np.linalg.eigvalsh(np.array(h))[0] > 0


def test_count_with_projectors():
    """(8N): the float count accepts nu below level 5 and is refused above it."""
    c = s.moved(crystal(), 40.0)                                                    # its box holds every wave of W that the count uses
    k = (0.1, 0.23, 0.37)
    G, _, e, U = c.solve(k, c.real_space(c.W), 4, None, 1e-6)
    X = np.linalg.qr(U[:, :4])[0]
    ab = [(a, b) for a, b in zip((0.3, 0.6), s.b_of(c, (0.3, 0.6), [k])[:, 0] + 0.02)]
    margin = lambda nu: s.base.count_float(c, k, G, X, nu, ab, [20.0], far=100.0)[20.0][0]
    assert margin(e[4] + 0.05) < 0 < margin(e[3] + 0.02)


def test_helium_is_reproduced():
    p = s.Problem(s.base.fcc(7.4), 1, 0.625 - 2 * 0.3535, 0.625, s.lih.base.A_B, list(zip(s.TS, (0.935, 0.744, 0.638, 0.550, 0.471, 0.400))))
    assert p.strip() == pytest.approx(0.0711, rel=0.01)
    assert 36 <= s.smallest_m(p, 5e-7) <= 42
    joint = s.Joint(p.A, 1, 0.625 - 2 * 0.3535, 0.625, s.lih.base.A_B, p.cs, [(t, t**-0.5) for t in np.geomspace(1, 40, 60)])
    assert joint.strip() == pytest.approx(p.strip(), rel=2e-3)                      # with t = Y the joint form is the old one


# --- experiments/rhfnonlocal/diagv.py: the joint step on one plane wave ---------------------------------------------------------------
spec = importlib.util.spec_from_file_location("rhfnonlocal_diagv", ROOT / "experiments" / "rhfnonlocal" / "diagv.py")
one = importlib.util.module_from_spec(spec)
spec.loader.exec_module(one)


def test_diagonal_agrees_with_the_projectors_of_the_estimator():
    way = np.array([2.0, -1.0, 2.0]) / 3                                            # any unit vector: the sum over m has no direction
    lengths = np.array([0.02, 0.5, 1.0, 2.3, 4.0, 7.0])
    beta, h = s.projectors(s.AR_NL, lengths[:, None] * way, one.OMEGA)
    V = beta @ h @ beta.T
    assert V == pytest.approx(np.array([[one.v(q, p) for p in lengths] for q in lengths]), rel=1e-7, abs=1e-12)


def test_diagonal_of_argon_falls_so_one_wave_does_not_refute_the_joint_slope():
    assert max(one.dv(q) for q in np.linspace(0.02, 12, 600)) < 0
    assert all(0.9906 < one.slope(u) < 0.992 for u in np.linspace(0.1, 8, 80))
    assert one.slope(8) < one.slope(12) < one.slope(20) < one.slope(30) < 1


def test_slope_is_the_diagonal_element_of_the_step():
    u, step = 5.4, 1e-4                                                             # u near Y_g for argon
    q = np.array([[0, 0, u**0.5], [0, 0, u**0.5 + step]])
    beta, h = s.projectors(s.AR_NL, q, one.OMEGA)
    V = np.diag(beta @ h @ beta.T)
    element = (q[1, 2]**2 - u + V[1] - V[0]) / (2 * u)
    assert element * u**0.5 / step == pytest.approx(one.slope(u), abs=1e-4)
