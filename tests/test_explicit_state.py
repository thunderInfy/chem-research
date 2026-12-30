"""notes/explicit-trial-state.md on cases with a known answer: the averages over a cell are upper bounds, have the claimed order
in the grid, and two wrong versions (sign of the linear term, factor of the second moment) are caught."""

import importlib.util
from fractions import Fraction as F
from itertools import product
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("explicit_state", ROOT / "experiments/explicit/state.py")
st = importlib.util.module_from_spec(spec)
spec.loader.exec_module(st)

WAVES = np.arange(-8, 9)


def chain(k, w):
    """(H0, D) of -d^2/dx^2 + 2 w cos(x) at k; the reciprocal lattice is the integers."""
    q = k + WAVES
    return np.diag(q**2) + w * (np.eye(17, k=1) + np.eye(17, k=-1)), np.array([q])


def exact(N, w, points=400):
    """Mean over the zone of the sum of the N lowest levels: a grid mean, exponentially accurate if there is a gap above N.
    Half the zone, by k -> -k (the finite basis is not periodic in k, so the points stay in |k| < 1/2)."""
    return np.mean([np.linalg.eigvalsh(chain((j + .5) / points - .5, w)[0])[:N].sum() for j in range(points)])


def bound(m, N, w, order, flip=False, factor=1.0):
    """The grid mean of level + second + fourth, with optional mistakes."""
    mu2, mu4 = st.segment(1 / (2 * m))
    total = 0
    for j in range(m):
        H0, D = chain((j - m // 2) / m, w)
        X, Y = st.correctors(H0, D, N, order)
        X, Y = st.orthonormal(X, -Y if flip else Y)
        total += sum(st.energy(*st.forms(X, Y, H0 @ X, H0 @ Y, D), factor * mu2, mu4))
    return total / m


def quadrature(H0, D, X, Y, h, n=12):
    x, w = np.polynomial.legendre.leggauss(n)
    values = [st.true_values(H0, D, X, Y, np.array([h * s])) for s in x]
    return sum(a * v[0] for a, v in zip(w, values)) / 2, sum(a * v[1] for a, v in zip(w, values)) / 2


def test_moments():
    assert st.octahedron([0, 0, 0]) == 1
    assert 3 * st.octahedron([2, 0, 0]) == F(19, 32)              # the second moment of the bcc cell
    assert st.hexagon([4, 0]) == 3 * st.hexagon([2, 2])
    x = (np.arange(60) + .5) / 60                                 # against a mesh of the cell
    X, Y, Z = np.meshgrid(x, x, x)
    inside = X + Y + Z <= 1.5
    for p in ([2, 0, 0], [4, 0, 0], [2, 2, 0]):
        assert (X**p[0] * Y**p[1] * Z**p[2])[inside].mean() == pytest.approx(float(st.octahedron(p)), rel=2e-2)
    u = (np.arange(2000) + .5) / 1000 - 1
    X, Y = np.meshgrid(u, u)
    inside = (abs(X) <= 3**.5 / 2) & (abs(Y) + abs(X) / 3**.5 <= 1)
    for p in ([2, 0], [4, 0], [2, 2]):
        assert (X**p[0] * Y**p[1])[inside].mean() == pytest.approx(float(st.hexagon(p)), rel=2e-3)


@pytest.mark.parametrize("m", [3, 5, 9, 15])
def test_free_electron(m):
    """N = 1, no potential, odd m (no level crossing on the grid): exactly 1/12, the mean of k^2 over |k| <= 1/2."""
    for order in (0, 1):
        assert bound(m, 1, 0.0, order) == pytest.approx(1 / 12, abs=1e-13)
        assert abs(bound(m, 1, 0.0, order, factor=0.5) - 1 / 12) > 1e-4      # a wrong factor of the second moment


@pytest.mark.parametrize("N,w", [(1, 0.3), (2, 0.6)])
def test_cosine_bound_and_order(N, w):
    reference = exact(N, w)
    for order, power in ((0, 2), (1, 4)):
        excess = [bound(m, N, w, order) - reference for m in (16, 32, 64)]
        assert min(excess) > 0
        for a, b in zip(excess, excess[1:]):
            assert np.log2(a / b) == pytest.approx(power, abs=0.25)


def cases():
    """A rough vector is as good a trial state as an exact one: half of the cases have noise in X and Y."""
    rng = np.random.default_rng(3)
    for N, w, k in product((1, 2, 3), (0.3, 0.8), (0.0, 0.21, 0.5)):
        H0, D = chain(k, w)
        X, Y = st.correctors(H0, D, N)
        for noise in (0, 1e-2):
            yield H0, D, *st.orthonormal(X + noise * rng.normal(size=X.shape), Y + 10 * noise * rng.normal(size=Y.shape))


def not_a_bound(flip=False, factor=1.0, h=0.03):
    """In how many of the 36 cases the number is below the true mean over the cell, or above it by more than
    the note allows: 0 <= number - true mean <= mean of Tr Q (K_+ + K_-)."""
    mu2, mu4 = st.segment(h)
    bad = 0
    for H0, D, X, Y in cases():
        true, _ = quadrature(H0, D, X, Y, h)
        A, M, K = st.forms(X, Y, H0 @ X, H0 @ Y, -D if flip else D)
        number = sum(st.energy(A, M, K, factor * mu2, mu4))
        slack = st.quartic(mu4, M, st.negative(K) + st.negative(-K))
        bad += not -1e-12 <= number - true <= slack + 1e-12
    return bad


def test_energy_is_a_bound_of_the_true_mean():
    assert not_a_bound() == 0


def test_wrong_versions_are_caught():
    assert not_a_bound(flip=True) >= 18
    assert not_a_bound(factor=1.1) >= 18
    assert not_a_bound(factor=0.9) >= 18


def test_flipped_correctors_lose_the_order():
    reference = exact(1, 0.3)
    a, b = (bound(m, 1, 0.3, 1, flip=True) - reference for m in (32, 64))
    assert np.log2(a / b) == pytest.approx(2, abs=0.2)


def test_density():
    """For each Fourier component w: |Tr w (true mean - second order)| <= |(T+t)^-1/2 w (T+t)^-1/2| times the bound of Tr (T+t)|R|."""
    h, t = 0.12, 1.0
    mu2, mu4 = st.segment(h)
    seen = 0
    for H0, D, X, Y in cases():
        _, P = quadrature(H0, D, X, Y, h)
        _, M, _ = st.forms(X, Y, H0 @ X, H0 @ Y, D)
        T = D[0] ** 2
        rest = P - st.matrix(X, Y, M, mu2)
        allowed = st.remainder(X, Y, M, T, t, mu4)
        half = np.sqrt(T + t)
        for n in range(1, 6):
            w = np.eye(17, k=n) + np.eye(17, k=-n)
            c = np.linalg.norm(w / half[:, None] / half[None, :], 2)
            assert abs(np.trace(w @ rest)) <= c * allowed + 1e-13
        # not vacuous: the positive and the negative part of R have about the size the bound says
        e, V = np.linalg.eigh(rest)
        size = np.einsum("a,ba,b->", abs(e), V**2, T + t)
        assert size <= allowed * (1 + 1e-9)
        seen = max(seen, size / allowed)
    assert seen > 0.5


def test_three_dimensions():
    """The forms with all the mixed terms: a random 3D problem and an anisotropic cell (a box), by product quadrature."""
    rng = np.random.default_rng(5)
    q = np.array(list(product((-1, 0, 1), repeat=3))) + np.array([.1, .23, -.31])
    W = rng.normal(size=(27, 27)) * .1
    H0, D = np.diag((q**2).sum(1)) + W + W.T, q.T
    sides = np.array([.05, .08, .03])
    x, w = np.polynomial.legendre.leggauss(5)

    def mean(p):
        return np.prod([sides[i] ** p[i] / (p[i] + 1) if p[i] % 2 == 0 else 0 for i in range(3)])

    mu2, mu4 = st.tensors(mean, 3)
    for N in (1, 2):
        X, Y = st.correctors(H0, D, N)
        X, Y = st.orthonormal(X, Y + .05 * rng.normal(size=Y.shape))
        true = sum(w[i] * w[j] * w[k] / 8 * st.true_values(H0, D, X, Y, sides * np.array([x[i], x[j], x[k]]))[0]
                   for i, j, k in product(range(5), repeat=3))
        A, M, K = st.forms(X, Y, H0 @ X, H0 @ Y, D)
        level, second, fourth = st.energy(A, M, K, mu2, mu4)
        slack = st.quartic(mu4, M, st.negative(K) + st.negative(-K))
        assert 0 <= level + second + fourth - true <= slack
        assert abs(second) > 5 * slack                             # the second order is seen
