"""experiments/explicit/bound.py, the ball version of notes/explicit-trial-state.md: the tests of test_explicit_state.py on it, with the same
wrong formulas to catch, and columns that are neither normalised nor orthogonal."""

import importlib.util
from fractions import Fraction as F
from itertools import product
from pathlib import Path

import numpy as np
import pytest
from flint import arb, arb_mat, ctx

import test_explicit_state as base

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("explicit_bound", ROOT / "experiments/explicit/bound.py")
bd = importlib.util.module_from_spec(spec)
spec.loader.exec_module(bd)
st = base.st


@pytest.fixture(autouse=True)
def the_bits_of_the_checker():
    """`averages` forms its products here, before bound.py sets its precision; explicit/check.py sets it before it forms them."""
    ctx.prec = bd.PREC


def exact(x):
    return arb_mat([[arb(float(v)) for v in row] for row in np.atleast_2d(x)])


def averages(H0, D, X, Y, mu2, mu4, metric=None, T=None, flip=False):
    """X (n, N), Y (d, n, N) as they are; every product of the floats is formed in balls."""
    d, N = len(Y), X.shape[1]
    Z = exact(np.hstack([X, *Y]))
    H, x, z = exact(H0), exact(X).transpose(), Z.transpose()
    T = np.diag((np.asarray(D) ** 2).sum(0)) if T is None else T
    sign = -1 if flip else 1
    return bd.Averages(N, z * Z, z * H * Z, z * exact(T) * Z, [x * exact(np.diag(sign * p)) * Z for p in D], metric or [1] * d, mu2, mu4)


def segment(h, factor=1):
    h = F(h)
    return [F(factor) * h**2 / 3], {(0, 0): h**4 / 5}


def upper(x):
    return float(x.upper())


def width(x):
    return float(x.rad())


def rough_cases():
    """The 36 cases of the float test, in a basis that is not orthonormal and with a part of X left in Y."""
    rng = np.random.default_rng(8)
    for H0, D, X, Y in base.cases():
        N = X.shape[1]
        R = np.eye(N) + .2 * rng.normal(size=(N, N))
        yield H0, D, X, Y, X @ R, np.array([y @ R + .3 * X @ rng.normal(size=(N, N)) for y in Y])


@pytest.mark.parametrize("m", [3, 5, 9, 15])
def test_free_electron(m):
    def mean(factor=1):
        total = arb(0)
        for j in range(m):
            H0, D = base.chain((j - m // 2) / m, 0.0)
            X, Y = st.correctors(H0, D, 1)
            total += sum(averages(H0, D, X, Y, *segment(F(1, 2 * m), factor)).energy())
        return upper(total) / m
    assert mean() == pytest.approx(1 / 12, abs=1e-12)
    assert abs(mean(F(1, 2)) - 1 / 12) > 1e-4


def grid(m, N, w, order, flip=False):
    total = arb(0)
    for j in range(m):
        H0, D = base.chain((j - m // 2) / m, w)
        X, Y = st.correctors(H0, D, N, order)
        total += sum(averages(H0, D, X, -Y if flip else Y, *segment(F(1, 2 * m))).energy())
    return upper(total) / m


@pytest.mark.parametrize("N,w", [(1, 0.3), (2, 0.6)])
def test_cosine_bound_and_order(N, w):
    reference = base.exact(N, w)
    for order, power in ((0, 2), (1, 4)):
        excess = [grid(m, N, w, order) - reference for m in (16, 32)]
        assert min(excess) > 0
        assert np.log2(excess[0] / excess[1]) == pytest.approx(power, abs=0.25)
        assert excess[0] + reference == pytest.approx(base.bound(16, N, w, order), abs=1e-10)


def test_flipped_correctors_lose_the_order():
    a, b = (grid(m, 1, 0.3, 1, flip=True) - base.exact(1, 0.3) for m in (32, 64))
    assert np.log2(a / b) == pytest.approx(2, abs=0.2)


def not_a_bound(flip=False, factor=1, h=0.03):
    bad = 0
    for H0, D, X, Y, x, y in rough_cases():
        true, _ = base.quadrature(H0, D, X, Y, h)
        a = averages(H0, D, x, y, *segment(h, factor), flip=flip)
        terms = a.energy()
        slack = upper(a.quartic(a.M, bd.negative(a.K)) + a.quartic(a.M, bd.negative([[-k for k in row] for row in a.K])))
        assert all(width(v) < 1e-25 for v in terms)
        bad += not -1e-12 <= upper(sum(terms)) - true <= slack + 1e-12
    return bad


def test_energy_is_a_bound_of_the_true_mean():
    assert not_a_bound() == 0


@pytest.mark.parametrize("mistake", [{"flip": True}, {"factor": F(11, 10)}, {"factor": F(9, 10)}])
def test_wrong_versions_are_caught(mistake):
    assert not_a_bound(**mistake) >= 18


def test_density():
    """As in the float test, and the matrix S gives the same second-order density matrix on columns that are not orthonormal."""
    h, t = 0.12, F(1)
    seen = 0
    for H0, D, X, Y, x, y in rough_cases():
        _, P = base.quadrature(H0, D, X, Y, h)
        a = averages(H0, D, x, y, *segment(h))
        S = np.array([[float(v.mid()) for v in row] for row in a.matrix().tolist()])
        Z = np.hstack([x, *y])
        P2 = Z @ S @ Z.T
        M = st.forms(X, Y, H0 @ X, H0 @ Y, D)[1]
        mu2, mu4 = st.segment(h)
        assert abs(P2 - st.matrix(X, Y, M, mu2)).max() < 1e-12
        allowed = upper(a.remainder(t))
        assert allowed == pytest.approx(st.remainder(X, Y, M, D[0] ** 2, 1.0, mu4), rel=1e-9)
        e, V = np.linalg.eigh(P - P2)
        size = np.einsum("a,ba,b->", abs(e), V**2, D[0] ** 2 + 1)
        assert size <= allowed * (1 + 1e-9)
        seen = max(seen, size / allowed)

        # the diagonal of S alone, and what that costs
        T = np.diag(D[0] ** 2)
        z = exact(Z)
        weights = [F(round(S[c, c] * 2**30), 2**30) for c in range(len(S))]
        heavy, plain = bd.off_diagonal(a.matrix(), weights, z.transpose() * z, z.transpose() * exact(T) * z, t)
        rest = P2 - Z @ np.diag([float(v) for v in weights]) @ Z.T
        half = np.sqrt(D[0] ** 2 + 1)
        assert np.linalg.norm(rest, "nuc") <= upper(plain) + 1e-12
        assert np.linalg.norm(rest * half[:, None] * half, "nuc") <= upper(heavy) + 1e-12
    assert seen > 0.5


def test_three_dimensions():
    """All the mixed terms; the same problem in coordinates of another length per axis, which `metric` has to undo."""
    rng = np.random.default_rng(5)
    q = np.array(list(product((-1, 0, 1), repeat=3))) + np.array([.1, .23, -.31])
    W = rng.normal(size=(27, 27)) * .1
    H0, D, T = np.diag((q**2).sum(1)) + W + W.T, q.T, np.diag((q**2).sum(1))
    sides = np.array([.05, .08, .03])
    x, w = np.polynomial.legendre.leggauss(5)
    for N in (1, 2):
        X, Y = st.correctors(H0, D, N)
        X, Y = st.orthonormal(X, Y + .05 * rng.normal(size=Y.shape))
        true = sum(w[i] * w[j] * w[k] / 8 * st.true_values(H0, D, X, Y, sides * np.array([x[i], x[j], x[k]]))[0]
                   for i, j, k in product(range(5), repeat=3))
        answers = []
        for scale in ((1, 1, 1), (2, F(1, 2), 4)):                    # f_j = scale_j e_j, so s_j is divided and D_j, Y_j are multiplied by it
            f = np.array([float(v) for v in scale])
            box = [(F(s) / v) ** 2 for s, v in zip(sides, scale)]
            mu2 = [b / 3 for b in box]
            mu4 = {(i, k): box[i] * box[k] / (5 if i == k else 9) for i in range(3) for k in range(3)}
            a = averages(H0, D * f[:, None], X, Y * f[:, None, None], mu2, mu4, metric=[F(v) ** 2 for v in scale], T=T)
            level, second, fourth = a.energy()
            slack = upper(fourth + a.quartic(a.M, bd.negative([[-k for k in row] for row in a.K])))
            assert 0 <= upper(level + second + fourth) - true <= slack
            assert abs(upper(second)) > 5 * slack
            answers.append([upper(v) for v in (level, second, a.square(), a.remainder(F(1)))])
        assert answers[0] == pytest.approx(answers[1], rel=1e-9)


def test_refusals():
    """Fail closed: dependent columns, a K_- that is not one, moments that are not moments, wrong shapes."""
    H0, D, X, Y = next(c for c in base.cases() if c[2].shape[1] == 2)
    mu = segment(0.03)
    with pytest.raises(bd.NotProven, match="X-N"):
        averages(H0, D, X[:, [0, 0]], Y, *mu)
    with pytest.raises(bd.NotProven, match="X-N"):
        averages(H0, D, 0 * X, Y, *mu)
    a = averages(H0, D, X, Y, *mu)
    good = bd.negative(a.K)
    a.energy(good)
    for bad in ([[g * 0 for g in row] for row in good], [[g * -1 for g in row] for row in good], [[g * arb(F(1, 2).numerator) * arb(0.5) for g in row] for row in good]):
        with pytest.raises(bd.NotProven, match="K_-"):
            a.energy(bad)
    with pytest.raises(bd.NotProven, match="moments"):
        averages(H0, D, X, Y, [F(0)], mu[1])
    with pytest.raises(bd.NotProven, match="moments"):
        averages(H0, D, X, Y, mu[0], {})
    with pytest.raises(bd.NotProven, match="shape"):
        bd.Averages(1, a.G, a.G, a.G, [a.G], [1], *mu)
    with pytest.raises(bd.NotProven, match="t>0"):
        a.remainder(F(0))
    with pytest.raises(bd.NotProven):
        averages(H0 * np.nan, D, X, Y, *mu).energy()
