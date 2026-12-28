"""Tests of experiments/rhfblock/kpoint.py: the block forms of (6) and (8) against float eigenvalues, N = 1 against the frozen
checker, one end-to-end case in the simple cubic cell with small cutoffs, and false claims that must be refused."""
import importlib.util
from fractions import Fraction as Fr
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

PATH = Path(__file__).parents[1] / "experiments" / "rhfblock" / "kpoint.py"
spec = importlib.util.spec_from_file_location("rhfblock_kpoint", PATH)
r = importlib.util.module_from_spec(spec)
spec.loader.exec_module(r)
q = r.q
UNIT = (2 * np.pi / 7.4)**2


# --- the block form of (6) on matrices --------------------------------------------------------------------------------------------

def matrix_case(seed, N, degenerate, scale=2**30):
    """H = T + W with T diagonal, multiples of 1/scale; X spans nearly the N lowest eigenvectors, and is far from orthonormal. Returns
    what `bound` needs, with a nu that is the true lowest value of H on the complement of ran X."""
    rng = np.random.default_rng(seed)
    size, t = 40, np.sort(rng.integers(0, 60, 40))
    if degenerate:                                                            # H = direct sum of two equal blocks: every level is double
        t = np.repeat(np.sort(rng.integers(0, 60, 20)), 2)
        W = np.kron(rng.normal(size=(20, 20)), np.eye(2))
    else:
        W = rng.normal(size=(size, size))
    H = np.rint((np.diag(t) + (W + W.T) / 2) * scale).astype(np.int64)
    levels, U = np.linalg.eigh(H / scale)
    mix = rng.normal(size=(N, N)) + 2 * np.eye(N)
    v = np.rint((U[:, :N] + 1e-3 * rng.normal(size=(size, N))) @ mix * 2.0**24).astype(np.int64)
    Z = np.linalg.svd(v.astype(float))[0][:, N:]                              # the complement
    nu = Fr(float(np.linalg.eigvalsh(Z.T @ (H / scale) @ Z)[0]) - 1e-9)
    a = Fr(1, 2)
    b = Fr(float(-np.linalg.eigvalsh(H / scale - 0.5 * np.diag(t))[0]) + 1e-9)
    v = v.astype(object)
    return levels, (v, H.astype(object) @ v, scale, t.astype(object), 1, int(t[0]), [(a, b)], nu)


@pytest.mark.parametrize("degenerate, N", [(False, 1), (False, 3), (True, 2), (True, 4)])
def test_block_6_encloses_the_sum(degenerate, N):
    for seed in range(5):
        levels, case = matrix_case(seed, N, degenerate)
        low, high, s, values, _ = r.bound(*case)
        total = levels[:N].sum()
        assert float(low) <= total + 1e-9 and total <= float(high) + 1e-9
        assert float(high - low) < 0.5 and s > Fr(float(values[-1]))
        if degenerate:
            assert levels[1] - levels[0] < 1e-9


def test_block_6_does_not_depend_on_the_basis():
    """Gamma^-1 undoes any change of basis: X and X A give the same two bounds, up to the rounding of s, L' and of the sum."""
    _, (v, y, *rest) = matrix_case(3, 3, False)
    A = np.array([[2, 1, 0], [0, 3, 1], [1, 0, 1]], object)
    one, two = r.bound(v, y, *rest), r.bound(v @ A, y @ A, *rest)
    assert one[1] == two[1] and abs(one[0] - two[0]) < Fr(1, 10**6)


def test_block_6_needs_nu_above_the_largest_ritz_value():
    levels, (*case, pairs, nu) = matrix_case(1, 3, False)
    with pytest.raises(q.NotProven, match="A_K"):
        r.bound(*case, pairs, Fr(float(levels[2]) - 0.1), sigma=(*pairs[0], Fr(0)))


def test_dependent_columns_are_refused():
    _, (v, y, *rest) = matrix_case(0, 2, False)
    with pytest.raises(q.NotProven, match="Gram"):
        r.bound(np.stack([v[:, 0], v[:, 0]], 1), np.stack([y[:, 0], y[:, 0]], 1), *rest)


def test_exact_small_matrices():
    A = [[Fr(2), Fr(1)], [Fr(1), Fr(1, 2)]]                                   # singular
    assert not r.is_positive_definite(A)
    A[1][1] += Fr(1, 10**30)
    assert r.is_positive_definite(A) and r.trace(r.inverse(A), A) == 2
    assert not r.is_positive_definite([[Fr(1), Fr(2)], [Fr(2), Fr(1)]]) and not r.is_positive_definite([[Fr(1), Fr(1)], [Fr(0), Fr(1)]])


# --- the block form of (8) --------------------------------------------------------------------------------------------------------

def test_block_8_on_matrices():
    """The inequality itself: H + c V V^T - nu >= S - lambda on P, with lambda from the norms of V_P and V_Q2, where Q_2 has a diagonal
    lower bound `edge`. V mixes degenerate eigenvectors."""
    rng = np.random.default_rng(4)
    for seed in range(20):
        p, q1, q2, N, c = 6, 8, 10, 3, 2.0
        size = p + q1 + q2
        t = np.concatenate([np.repeat([0.0, 1.0], 3), np.full(q1, 12.0), np.full(q2, 30.0)])
        W = 0.3 * rng.normal(size=(size, size))
        W = (W + W.T) / 2
        V = np.linalg.qr(np.linalg.eigh(np.diag(t) + W)[1][:, :N] @ rng.normal(size=(N, N)))[0]
        w = np.linalg.norm(W, 2)
        full = np.diag(t) + W + c * V @ V.T
        P, Q1, Q2 = slice(0, p), slice(p, p + q1), slice(p + q1, size)
        lower = np.concatenate([np.full(q1, 12 - w), np.full(q2, 30 - w)])    # H_QQ + c V_Q V_Q^T >= T - |W|
        lam = (np.linalg.norm(W[P, Q2]) + c * np.linalg.norm(V[P], 2) * np.linalg.norm(V[Q2]))**2 / (30 - w)
        S = full[P, P] - full[P, Q1] / lower[:q1] @ full[P, Q1].T - lam * np.eye(p)
        low = np.linalg.eigvalsh(S)[0]
        assert min(low, 0) <= min(np.linalg.eigvalsh(full)[0], 0) + 1e-12
        exact = full[P, P] - full[P, p:] / lower @ full[P, p:].T
        assert low <= np.linalg.eigvalsh(exact)[0] + 1e-12


def random_potential(seed, g2=8):
    """The helium cell with a density that makes the coefficients random, W_G/u in [-0.1, 0.1] on each orbit."""
    rng, base, rho = np.random.default_rng(seed), q.Potential({}, g2=g2, far=None), {}
    for G in base.orbits:
        n2 = sum(i * i for i in G)
        x = n2 * (base.unit * q.ball(Fr(float(rng.uniform(-0.1, 0.1)))) - base.V[n2]) / base.kappa
        rho[G] = Fr(round(q.fraction(x.mid()) * 10**30), 10**30)
    return q.Potential(rho, g2=g2, far=None)


def dense(pot, lattice, j, m, cut):
    """H_rat (floats) on the waves up to cut."""
    G, t = lattice.waves(j, m, cut)
    box = r.Box(lattice, 2 * G, pot.G)
    at = box.at(G)
    return G, np.diag(t / m**2) + box.table(pot.G, pot.W)[at[:, None] - at[None] + box.zero] / 2.0**q.WBITS


@pytest.mark.parametrize("j, m, N", [((0, 0, 0), 1, 1), ((0, 0, 0), 1, 7), ((1, 1, 1), 2, 8), ((5, 2, 1), 12, 2)])
def test_positivity_against_a_larger_matrix(j, m, N):
    """The proven margin is not above the lowest eigenvalue of H + c'XX^T - nu in many more waves, and near it. At k = 0 and at the
    corner of the zone the levels are degenerate by symmetry."""
    pot = random_potential(N)
    G, H = dense(pot, r.SC, j, m, 30)
    levels, U = np.linalg.eigh(H)
    turn = np.linalg.qr(np.random.default_rng(N).normal(size=(N, N)))[0]
    X = np.rint(U[:, :N] @ turn * 2.0**30).astype(np.int64)
    nu, beta = Fr(float(levels[N])) - Fr(1, 10), pot.modulus
    out = r.positive(pot, r.SC, j, m, 8, 30, 1, nu, 1, beta, (G, X), 3)
    low = np.linalg.eigvalsh(H + 3 * (X / 2.0**30) @ (X / 2.0**30).T)[0] - float(nu)
    assert 0 < float(out["margin"]) <= low + 1e-9 and low - float(out["margin"]) < 0.05
    with pytest.raises(q.NotProven, match="not positive"):
        r.positive(pot, r.SC, j, m, 8, 30, 1, Fr(float(levels[N])) + Fr(1, 1000), 1, beta, (G, X), 3)
    if N > 1:
        assert levels[N - 1] < float(nu) - 1e-3                               # so one column fewer must be refused
        with pytest.raises(q.NotProven, match="not positive"):
            r.positive(pot, r.SC, j, m, 8, 30, 1, nu, 1, beta, (G, np.rint(U[:, :N - 1] * 2.0**30).astype(np.int64)), 3)


def test_block_8_needs_F_at_least_E():
    """W = 0, X = (1/4 at K = 0, 1 at (1,0,0)), nu = 1/4: the form is 1/16 - 1/4 < 0 at K = 0. With E = 3/4 and F = 0 the denominator of
    lambda is negative, and S_1 - lambda = 1/16 > 0 would prove the false claim."""
    free = SimpleNamespace(G=np.zeros((1, 3), np.int64), W=np.zeros(1, np.int64), square=0)
    vectors = np.array([[0, 0, 0], [1, 0, 0]]), np.array([[2**28], [2**30]])
    for F, message in ((0, "F >= E"), (Fr(3, 4), "matrix not positive")):
        with pytest.raises(q.NotProven, match=message):
            r.positive(free, r.SC, (0, 0, 0), 1, Fr(3, 4), F, 1, Fr(1, 4), Fr(1, 2), 0, vectors, 1)


# --- lattice ------------------------------------------------------------------------------------------------------------------------

def test_waves_of_the_simple_cubic_lattice():
    for j, m, cut in (((0, 0, 0), 1, 20), ((5, 2, 1), 12, 13), ((-7, 30, 1), 12, 9), ((1, 1, 1), 2, Fr(3, 4))):
        span = range(-12, 13)
        brute = sum((m * x + j[0])**2 + (m * y + j[1])**2 + (m * z + j[2])**2 <= cut * m * m for x in span for y in span for z in span)
        G, t = r.SC.waves(j, m, cut)
        assert len(G) == brute == r.SC.count(j, m, cut)
    for change in ("missing", "twice"):
        G, t = r.SC.waves((5, 2, 1), 12, 13)
        G, t = (G[:-1], t[:-1]) if change == "missing" else (np.concatenate([G[:-1], G[-2:-1]]), np.concatenate([t[:-1], t[-2:-1]]))
        with pytest.raises(q.NotProven, match="wave"):
            r.SC.check_list(G, t, (5, 2, 1), 12, 13)


def test_folding():
    """Z^3 is the disjoint union of the fcc reciprocal lattice (triples of one parity) and its translates by the three shifts."""
    span = np.arange(-4, 5)
    G = np.stack(np.meshgrid(span, span, span, indexing="ij"), -1).reshape(-1, 3)
    member = [((G - s)[:, :1] % 2 == (G - s) % 2).all(1) for s in np.array(r.SHIFTS)]
    assert (np.sum(member, 0) == 1).all()


def test_convolution_against_a_direct_sum():
    rng = np.random.default_rng(6)
    for lattice in (r.SC, r.FCC):
        A, B = lattice.waves((0, 0, 0), 1, 5)[0], lattice.waves((0, 0, 0), 1, 9)[0]
        x, y = rng.integers(-2**40, 2**40, len(A)), rng.integers(-2**40, 2**40, len(B))
        direct = {}
        for g, a in zip(A.tolist(), x.tolist()):
            for h, b in zip(B.tolist(), y.tolist()):
                key = tuple(i + k for i, k in zip(g, h))
                direct[key] = direct.get(key, 0) + a * b
        G, z = r.convolve(lattice, A, x, B, y)
        assert dict(zip(map(tuple, G.tolist()), z)) == {g: v for g, v in direct.items() if v}


# --- the whole check, on the helium operator cut at |G|^2 <= 48 ---------------------------------------------------------------------

class Model:
    j, m, trial = (5, 2, 1), 12, 60
    options = {"E": 26, "F": 110, "c": 3}

    def __init__(self):
        rho = {G: x for G, x in q.read_rho().items() if sum(i * i for i in G) <= 48}
        self.pot = q.Potential(rho, g2=48, far=None)
        _, H = dense(self.pot, r.FCC, (0, 0, 0), 1, self.trial)
        T = np.diag(q.waves((0, 0, 0), 1, self.trial)[1].astype(float))
        self.pairs = [(str(a), f"{0.02 - UNIT * np.linalg.eigvalsh(H - a * T)[0]:.4f}") for a in (0.35, 0.65)]
        self.single, levels = [], []
        for k in r.fcc_points(self.j, self.m):
            e, U = np.linalg.eigh(dense(self.pot, r.FCC, k, self.m, self.trial)[1])
            self.single.append(np.rint(U[:, 0] * 2.0**30).astype(np.int64))
            levels += (e[:3] * UNIT).tolist()
        self.levels = np.sort(levels)
        self.plain = r.unfold(self.j, self.m, self.trial, self.single)
        self.X = r.rotate(self.plain, r.Q4)
        self.nu, self.top = f"{self.levels[4] - 0.1:.5f}", f"{self.levels[3] + 0.01:.5f}"

    def check(self, X=None, **changes):
        options = {**self.options, "pairs": self.pairs, "nu": self.nu, "U": self.top, **changes}
        return r.check(self.pot, r.SC, self.j, self.m, self.X if X is None else X, self.trial, **options)


@pytest.fixture(scope="module")
def model():
    return Model()


@pytest.fixture(scope="module")
def result(model):
    return model.check()


def test_the_sum_against_the_levels_of_the_fcc_points(model, result):
    total = model.levels[:4].sum()
    assert result["N"] == 4 and result["l"] < total + 1e-9 and total < result["ubar"] + 1e-9
    assert 0 < float(result["width"]) < 0.05 and float(result["ubar"].mid()) == pytest.approx(total, abs=1e-8)
    assert np.allclose(result["ritz"], model.levels[:4], atol=1e-7)


def test_the_sum_against_the_frozen_checker(model, result):
    low = high = width = 0
    for k, x in zip(r.fcc_points(model.j, model.m), model.single):
        out = q.check(model.pot, k, model.m, x, model.trial, **{**model.options, "pairs": model.pairs, "nu": model.nu, "U": model.top})
        low, high, width = low + float(out["l"].mid()), high + float(out["rayleigh"].mid()), width + float(out["excess"])
    assert float(result["l"].lower()) <= high and low <= float(result["ubar"].upper())
    assert 0.99 < float(result["width"]) / width < 2


def test_one_column_gives_the_old_formulas(model):
    """N = 1 on the fcc lattice: the same matrix and errors as the frozen checker, and the same bounds up to the 2^-30 in s."""
    k, x = r.fcc_points(model.j, model.m)[0], model.single[0]
    options = {**model.options, "pairs": model.pairs, "nu": model.nu, "U": model.top}
    old = q.check(model.pot, k, model.m, x, model.trial, **options)
    new = r.check(model.pot, r.FCC, k, model.m, x[:, None], model.trial, **options)
    assert all(old[name] == new[name] for name in ("n", "q", "eps_B", "a, sigma", "a of (8)"))
    assert abs(old["lambda"] - new["lambda"]) < Fr(1, 2**60) and abs(old["margin"] - new["margin"]) < Fr(1, 10**9)
    assert abs(float((old["l"] - new["l"]).mid())) < 1e-8 and abs(float(old["rayleigh"].upper() - new["ubar"].upper())) < 1e-14


def test_false_claims_are_refused(model):
    three = r.rotate(model.plain[:, np.argsort([x.mean() for x in model.plain.T])[:3]], r.Q3)
    with pytest.raises(q.NotProven, match="matrix not positive"):
        model.check(three)
    with pytest.raises(q.NotProven, match="matrix not positive"):
        model.check(nu=f"{model.levels[4] + 1e-3:.6f}")
    copy, near = model.X.copy(), model.X.copy()
    copy[:, 3] = copy[:, 0]
    near[:, 3] = near[:, 0] + np.random.default_rng(7).integers(-3000, 3001, len(near))
    with pytest.raises(q.NotProven, match="Gram"):
        model.check(copy)
    with pytest.raises(q.NotProven, match="largest Ritz value"):
        model.check(near)
    with pytest.raises(q.NotProven, match="largest Ritz value"):
        model.check(U=f"{model.levels[3] - 1e-5:.6f}")
    with pytest.raises(q.NotProven, match="bad trial vectors"):
        model.check(model.X * 2)
    with pytest.raises(TypeError, match="unknown options"):
        model.check(typo=1)


def test_products_that_do_not_fit_are_refused(model):
    """Four columns that are all 2^30 on one wave: c x x^T = 3 * 2^62 there."""
    G, _ = r.SC.waves((0, 0, 0), 1, 3)
    X = np.zeros((len(G), 4), np.int64)
    X[0] = 2**30
    with pytest.raises(q.NotProven, match="may not fit into 64 bits"):
        r.positive(model.pot, r.SC, (0, 0, 0), 1, 3, 5, 1, 0, 1, 0, (G, X), 3)
