"""The formula of W in Lemma 6 (notes/gap-route.md, section 5), tested against the operator itself.

`formula` below is written from the text of the lemma, not from our programs. What it is compared with does not use W:

  part 1   exact fractions, every estimate of the proof an equality: f* W f is the minimum of the form of H - beta + T T*/2 over f_I and f_Q,
           found by one linear system, and W and the large matrix have equally many eigenvalues < 0 and = 0
  part 2   exact fractions, any X, k, hull and block QQ: the minimum is at least f* W f, the difference of the two matrices is positive
           semidefinite, and W >= 0 leaves at most n levels of H below beta
  part 3   the two crystals: E against the sum over Q; W of check.gap() against ours, entry by entry; the levels of H(k) in a large box
  part 4   W(k) = sum t_i W(k_i) - sum t_i |k_i - k|^2, exact
  part 5   15 errors made on purpose in the formula, and which of these parts reports each

Part 3 with the levels is a necessary condition only. The levels of H in a finite box lie above those of H, so more than n of them below beta
would refute the lemma, and n or fewer do not prove it. Its eigenvalues are floats, 1e-6 or more away from beta.

Not here: that the loss of the mesh is at least the exact maximum of the variance on a cell. experiments/gaproute_steps (its item 6) computes that
maximum in exact fractions for every wedge and several meshes, and tests/test_gaproute_steps.py runs it.

These are tests on small matrices. The proof of the lemma is the note's. `uv run python tests/test_gaproute_lemma6.py` prints the numbers and
the table of the errors made on purpose."""
import itertools
import math
import os
import sys
from fractions import Fraction as Fr
from functools import lru_cache
from pathlib import Path
from types import SimpleNamespace

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np  # noqa: E402
import pytest  # noqa: E402
from flint import arb, ctx, fmpq, fmpq_mat, fmpz_mat  # noqa: E402

sys.path[:0] = [] if str(Path(__file__).parent) in sys.path else [str(Path(__file__).parent)]
from plain_imports import PlainImports  # noqa: E402

pytestmark = pytest.mark.xdist_group("gaproute_lemma6")                # one process: the tests share the examples
GAPROUTE = PlainImports(Path(__file__).resolve().parent.parent / "experiments" / "gaproute")
with ctx.workprec(ctx.prec), GAPROUTE:
    import check
    import core


# --- Lemma 6 ----------------------------------------------------------------------------------------------------------------------------

# What the lemma says. Every error made on purpose changes one of these.
LEMMA = SimpleNamespace(pick=min, b_in_c=1, beta_in_c=1, e_a=-1, e_b=-1, e_j=-1, divide=True, tt=Fr(1, 2), xb=1, bx=1, xax=-1, last=-1, by_a=True)


def times(a, b):
    """a @ b. Of fractions by FLINT, which is the same and faster."""
    if a.dtype != object:
        return a @ b
    return np.array((fmpq_mat(*a.shape, a.ravel().tolist()) * fmpq_mat(*b.shape, b.ravel().tolist())).entries(), dtype=object).reshape(len(a), -1)


def x_of(square, products, rule=LEMMA):
    """x_G = |G|^2 + 2 min G.k over the points of the hull. products: G.k for each of them."""
    return square + 2 * rule.pick(products)


def blocks(x_i, x_q, b, beta, v_pp, v2_pp, nj, rule=LEMMA):
    """c_Q, A, B and the constant part of block JJ. P is J, then I. Works for arrays of fractions and of floats."""
    c = x_q - rule.b_in_c * b - rule.beta_in_c * beta
    e = v2_pp - times(v_pp, v_pp)
    if rule.divide:
        e = e / c
    j, i = slice(None, nj), slice(nj, None)
    a = np.diag([x - beta for x in x_i]) + v_pp[i, i] + rule.e_a * e[i, i]
    return c, a, v_pp[i, j] + rule.e_b * e[i, j], v_pp[j, j] + rule.e_j * e[j, j]


def formula(kinetic_j, beta, a, b, jj, t, x, floor, rule=LEMMA):
    """W(k). kinetic_j: |G+k|^2 on J. The result is made symmetric, which changes no form f* W f."""
    half = q(rule.tt) if jj.dtype == object else float(rule.tt)
    ax = times(a, x)
    rest = b - ax
    square = (rest * rest).sum()
    w = np.diag([y - beta for y in kinetic_j]) + jj + times(t, t.T) * half
    w = w - (rule.xb * times(x.T, b) + rule.bx * times(b.T, x) + rule.xax * times(x.T, ax))
    w = w + rule.last * (square / floor if rule.by_a else square) * np.eye(len(w), dtype=int)
    return (w + w.T) / 2


def rule(**change):
    return SimpleNamespace(**{**vars(LEMMA), **change})


FAULTS = {
    "sign of E in A": rule(e_a=1),
    "sign of E in B": rule(e_b=1),
    "sign of E in block JJ": rule(e_j=1),
    "E not divided by c_Q": rule(divide=False),
    "-TT*/2": rule(tt=Fr(-1, 2)),
    "TT* for TT*/2": rule(tt=Fr(1)),
    "sign of X*AX": rule(xax=1),
    "X*B dropped": rule(xb=0),
    "B*X dropped": rule(bx=0),
    "last term with +": rule(last=1),
    "last term without 1/a": rule(by_a=False),
    "last term dropped": rule(last=0),
    "c_Q without beta": rule(beta_in_c=0),
    "c_Q without b": rule(b_in_c=0),
    "x_G with max": rule(pick=max),
}


# --- exact linear algebra ---------------------------------------------------------------------------------------------------------------

def q(x):
    return fmpq(x.numerator, x.denominator)


def exact(rows):
    """An array of fractions of FLINT."""
    a = np.array(rows, dtype=object)
    return np.array([q(Fr(x)) if not isinstance(x, fmpq) else x for x in a.ravel()], dtype=object).reshape(a.shape)


def solve(a, b):
    return np.array(fmpq_mat(*a.shape, a.ravel().tolist()).solve(fmpq_mat(*b.shape, b.ravel().tolist())).entries(), dtype=object).reshape(b.shape)


def inertia(m):
    """Numbers of eigenvalues < 0, = 0, > 0 of a symmetric matrix of fractions. All roots of its characteristic polynomial are real, so the
    rule of Descartes counts exactly: as many positive roots as changes of sign in the coefficients."""
    assert (m == m.T).all()
    c = [x for x in fmpq_mat(*exact(m).shape, exact(m).ravel().tolist()).charpoly().coeffs()]
    zero = next(i for i, x in enumerate(c) if x != 0)
    signs = [x > 0 for x in c if x != 0]
    plus = sum(a != b for a, b in itertools.pairwise(signs))
    return len(m) - zero - plus, zero, plus


def below(m):
    """A fraction a little below the lowest eigenvalue, proved. None if the matrix is not positive."""
    low = float(np.linalg.eigvalsh(m.astype(float))[0])
    a = q(Fr(low) * Fr(999, 1000))
    return a if low > 0 and inertia(m - a * np.eye(len(m), dtype=int))[0] == 0 else None


# --- parts 1 and 2: finite matrices -----------------------------------------------------------------------------------------------------

def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


SHELLS = {"J": [x for x in itertools.product(range(-1, 2), repeat=3) if dot(x, x) <= 2],
          "I": [x for x in itertools.product(range(-2, 3), repeat=3) if 5 <= dot(x, x) <= 6],
          "Q": [x for x in itertools.product(range(-3, 4), repeat=3) if dot(x, x) == 14]}


class Small:
    """H(k) = |G+k|^2 + v on a finite set of integer vectors G, v any symmetric matrix of fractions, b a bound of the norm of v_QQ.

    equal: 0 is the only point of the hull, k = 0, and v_QQ = -b. All |G|^2 on Q are 14, so H - beta is c_Q on Q and x_G - beta + v_II on I.
    low: the eigenvalues that the exact minimum over f_I and f_Q shall have on J, by the choice of v_JJ, which enters nothing else."""

    def __init__(self, seed, sizes, n, equal, low=None):
        rng = np.random.default_rng([seed, *sizes, n])
        self.nj, self.ni, self.nq = sizes
        self.n, self.equal = n, equal
        self.exact = equal and self.nj == self.ni == 1     # then the last term is the exact one too, for every X
        np_, size = self.nj + self.ni, sum(sizes)

        def some(*shape, d=6, high=9):
            return exact([Fr(int(x), d) for x in rng.integers(-high, high + 1, math.prod(shape))]).reshape(shape)
        self.noise = some(self.ni, self.nj, d=40)
        for _ in range(1000):
            self.g = [SHELLS[k][i] for k, m in zip("JIQ", sizes, strict=True) for i in rng.choice(len(SHELLS[k]), m, replace=False)]
            self.hull = [(Fr(0),) * 3] if equal else [tuple(Fr(int(x), 12) for x in rng.integers(-3, 4, 3)) for _ in range(3)]
            weights = [Fr(int(x)) for x in rng.integers(1, 9, len(self.hull))]
            self.k = tuple(dot(weights, y) / sum(weights) for y in zip(*self.hull, strict=True))
            self.beta = q(Fr(int(rng.integers(3, 20)), 8))
            v = some(size, size)
            v = v + v.T
            if equal:
                self.b = q(Fr(int(rng.integers(30, 75)), 7))
                v[np_:, np_:] = -self.b * np.eye(self.nq, dtype=int)
            else:
                v[np_:, np_:] = v[np_:, np_:] / 4
                self.b = max(sum(abs(x) for x in row) for row in v[np_:, np_:])
            self.v = v
            self.t = 3 * some(self.nj, n)
            x_q = q(Fr(min(x_of(dot(g, g), [dot(g, y) for y in self.hull]) for g in self.g[np_:])))
            if x_q - self.b - self.beta > 0 and inertia(self.large()[self.nj:, self.nj:])[2] == size - self.nj and self.parts(LEMMA, False)[4]:
                break
        else:
            raise AssertionError("no example")
        self.f = [some(self.nj) for _ in range(12)]
        if low is not None:
            turn = some(self.nj, self.nj, high=3) + 4 * np.eye(self.nj, dtype=int)
            self.v[:self.nj, :self.nj] += turn @ np.diag(exact(low)) @ turn.T - self.minimum()

    def large(self, half=Fr(1, 2)):
        """H(k) - beta + half T T*, T = 0 outside J."""
        kin = exact([dot(y, y) for y in ([a + b for a, b in zip(g, self.k, strict=True)] for g in self.g)])
        m = np.diag(kin - self.beta) + self.v
        m[:self.nj, :self.nj] += self.t @ self.t.T * q(Fr(half))
        return m

    def minimum(self, half=Fr(1, 2)):
        """The matrix on J of the minimum over f_I and f_Q together."""
        m, j = self.large(half), self.nj
        return m[:j, :j] - m[:j, j:] @ solve(m[j:, j:], m[j:, :j])

    def parts(self, change, noise):
        """(A, B, JJ, X, a) of the lemma; a is None if A is not positive, and then the lemma says nothing."""
        np_ = self.nj + self.ni
        x = [q(Fr(x_of(dot(g, g), [dot(g, y) for y in self.hull], change))) for g in self.g]
        _, a, b, jj = blocks(x[self.nj:np_], min(x[np_:]), self.b, self.beta, self.v[:np_, :np_], (self.v @ self.v)[:np_, :np_], self.nj, change)
        return a, b, jj, solve(a, b) + (self.noise if noise else 0 * self.noise), (a[0, 0] if a[0, 0] > 0 else None) if len(a) == 1 else below(a)

    def w(self, change=LEMMA, noise=False, at=None, parts=None):
        a, b, jj, x, floor = parts or self.parts(change, noise)
        if floor is None and noise:
            return None
        k = at or self.k
        kin = exact([dot(y, y) for y in ([c + d for c, d in zip(g, k, strict=True)] for g in self.g[:self.nj])])
        return formula(kin, self.beta, a, b, jj, self.t, x, floor or fmpq(1), change)


SIZES = [(1, 1, 1), (2, 1, 3), (2, 3, 2), (3, 2, 4), (4, 3, 5), (3, 5, 6)]


@lru_cache
def equal_cases():
    """(the example, the signs asked for on J). Half of them have a zero eigenvalue."""
    out = []
    for i, (sizes, n) in enumerate(itertools.product(SIZES, (1, 2))):
        for low in ([Fr(y) for y in ([0, 1, -2, 3] if i % 2 else [-1, 2, 0, 0])][:sizes[0]], [Fr(0), Fr(1, 5), Fr(2), Fr(1, 9)][:sizes[0]]):
            out.append(Small(i, sizes, n, True, low))
    return out


def part1(change=LEMMA, half=Fr(1, 2)):
    """Complaints of part 1. half: the multiple of TT* in the large matrix."""
    bad = set()
    for s in equal_cases():
        w, m, j = s.w(change), s.large(half), s.nj
        if w is None:
            continue
        for f in s.f:
            y = -solve(m[j:, j:], (m[j:, :j] @ f).reshape(-1, 1)).ravel()
            z = np.concatenate([f, y])
            if f @ w @ f != z @ m @ z:
                bad.add("minimum")
        minus, zero, plus = inertia(m)
        if inertia(w) != (minus, zero, plus - s.ni - s.nq):
            bad.add("signs")
    return bad


@lru_cache
def unequal_cases():
    """All estimates at once (equal = False), and X alone not exact (equal = True). With one vector in J and in I and equal = True the last term
    is exact as well, and the lemma is an equality for every X: those are the cases `exact`."""
    return [Small(100 + i, sizes, n, equal) for i, (sizes, n, equal) in enumerate(itertools.product(SIZES * 2, (1, 2), (False, True)))]


def part2(change=LEMMA, seen=None):
    """Complaints of part 2."""
    bad = set()
    for s in unequal_cases():
        parts = s.parts(change, True)
        w = s.w(change, True, parts=parts)
        if w is None:
            continue
        most = s.minimum()
        difference = most - w
        if any(f @ difference @ f < 0 for f in s.f):
            bad.add("form")
        if inertia(difference)[0]:
            bad.add("difference")
        if s.exact and difference[0, 0] != 0:
            bad.add("equality")
        # v_JJ + shift moves W and the minimum alike. With the shift that makes W just positive: the levels of H below beta
        shift = q(Fr(1, 10**6) - Fr(float(np.linalg.eigvalsh(w.astype(float))[0])))
        one = np.eye(s.nj, dtype=int)
        h = s.large(0)
        h[:s.nj, :s.nj] += shift * one
        assert inertia(w + shift * one)[0] == 0
        levels = sum(inertia(h)[:1])
        if levels > s.n:
            bad.add("levels")
        if seen is not None:
            seen.append((s, difference, levels))
    return bad


def test_products():
    a, b = exact([[Fr(1, 3), 2, -1], [0, Fr(-5, 7), 4]]), exact([[1, Fr(2, 9)], [3, 0], [Fr(1, 2), -6]])
    assert times(a, b).shape == (2, 2) and (times(a, b) == a @ b).all() and (times(b, a) == b @ a).all()


def test_the_count_of_signs():
    for eigenvalues in itertools.product((-2, 0, 3), repeat=4):
        turn = exact([[1, 2, 0, 1], [0, 1, -1, 3], [2, 0, 1, 1], [1, 1, 1, 1]])
        assert inertia(turn @ np.diag(exact(eigenvalues)) @ turn.T) == tuple(sum(np.sign(x) == y for x in eigenvalues) for y in (-1, 0, 1))


def test_part_1_w_is_the_exact_minimum():
    assert part1() == set()
    for s in equal_cases():
        j, np_, m = s.nj, s.nj + s.ni, s.large()
        # the setting is the one that is claimed
        c, *_ = blocks([], q(Fr(14)), s.b, s.beta, s.v[:j, :j], (s.v @ s.v)[:j, :j], j)
        assert (m[np_:, np_:] == c * np.eye(s.nq, dtype=int)).all() and c > 0 and inertia(m[j:, j:]) == (0, 0, s.ni + s.nq)
        assert ((s.v @ s.v)[:np_, :np_] - s.v[:np_, :np_] @ s.v[:np_, :np_] == s.v[:np_, np_:] @ s.v[np_:, :np_]).all()
    signs = [inertia(s.w()) for s in equal_cases()]
    assert sum(x[0] > 0 for x in signs) >= 6 and sum(x[1] > 0 for x in signs) >= 12


def test_part_2_w_is_below_the_minimum():
    seen = []
    assert part2(seen=seen) == set()
    assert len(seen) == len(unequal_cases())                # A was positive in every example
    for s, difference, _ in seen:
        assert s.exact or inertia(difference)[2] > 0        # room is left everywhere else
    assert sum(s.exact for s, *_ in seen) == 4
    for n in 1, 2:                                          # n levels do occur: the count n of the lemma is not too large by one here
        assert max(levels for s, _, levels in seen if s.n == n) == n


def test_the_factor_of_tt_is_a_choice():
    """TT* in place of TT*/2 is the lemma for sqrt(2) T. The form with TT* has the same minimum as W with TT*, and the count is the same."""
    assert part1(FAULTS["TT* for TT*/2"], half=1) == set()
    assert part1(FAULTS["TT* for TT*/2"]) == {"minimum", "signs"}
    assert "levels" not in part2(FAULTS["TT* for TT*/2"])
    turn = exact([[1, 1], [1, -1]])                         # T turn is sqrt(2) T times a rotation
    for s in equal_cases():
        if s.n == 2:
            twice, old = s.w(FAULTS["TT* for TT*/2"]), s.t
            s.t = old @ turn
            try:
                assert (s.w() == twice).all()
            finally:
                s.t = old


# --- part 4 -----------------------------------------------------------------------------------------------------------------------------

def test_part_4_from_points_to_all_k():
    rng = np.random.default_rng(4)
    for s in unequal_cases():
        points = [tuple(Fr(int(x), 24) for x in rng.integers(-12, 13, 3)) for _ in range(int(rng.integers(2, 7)))]
        t = [Fr(int(x)) for x in rng.integers(1, 20, len(points))]
        t = [x / sum(t) for x in t]
        k = tuple(dot(t, y) for y in zip(*points, strict=True))
        parts, one = s.parts(LEMMA, True), np.eye(s.nj, dtype=int)

        def at(y, s=s, parts=parts):
            return s.w(noise=True, at=y, parts=parts)

        def far(a, b):
            return sum((x - y)**2 for x, y in zip(a, b, strict=True))
        mean = sum(q(a) * at(p) for a, p in zip(t, points, strict=True))
        variance = sum(a * far(p, k) for a, p in zip(t, points, strict=True))
        assert variance > 0 and (at(k) == mean - q(variance) * one).all()
        assert variance == sum(a * b * far(x, y) for (a, x), (b, y) in itertools.product(zip(t, points, strict=True), repeat=2)) / 2
        assert (at(k) == at((Fr(0),) * 3) + np.diag(exact([2 * dot(g, k) + dot(k, k) for g in s.g[:s.nj]]))).all()


# --- part 3: the two crystals -----------------------------------------------------------------------------------------------------------

def middle(x):
    """A ball as (middle, radius) in fractions."""
    (m, e), (r, f) = x.mid().man_exp(), x.rad().man_exp()
    return int(m) * Fr(2)**int(e), int(r) * Fr(2)**int(f)


with ctx.workprec(200):
    PI2 = q(middle(arb.pi()**2)[0])           # within 1e-58
UNIT = Fr(1, 2**core.V_BITS)
# vectors of v: norm up to `reach`. P: x_G < kappa far, J: x_G < kappa near. box: |G|^2 <= kappa box. pad: see below
SETTING = {"fcc": SimpleNamespace(reach=8, far=17, near=6, box=90, pad=30, size=.11), "hcp": SimpleNamespace(reach=41, far=150, near=45, box=900, pad=270, size=.09)}


class Lattice:
    """v random, real, even and with the symmetry of the crystal, on the first stars. seed 0: attractive at the atoms; other seeds: any sign."""

    def __init__(self, kind, seed):
        self.kind, self.cr, self.set = kind, core.CRYSTALS[kind], SETTING[kind]
        cr, rng = self.cr, np.random.default_rng([seed, core.CRYSTALS[kind].atoms])
        self.n, self.kappa = cr.atoms, q(cr.kappa_pi2) * PI2
        g, n = core.lattice(cr, self.set.reach)
        g, n = g[1:], n[1:]
        size = {m: (-1 if seed == 0 else rng.choice([-1, 1])) * rng.uniform(.6, 1.4) * self.set.size for m in sorted(set(n.tolist()))}
        factor = [1.0] * 12 if cr.atoms == 1 else [2., 3**.5, 1., 0., -1., -3**.5, -2., -3**.5, -1., 0., 1., 3**.5]
        v = [round(size[int(m)] * factor[int(y @ np.array(cr.twelfths)) % 12] * 2**core.V_BITS) for y, m in zip(g, n, strict=True)]
        self.v = {tuple(y): x for y, x in zip(g.tolist(), v, strict=True) if x}
        # check.py wants the differences of P inside twice the box of v, so the program gets zeros on more vectors
        g, n = (x[1:] for x in core.lattice(cr, self.set.pad))
        v = np.array([self.v.get(tuple(y), 0) for y in g.tolist()], dtype=np.int64)
        with ctx.workprec(128):
            self.pot = core.Potential(g, n, v, v, core.characters(cr, g, v), arb(0), arb(0), arb(sum(abs(int(x)) for x in v)) * core.half_power(core.V_BITS))
        self.b = q(sum(abs(x) for x in self.v.values()) * UNIT)
        self.corners = sorted({p for w in cr.wedges for p in w})
        if cr.top:
            self.corners += [tuple(x + y for x, y in zip(p, cr.top, strict=True)) for p in self.corners]
        wedge = cr.wedges[int(rng.integers(len(cr.wedges)))]
        t = [Fr(int(x)) for x in rng.integers(1, 9, len(wedge))]
        self.k = tuple(dot(t, y) / sum(t) for y in zip(*wedge, strict=True))
        if cr.top:
            self.k = tuple(x + y * Fr(int(rng.integers(1, 8)), 8) for x, y in zip(self.k, cr.top, strict=True))
        big, m = core.lattice(cr, self.set.box)
        self.big, self.m = [tuple(y) for y in big.tolist()], m
        box = core.Box.of(2 * big)
        table = box.fill(g, v).ravel().astype(float) * 2.0**-core.V_BITS
        self.big_v = table[box.index(big[:, None] - big[None])]
        self.noise = rng.uniform(-6e-4, 6e-4, (400, 100))

    @lru_cache(None)        # noqa: B019
    def levels(self, k):
        """The lowest levels of H(k) in the box, and the states. Floats."""
        kin = [float(self.kappa) * float(core.norm(self.cr, [a + b for a, b in zip(g, k, strict=True)])) for g in self.big]
        e, f = np.linalg.eigh(self.big_v + np.diag(kin))
        return e, f[:, :self.n]

    @lru_cache(None)        # noqa: B019
    def sets(self, hull, pick=min):
        """J, I and {G: x_G / kappa}, in the order of x_G. Q is what is not in P."""
        x = {g: x_of(Fr(core.norm(self.cr, g)), [core.norm(self.cr, g, y) for y in hull], rule(pick=pick)) for g in self.big}
        order = sorted((g for g in self.big if x[g] < self.set.far), key=x.get)
        assert max(int(self.m[self.big.index(g)]) for g in order) < self.set.box / 2        # P is far inside the box
        return [g for g in order if x[g] < self.set.near], [g for g in order if x[g] >= self.set.near], x

    def squares(self, p):
        """v_PP and (v^2)_PP, integers in units 2^-56 and 2^-112; v^2 is the convolution square."""
        v2 = {}
        for (a, x), (b, y) in itertools.product(self.v.items(), repeat=2):
            c = tuple(map(sum, zip(a, b, strict=True)))
            v2[c] = v2.get(c, 0) + x * y

        def table(f):
            return np.array([[f.get(tuple(x - y for x, y in zip(a, b, strict=True)), 0) for b in p] for a in p], dtype=object)
        return table(self.v), table(v2)

    @lru_cache(None)        # noqa: B019
    def matrices(self, hull, pick, real):
        """Everything of the lemma that does not depend on beta: as fractions, or as floats (real)."""
        j, i, x = self.sets(hull, pick)
        v, v2 = self.squares(j + i)
        v, v2 = exact(v) * q(UNIT), exact(v2) * q(UNIT**2)
        x_i = exact([x[g] for g in i]) * self.kappa
        return (j, i, x_i.astype(float), v.astype(float), v2.astype(float)) if real else (j, i, x_i, v, v2)

    def program_t(self, j):
        """T of check.py: the cosines, and for two atoms the sines, of 2 pi (G . place of the atom)."""
        angle = 2 * np.pi * ((np.array(j) @ np.array(self.cr.twelfths)) % 12) / 12
        return np.stack((np.cos(angle), np.sin(angle))[:self.n], axis=1)

    def good_t(self, j, k):
        """Any T is allowed. This one is long and along the n lowest states."""
        f = self.levels(k)[1]
        return 20 * np.array([f[self.big.index(g)] for g in j])

    def w(self, beta, k, hull, t, rule=LEMMA, x=None, floor=None):
        """W(k) of ours: in fractions if X is given, with a = floor. Otherwise in floats, X = A^-1 B + noise, a the lowest eigenvalue of A or
        the floor, and None if A is not above it."""
        real = x is None
        number = float if real else q
        j, i, x_i, v, v2 = self.matrices(hull, rule.pick, real)
        kappa, one = number(self.kappa), number(Fr(beta))
        c, a, b, jj = blocks(x_i, kappa * self.set.far, number(self.b), one, v, v2, len(j), rule)
        if real:
            low = np.linalg.eigvalsh(a)[0]
            if c <= 0 or low <= (floor or 1e-6):
                return None
            x, floor = np.linalg.solve(a, b) + self.noise[:len(i), :len(j)], floor or low * (1 - 1e-9)
        kin = [kappa * number(Fr(core.norm(self.cr, [y + z for y, z in zip(g, k, strict=True)]))) for g in j]
        return formula(kin if real else exact(kin), one, a, b, jj, t, x, number(Fr(floor)) if not real else floor, rule)

    def positive(self, *args, **more):
        w = self.w(*args, **more)
        return w is not None and np.linalg.eigvalsh(w)[0] > 1e-8

    def best(self, *args, **more):
        """The largest beta, to 1e-9, for which our W is positive."""
        low, high = -5., 5.
        assert self.positive(low, *args, **more) and not self.positive(high, *args, **more)
        while high - low > 1e-9:
            beta = (low + high) / 2
            low, high = (beta, high) if self.positive(beta, *args, **more) else (low, beta)
        return low

    def program(self, beta, k, floor):
        """check.gap() as it is, with k for its mesh, the loss 0, and the noise added to its guess for X. It refuses, or returns its local
        variables when it tests W(k)."""
        seen, guess, test = {}, check.guess, check.positive

        def noisy(f, *x):
            y = guess(f, *x)
            return y + self.noise[:y.shape[0], :y.shape[1]] if f is np.linalg.solve else y

        def log(text):
            if text == "gap: v_PP^2 done":
                seen["e"] = sys._getframe(1).f_locals["e"]

        def positive(m, slack):
            seen.update(w=m, local=dict(sys._getframe(1).f_locals))
            return test(m, slack)
        with pytest.MonkeyPatch.context() as patch, ctx.workprec(128):
            for name, f in (("guess", noisy), ("log", log), ("positive", positive), ("mesh", lambda *_: ({k}, arb(0)))):
                patch.setattr(check, name, f)
            check.gap(self.cr, self.pot, beta, far=self.set.far, near=self.set.near, floor=floor)
        return seen


SEEDS = range(3)
KINDS = ("fcc", "hcp")
MARGIN = 1e-6
FLOOR = .5


@lru_cache(None)
def lattice(kind, seed):
    return Lattice(kind, seed)


@lru_cache(None)
def runs(kind):
    """check.gap() for the attractive v: beta just below the largest possible one, and far below it. [(lattice, beta, what it did)]"""
    s = lattice(kind, 0)
    hull = tuple(s.corners)
    top = s.best(s.k, hull, s.program_t(s.sets(hull)[0]), floor=FLOOR)
    return [(s, beta, s.program(beta, s.k, FLOOR)) for beta in (Fr(math.floor((top - less) * 2**24), 2**24) for less in (1e-5, .25))]


def against_program(kind, rule=LEMMA, first=None):
    """The largest entry of |our W - W of check.py|, and the largest radius of the latter."""
    worst, radius = 0, 0
    for s, beta, seen in runs(kind)[:first]:
        here = seen["local"]
        j = [tuple(y) for y in here["g"][:here["nj"]].tolist()]
        x, t = (exact([middle(y)[0] for y in here[key].entries()]).reshape(here[key].nrows(), -1) for key in ("xx", "tm"))
        mine, order = s.sets(tuple(s.corners), rule.pick)[:2], [tuple(y) for y in here["g"].tolist()]
        if set(mine[0]) != set(j) or set(mine[1]) != set(order[here["nj"]:]):
            return math.inf, 0
        # our order of the vectors may be another one among equal x_G
        rows, cols = [order[here["nj"]:].index(g) for g in mine[1]], [j.index(g) for g in mine[0]]
        w = s.w(beta, s.k, tuple(s.corners), t[cols], rule, x[np.ix_(rows, cols)], Fr(FLOOR))
        theirs = [middle(y) for y in seen["w"].entries()]
        for (a, p), (b, r) in itertools.product(enumerate(cols), repeat=2):
            m, rad = theirs[p * len(j) + r]
            worst, radius = max(worst, abs(w[a, b] - q(m))), max(radius, rad)
    return float(worst), float(radius)


def places(s):
    """(k, hull): a k inside a wedge with the corners of all wedges, as in check.py; that k alone; and k = 0 alone."""
    zero = (Fr(0),) * 3
    return [(s.k, tuple(s.corners)), (s.k, (s.k,)), (zero, (zero,))]


def too_high(kind, rule=LEMMA):
    """Where W >= 0 for a beta above level n+1 of the box, which is above that of H: the lemma would be false. T is good_t."""
    bad = set()
    for seed in SEEDS:
        s = lattice(kind, seed)
        for where, (k, hull) in zip(("wedge", "k alone", "0 alone"), places(s), strict=True):
            level = s.levels(k)[0][s.n]
            t = s.good_t(s.sets(hull, rule.pick)[0], k)
            if any(s.positive(level + up, k, hull, t, rule) for up in (MARGIN, 1e-3, .01, .03, .1, .3)):
                bad.add(where)
    return bad


@pytest.mark.parametrize("kind", KINDS)
def test_part_3_e_is_the_sum_over_q(kind):
    """(v^2)_PP - v_PP^2 = v_PQ v_QP, integers; Q is every vector outside P that v reaches from P. And E of check.py is this number."""
    for seed in SEEDS:
        s = lattice(kind, seed)
        for _, hull in places(s):
            j, i, _ = s.sets(hull)
            p = j + i
            v, v2 = s.squares(p)
            far = sorted({tuple(x - y for x, y in zip(g, h, strict=True)) for g in p for h in s.v} - set(p))
            pq = fmpz_mat([[s.v.get(tuple(x - y for x, y in zip(a, b, strict=True)), 0) for b in far] for a in p])
            total = np.array([int(x) for x in (pq * pq.transpose()).entries()], dtype=object).reshape(v.shape)
            assert len(far) > len(p) / 2 and (v2 - v @ v == total).all() and total.any()
    s, _, seen = runs(kind)[0]
    p = [tuple(y) for y in seen["local"]["g"].tolist()]
    v, v2 = s.squares(p)
    for ours, ball in zip((v2 - v @ v).ravel(), seen["e"].entries(), strict=True):
        m, r = middle(ball)
        assert abs(m - int(ours) * UNIT**2) <= r < 1e-30


@pytest.mark.parametrize("kind", KINDS)
def test_part_3_w_of_the_program(kind):
    """check.gap() accepts both beta, so W >= 0 is proved in balls there; its W(k) is ours; at most n levels are below beta."""
    worst, radius = against_program(kind)
    assert worst < 1e-28 and radius < 1e-28
    margins, counts = [], []
    for s, beta, seen in runs(kind):
        assert float(seen["local"]["rest"].mid())**2 / FLOOR > .01         # the last term of W is not small
        e = s.levels(s.k)[0]
        assert np.abs(e - float(beta)).min() > MARGIN and (e < float(beta)).sum() <= s.n
        counts.append((e < float(beta)).sum())
        margins.append(seen["local"]["low"])
    assert 0 < margins[0] < 1e-3 and margins[1] > .05 and counts[0] == s.n


@pytest.mark.parametrize("kind", KINDS)
def test_part_3_the_levels_in_a_large_box(kind):
    """With a good T, W >= 0 holds up to a beta close to level n+1, and never above it."""
    assert too_high(kind) == set()
    for seed in SEEDS:
        s = lattice(kind, seed)
        for k, hull in places(s):
            e, t = s.levels(k)[0], s.good_t(s.sets(hull)[0], k)
            top = s.best(k, hull, t)
            for beta in top - 1e-5, top - .25:
                assert s.positive(beta, k, hull, t)
                assert np.abs(e - beta).min() > MARGIN and (e < beta).sum() <= s.n


# --- errors made on purpose ------------------------------------------------------------------------------------------------------------

def reports(change):
    """Which part reports a changed formula."""
    out = {f"1 {x}" for x in part1(change)} | {f"2 {x}" for x in part2(change)}
    for kind in KINDS:
        out |= {f"3 program {kind}"} if against_program(kind, change, 1)[0] > 1e-6 else set()
        out |= {f"3 levels {kind}"} if too_high(kind, change) else set()
    return out


# The record: what reports each error, besides the comparison with check.py, which reports all of them. Part 1 and part 2 are the finite matrices.
# levels: W >= 0 for a beta above level n+1 of the box, so the lemma would be false. An error that makes W smaller leaves the lemma true and
# only a case of equality can report it: E not divided by c_Q (where c_Q > 1), -TT*/2, the sign of X*AX, the last term without 1/a (where a > 1).
REPORTED = {
    "sign of E in A": "1 minimum, 1 signs, 2 difference, 2 equality, 2 form",
    "sign of E in B": "1 minimum, 1 signs, 2 difference, 2 equality, 2 form, 3 levels fcc",
    "sign of E in block JJ": "1 minimum, 1 signs, 2 difference, 2 equality, 2 form, 2 levels, 3 levels fcc",
    "E not divided by c_Q": "1 minimum, 1 signs, 2 equality",
    "-TT*/2": "1 minimum, 1 signs, 2 equality",
    "TT* for TT*/2": "1 minimum, 1 signs, 2 difference, 2 equality, 2 form",          # harmless: test_the_factor_of_tt_is_a_choice
    "sign of X*AX": "1 minimum, 1 signs, 2 equality",
    "X*B dropped": "1 minimum, 1 signs, 2 difference, 2 equality, 2 form, 2 levels, 3 levels fcc, 3 levels hcp",
    "B*X dropped": "1 minimum, 1 signs, 2 difference, 2 equality, 2 form, 2 levels, 3 levels fcc, 3 levels hcp",
    "last term with +": "2 difference, 2 equality, 2 form, 2 levels, 3 levels fcc, 3 levels hcp",
    "last term without 1/a": "2 equality",
    "last term dropped": "2 difference, 2 equality, 2 form, 2 levels",
    "c_Q without beta": "1 minimum, 1 signs, 2 difference, 2 equality, 2 form",
    "c_Q without b": "1 minimum, 1 signs, 2 difference, 2 equality, 2 form, 2 levels",
    "x_G with max": "2 difference, 2 form, 3 levels fcc, 3 levels hcp",
}


def test_errors_made_on_purpose():
    assert reports(LEMMA) == set()
    program = {f"3 program {kind}" for kind in KINDS}
    assert {name: reports(change) for name, change in FAULTS.items()} == {name: program | set(text.split(", ")) for name, text in REPORTED.items()}


def main():
    for kind in KINDS:
        worst, radius = against_program(kind)
        print(f"{kind}: largest |our W - W of check.py| {worst:.1e}, largest radius {radius:.1e}")
        for s, beta, seen in runs(kind):
            e = s.levels(s.k)[0]
            print(f"   |J| {seen['local']['nj']}, |P| {len(seen['local']['g'])}, box {len(s.big)}, b {float(s.b):.3f}, beta {float(beta):.6f}, lowest eigenvalue of W "
                  f"{seen['local']['low']:.2e}, levels n and n+1 {e[s.n - 1]:.6f} {e[s.n]:.6f}")
        for seed in SEEDS:
            s = lattice(kind, seed)
            print(f"   v {seed}: level n+1 less the largest beta: " + ", ".join(
                f"{s.levels(k)[0][s.n] - s.best(k, hull, s.good_t(s.sets(hull)[0], k)):.4f}" for k, hull in places(s)))
    for name, change in {"no change": LEMMA, **FAULTS}.items():
        print(f"{name} | {', '.join(sorted(reports(change))) or 'not reported'}", flush=True)


if __name__ == "__main__":
    main()
