# /// script
# requires-python = ">=3.11"
# dependencies = ["python-flint==0.9.0", "numpy==2.5.5", "scipy==1.18.1"]
# ///
"""Checker for the SUM of the N lowest levels at ONE k-point, N > 1: the block forms of (6), (7), (8). No energy is certified.

    uv run experiments/rhfblock/kpoint.py check 40 0,0,0 13,7,3    # helium in the simple cubic cell, with the reference; k = j/40
    uv run experiments/rhfblock/kpoint.py controls                 # the controls of PLAN.md, at k = 0
    options before the command: --F 624

For the operator H of rhfpsp/kpoint.py (its Potential) on the lattice SC or FCC, `check` proves at one k: exactly N levels lie below mu
and none in (U, nu), and the sum of the N lowest lies in [l, ubar]. N is the number of columns of X. It ASSUMES (3)' for every pair
(a, b) it is given: (1 - a) D^2 + W >= -b, at this k. `rhfpsp/kpoint.py kinetic` proves that at k = 0 of the fcc cell; it then holds at
every k of the fcc cell, and so at every k of the simple cubic cell, whose operators are direct sums of four of those.

Formula numbers: notes/rhf-local-psp.md. Proofs of the block forms, and why the imported functions may be used here: notes/rhf-block-kpoint.md.

Trust base: as in rhfpsp/kpoint.py (Python integers and Fractions, python-flint, numpy for integers only). Not trusted: scipy, BLAS,
LAPACK, the trial vectors, the Cholesky factor, s, sigma, Lambda', the weights w. A statement that cannot be proven raises NotProven.

Units: after the enclosures everything is divided by u = (2 pi/a)^2. K = G + j/m, G integer triples, in both lattices.

Exit codes: 0 everything asked for is proven (controls: all as required), 1 not, 2 usage, 3 internal error, nothing proven.
"""
import argparse
import importlib.util
import os
import resource
import sys
import time
import traceback
from fractions import Fraction as Fr
from math import isqrt
from pathlib import Path


def internal_error(error):
    """An error of the program, not an answer: the traceback, then one line, on stderr. Returns the exit code of all our checkers for it.
    The same text as in our other programs that load nothing from src/chemcert/source.py; tests/test_exit_codes.py compares them."""
    traceback.print_exception(error)
    print(f"INTERNAL ERROR, nothing proven: {error!r}".replace("\n", "\\n"), file=sys.stderr)
    try:
        sys.stdout.flush()
    except OSError:                                                           # stdout is what failed: at the end Python would make 120 of the code
        os.dup2(os.open(os.devnull, os.O_WRONLY), 1)
    return 3


HERE = Path(__file__).parent
try:
    spec = importlib.util.spec_from_file_location("rhfpsp_kpoint", HERE.parent / "rhfpsp" / "kpoint.py")
    q = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(q)                                                # also sets OPENBLAS_NUM_THREADS

    import numpy as np
    from flint import arb, fmpz_mat, fmpz_poly
except Exception as error:
    if __name__ != "__main__":
        raise
    sys.exit(internal_error(error))

need, within, above, ball, NotProven = q.need, q.within, q.above, q.ball, q.NotProven
WBITS, VBITS, BBITS, DBITS = q.WBITS, q.VBITS, q.BBITS, q.DBITS
CHUNK = 2000                                                                  # columns of B at a time; square_sum needs fewer than 2^15


# --- lattices ---------------------------------------------------------------------------------------------------------------

class FCC:
    """The lattice of the frozen checker, for N = 1 and for comparisons."""
    waves, check_list = staticmethod(q.waves), staticmethod(q.check_list)
    coordinates, triples = staticmethod(q.primitive), staticmethod(q.estimate.triples)


class SC:
    """All integer triples. The coordinates are the triples."""

    @staticmethod
    def coordinates(G):
        return G

    @staticmethod
    def triples(n):
        return n

    @staticmethod
    def count(j, m, cut):
        """Number of K = G + j/m with |K|^2 <= cut, without listing them."""
        q.need_k(j, m)
        top, total = (Fr(cut) * m * m).__floor__(), 0
        if top < 0:
            return 0
        reach = isqrt(top) // m + max(map(abs, j)) // m + 2
        for x in range(-reach, reach + 1):
            for y in range(-reach, reach + 1):
                rest = top - (m * x + j[0])**2 - (m * y + j[1])**2
                if rest >= 0:
                    s = isqrt(rest)                                           # -s <= m z + j_3 <= s
                    total += (s - j[2]) // m + (s + j[2]) // m + 1
        return total

    @staticmethod
    def waves(j, m, cut):
        """As q.waves: the triples and m^2 |K|^2 in increasing order, checked."""
        q.need_k(j, m)
        top = (Fr(cut) * m * m).__floor__()
        need(top >= 0, "a negative cutoff")
        reach = isqrt(top) // m + max(map(abs, j)) // m + 2
        need((m * (reach + 1) + max(map(abs, j)))**2 * 3 < 2**62, "|K|^2 may not fit into 64 bits")
        r = np.arange(-reach, reach + 1)
        G = np.stack(np.meshgrid(r, r, r, indexing="ij"), -1).reshape(-1, 3)
        t = ((m * G + np.array(j))**2).sum(1)
        G, t = G[t <= top], t[t <= top]
        order = np.argsort(t, kind="stable")
        SC.check_list(G[order], t[order], j, m, cut)
        return G[order], t[order]

    @staticmethod
    def check_list(G, t, j, m, cut):
        """The list holds every wave up to cut once. As q.check_list, without the parity of the fcc lattice."""
        q.need_k(j, m)
        need(G.dtype == t.dtype == np.int64 and t.ndim == 1 and G.shape == (len(t), 3), "the waves must be int64 arrays, N x 3 and N")
        largest = max(-int(G.min()), int(G.max())) if len(G) else 0
        need((m * largest + max(map(abs, j)))**2 * 3 < 2**62, "a wave in the list is so large that |K|^2 may not fit into 64 bits")
        need(len(np.unique(G, axis=0)) == len(G), "repeated wave")
        need((t == ((m * G + np.array(j))**2).sum(1)).all() and (t <= (Fr(cut) * m * m).__floor__()).all(), "wrong wave in the list")
        need(len(G) == SC.count(j, m, cut), "the list of plane waves is not complete")


class Box:
    """As q.Box, for the coordinates of any lattice: positions in a flat array, additive while the coordinates stay within h."""

    def __init__(self, lattice, *lists):
        self.lattice = lattice
        self.h = max(int(abs(lattice.coordinates(G)).max()) for G in lists if len(G))
        self.n = 2 * self.h + 1
        self.zero = (self.h * self.n + self.h) * self.n + self.h

    def at(self, G):
        need(within(G, 2**61), "a lattice vector outside the box")
        n = self.lattice.coordinates(G)
        need(within(n, self.h), "a lattice vector outside the box")
        return (n[:, 0] * self.n + n[:, 1]) * self.n + n[:, 2] + self.zero

    def table(self, G, x):
        """Values x (one per G, or rows) at the places of G, zero elsewhere."""
        out = np.zeros((self.n**3, *x.shape[1:]), x.dtype)
        out[self.at(G)] = x
        return out


def convolve(lattice, G1, x1, G2, x2):
    """Exact convolution of two int64 functions: triples and Python integers, zeros left out. Kronecker substitution: the sums of
    coordinates lie in [-h, h], h = h1 + h2, and are the digits of the exponent in base 2h + 1, so different sums have different exponents."""
    n1, n2 = lattice.coordinates(G1), lattice.coordinates(G2)
    h1, h2 = int(abs(n1).max()), int(abs(n2).max())
    N, polys = 2 * (h1 + h2) + 1, []
    for n, h, x in ((n1, h1, x1), (n2, h2, x2)):
        dense = np.zeros((2 * h + 1) * N * N, np.int64)
        dense[((n[:, 0] + h) * N + n[:, 1] + h) * N + n[:, 2] + h] = x
        polys.append(fmpz_poly(dense.tolist()))
    out = np.array([int(y) for y in (polys[0] * polys[1]).coeffs()], object)
    at = np.flatnonzero(out != 0)
    n = np.stack([at // N // N, at // N % N, at % N], 1) - (h1 + h2)
    return lattice.triples(n), out[at]


# --- small exact matrices ---------------------------------------------------------------------------------------------------

def product(A, B):
    """A^T B as lists of Python integers or Fractions."""
    return [[sum((a * b for a, b in zip(x, y)), Fr(0)) for y in zip(*B)] for x in zip(*A)]


def gram(X, Y):
    """X^T Y of two arrays of Python integers, exactly."""
    return [[int((X[:, i] * Y[:, k]).sum()) for k in range(Y.shape[1])] for i in range(X.shape[1])]


def is_positive_definite(A):
    """Symmetric A of Fractions: all pivots of the elimination without row exchanges are > 0."""
    n = len(A)
    A = [[Fr(x) for x in row] for row in A]
    if any(A[i][k] != A[k][i] for i in range(n) for k in range(i)):
        return False
    for i in range(n):
        if A[i][i] <= 0:
            return False
        for k in range(i + 1, n):
            f = A[k][i] / A[i][i]
            A[k] = [x - f * y for x, y in zip(A[k], A[i])]
    return True


def inverse(A):
    """Of an invertible symmetric positive definite matrix of Fractions, by Gauss-Jordan; the result is multiplied back."""
    n = len(A)
    M = [[Fr(x) for x in row] + [Fr(i == k) for k in range(n)] for i, row in enumerate(A)]
    for i in range(n):
        M[i] = [x / M[i][i] for x in M[i]]
        for k in range(n):
            if k != i:
                M[k] = [x - M[k][i] * y for x, y in zip(M[k], M[i])]
    C = [row[n:] for row in M]
    need(product(A, C) == [[Fr(i == k) for k in range(n)] for i in range(n)], "the inverse of the Gram matrix is wrong")
    return C


def trace(A, B):
    return sum((A[i][k] * B[k][i] for i in range(len(A)) for k in range(len(A))), Fr(0))


# --- (8) and (9) with N columns -----------------------------------------------------------------------------------------------

def positive(pot, lattice, j, m, E, F, gamma, shift, alpha, beta, vectors=None, c=0, waves_=None):
    """Proves gamma |K|^2 + W_rat + c' X X^T - shift >= 0 in the full space at k = j/m, given that on the span of ALL plane
    waves with |K|^2 > E the same form is at least alpha |K|^2 - beta - shift, as an inequality between forms: for every combination of
    these waves, not only for each wave alone (that would not be enough). c' = c 2^(-2 VBITS). vectors = (G, X): integers, one row per G.
    q.positive with N columns; the matrix is made in pieces."""
    E, F, gamma, shift, alpha, beta = map(Fr, (E, F, gamma, shift, alpha, beta))
    need(F >= E >= 0 and alpha > 0 and gamma > 0 and c >= 0, "need F >= E >= 0, alpha > 0, gamma > 0, c >= 0")
    G, t = waves_ or lattice.waves(j, m, F)
    lattice.check_list(G, t, j, m, F)
    n = int((t <= (E * m * m).__floor__()).sum())
    need(n > 0 and (np.diff(t) >= 0).all(), "the waves must be sorted, and P not empty")
    n_q = len(G) - n
    each, coupled, x = Fr(1, 2**(BBITS + 1)), arb(0), None
    if vectors is not None:
        Gv, X = vectors
        need(isinstance(c, int) and c <= 4, "c must be an integer up to 4")
        need(X.dtype == np.int64 and X.ndim == 2 and len(X) == len(Gv) and within(X, 2**VBITS), "bad trial vectors")
        need(len(np.unique(Gv, axis=0)) == len(Gv), "repeated wave in the trial vectors")
        x = Box(lattice, G, Gv).table(Gv, X)[Box(lattice, G, Gv).at(G)]
        rows = (x.astype(object)**2).sum(1)
        need(c * int(rows.max()) <= 2**62, "c' X X^T may not fit into 64 bits")    # by Cauchy-Schwarz every partial sum is below this
        g = gram(X.astype(object), X.astype(object))
        first, inside, whole = int(rows[:n].sum()), int(rows.sum()), sum(g[i][i] for i in range(len(g)))
        need(whole >= inside, "the trial vectors are longer in P and Q_1 than in total")
        first = min(first, max(sum(map(abs, row)) for row in g))              # |X_P|^2 <= |X_P|_F^2 and <= |Gamma| <= its largest row sum
        coupled = ball(Fr(c, 4**VBITS)) * (arb(first) * arb(whole - inside)).sqrt()
        each += Fr(1, 2**(WBITS + 1))
    eps = q.rounding_norm(n, n_q, each)
    shift = above(shift + eps)                                                # before the Schur complement
    # D = alpha |K|^2 - beta - shift on Q_1; w^2 D >= 4^DBITS
    slope, offset, d = q.common(alpha / (m * m), beta + shift)
    D = slope * t[n:].astype(object) - offset
    need(n_q == 0 or D.min() > 0, "alpha |K|^2 - b - nu is not positive on Q")
    w = np.ceil(2.0**DBITS / np.sqrt((D / d).astype(float)) * (1 + 1e-12))
    need(((w > 0) & (w < 2**24)).all(), "a weight w is outside (0, 2^24)")
    w = w.astype(np.int64)
    need((w.astype(object)**2 * D >= 4**DBITS * d).all(), "a weight w is too small")
    edge = alpha * F - beta - shift
    need(edge > 0, "alpha F - b - nu is not positive")

    box = Box(lattice, 2 * G, pot.G)
    table, at = box.table(pot.G, pot.W), box.at(G)

    def piece(columns):
        """The columns of B = W + c' x x^T on the rows P, in multiples of 2^-BBITS, and the sum of the squares of those of W."""
        W = table[at[:n, None] - at[None, columns] + box.zero]
        B = W
        if x is not None:
            half = 2 * VBITS - WBITS
            B = W + (((c * x[:n]) @ x[columns].T + 2**(half - 1)) >> half)
        B = (B + 2**(WBITS - BBITS - 1)) >> (WBITS - BBITS)
        need(within(B, 2**(BBITS + 4) - 1), "B w may not fit into 64 bits")
        return B, q.square_sum(W)

    squares, parts = 0, []
    for start in range(0, n, CHUNK):
        B, s = piece(slice(start, min(start + CHUNK, n)))
        parts.append(B)
        squares += s
    BP, total = np.concatenate(parts, 1), fmpz_mat(n, n)
    for start in range(n, n + n_q, CHUNK):
        B, s = piece(slice(start, start + CHUNK))
        squares += s
        B = B * w[start - n:start - n + CHUNK]
        B = fmpz_mat(*B.shape, B.ravel().tolist())
        total += B * B.transpose()
    outside = Fr(n * pot.square - squares, 4**WBITS)                          # w_2^2 of (8), exactly
    need(outside >= 0, "the matrix and the list of coefficients disagree: w_2^2 < 0")
    lam = above((ball(outside).sqrt() + coupled)**2 / ball(edge))
    bits = 2 * BBITS + 2 * DBITS
    S = BP.astype(object) * 2**(bits - BBITS) - np.array([int(y) for y in total.entries()], object).reshape(n, n)
    for i in range(n):                                                        # rounded down
        S[i, i] += ((gamma * int(t[i]) / (m * m) - shift - lam) * 2**bits).__floor__()
    margin, residual = q.cholesky_margin(S, bits)
    need(margin >= 0, "not positive: the residual of the Cholesky factor is larger than the shift")
    return {"margin": margin, "n": n, "q": n_q, "lambda": lam, "eps_B": eps, "cholesky": residual}


# --- (6) with N columns -------------------------------------------------------------------------------------------------------

def products(pot, lattice, j, m, G, X):
    """X and H_rat X on a list of waves that holds the supports of both, exactly: triples, t = m^2 |K|^2, X, and Y with
    H_rat X = Y/(m^2 2^WBITS), as arrays of Python integers."""
    parts = []
    for x in X.T:
        keep = x != 0
        need(keep.any(), "a trial vector is zero")
        far, y = convolve(lattice, G[keep], x[keep], pot.G, pot.W)
        need(sum(y) == int(pot.W.astype(object).sum()) * sum(map(int, x)), "convolution: the sum of the coefficients is wrong")
        parts.append((far, y))
    box = Box(lattice, G, *(far for far, _ in parts))
    v, y = box.table(G, X.astype(object)), np.zeros((box.n**3, X.shape[1]), object)
    for i, (far, z) in enumerate(parts):
        y[box.at(far), i] = z
    keep = np.flatnonzero((v != 0).any(1) | (y != 0).any(1))
    n = np.stack([keep // box.n // box.n, keep // box.n % box.n, keep % box.n], 1) - box.h
    G = lattice.triples(n)
    need((box.at(G) == keep).all(), "the box and its inverse disagree")
    t = ((m * G.astype(object) + np.array(j, object))**2).sum(1)
    v = v[keep]
    return G, t, v, y[keep] * (m * m) + t[:, None] * v * 2**WBITS


def ritz(v, y, scale):
    """Gamma = X^T X and M = X^T H X (Fractions; H X = y/scale). Refuses dependent columns."""
    g, k = gram(v, v), gram(v, y)
    need(is_positive_definite(g), "the Gram matrix of the trial vectors is not positive definite")
    need(all(k[i][l] == k[l][i] for i in range(len(k)) for l in range(i)), "X^T H X is not symmetric")
    return [[Fr(z) for z in row] for row in g], [[Fr(z, scale) for z in row] for row in k]


def top_of(g, k):
    """s with s Gamma - M > 0, proven: at least every Ritz value. The float guess is not trusted."""
    n, basis = len(g), []                                                     # Gram-Schmidt in Fractions: columns close to dependent do no harm
    form = lambda A, x, y: sum((x[i] * A[i][l] * y[l] for i in range(n) for l in range(n)), Fr(0))
    for i in range(n):
        x = [Fr(i == l) for l in range(n)]
        for y, size in basis:
            f = form(g, x, y) / size
            x = [a - f * b for a, b in zip(x, y)]
        basis.append((x, form(g, x, x)))
    values = np.linalg.eigvalsh([[float(form(k, x, y) / a) * float(a / b)**0.5 for y, b in basis] for x, a in basis])
    s = Fr(round((float(values.max()) + 2.0**-30) * 2**40), 2**40)
    need(is_positive_definite([[s * g[i][l] - k[i][l] for l in range(n)] for i in range(n)]), "s is not above all Ritz values")
    return s, values


def excess(C, v, y, scale, t, m, a, b, sigma, nu, s, smallest):
    """Upper bound on Tr Gamma^-1 R'^T A^-1 R' of the block form of (6), with C = Gamma^-1, R' = H X - X L' for a rational L' near
    Gamma^-1 M, and A_K = sigma (a |K|^2 - b) + (1 - sigma) nu - s. smallest: the smallest m^2 |K|^2 of ALL waves, not only of those here."""
    need(0 <= sigma <= 1 and 0 < a < 1, "(6) needs 0 <= sigma <= 1 and 0 < a < 1")
    slope, offset, d = q.common(sigma * a / (m * m), (1 - sigma) * nu - sigma * b - s)
    need(slope * smallest + offset > 0, "(6): A_K is not positive for all K")
    A = slope * t + offset
    need((A > 0).all(), "(6): A_K is not positive for all K")
    form, den = quadratic(C, v, y, scale)
    return Fr(int(((form * 2**20) // A + 1).sum()) * d, 2**20 * den)


def quadratic(C, v, y, scale):
    """For every K the number R'_K C R'_K^T >= 0 (R'_K a row of R') as integers and their common denominator."""
    n = len(C)
    M = [[Fr(z, scale) for z in row] for row in gram(v, y)]
    L = [[round(sum((C[i][l] * M[l][k] for l in range(n)), Fr(0)) * scale) for k in range(n)] for i in range(n)]     # over `scale`
    R = np.stack([y[:, k] - sum(v[:, i] * L[i][k] for i in range(n)) for k in range(n)], 1)
    *flat, den = q.common(*(z for row in C for z in row))
    form = sum(R[:, i] * R[:, k] * flat[i * n + k] for i in range(n) for k in range(n))
    need((form >= 0).all(), "(6): a negative square")
    return form, den * scale**2


def bound(v, y, scale, t, m, smallest, pairs, nu, sigma=None):
    """Block form of (6): bounds on the sum of the N lowest levels of H_rat, given (3)' for the pairs and (7) for nu, both for H_rat."""
    g, k = ritz(v, y, scale)
    C, (s, values) = inverse(g), top_of(g, k)
    high = trace(C, k)
    if sigma is None:                                                         # untrusted
        form, den = quadratic(C, v, y, scale)
        root = np.array([float(Fr(int(z), den))**0.5 for z in form])
        a, b, sigma = q.choose(root, t, m, s, pairs, nu, Fr(int(smallest), m * m))
    else:
        a, b, sigma = sigma
        need((a, b) in pairs, "sigma: (a, b) is not one of the pairs")
    return high - excess(C, v, y, scale, t, m, a, b, sigma, nu, s, smallest), high, s, values, (a, sigma)


# --- one k-point --------------------------------------------------------------------------------------------------------------

DEFAULT = {**q.DEFAULT}


def check(pot, lattice, j, m, X, trial=q.TRIAL, clock=None, sigma=None, waves_=None, **options):
    """Everything about k = j/m. X: int64, one row per wave with |K|^2 <= trial in the order of lattice.waves, N columns.
    options: those of DEFAULT. sigma: (a, b, sigma) with (a, b) one of the pairs. waves_: the list for (8)."""
    if not set(options) <= set(DEFAULT):
        raise TypeError(f"unknown options {sorted(set(options) - set(DEFAULT))}")
    p, clock, start = {**DEFAULT, **options}, clock if clock is not None else {}, time.process_time()
    G, t = lattice.waves(j, m, trial)
    X = np.asarray(X)
    need(X.dtype == np.int64 and X.ndim == 2 and len(X) == len(G) and X.shape[1] > 0 and within(X, 2**VBITS), "bad trial vectors")
    N = X.shape[1]
    given = [(Fr(a), Fr(b)) for a, b in p["pairs"]]
    pairs = [(a, above(ball(b) / pot.unit + ball(pot.delta))) for a, b in given]                     # (3)' for H_rat
    nu = above(ball(p["nu"]) / pot.unit + ball(pot.delta))
    need(all(0 < a < 1 for a, _ in pairs), "need 0 < a < 1")
    need(Fr(p["U"]) < Fr(p["nu"]), "need U < nu, so that g > 0")
    if sigma is not None:
        need((Fr(sigma[0]), Fr(sigma[1])) in given, "sigma: (a, b) is not one of the pairs")
        sigma = *pairs[given.index((Fr(sigma[0]), Fr(sigma[1])))], Fr(sigma[2])

    _, tr, v, y = products(pot, lattice, j, m, G, X)
    scale = m * m * 2**WBITS
    g, k = ritz(v, y, scale)
    s, _ = top_of(g, k)
    highest = pot.unit * (ball(s) + ball(pot.delta))                          # of H, at least every Ritz value
    need(highest <= ball(p["U"]), f"the largest Ritz value, about {q.show(highest, 8)}, is not proven to be at most U = {p['U']}")
    smallest = int(lattice.waves(j, m, 3)[1].min())                           # covering radius squared: fcc list 5/4, sc 3/4
    low, high, s, values, choice = bound(v, y, scale, tr, m, smallest, pairs, nu, sigma)
    l, ubar = (pot.unit * (ball(x) + sign * N * ball(pot.delta)) for x, sign in ((low, -1), (high, 1)))
    now = time.process_time()
    clock["block (6)"], start = now - start, now
    E = Fr(p["E"])
    a8, b8 = max(pairs, key=lambda z: z[0] * E - z[1])
    count = positive(pot, lattice, j, m, E, p["F"], 1, nu, a8, b8, (G, X), p["c"], waves_)
    clock["block (8)"] = time.process_time() - start
    # (6) uses (7), so nothing above is a statement before this line
    return {"N": N, "l": l, "ubar": ubar, "width": (ubar - l).upper(), "highest": highest, "ritz": values * float(pot.unit.mid()),
            "a, sigma": choice, "a of (8)": a8, "U": p["U"], "nu": p["nu"], **count}


def report(pot, j, m, out, clock):
    print(f"k ({', '.join(str(Fr(i, m)) for i in j)}): PROVEN under (3)': exactly N = {out['N']} levels below mu and none in ({out['U']}, {out['nu']}); "
          f"their sum is in [{q.show(out['l'], 10, up=False)}, {q.show(out['ubar'], 10, up=True)}], width {q.show(out['width'], up=True)} Ry\n"
          f"   largest Ritz value <= {q.show(out['highest'], 9, up=True)}; Ritz values (floats) {', '.join(f'{x:.6f}' for x in out['ritz'])}\n"
          f"   (6) with a, sigma = {', '.join(map(str, out['a, sigma']))}; (8) with a = {out['a of (8)']}, n {out['n']}, Q_1 {out['q']}, "
          f"margin {q.show(pot.unit * ball(out['margin']), up=False)}\n   errors in Ry: {q.errors(pot, out)}\n"
          "   CPU s: " + ", ".join(f"{name} {x:.1f}" for name, x in clock.items()) + f", all {sum(clock.values()):.1f}; peak memory "
          f"{resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 2**20:.2f} GB", flush=True)


# --- the test case: helium in the simple cubic cell. Nothing here is trusted by `check` -------------------------------------------

SHIFTS = ((0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1))
Q4 = np.array([[1, -2, -3, -4], [2, 1, -4, 3], [3, 4, 1, -2], [4, -3, 2, 1]]) / 30**0.5
Q3 = np.array([[1, 2, 2], [2, 1, -2], [2, -2, 1]]) / 3


def fcc_points(j, m):
    return [tuple(int(a + m * b) for a, b in zip(j, shift)) for shift in SHIFTS]


def unfold(j, m, trial, vectors):
    """Vectors on the fcc lists at the four points, one per point, as orthogonal columns on the sc list at k = j/m. Also the check that
    the four lists tile the sc list."""
    G, t = SC.waves(j, m, trial)
    box = Box(SC, G)
    row = np.full(box.n**3, -1)
    row[box.at(G)] = np.arange(len(G))
    out, seen = np.zeros((len(G), 4), np.int64), np.zeros(len(G), int)
    for i, (shift, x) in enumerate(zip(SHIFTS, vectors)):
        H, tH = q.waves(fcc_points(j, m)[i], m, trial)
        at = row[box.at(H + np.array(shift))]
        assert (at >= 0).all() and (t[at] == tH).all()
        seen[at] += 1
        out[at, i] = x
    assert (seen == 1).all(), "the four fcc lists do not tile the sc list"
    return out


def rotate(X, Q):
    """Columns mixed by Q and rounded to multiples of 2^-VBITS, after normalisation."""
    X = X / np.linalg.norm(X.astype(float), axis=0)
    return np.rint(X @ Q * 2.0**VBITS).astype(np.int64)


def reference(pot, j, m, vectors, **options):
    """Sum of the four enclosures of lambda_1 by the frozen checker at the fcc points."""
    l, high, width = arb(0), arb(0), arb(0)
    for k, x in zip(fcc_points(j, m), vectors):
        out = q.check(pot, k, m, x, **options)
        print(f"   reference, fcc {k}/{m}: [{q.show(out['l'], 9, up=False)}, {q.show(out['rayleigh'], 9, up=True)}], width {q.show(out['excess'], up=True)}", flush=True)
        l, high, width = l + out["l"], high + out["rayleigh"], width + out["excess"]
    print(f"   reference, sum: [{q.show(l, 10, up=False)}, {q.show(high, 10, up=True)}], width {q.show(width, up=True)}", flush=True)
    return l, high, width


def run(pot, j, m, solver, options):
    vectors = [solver(k, m) for k in fcc_points(j, m)]
    X, clock, start = rotate(unfold(j, m, q.TRIAL, vectors), Q4), {}, time.time()
    out = check(pot, SC, j, m, X, clock=clock, **options)
    report(pot, j, m, out, clock)
    l, high, width = reference(pot, j, m, vectors)
    overlap = not (out["ubar"] < l or out["l"] > high)
    ratio = float(out["width"]) / float(width.upper())
    print(f"   overlaps the reference: {overlap}; width / sum of four widths = {ratio:.3f}; PASS: {overlap and ratio <= 1.5 and out['N'] == 4}; "
          f"wall time with the reference {time.time() - start:.0f} s", flush=True)
    return overlap and ratio <= 1.5


def controls(pot, solver):
    j, m = (0, 0, 0), 40
    vectors = [solver(k, m) for k in fcc_points(j, m)]
    plain = unfold(j, m, q.TRIAL, vectors)
    X = rotate(plain, Q4)
    unit, good = float(pot.unit.mid()), True

    def fifth():
        """Float value of the fifth level: the smallest second level of the four points."""
        levels = []
        for k in fcc_points(j, m):
            H, _, values, _ = solver.d.solve(tuple(i / m for i in k), solver.W_r, tol=1e-5, count=1)
            levels.append(float(np.sort(np.ravel(values))[1]))
        return min(levels)

    def replaced(y):
        Y = X.copy()
        Y[:, 3] = y
        return Y

    level = fifth()
    noise = np.random.default_rng(5).normal(size=len(X))
    noise = np.rint(noise / np.linalg.norm(noise) * 1e-6 * 2.0**VBITS).astype(np.int64)
    cases = [("1. N = 3 at k = 0", rotate(plain[:, :3], Q3), {}), (f"2. nu above the fifth level, {level:.6f}", X, {"nu": f"{level + 0.002:.6f}"}),
             ("3. fourth column = first", replaced(X[:, 0]), {}), ("4. fourth column = first + noise 1e-6", replaced(X[:, 0] + noise), {}),
             ("5. fourth column = first + 1e-6 fourth", replaced(X[:, 0] + np.rint(X[:, 3] * 1e-6).astype(np.int64)), {})]
    for name, Y, options in cases:
        start = time.process_time()
        try:
            check(pot, SC, j, m, Y, **options)
            print(f"{name}: ACCEPTED", flush=True)
            good = False
        except NotProven as e:
            print(f"{name}: refused: {e} ({time.process_time() - start:.0f} CPU s)", flush=True)
    l, high, _ = reference(pot, j, m, vectors)
    for name, change in (("6.", Fr(1, 10**5)), ("7.", Fr(1, 10**6))):
        rho = q.read_rho()
        rho[1, 1, 1] += change
        other = q.Potential(rho)
        norm = other.unit * sum((int(size) * abs(a - b) for a, b, size in zip(other.W_ball, pot.W_ball, pot.sizes)), arb(0))
        need(norm < ball("1e-4"), "the change of the operator is not below 1e-4 Ry")
        clock = {}
        out = check(other, SC, j, m, X, clock=clock, pairs=[(a, str(Fr(b) + Fr(1, 10**4))) for a, b in DEFAULT["pairs"]])
        report(other, j, m, out, clock)
        missed = bool(out["l"] > high or out["ubar"] < l)
        print(f"{name} rho(1,1,1) + {float(change):.0e}, norm of the change <= {q.show(norm, up=True)} Ry: misses the reference: {missed}; "
              f"distance of the lower ends {q.show(out['l'] - l)}", flush=True)
        good = good and (missed or name == "7.")
    print(f"controls as required: {good}")
    return good


def whole(text, least=None):
    """The integer that an argument says, or a ValueError."""
    x = int(text)
    if least is not None and x < least:
        raise ValueError(f"{x} is less than {least}")
    return x


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--F", default=DEFAULT["F"])
    parser.add_argument("what", choices=["check", "controls"])
    parser.add_argument("rest", nargs="*")
    args = parser.parse_args()
    m, points = None, []
    try:
        Fr(args.F)
        if args.what == "check":
            m, *points = args.rest
            m, points = whole(m, least=1), [tuple(map(whole, s.split(","))) for s in points]
            if not points or any(len(j) != 3 for j in points):
                raise ValueError("no k-point, or one that is not three integers")
    except (ValueError, ZeroDivisionError) as e:
        parser.error(f"expected `check M J1,J2,J3 ...` or `controls`, all integers, and a number for --F: {e}")
    pot = q.header()
    solver = q.Solver(pot)
    print("ASSUMED: (3)' for a, b = " + "; ".join(", ".join(x) for x in DEFAULT["pairs"]) + " (proven at k = 0 of the fcc cell by rhfpsp/kpoint.py kinetic; "
          f"the simple cubic cell inherits it). Asked for: nu = {DEFAULT['nu']}, U = {DEFAULT['U']} Ry; F = {args.F}", flush=True)
    if args.what == "controls":
        return 0 if controls(pot, solver) else 1
    failed = 0
    for j in points:
        try:
            failed += not run(pot, j, m, solver, {"F": args.F})
        except NotProven as e:
            failed += 1
            print(f"k {j}/{m}: NOT PROVEN: {e}", flush=True)
    return 1 if failed else 0


if __name__ == "__main__":
    try:
        code = main()
        sys.stdout.flush()
    except Exception as error:
        code = internal_error(error)
    sys.exit(code)
