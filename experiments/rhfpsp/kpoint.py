# /// script
# requires-python = ">=3.11"
# dependencies = ["python-flint==0.9.0", "numpy==2.5.5", "scipy==1.18.1"]
# ///
"""Checker for ONE k-point of fcc helium with a published local pseudopotential (reduced Hartree-Fock). No energy is certified.

    uv run experiments/rhfpsp/kpoint.py rho 8 300        # OVERWRITES rho.json, which is from make.py, with a first one: 8^3 grid, 300 Ry (floats)
    uv run experiments/rhfpsp/kpoint.py check 40 5       # L, Gamma, (1, 1/2, 0) and 5 random orbits of the 40^3 grid, timed
    uv run experiments/rhfpsp/kpoint.py check 40 0,0,0   # one k-point, given as integers over 40
    uv run experiments/rhfpsp/kpoint.py kinetic 0.65 5.0 166 624     # proves (3)' for a, b with E, F in units of u

For W = V^c + V_rho, V^c the pseudopotential up to |G|^2 <= g2 and V_rho the Hartree potential of a rational density rho, and
H = |k+G|^2 u + W with u = (2 pi/a)^2, `check` proves at one k: lambda_1 lies in [l, rayleigh], at most one level lies below nu, the
Rayleigh quotient is at most U, and the density of the trial state. It ASSUMES (3)' for every pair (a, b) it is given: (1 - a) D^2 + W
>= -b at k = 0. `kinetic` proves that for one pair. What is proven is about V^c; V itself differs by at most tau in norm.

Formula numbers are those of notes/rhf-local-psp.md, where section 7 has the proofs of the steps that keep the arithmetic exact.

Trust base: Python integers and Fractions; python-flint (arb for u, kappa, V_G, tau; fmpz_poly and fmpz_mat for exact products);
numpy for integer arrays (int64 with stated bounds, and arrays of Python integers), never for float results; `convolve` of estimate.py,
which is of the same kind. Not trusted, and never used in a statement: scipy, BLAS, LAPACK, the trial vector, the Cholesky factor, the
choice of sigma, the weights w, the density rho, the rational coefficients. A statement that cannot be proven raises NotProven.

Hypotheses on the input: k = j/m with Python integers, m > 0; a > 0, r_loc > 0, Z >= 0; all three are checked. Parameters are exact:
strings, integers or Fractions, and a float means its exact binary value. The attributes of a Potential are not changed after it is
made. The convolution is exact (section 7).

Units: everything after the enclosures is divided by u, so kinetic energies are |K|^2, K = G + j/m with integer triples j. E and F
are bounds on |K|^2. Energies that are given or printed (a has none; b, nu, U, l) are in Ry. "Rayleigh" is what the note calls u in (6).
"""
import importlib.util
import json
import os
import resource
import sys
import time
from decimal import ROUND_CEILING, ROUND_FLOOR, Context, Decimal
from fractions import Fraction as Fr
from math import isqrt, lcm
from pathlib import Path

os.environ.setdefault("OPENBLAS_NUM_THREADS", "2")
import numpy as np
from flint import arb, ctx, fmpq, fmpz_mat

HERE = Path(__file__).parent
spec = importlib.util.spec_from_file_location("rhfpsp_estimate", HERE / "estimate.py")
estimate = importlib.util.module_from_spec(spec)
spec.loader.exec_module(estimate)

# Digits of the CP2K file GTH_POTENTIALS, entry He GTH-PADE-q2; Hartree atomic units. The lattice constant is our choice.
HELIUM = {"Z": "2", "r": "0.2", "C1": "-9.11202340", "C2": "1.69836797"}
A_HE = "7.4"
WBITS = 44            # the coefficients W_G/u become multiples of 2^-WBITS
VBITS = 30            # the entries of a trial vector are integers of at most this many bits
BBITS = 28            # the matrix B is rounded to multiples of 2^-BBITS
DBITS = 16            # the weights w of (8)
LBITS = 30            # the Cholesky factor is rounded to multiples of 2^-LBITS
FINE = 80             # scalars are rounded in the safe direction to multiples of 2^-FINE
DEFAULT = {"pairs": [("0.35", "1.48"), ("0.65", "5.0")], "nu": "0.625", "U": "-0.082", "c": 3, "E": 42, "F": 416}
G2, G2_FAR, TRIAL = 1248, 2500, 832       # |G|^2 <= G2 is |G| <= 30 bohr^-1; direct sum for the tail; trial vector at 600 Ry


class NotProven(Exception):
    pass


def need(condition, message):
    if not condition:
        raise NotProven(message)


def within(x, bound):
    """Every entry of the integer array x is in [-bound, bound]. Without abs, which leaves -2^63 negative in int64."""
    return x.size == 0 or (int(x.min()) >= -bound and int(x.max()) <= bound)


# --- balls and safe rounding ----------------------------------------------------------------------------------------------

def ball(x):
    x = Fr(x)
    return arb(fmpq(x.numerator, x.denominator))


def fraction(x):
    """The exact value of an arb with radius 0."""
    man, exp = x.man_exp()
    return Fr(int(man)) * Fr(2)**int(exp)


def above(x):
    """A multiple of 2^-FINE that is at least x (Fraction or arb)."""
    x = fraction(x.upper()) if isinstance(x, arb) else Fr(x)
    return Fr(-((-x.numerator * 2**FINE) // x.denominator), 2**FINE)


def below(x):
    return -above(-x)


def common(*fractions):
    """Integers and the common denominator."""
    d = lcm(*(f.denominator for f in fractions))
    return *(int(f * d) for f in fractions), d


# --- lattice ----------------------------------------------------------------------------------------------------------------

def primitive(G):
    return np.stack([G[:, 1] + G[:, 2], G[:, 0] + G[:, 2], G[:, 0] + G[:, 1]], 1) // 2


class Box:
    """Positions of lattice vectors in a flat array, additive as long as the primitive coordinates stay within h."""

    def __init__(self, h):
        self.h, self.n = h, 2 * h + 1
        self.zero = ((h * self.n) + h) * self.n + h

    def at(self, G):
        need(within(G, 2**61), "a lattice vector outside the box")            # so that the sums in primitive fit
        n = primitive(G)
        need(within(n, self.h), "a lattice vector outside the box")
        return (n[:, 0] * self.n + n[:, 1]) * self.n + n[:, 2] + self.zero

    def table(self, G, x):
        out = np.zeros(self.n**3, np.int64)
        out[self.at(G)] = x
        return out


def need_k(j, m):
    need(len(j) == 3 and all(type(i) is int for i in (*j, m)) and m > 0, "k = j/m needs three Python integers j and a Python integer m > 0")


def count_waves(j, m, cut):
    """Number of K = G + j/m with |K|^2 <= cut, without listing them: an interval of z for each x, y, by integer square roots."""
    need_k(j, m)
    top, total = (Fr(cut) * m * m).__floor__(), 0
    reach = isqrt(top) // m + max(map(abs, j)) // m + 2
    for x in range(-reach, reach + 1):
        for y in range(-reach, reach + 1):
            rest = top - (m * x + j[0])**2 - (m * y + j[1])**2
            if (x - y) % 2 == 0 and rest >= 0:
                s = isqrt(rest)                                               # -s <= m z + j_3 <= s, z = x mod 2
                low, high = -((s + j[2]) // m), (s - j[2]) // m
                total += (high - x) // 2 - (low - 1 - x) // 2
    return total


def waves(j, m, cut):
    """All G with |G + j/m|^2 <= cut and the integers m^2 |G + j/m|^2, in increasing order, checked against count_waves."""
    need_k(j, m)
    top = (Fr(cut) * m * m).__floor__()
    reach = isqrt(top) // m + max(map(abs, j)) // m + 2
    need((m * (reach + 1) + max(map(abs, j)))**2 * 3 < 2**62, "|K|^2 may not fit into 64 bits")
    out = []
    for parity in (0, 1):
        r = np.arange(-reach, reach + 1)
        r = r[(r & 1) == parity]
        G = np.stack(np.meshgrid(r, r, r, indexing="ij"), -1).reshape(-1, 3)
        out.append(G[((m * G + np.array(j))**2).sum(1) <= top])
    G = np.concatenate(out)
    t = ((m * G + np.array(j))**2).sum(1)
    order = np.argsort(t, kind="stable")
    check_list(G[order], t[order], j, m, cut)
    return G[order], t[order]


def check_list(G, t, j, m, cut):
    """The list holds every wave up to cut once: no repetition, right |K|^2, all inside, and as many as count_waves says."""
    need_k(j, m)
    need(G.dtype == t.dtype == np.int64 and t.ndim == 1 and G.shape == (len(t), 3), "the waves must be int64 arrays, N x 3 and N")
    largest = max(-int(G.min()), int(G.max())) if len(G) else 0
    need((m * largest + max(map(abs, j)))**2 * 3 < 2**62, "a wave in the list is so large that |K|^2 may not fit into 64 bits")
    need(len(np.unique(G, axis=0)) == len(G) and ((G - G[:, :1]) % 2 == 0).all(), "repeated wave, or not a lattice vector")
    need((t == ((m * G + np.array(j))**2).sum(1)).all() and (t <= (Fr(cut) * m * m).__floor__()).all(), "wrong wave in the list")
    need(len(G) == count_waves(j, m, cut), "the list of plane waves is not complete")


def shape(G):
    """The orbit of G under the 48 cubic operations, as |G| components in decreasing order."""
    return np.sort(abs(G), axis=1)[:, ::-1]


# --- the operator -----------------------------------------------------------------------------------------------------------

class Potential:
    """Enclosures of u, kappa and V_G, the tail tau of (2), and the operator with rational coefficients.

    rho: {orbit representative: Fraction}, zero elsewhere. `rational` overrides the integers that stand for W_G/u, one per orbit;
    whatever they are, delta is measured against the enclosures, so a wrong list costs a larger delta and never a wrong statement."""

    def __init__(self, rho, a=A_HE, psp=HELIUM, g2=G2, far=G2_FAR, rational=None):
        need(Fr(a) > 0 and Fr(psp["r"]) > 0 and Fr(psp["Z"]) >= 0, "need a > 0, r_loc > 0, Z >= 0")
        ctx.prec = 128
        self.a, self.g2, self.psp = ball(a), g2, {name: ball(x) for name, x in psp.items()}
        self.unit, self.kappa, self.omega = (2 * arb.pi() / self.a)**2, 8 / (arb.pi() * self.a), self.a**3 / 4
        self.G, n = waves((0, 0, 0), 1, g2)
        self.G, n = self.G[1:], n[1:]                                         # without G = 0
        orbits, self.orbit, self.sizes = np.unique(shape(self.G), axis=0, return_inverse=True, return_counts=True)
        self.orbit, self.orbits = self.orbit.ravel(), [tuple(x) for x in orbits.tolist()]
        need(set(rho) <= set(self.orbits), "rho has a coefficient beyond the cutoff, or not in decreasing order")
        v = {}
        W = []
        for G in self.orbits:
            n2 = sum(x * x for x in G)
            if n2 not in v:
                v[n2] = self.v(n2)
            W.append((v[n2] + self.kappa * ball(rho.get(G, 0)) / n2) / self.unit)
        self.V, self.W_ball = v, W
        if rational is None:
            rational = [round(fraction(x.mid()) * 2**WBITS) for x in W]
        rational = list(rational)
        need(len(rational) == len(W) and all(type(i) is int or isinstance(i, np.integer) for i in rational), "`rational` needs one integer per orbit")
        rational = [int(i) for i in rational]                                 # delta, W, square and modulus all come from this list
        delta = sum((int(size) * abs(x - ball(Fr(i, 2**WBITS))) for x, i, size in zip(W, rational, self.sizes)), arb(0))
        self.delta = above(delta)                                             # norm of H/u - H_rat, at every k
        self.radius = max(float(x.rad()) for x in W)                          # for display
        self.rational = rational
        need(max(map(abs, rational)) < 2**(WBITS + 4), "a coefficient W_G/u is too large")
        self.W = np.array(rational, np.int64)[self.orbit]
        self.square = sum(int(s) * x * x for s, x in zip(self.sizes, rational))                       # times 4^-WBITS
        self.rho = rho
        self.modulus = Fr(sum(int(s) * abs(x) for s, x in zip(self.sizes, rational)), 2**WBITS)      # sum |W_G/u|
        if far:
            self.tau_direct, self.tau_far = self.tail(far)
            self.tau = (self.tau_direct + self.tau_far).upper()

    def v(self, n2):
        """(1) at |G|^2 = n2, in Ry."""
        p, K2 = self.psp, self.unit * n2
        x2 = K2 * p["r"]**2
        return 2 / self.omega * (-x2 / 2).exp() * (
            -4 * arb.pi() * p["Z"] / K2 + (2 * arb.pi())**ball("3/2") * p["r"]**3 * (p["C1"] + p["C2"] * (3 - x2)))

    def tail(self, far):
        """sum |V_G| over g2 < |G|^2 <= far, and (2) beyond."""
        _, n = waves((0, 0, 0), 1, far)
        counts = np.bincount(n)
        direct = sum((int(c) * abs(self.v(n2)) for n2, c in enumerate(counts) if n2 > self.g2 and c), arb(0))
        return direct, tail_integral(self.psp, self.unit, (self.unit * far).sqrt())


def tail_integral(p, unit, R):
    """The right side of (2). With s = |y| - c it is (1/2 pi^2) times the integral of (s + c)^2 f(s) over s > L = R - 2c, a sum of
    moments: the integral of s^n exp(-r^2 s^2/2) over s > L is (1/2) (2/r^2)^((n+1)/2) Gamma((n+1)/2, r^2 L^2/2), n = -2, ..., 4."""
    r, c = p["r"], arb(5).sqrt() / 2 * unit.sqrt()
    L = R - 2 * c
    need(L * r >= arb(2).sqrt(), "tail: (2) needs (R - 2c) r_loc >= sqrt(2)")
    x = (r * L)**2 / 2

    def moment(n):
        s = ball(Fr(n + 1, 2))
        return (2 / r**2)**s * x.gamma_upper(s) / 2

    front = (2 * arb.pi())**ball("3/2") * r**3
    f = {-2: 4 * arb.pi() * p["Z"], 0: front * abs(p["C1"] + 3 * p["C2"]), 2: front * abs(p["C2"]) * r**2}
    total = sum((x * (moment(n + 2) + 2 * c * moment(n + 1) + c**2 * moment(n)) for n, x in f.items()), arb(0))
    return 2 * total / (2 * arb.pi()**2)


# --- positivity in the full space: (7), (8), (9), and (3)' -------------------------------------------------------------------

def square_sum(X):
    """Sum of the squares of an int64 matrix with entries below 2^47 and rows shorter than 2^15, exactly."""
    hi, lo = X >> 24, X & (2**24 - 1)
    need(X.shape[1] < 2**15 and within(hi, 2**23 - 1), "sum of squares: may not fit into 64 bits")
    parts = [(s, (p * q).sum(1).tolist()) for s, p, q in ((48, hi, hi), (25, hi, lo), (0, lo, lo))]
    return sum(sum(x) << s for s, x in parts)


def rounding_norm(n, q, each):
    """Bound on the norm of the symmetric [[E1, E2], [E2^T, 0]], E1 n x n, E2 n x q, all entries at most `each` in modulus:
    sqrt(|E1|_F^2 + 2 |E2|_F^2). The norm is in general NOT at most |[E1 E2]|_F."""
    return above(ball(each) * arb(n * n + 2 * n * q).sqrt())


def cholesky_margin(A, bits):
    """(9) with Delta = 0: a number not above the lowest eigenvalue of the symmetric matrix of integers A 2^-bits. The shift s and
    the factor come from LAPACK and are not trusted; the residual A - s - L L^T is computed in integers."""
    n = len(A)
    need(bits >= 2 * LBITS, "(9) needs at least 2 LBITS bits")                # otherwise 2**(bits - 2 LBITS) is a float
    need((A == A.T).all(), "(9) needs a symmetric matrix")
    guess = A.astype(float) / 2.0**bits
    low = np.linalg.eigvalsh(guess)[0]
    need(low > 0, f"matrix not positive: lowest eigenvalue about {low:.4f} in units of u")
    s = Fr(int(low * 0.999 * 2**30), 2**30)
    try:
        L = np.linalg.cholesky(guess - float(s) * np.eye(n))
    except np.linalg.LinAlgError:
        raise NotProven("Cholesky factorisation breaks down") from None
    L = fmpz_mat(n, n, np.rint(L * 2.0**LBITS).astype(np.int64).ravel().tolist())
    LL = np.array([int(x) for x in (L * L.transpose()).entries()], object).reshape(n, n)
    R = A - LL * 2**(bits - 2 * LBITS)
    R[np.diag_indices(n)] -= int(s * 2**bits)
    norm = Fr(int(abs(R).sum(1).max()), 2**bits)
    return s - norm, norm


def positive(pot, j, m, E, F, gamma, shift, alpha, beta, v=None, c=0, waves_=None):
    """Proves gamma |K|^2 + W_rat + c' |v><v| - shift >= 0 in the full space at k = j/m, given that on every plane wave with |K|^2 > E
    the same form is at least alpha |K|^2 - beta - shift. Returns the margin and the sizes of the error terms, in units of u.

    v = (G, integers, sum of squares), G distinct lattice vectors, and c' = c 2^(-2 VBITS), so c'|v|^2 is c times about 1. F >= E splits Q; |K|^2 = E belongs to P
    and |K|^2 = F to Q_1. `waves_` replaces the list of waves, and is checked like any other."""
    E, F, gamma, shift, alpha, beta = map(Fr, (E, F, gamma, shift, alpha, beta))
    need(F >= E >= 0 and alpha > 0 and gamma > 0 and c >= 0, "need F >= E >= 0, alpha > 0, gamma > 0, c >= 0")
    G, t = waves_ or waves(j, m, F)
    check_list(G, t, j, m, F)
    n = int((t <= (E * m * m).__floor__()).sum())
    need(n > 0 and (np.diff(t) >= 0).all(), "the waves must be sorted, and P not empty")
    q = len(G) - n
    # B = W + c' v v^T on the rows P, in multiples of 2^-WBITS and then of 2^-BBITS
    reach = int(max(abs(primitive(G)).max() * 2, abs(primitive(pot.G)).max()))
    box = Box(reach)
    W = box.table(pot.G, pot.W)[box.at(G[:n])[:, None] - box.at(G)[None] + box.zero]
    outside = Fr(n * pot.square - square_sum(W), 4**WBITS)                    # w_2^2 of (8), exactly
    need(outside >= 0, "the matrix and the list of coefficients disagree: w_2^2 < 0")
    each, coupled = Fr(1, 2**(BBITS + 1)), arb(0)
    B = W
    if v is not None:
        Gv, x, norm = v
        need(isinstance(c, int) and c <= 4, "c must be an integer up to 4")
        need(x.dtype == np.int64 and within(x, 2**VBITS), "bad trial vector")     # so c x x <= 2^62
        need(norm == sum(int(y)**2 for y in x), "the norm of the trial vector is wrong")
        wide = Box(int(max(abs(primitive(G)).max(), abs(primitive(Gv)).max())))
        x = wide.table(Gv, x)[wide.at(G)]
        half = 2 * VBITS - WBITS
        rank_one = c * x[:n, None] * x[None]
        B = W + ((rank_one + 2**(half - 1)) >> half)
        each += Fr(1, 2**(WBITS + 1))
        inside = sum(int(y)**2 for y in x)
        first = sum(int(y)**2 for y in x[:n])
        need(norm >= inside, "the trial vector is longer in P and Q_1 than in total")
        coupled = Fr(c, 4**VBITS)
        coupled = ball(coupled) * (arb(first) * arb(norm - inside)).sqrt()     # c' |v_P| |v_Q2|
    B = (B + 2**(WBITS - BBITS - 1)) >> (WBITS - BBITS)
    eps = rounding_norm(n, q, each)
    shift = above(shift + eps)                                                # before the Schur complement
    # D = alpha |K|^2 - beta - shift on Q_1; w^2 D >= 4^DBITS, so 1/D <= w^2/4^DBITS
    slope, offset, d = common(alpha / (m * m), beta + shift)
    D = slope * t[n:].astype(object) - offset
    need(q == 0 or D.min() > 0, "alpha |K|^2 - b - nu is not positive on Q")
    w = np.ceil(2.0**DBITS / np.sqrt((D / d).astype(float)) * (1 + 1e-12))
    need(((w > 0) & (w < 2**24)).all(), "a weight w is outside (0, 2^24)")    # as floats: a cast of a larger one can give any integer
    w = w.astype(np.int64)
    need((w.astype(object)**2 * D >= 4**DBITS * d).all(), "a weight w is too small")
    edge = alpha * F - beta - shift
    need(edge > 0, "alpha F - b - nu is not positive")
    lam = above((ball(outside).sqrt() + coupled)**2 / ball(edge))
    # S_1 - lambda in integers: multiples of 2^-(2 BBITS + 2 DBITS)
    bits = 2 * BBITS + 2 * DBITS
    need(within(B, 2**(BBITS + 4) - 1), "B w may not fit into 64 bits")
    total = fmpz_mat(n, n)
    for start in range(n, n + q, 2000):
        X = B[:, start:start + 2000] * w[start - n:start - n + 2000]
        X = fmpz_mat(*X.shape, X.ravel().tolist())
        total += X * X.transpose()
    S = B[:, :n].astype(object) * 2**(bits - BBITS) - np.array([int(x) for x in total.entries()], object).reshape(n, n)
    for i in range(n):                                                        # rounded down, which makes the matrix smaller
        S[i, i] += ((gamma * int(t[i]) / (m * m) - shift - lam) * 2**bits).__floor__()
    margin, residual = cholesky_margin(S, bits)
    need(margin >= 0, "not positive: the residual of the Cholesky factor is larger than the shift")
    return {"margin": margin, "n": n, "q": q, "lambda": lam, "eps_B": eps, "cholesky": residual}


# --- one k-point ------------------------------------------------------------------------------------------------------------

def convolve(*lists):
    """estimate.convolve, with Python integers instead of flint's."""
    G, x = estimate.convolve(*lists)
    return G, np.array([int(y) for y in x], object)


def residual(pot, j, m, G, t, x):
    """The exact Rayleigh quotient of H_rat, and r = H_rat v - u' v for a multiple u' of 2^-WBITS near it, as integers over
    m^2 2^WBITS (v taken as integers, not normalised), with the integers m^2 |K|^2."""
    norm = sum(int(y)**2 for y in x)
    keep = x != 0
    far, y = convolve(G[keep], x[keep], pot.G, pot.W)
    need(sum(y) == int(pot.W.astype(object).sum()) * sum(map(int, x)), "convolution: the sum of the coefficients is wrong")
    box = Box(int(max(abs(primitive(far)).max(), abs(primitive(G)).max())))
    v = box.table(G, x)[box.at(far)].astype(object)
    need(sum(z * z for z in v if z) == norm, "part of the trial vector is not covered by the convolution")
    t = ((m * far.astype(object) + np.array(j, object))**2).sum(1)            # Python integers: |K| goes beyond the lists of `waves`
    y = y * (m * m) + (t * v) * 2**WBITS
    energy = Fr(sum(a * b for a, b in zip(v, y) if a), norm * m * m * 2**WBITS)
    r = y - v * (round(energy * 2**WBITS) * m * m)
    return norm, energy, r, t


def choose(r, t, m, energy, pairs, nu, start):
    """Untrusted: a pair (a, b) and sigma that make the sum in (6) small, from floats on a histogram in |K|^2."""
    T = t.astype(float) / m**2
    top = np.linspace(0, T.max() * 1.0001, 2000)
    weight = np.bincount(np.digitize(T, top), (r.astype(float))**2)
    T = np.maximum(np.concatenate([[0], top])[:len(weight)], float(start))
    best = np.inf, None
    for a, b in pairs:
        for i in range(0, 65):
            s = i / 64
            A = s * (float(a) * T - float(b)) + (1 - s) * float(nu) - float(energy)
            if A.min() > 1e-3:
                best = min(best, ((weight / A).sum(), (a, b, Fr(i, 64))), key=lambda z: z[0])
    need(best[1] is not None, "(6): no sigma with A_K > 0 for all K")
    return best[1]


def lower_bound(norm, energy, r, t, j, m, a, b, sigma, nu):
    """(6) for H_rat: energy - sum |r_K|^2/A_K, with a, b of (3)' and nu of (7) for H_rat. A_K grows with |K|, so A_K > 0 for all K
    follows from the smallest |K|^2, taken from a complete list."""
    need(0 <= sigma <= 1 and 0 < a < 1, "(6) needs 0 <= sigma <= 1 and 0 < a < 1")
    top = above(energy)
    slope, offset, d = common(sigma * a / (m * m), (1 - sigma) * nu - sigma * b - top)
    smallest = int(waves(j, m, 3)[1].min())                                   # the covering radius squared is 5/4 < 3
    need(slope * smallest + offset > 0, "(6): A_K is not positive for all K")
    A = slope * t.astype(object) + offset
    need((A > 0).all(), "(6): A_K is not positive for all K")
    total = sum((r * r * 2**20) // A + 1)                                     # rounded up
    return energy - Fr(total * d, 2**20 * norm * (m * m * 2**WBITS)**2)


def density(pot, G, x, norm):
    """Of the trial state at this k, averaged over the 48 operations: rho_G = 2 sum_K v_(K+G) v_K/|v|^2 for each orbit with
    |G|^2 <= g2, as integers over 2^60 with an error of at most 2^-61; and an upper bound on the squared dual norm, in Ry, of the
    part beyond g2 (the bound of a mean over k is the mean of the roots)."""
    keep = x != 0
    H, r = convolve(G[keep], x[keep], -G[keep], x[keep])
    need(sum(r) == sum(map(int, x))**2, "convolution: the sum of the density is wrong")
    n2 = (H**2).sum(1)
    need(r[n2 == 0].tolist() == [norm], "convolution: the density at G = 0 is wrong")
    box = Box(int(max(abs(primitive(H)).max(), abs(primitive(pot.G)).max())))
    where = np.full(box.n**3, -1)
    where[box.at(pot.G)] = pot.orbit
    near = n2 <= pot.g2
    sums = [0] * len(pot.orbits)
    for i, y in zip(where[box.at(H[near])].tolist(), r[near]):
        if i >= 0:                                                            # not G = 0
            sums[i] += y
    values = [round(Fr(2 * y * 2**60, int(size) * norm)) for y, size in zip(sums, pot.sizes)]
    far = sum((r[~near]**2) // n2[~near].astype(object) + 1)
    return values, (4 * pot.kappa * ball(Fr(far, norm**2))).upper()


def check(pot, j, m, x, trial=TRIAL, claim_l=None, claim_density=(), clock=None, sigma=None, waves_=None, **options):
    """Everything about one k-point k = j/m. x: integers on the waves with |K|^2 <= trial, in the order of `waves`.
    claim_l: a claimed lower bound on lambda_1 in Ry. claim_density: triples (orbit, value, tolerance) for the density.
    options: those of DEFAULT. sigma: (a, b, sigma) for (6) instead of the choice made here, with (a, b) one of the pairs.
    waves_: the list for (8), see `positive`."""
    if not set(options) <= set(DEFAULT):
        raise TypeError(f"unknown options {sorted(set(options) - set(DEFAULT))}")
    p = {**DEFAULT, **options}
    clock = clock if clock is not None else {}
    start = time.process_time()

    def lap(name):
        nonlocal start
        now = time.process_time()
        clock[name], start = now - start, now

    G, t = waves(j, m, trial)
    x = np.asarray(x)
    need(x.dtype == np.int64 and x.shape == (len(G),) and x.any() and within(x, 2**VBITS), "bad trial vector")
    pairs = [(Fr(a), above(ball(b) / pot.unit + ball(pot.delta))) for a, b in p["pairs"]]           # (3)' for H_rat
    nu = above(ball(p["nu"]) / pot.unit + ball(pot.delta))
    need(all(0 < a < 1 for a, _ in pairs), "need 0 < a < 1")
    need(Fr(p["U"]) < Fr(p["nu"]), "need U < nu, so that g > 0")

    norm, energy, r, tr = residual(pot, j, m, G, t, x)
    rayleigh = pot.unit * (ball(energy) + ball(pot.delta) * arb(0, 1))         # of H: energy +- delta
    need(rayleigh <= ball(p["U"]), f"the Rayleigh quotient {rayleigh.str(8, radius=False)} is not proven to be at most U = {p['U']}")
    if sigma is None:
        a, b, sigma = choose(r, tr, m, energy, pairs, nu, Fr(int(t[0]), m * m))
    else:
        given = [(Fr(a), Fr(b)) for a, b in p["pairs"]]
        need((Fr(sigma[0]), Fr(sigma[1])) in given, "sigma: (a, b) is not one of the pairs")
        (a, b), sigma = pairs[given.index((Fr(sigma[0]), Fr(sigma[1])))], Fr(sigma[2])
    l_rat = lower_bound(norm, energy, r, tr, j, m, a, b, sigma, nu)
    l = pot.unit * (ball(l_rat) - ball(pot.delta))
    lap("residual")
    rho, rho_far = density(pot, G, x, norm)
    lap("density")
    E = Fr(p["E"])
    a8, b8 = max(((a * E - b, a, b) for a, b in pairs), key=lambda z: z[0])[1:]
    count = positive(pot, j, m, E, p["F"], 1, nu, a8, b8, (G, x, norm), p["c"], waves_)
    lap("positivity")
    # (6) uses (7), so nothing above is a statement before this line
    if claim_l is not None:
        need(l >= ball(claim_l), f"claimed l = {claim_l} is not proven")
    for orbit, value, tolerance in claim_density:
        off = abs(Fr(rho[pot.orbits.index(orbit)], 2**60) - Fr(value)) + Fr(1, 2**61)
        need(off <= Fr(tolerance), f"claimed density at {orbit} is not proven")
    return {"rayleigh": rayleigh, "l": l, "excess": (pot.unit * (ball(energy - l_rat) + 2 * ball(pot.delta))).upper(),
            "excess_rational": pot.unit * ball(energy - l_rat), "a, sigma": (a, sigma), "a of (8)": a8,
            "density": rho, "density_far": rho_far, "norm": norm, **count}


def kinetic(pot, a, b, E, F):
    """Proves (3)' at k = 0 for W = V^c + V_rho: (1 - a) D^2 + W >= -b in the full space, by the argument of (8) without a trial
    vector. On Q the norm of W_rat is at most sum |W_G|."""
    a = Fr(a)
    need(0 < a < 1, "need 0 < a < 1")
    return positive(pot, (0, 0, 0), 1, E, F, 1 - a, -below(ball(b) / pot.unit - ball(pot.delta)), 1 - a, pot.modulus)


# --- untrusted: densities and trial vectors ---------------------------------------------------------------------------------

def read_rho(path=HERE / "rho.json"):
    data = json.loads(Path(path).read_text())
    return {tuple(map(int, G.split())): Fr(x, 2**data["bits"]) for G, x in data["rho"].items()}


def write_rho(m, ecut):
    c = estimate.Crystal(ecut=ecut).scf(m, tol=1e-8, log=lambda s: print(s, flush=True))
    reach = np.argwhere((c.G2 > 0) & (c.G2 <= G2))
    n = np.where(reach > c.L // 2, reach - c.L, reach)
    G = shape(estimate.triples(n))
    rho = {}
    for g, i in zip(map(tuple, G.tolist()), map(tuple, reach)):
        rho.setdefault(g, round(float(c.rho[i]) * 2**48))
    lines = ",\n".join(f'  "{" ".join(map(str, g))}": {x}' for g, x in sorted(rho.items(), key=lambda z: (sum(i * i for i in z[0]), z[0])))
    head = f"Trial density, floats from kpoint.py rho {m} {ecut}: one coefficient per orbit of G, times 2^-bits. Nothing depends on where it comes from."
    (HERE / "rho.json").write_text(f'{{"description": "{head}",\n "bits": 48,\n "rho": {{\n{lines}\n}}}}\n')
    print(f"E {c.energy:.7f}, {len(rho)} orbits, levels {c.levels[:, 0].min():.5f} to {c.levels[:, 0].max():.5f}")


class Solver:
    """Trial vectors from the float eigensolver of estimate.py for the potential in `pot`."""

    def __init__(self, pot, trial=TRIAL):
        self.trial = trial
        unit = float(pot.unit.mid())
        ecut = (trial + 0.01) * unit
        d = estimate.Crystal(ecut=ecut, rho_cut=unit * (trial**0.5 + pot.g2**0.5 + 0.1)**2)
        W = np.zeros(d.L**3)
        W[d.index(pot.G)] = pot.W / 2.0**WBITS * unit
        self.d, self.W_r = d, d.real_space(W.reshape((d.L,) * 3))

    def __call__(self, j, m, tol=1e-5, level=0):
        G, _ = waves(j, m, self.trial)
        H, _, _, U = self.d.solve(tuple(i / m for i in j), self.W_r, tol=tol, count=level)
        U = U[:, level] / np.linalg.norm(U[:, level])
        dense = np.zeros(self.d.L**3)
        dense[self.d.index(H)] = U
        return np.rint(dense[self.d.index(G)] * 2.0**VBITS).astype(np.int64)


def show(x, digits=3, up=None):
    """x in decimal. A bound is printed with up=True (rounded up, from the upper end of a ball) or up=False (down, from the lower end),
    in exact arithmetic. Without a direction it is rounded to nearest and only a diagnostic."""
    if up is None:
        return f"{float(x.mid() if isinstance(x, arb) else x):.{digits}g}"
    x = fraction(x.upper() if up else x.lower()) if isinstance(x, arb) else Fr(x)
    return f"{Context(prec=digits, rounding=ROUND_CEILING if up else ROUND_FLOOR).divide(Decimal(x.numerator), Decimal(x.denominator)):g}"


def errors(pot, out):
    return (f"lambda {show(pot.unit * ball(out['lambda']), up=True)}, rounding of B {show(pot.unit * ball(out['eps_B']), up=True)}, "
            f"Cholesky residual {show(pot.unit * ball(out['cholesky']), up=True)}")


def report(pot, j, m, out, clock):
    """Every number is a bound rounded in the safe direction, except the times and the memory, which are diagnostics."""
    print(f"k ({', '.join(str(Fr(i, m)) for i in j)}): PROVEN under (3)': lambda_1 in [{show(out['l'], 9, up=False)}, "
          f"{show(out['rayleigh'], 9, up=True)}], width {show(out['excess'], up=True)}, at most one level below nu\n"
          f"   (6) with a, sigma = {', '.join(map(str, out['a, sigma']))}; (8) with a = {out['a of (8)']}, n {out['n']}, Q_1 {out['q']}, "
          f"margin {show(pot.unit * ball(out['margin']), up=False)}\n"
          f"   errors in Ry: {errors(pot, out)}; density beyond the cutoff, dual norm {show(out['density_far'].sqrt(), up=True)}\n"
          "   CPU s: " + ", ".join(f"{name} {x:.2f}" for name, x in clock.items()) + f", all {sum(clock.values()):.2f}; peak memory "
          f"{resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 2**20:.2f} GB", flush=True)


def header():
    start = time.process_time()
    pot = Potential(read_rho())
    print(f"u = {pot.unit.str(20)} Ry, kappa = {pot.kappa.str(20)}, {len(pot.G)} coefficients in {len(pot.orbits)} orbits up to "
          f"{float((pot.unit * pot.g2).sqrt().mid()):.3f} bohr^-1")
    # the cutoff in bohr^-1, the radius and the time are diagnostics, the rest are upper bounds
    print(f"largest radius of W_G/u {pot.radius:.1e}; delta {show(pot.unit * ball(pot.delta), up=True)} Ry; tau {show(pot.tau, up=True)} Ry, "
          f"of this from (2) {show(pot.tau_far, up=True)}; sum |W_G| {show(pot.unit * ball(pot.modulus), 5, up=True)} Ry; once: {time.process_time() - start:.1f} CPU s")
    return pot


def main():
    what, *rest = sys.argv[1:]
    if what == "rho":
        write_rho(*map(int, rest))
    elif what == "kinetic":
        pot, start = header(), time.process_time()
        out = kinetic(pot, *rest)
        print(f"PROVEN: (3)' for a = {rest[0]}, b = {rest[1]}: n {out['n']}, Q_1 {out['q']}, margin "
              f"{show(pot.unit * ball(out['margin']), up=False)} Ry, {errors(pot, out)}; {time.process_time() - start:.0f} CPU s, "
              f"peak memory {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 2**20:.2f} GB")
    elif what == "check":
        m = int(rest[0])
        if "," in rest[1]:
            js = [tuple(map(int, s.split(","))) for s in rest[1:]]
        else:
            ks, _ = estimate.grid(m)
            pick = np.random.default_rng(3).choice(len(ks), int(rest[1]), replace=False)
            js = [(m // 2,) * 3, (0, 0, 0), (m, m // 2, 0)] + [tuple(round(x * m) for x in ks[i]) for i in pick]
        pot = header()
        solver, failed, times = Solver(pot), 0, []
        print("ASSUMED: (3)' for a, b = " + "; ".join(", ".join(x) for x in DEFAULT["pairs"]) + f". Asked for: nu = {DEFAULT['nu']}, U = "
              f"{DEFAULT['U']} Ry")
        for j in js:
            start = time.process_time()
            x = solver(j, m)
            clock = {"solve": time.process_time() - start}
            try:
                report(pot, j, m, check(pot, j, m, x, clock=clock), clock)
                times.append(sum(clock.values()))
            except NotProven as e:
                failed += 1
                print(f"k {j}/{m}: NOT PROVEN: {e}", flush=True)
        if times:
            print(f"mean {np.mean(times):.2f} CPU s per k-point, {min(times):.2f} to {max(times):.2f}")
        return failed
    else:
        raise SystemExit(__doc__)
    return 0


if __name__ == "__main__":
    sys.exit(1 if main() else 0)
