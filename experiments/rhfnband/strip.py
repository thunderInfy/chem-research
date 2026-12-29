"""The strip: (C1) to (C7) of notes/nband-zone.md, section 6.1, at one k_0 and for one family. Exact rationals; scaled units.

    point = Point(A, Z, L, X, C, M, delta, ...)     # the exact matrices of one k_0, from the one X
    free = choose(point, family, polytope)          # sigma, omega, r_1', r_1, r_2 and the pair of (C2): floats, not trusted
    strip(point, family, polytope, free)            # the proof, or NotProven with the name of the condition

mu here is the one mu of the strip. The other mu', of section 4, is `middle` in zone.alpha and is never seen here.
"""
from dataclasses import dataclass
from fractions import Fraction as Fr
from math import lcm

import numpy as np

need = LOADER.get("crystal").need
SCHUR_BITS = 60


@dataclass(frozen=True)
class Family:
    """One use of (S): the energy has rel = 0, the density rel > 0. h and mu are those of the whole grid."""
    name: str
    mu: Fr
    h: Fr
    eta: Fr
    rel: Fr
    t: Fr


@dataclass(frozen=True)
class Free:
    """What may differ from k to k and from family to family."""
    pair: int
    sigma: Fr
    omega: Fr
    r1_real: Fr                                                               # r_1'
    r1: Fr
    r2: Fr


def semidefinite(A, strict=False):
    """A >= 0 (or > 0) for an exact symmetric matrix, by elimination: a zero pivot needs a zero row."""
    A = [[Fr(x) for x in row] for row in A]
    n = len(A)
    need(all(A[i][k] == A[k][i] for i in range(n) for k in range(i)), "semidef", "the matrix is not symmetric")
    for i in range(n):
        if A[i][i] < 0 or A[i][i] == 0 and (strict or any(A[i][i:])):
            return False
        if A[i][i] == 0:
            continue
        for j in range(i + 1, n):
            f = A[j][i] / A[i][i]
            if f:
                A[j] = [x - f * y for x, y in zip(A[j], A[i])]
    return True


def add(*terms):
    """Sum of (number, matrix)."""
    n = len(terms[0][1])
    return [[sum((c * A[i][k] for c, A in terms), Fr(0)) for k in range(n)] for i in range(n)]


def matmul(A, B):
    return [[sum((x * y for x, y in zip(row, col)), Fr(0)) for col in zip(*B)] for row in A]


def transpose(A):
    return [list(x) for x in zip(*A)]


class Point:
    """Exact sums over the waves of X at one k_0: Gamma, X'TX, X'z_iX. The metric A that gives T_K also gives D_eps, as z_K . eps."""

    def __init__(self, A, Z, L, X, C, M, delta, pairs, nu, counted):
        """Z/L: the z_K. X: integer columns. C = Gamma^-1. M = X'H_rat X. delta >= |H - H_rat|. pairs: proven (a, b), nu: proven, both for H.
        counted: the columns for which (C3) was proven; they must be these."""
        X = np.asarray(X)
        need(X.shape == np.shape(counted) and (X == counted).all(), "C3", "nu was proven for other columns than those of the strip")
        need(delta >= 0, "C1-delta", "delta < 0")
        self.N, self.delta, self.nu, self.M = X.shape[1], Fr(delta), Fr(nu), [[Fr(x) for x in row] for row in M]
        self.pairs = [(Fr(a), Fr(b)) for a, b in pairs]
        keep = (X != 0).any(1)
        self.X, self.Z, self.L = X[keep].astype(object), np.asarray(Z)[keep].astype(object), int(L)
        self.d = lcm(*(Fr(x).denominator for row in A for x in row)) * self.L**2                                                       # T = T_int/d
        q = [[int(Fr(x) * self.d / self.L**2) for x in row] for row in A]
        self.T = sum(q[i][k] * self.Z[:, i] * self.Z[:, k] for i in range(3) for k in range(3))
        need((self.T >= 0).all(), "Z4d-A", "a negative |K|^2")
        ones = np.array([1] * len(self.X), object)
        self.Gamma = self.moment(ones, 1)
        need(semidefinite(self.Gamma, strict=True), "C1-gram", "Gamma > 0 fails")
        need(matmul(C, self.Gamma) == [[Fr(i == k) for k in range(self.N)] for i in range(self.N)], "inverse", "C Gamma = 1 fails")
        self.kinetic = self.moment(self.T, self.d)
        self.first = [self.moment(self.Z[:, i], self.L) for i in range(3)]                                                             # X' z_i X
        self.B = [matmul(C, S) for S in self.first]                                                                                    # Gamma^-1 X' z_i X

    def moment(self, weights, denominator):
        out = self.X.T @ (weights[:, None] * self.X)
        return [[Fr(int(x), int(denominator)) for x in row] for row in out]

    def P0(self, f, v):
        """(Z29)."""
        return add((f.mu + v - f.h**2 - self.delta, self.Gamma), (-1, self.M), (-f.rel, self.kinetic), (-f.rel * f.t, self.Gamma))

    def N_eps(self, eps):
        """2 X'D_eps X."""
        return add(*((2 * e, S) for e, S in zip(eps, self.first)))

    def alphas(self, f, free):
        """(Z28), with the b and the nu of H."""
        a, b = self.pairs[free.pair]
        s = free.sigma
        return s * a - f.h / free.omega - f.rel, (1 - s) * self.nu - s * b - f.mu - f.eta**2 - f.h * free.omega - f.rel * f.t

    def schur(self, alpha_1, alpha_0):
        """W_ij with W_eps = sum eps_i eps_j W_ij >= 4 Y'(alpha_0 + alpha_1 T)^-1 Y: 1/(alpha_0 + alpha_1 T_K) is rounded UP for each wave.
        Row K of Y_eps is sum_i eps_i (z_i x_K - x_K B_i)."""
        den = lcm(alpha_1.denominator * self.d, alpha_0.denominator)
        slope, offset = int(alpha_1 * den / self.d), int(alpha_0 * den)
        K = slope * self.T + offset
        need((K > 0).all(), "C4-K", "alpha_0 + alpha_1 T_K > 0 fails at a wave of X")
        w = np.array([-(-(den << SCHUR_BITS) // int(k)) for k in K], object)
        one, S0 = 1 << SCHUR_BITS, self.moment(w, 1 << SCHUR_BITS)
        S1 = [self.moment(w * self.Z[:, i], one * self.L) for i in range(3)]
        out = {}
        for i in range(3):
            for k in range(i, 3):
                S2 = self.moment(w * self.Z[:, i] * self.Z[:, k], one * self.L**2)
                left, right = matmul(S1[i], self.B[k]), matmul(S1[k], self.B[i])
                full = matmul(transpose(self.B[i]), matmul(S0, self.B[k]))
                if i == k:
                    out[i, k] = add((4, S2), (-4, left), (-4, transpose(left)), (4, full))
                else:                                                         # W_ik + W_ki
                    out[i, k] = add((8, S2), (-4, left), (-4, transpose(left)), (-4, right), (-4, transpose(right)), (4, full), (4, transpose(full)))
        return out


def at(W, eps):
    return add(*((eps[i] * eps[k], S) for (i, k), S in W.items()))


def strip(point, f, polytope, free, U):
    """Proves (C1), (C4) to (C7) for one family; (C2) and (C3) are the proven pairs and nu that `point` holds. Returns the margins."""
    where = f"({f.name}) "
    need(f.rel >= 0 and f.h > 0 and f.eta > 0, "rel", where + "rel >= 0, h > 0, eta > 0 fails")
    need(f.t > 0, "t>0", where + "t > 0 fails")
    need(0 <= free.sigma <= 1 and free.omega > 0, "C1-sigma", where + "0 <= sigma <= 1 and omega > 0 fail")
    need(U < f.mu < point.nu, "C1-mu", where + "U < mu < nu fails")
    need(0 <= free.pair < len(point.pairs), "pairs", where + "no such pair")
    need(0 < point.pairs[free.pair][0] < 1, "C2", where + "0 < a < 1 fails for the pair of (C2)")
    v = f.eta**2
    alpha_1, alpha_0 = point.alphas(f, free)
    need(alpha_1 >= 0, "C4-1", where + f"alpha_1 >= 0 fails: {float(alpha_1):.6g}")
    need(alpha_0 > 0, "C4-0", where + f"alpha_0 > 0 fails: {float(alpha_0):.6g}")
    P0, Pv = point.P0(f, Fr(0)), point.P0(f, v)
    need(semidefinite(P0, strict=True), "C5", where + "P_0(0) > 0 fails")
    near, far = f.h * free.r1_real, f.h * free.r1 + v * free.r2
    need(near < 1, "C6-h", where + f"h r_1' < 1 fails: {float(near):.6g}")
    need(far < 1, "C7-h", where + f"h r_1 + v r_2 < 1 fails: {float(far):.6g}")
    W = point.schur(alpha_1, alpha_0)
    for eps in polytope.half:
        N = point.N_eps(eps)
        for sign in (1, -1):
            need(semidefinite(add((free.r1_real, P0), (sign, N))), "C6", where + f"r_1' P_0(0) +- N >= 0 fails at {show(eps)}")
            need(semidefinite(add((free.r1, Pv), (sign, N))), "C7-1", where + f"r_1 P_0(v) +- N >= 0 fails at {show(eps)}")
        need(semidefinite(add((free.r2, Pv), (-1, at(W, eps)))), "C7-2", where + f"r_2 P_0(v) - W >= 0 fails at {show(eps)}")
    return {"h r_1'": near, "h r_1 + v r_2": far, "alpha_0": alpha_0, "alpha_1": alpha_1}


def show(eps):
    return "(" + ", ".join(f"{float(x):.4f}" for x in eps) + ")"


# --- untrusted choices ------------------------------------------------------------------------------------------------------------------

def _floats(M):
    return np.array([[float(x) for x in row] for row in M])


def _dyadic(x, bits=40):
    return Fr(int(np.ceil(x * (1 + 2.0**-24) * 2**bits)), 2**bits)


def choose(point, f, polytope):
    """sigma, omega, the pair and the r's by floats. Returns None where even the floats find nothing; then `strip` is not asked.
    Only r_2 depends on sigma and omega: a coarse grid, then a finer one around its best point."""
    P0, Pv = _floats(point.P0(f, Fr(0))), _floats(point.P0(f, f.eta**2))
    if np.linalg.eigvalsh(P0)[0] <= 0:
        return None
    white = lambda P: np.linalg.inv(np.linalg.cholesky(P))
    L0, Lv = white(P0), white(Pv)
    eps = np.array([[float(x) for x in v] for v in polytope.half])
    N = np.einsum("vi,ijk->vjk", 2 * eps, np.array([_floats(S) for S in point.first]))
    top = lambda L, M: np.abs(np.linalg.eigvalsh(L @ M @ L.T)).max()
    r1_real, r1 = top(L0, N), top(Lv, N)
    X, T, Z = point.X.astype(float), point.T.astype(float) / point.d, point.Z.astype(float) / point.L
    Y = np.stack([Z[:, [i]] * X - X @ _floats(point.B[i]) for i in range(3)])  # Y[i, K, n]
    products = np.einsum("iKn,jKm->ijKnm", Y, Y)
    quadratic = np.einsum("vi,vj->vij", eps, eps)
    h, v, rel = float(f.h), float(f.eta)**2, float(f.rel)
    shift = float(f.mu) + v + rel * float(f.t)

    def r2(index, sigma, omega):
        a, b = map(float, point.pairs[index])
        a1, a0 = sigma * a - h / omega - rel, (1 - sigma) * float(point.nu) - sigma * b - shift - h * omega
        if a1 < 0 or a0 <= 0:
            return np.inf
        W = 4 * np.einsum("vij,ijnm->vnm", quadratic, np.einsum("ijKnm,K->ijnm", products, 1 / (a0 + a1 * T)))
        return top(Lv, W)

    best = (np.inf, None, None, None)
    for i in range(len(point.pairs)):
        for s in np.linspace(0.02, 1, 25):
            for w in np.geomspace(0.05, 20, 25):
                best = min(best, (r2(i, s, w), i, s, w), key=lambda x: x[0])
    if best[1] is None:
        return None
    for step in (0.02, 0.005):
        _, i, s, w = best
        for ds in np.linspace(-1, 1, 7):
            for dw in np.linspace(-1, 1, 7):
                s1, w1 = min(max(s + ds * step, 0.0), 1.0), w * (1 + 6 * step * dw)
                best = min(best, (r2(i, s1, w1), i, s1, w1), key=lambda x: x[0])
    _, i, s, w = best
    sigma, omega = Fr(round(s * 2**20), 2**20), Fr(round(w * 2**20), 2**20)
    return Free(i, sigma, omega, _dyadic(r1_real), _dyadic(r1), _dyadic(r2(i, float(sigma), float(omega))))
