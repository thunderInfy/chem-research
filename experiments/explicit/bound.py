"""The averages over one cell of the k-grid of notes/explicit-trial-state.md in ball arithmetic, for any dimension d and any number of
bands N. An upper bound only: there is nothing about the spectrum of H here, and nothing that a lower bound would need.

A state is given by c = (1 + d) N real columns Z = [X, Y_1, ..., Y_d], not normalised, and this module sees only their exact inner products

    G = Z'Z,    H = Z'H_0 Z,    T = Z'TZ,    D[j] = X'D_j Z  (N x c),        as arb_mat.

s are the coordinates of a displacement delta = sum_j s_j f_j on orthogonal vectors f_j with |f_j|^2 = metric[j], in which
H(k_0 + delta) = H_0 + 2 sum_j s_j D_j + sum_j metric[j] s_j^2. mu2[j] is the mean of s_j^2 over the cell and mu4[i, j] that of s_i^2 s_j^2. The cell
must have a mean of s_i s_j that vanishes for i != j, and likewise every fourth moment that is not one of these: true for a cell that the
reflections of the axes leave unchanged.

`Averages` takes the columns to X R and Y_i R - X R R'X'Y_i R with a ball matrix R, R'(X'X)R = 1, so that (2) of the note holds exactly for the
state that the balls enclose. Everything returned is a ball around an exact number or a proven inequality; NotProven is raised otherwise."""

from fractions import Fraction as Fr

import numpy as np
from flint import arb, arb_mat, ctx, fmpq

PREC = 128
SHIFT = Fr(1, 2**44)                                            # K_- = float negative part + SHIFT max(1, |K|), before the proof


class NotProven(Exception):
    """A condition that is not proven."""


def need(condition, tag, message):
    if not condition:
        raise NotProven(f"({tag}) {message}")


def ball(x):
    if isinstance(x, arb):
        return x
    x = Fr(x)
    return arb(fmpq(x.numerator, x.denominator))


def cholesky(A, tag, message):
    """Lower L with L L' = A for the symmetric matrix that A encloses. Only the lower triangle is read. All pivots are proven > 0, which
    also proves A > 0."""
    n = A.nrows()
    need(n == A.ncols(), tag, "not a square matrix")
    L = arb_mat(n, n)
    for i in range(n):
        for k in range(i + 1):
            x = A[i, k] - sum((L[i, s] * L[k, s] for s in range(k)), arb(0))
            if i == k:
                need(x.is_finite() and x > 0, tag, message)
                L[i, i] = x.sqrt()
            else:
                L[i, k] = x / L[k, k]
    return L


def lower_inverse(L):
    n = L.nrows()
    R = arb_mat(n, n)
    for k in range(n):
        for i in range(k, n):
            R[i, k] = (arb(int(i == k)) - sum((L[i, s] * R[s, k] for s in range(k, i)), arb(0))) / L[i, i]
    return R


def block(A, i, k, N):
    """The N x N block (i, k)."""
    return arb_mat([[A[i * N + a, k * N + b] for b in range(N)] for a in range(N)])


def symmetric(A):
    return (A + A.transpose()) * ball(Fr(1, 2))


def whole(blocks):
    """The dN x dN matrix of a form given by its blocks."""
    d, N = len(blocks), blocks[0][0].nrows()
    return arb_mat([[blocks[i][k][a, b] for k in range(d) for b in range(N)] for i in range(d) for a in range(N)])


def negative(K):
    """Blocks of a form K_- with K_- >= 0 and K + K_- >= 0, both proven. The float eigenvectors are a guess and nothing else."""
    d, N = len(K), K[0][0].nrows()
    big = whole(K)
    f = np.array([[float(big[i, k].mid()) for k in range(d * N)] for i in range(d * N)])
    need(np.isfinite(f).all(), "K_-", "the form K is not finite")
    w, V = np.linalg.eigh((f + f.T) / 2)
    f = (V * np.maximum(-w, 0)) @ V.T
    shift = float(SHIFT) * max(1.0, float(abs(w).max()))
    guess = arb_mat([[arb(float((f[i, k] + f[k, i]) / 2 + shift * (i == k))) for k in range(d * N)] for i in range(d * N)])
    return proven_negative(K, [[block(guess, i, k, N) for k in range(d)] for i in range(d)])


def proven_negative(K, minus):
    """Returns `minus` if minus >= 0 and K + minus >= 0 as dN x dN forms; refuses otherwise."""
    A, B = whole(minus), whole(K)
    need(A.nrows() == B.nrows() and all(A[i, k] == A[k, i] for i in range(A.nrows()) for k in range(i)), "K_-", "K_- is not an exact symmetric form")
    cholesky(A, "K_-", "K_- >= 0 is not proven")
    cholesky(A + B, "K_-", "K + K_- >= 0 is not proven")
    return minus


def trace(A, B):
    """Tr AB."""
    return sum((A[i, k] * B[k, i] for i in range(A.nrows()) for k in range(A.ncols())), arb(0))


class Averages:
    def __init__(self, N, G, H, T, D, metric, mu2, mu4):
        ctx.prec = PREC
        d = self.d = len(D)
        c = (1 + d) * N
        need(type(N) is int and N >= 1 and d >= 1, "shape", "N >= 1 and d >= 1 fail")
        need(all((A.nrows(), A.ncols()) == (c, c) for A in (G, H, T)) and all((A.nrows(), A.ncols()) == (N, c) for A in D), "shape",
             "the inner products do not have the shape of (1 + d) N columns")
        need(len(metric) == len(mu2) == d and set(mu4) == {(i, k) for i in range(d) for k in range(d)}, "moments", "the moments of the cell are not complete")
        need(all(x > 0 for x in (*metric, *mu2, *mu4.values())) and all(mu4[i, k] == mu4[k, i] for i, k in mu4), "moments", "a moment of the cell is not > 0")
        self.N, self.metric, self.mu2, self.mu4 = N, *([ball(x) for x in v] for v in (metric, mu2)), {ik: ball(x) for ik, x in mu4.items()}

        # the gauge: B with [X^, Y^_1, ...] = Z B
        R = lower_inverse(cholesky(block(G, 0, 0, N), "X-N", "the columns of X are not proven independent")).transpose()
        B = arb_mat(c, c)
        for i in range(1 + d):
            top = R if i == 0 else R * (R.transpose() * block(G, 0, i, N) * R) * -1
            for a in range(N):
                for b in range(N):
                    B[a, i * N + b] = top[a, b]
                    if i:
                        B[i * N + a, i * N + b] = R[a, b]
        self.B = B
        G, H, T = (B.transpose() * A * B for A in (G, H, T))
        D = [R.transpose() * A * B for A in D]
        self.G, self.T = G, T

        # A, M_ij, K_ij, all symmetrised in i, j
        A = self.A = symmetric(block(H, 0, 0, N))
        pairs = [[None] * d for _ in range(d)]
        self.M, self.K = [row[:] for row in pairs], [row[:] for row in pairs]
        XDY = lambda j, i: arb_mat([[D[j][a, (1 + i) * N + b] for b in range(N)] for a in range(N)])
        for i in range(d):
            for j in range(d):
                M = symmetric(block(G, 1 + i, 1 + j, N))                      # sym in a, b is sym in i, j, since M_ji = M_ij'
                S = symmetric(block(H, 1 + i, 1 + j, N)) + 2 * symmetric(XDY(j, i) + XDY(i, j))
                self.M[i][j], self.K[i][j] = M, S - symmetric(M * A)          # sym(MA) = (MA + AM)/2

    # Theorem 1
    def quartic(self, P, Q):
        """Mean of Tr P(s) Q(s) for two forms: only s_i^2 s_j^2 has a mean, that is the index patterns iijj, ijij, ijji (and iiii once)."""
        out = arb(0)
        for i in range(self.d):
            out += self.mu4[i, i] * trace(P[i][i], Q[i][i])
            for j in range(self.d):
                if i != j:
                    out += self.mu4[i, j] * (trace(P[i][i], Q[j][j]) + trace(P[i][j], Q[i][j]) + trace(P[i][j], Q[j][i]))
        return out

    def quadratic(self, P):
        """Mean of P(s), an N x N matrix."""
        out = arb_mat(self.N, self.N)
        for i in range(self.d):
            out += P[i][i] * self.mu2[i]
        return out

    def energy(self, minus=None):
        """(level, second, fourth): <Tr H(k_0 + delta) P(delta)> is at most their sum."""
        second = self.N * sum((g * x for g, x in zip(self.metric, self.mu2)), arb(0)) + self.quadratic(self.K).trace()
        minus = negative(self.K) if minus is None else proven_negative(self.K, minus)
        return self.A.trace(), second, self.quartic(self.M, minus)

    # Theorem 2
    def square(self):
        """<Tr Q^2>."""
        return self.quartic(self.M, self.M)

    def remainder(self, t):
        """theta of (7), a bound of Tr (T + t)|R|."""
        need(t > 0, "t>0", "t > 0 fails")
        d, N, W = self.d, self.N, self.T + self.G * ball(t)
        QQ = arb_mat(N, N)                                                    # <Q^2>
        for i in range(d):
            QQ += self.M[i][i] * self.M[i][i] * self.mu4[i, i]
            for j in range(d):
                if i != j:
                    QQ += (self.M[i][i] * self.M[j][j] + self.M[i][j] * self.M[i][j] + self.M[i][j] * self.M[j][i]) * self.mu4[i, j]
        return trace(QQ, block(W, 0, 0, N)) + self.quartic(self.M, [[block(W, 1 + i, 1 + j, N) for j in range(d)] for i in range(d)])

    def matrix(self):
        """S with P_2 = X X' + <y y'> - X <Q> X' = Z S Z' for the columns Z that were given."""
        N, inner = self.N, arb_mat(self.B.nrows(), self.B.nrows())
        Q = self.quadratic(self.M)
        for a in range(N):
            for b in range(N):
                inner[a, b] = arb(int(a == b)) - Q[a, b]
            for i in range(self.d):
                inner[(1 + i) * N + a, (1 + i) * N + a] = self.mu2[i]
        return self.B * inner * self.B.transpose()


def off_diagonal(S, weights, G, T, t):
    """What is lost by taking sum_c weights[c] z_c z_c' for Z S Z': (sum |E_ab| |z_a|_(T+t) |z_b|_(T+t), sum |E_ab| |z_a| |z_b|) with E = S - diag(weights).
    The first bounds the norm of (T + t)^1/2 Z E Z' (T + t)^1/2 in the trace class, the second that of Z E Z'."""
    c, t = S.nrows(), ball(t)
    plain = [G[a, a].sqrt() for a in range(c)]
    heavy = [(T[a, a] + t * G[a, a]).sqrt() for a in range(c)]
    E = [[abs(S[a, b] - (ball(weights[a]) if a == b else 0)) for b in range(c)] for a in range(c)]
    return tuple(sum((E[a][b] * n[a] * n[b] for a in range(c) for b in range(c)), arb(0)) for n in (heavy, plain))
