# /// script
# requires-python = ">=3.11"
# dependencies = ["numpy==2.5.5"]
# ///
"""The averages over one cell of the k-grid of notes/explicit-trial-state.md, in floating point and for any dimension d and
any number of bands N. Nothing here is certified: it is the formula of the note, evaluated to see how large the terms are.

At a grid point k0 the state at k0 + s, s in the cell C, is the projector on the columns of  U(s) = X + sum_j s_j Y[j].
Energies are in the unit of H and s in the unit in which H(k0 + s) = H0 + 2 s.D + s^2, that is sqrt(energy)."""

from fractions import Fraction as F
from itertools import product
from math import comb, factorial

import numpy as np


# --- moments of the cells: mean of s_i s_j and of s_i s_j s_k s_l ------------------------------------------------------

def simplex(powers, dim):
    """Integral of x^powers over |x_1| + ... + |x_dim| <= 1, all powers even."""
    c = F(2**dim, factorial(sum(powers) + dim))
    for p in powers:
        c *= factorial(p)
    return c


def octahedron(powers):
    """Exact mean of x^powers over the truncated octahedron |x_i| <= 1, |x|+|y|+|z| <= 3/2, the cell of the lattice of the
    integer triples that are all even or all odd (volume 4). An octahedron minus six pyramids."""
    if any(p % 2 for p in powers):
        return F(0)
    total = simplex(powers, 3) * F(3, 2) ** (sum(powers) + 3)
    for i, p in enumerate(powers):                      # pyramid x_i = 3/2 - u, 0 <= u <= 1/2, |x_j| + |x_k| <= u
        rest = [r for j, r in enumerate(powers) if j != i]
        n = sum(rest) + 2
        total -= 2 * simplex(rest, 2) * sum(comb(p, q) * F(3, 2) ** (p - q) * (-1) ** q * F(1, 2) ** (n + q + 1) / (n + q + 1)
                                            for q in range(p + 1))
    return total / 4


def hexagon(powers):
    """Exact mean of x^p y^q, p + q <= 4, over a regular hexagon of side 1. Up to degree 5 it is that of a rotation-invariant law."""
    p, q = powers
    if p % 2 or q % 2:
        return F(0)
    return {0: F(1), 2: F(5, 24), 4: F(7, 30) * (F(3, 8) if 4 in (p, q) else F(1, 8))}[p + q]


def tensors(mean, d):
    """(mu2, mu4) from the function mean(powers)."""
    def table(rank):
        return np.array([float(mean([ix.count(j) for j in range(d)])) for ix in product(range(d), repeat=rank)]).reshape((d,) * rank)
    return table(2), table(4)


def segment(h):
    """[-h, h]."""
    return np.array([[h**2 / 3]]), np.array([[[[h**4 / 5]]]])


def fcc_cell(m, unit):
    """Cell of the m-grid of an fcc crystal; unit = (2 pi/a)^2."""
    a, b = tensors(octahedron, 3)
    return a * unit / m**2, b * unit**2 / m**4


def prism_cell(side2, height):
    """Hexagonal prism: side squared of the hexagon, and full height along z."""
    def mean(p):
        if p[2] % 2:
            return 0.0
        return float(hexagon(p[:2])) * side2 ** ((p[0] + p[1]) / 2) * (height / 2) ** p[2] / (p[2] + 1)
    return tensors(mean, 3)


# --- one grid point ----------------------------------------------------------------------------------------------------

def orthonormal(X, Y):
    """The same family of spaces with X'X = 1 and X'Y_j = 0 (the second changes the family, which is ours to choose)."""
    w, V = np.linalg.eigh(X.conj().T @ X)
    R = V / np.sqrt(w) @ V.conj().T
    X = X @ R
    return X, np.array([y @ R - X @ (X.conj().T @ (y @ R)) for y in Y])


def forms(X, Y, HX, HY, Dp):
    """A, M_ij, K_ij of the note. Dp[j] is the diagonal of D_j, HX = H0 X, HY[j] = H0 Y_j."""
    d = len(Y)
    herm = lambda B: (B + B.conj().T) / 2
    A = herm(X.conj().T @ HX)
    M = np.array([[Y[i].conj().T @ Y[j] for j in range(d)] for i in range(d)])
    L = np.array([[X.conj().T @ (Dp[j][:, None] * Y[i]) for j in range(d)] for i in range(d)])       # X' D_j Y_i
    S = np.array([[Y[i].conj().T @ HY[j] for j in range(d)] for i in range(d)]) + 2 * (L + L.conj().transpose(0, 1, 3, 2))
    M, S = ((B + B.transpose(1, 0, 2, 3)) / 2 for B in (M, S))                                       # only s_i s_j B_ij is used
    K = np.array([[herm(S[i, j]) - herm(M[i, j] @ A) for j in range(d)] for i in range(d)])
    return A, M, K


def negative(K):
    """A form K_- >= 0 with K + K_- >= 0, as blocks K_-[i, j] (N x N): the negative part of the dN x dN matrix."""
    d, _, N, _ = K.shape
    w, V = np.linalg.eigh(K.transpose(0, 2, 1, 3).reshape(d * N, d * N))
    return ((V * np.maximum(-w, 0)) @ V.conj().T).reshape(d, N, d, N).transpose(0, 2, 1, 3)


def quartic(mu4, P, Q):
    """Mean of Tr P(s) Q(s) for two quadratic forms."""
    return np.einsum("ijkl,ijab,klba->", mu4, P, Q).real


def energy(A, M, K, mu2, mu4):
    """(level, second, fourth): the mean of Tr H(k0 + s) P(s) over the cell is at most their sum."""
    second = len(A) * np.trace(mu2) + np.einsum("ij,ijaa->", mu2, K).real
    return np.trace(A).real, second, quartic(mu4, M, negative(K))


def remainder(X, Y, M, T, t, mu4):
    """A bound of Tr (T + t)|R| for the part R of the mean projector that the second order leaves out. Times 2 c_w it bounds
    the Coulomb norm of its density."""
    d, w = len(Y), (T + t)[:, None]
    tx = X.conj().T @ (w * X)
    ty = np.array([[Y[i].conj().T @ (w * Y[j]) for j in range(d)] for i in range(d)])
    return np.einsum("ijkl,ijab,klbc,ca->", mu4, M, M, tx).real + quartic(mu4, M, ty)


def matrix(X, Y, M, mu2):
    """The second-order one-body matrix  X X' + mean(y y') - X mean(Q) X'  (small bases and tests)."""
    Q = np.einsum("ij,ijab->ab", mu2, M)
    return X @ X.conj().T + np.einsum("ij,iab,jcb->ac", mu2, Y, Y.conj()) - X @ Q @ X.conj().T


# --- the state itself, for tests ---------------------------------------------------------------------------------------

def true_values(H0, Dp, X, Y, s):
    """(Tr H(k0 + s) P(s), P(s)) without any expansion."""
    U = X + np.einsum("j,jab->ab", s, Y)
    H = H0 + np.diag(2 * np.einsum("j,ja->a", s, Dp) + s @ s)
    P = U @ np.linalg.solve(U.conj().T @ U, U.conj().T)
    return np.einsum("ab,ba->", H, P).real, P


def correctors(H0, Dp, N, order=1):
    """X = the N lowest eigenvectors, and Y_jb = -2 (H0 - e_b)^+ D_j x_b outside X, dense. Y = 0 at order 0."""
    e, V = np.linalg.eigh(H0)
    X, W = V[:, :N], V[:, N:]
    Y = np.zeros((len(Dp),) + X.shape, X.dtype)
    if order:
        for j, D in enumerate(Dp):
            Y[j] = -2 * W @ ((W.conj().T @ (D[:, None] * X)) / (e[N:, None] - e[None, :N]))
    return X, Y
