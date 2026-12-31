"""Matrices with an error radius: a float64 matrix M and a number e, for every real matrix X with ||X - M||_F <= e.

Assumed of the machine, and of nothing else in this file: IEEE binary64 with rounding to nearest, gradual underflow; numpy's sums and
products of one operation are correctly rounded; a matrix product or a sum of K terms is computed from the K products and K - 1 additions
in some order, with or without fused operations (as conventional BLAS does; no Strassen). Then with U = 2^-53 (Higham, Accuracy and Stability of Numerical Algorithms,
ch. 3) a computed sum of K products differs from the exact one by at most g(K) sum |a_i b_i| + K 2^-1074, g(K) = K U / (1 - K U), in any order.
numpy.linalg.cholesky, eigh and solve only make guesses.
"""
import math
from dataclasses import dataclass
from fractions import Fraction as Fr

import numpy as np
from flint import arb

U = 2.0**-53
TINY = 2.0**-900                                                            # added to every radius: far above any sum of underflows here
SAFE = 1 + 2.0**-40                                                         # above the rounding of the few operations on the radii


def up(x):
    """A float >= the exact value of an expression of at most 100 operations + * / sqrt on numbers >= 0 whose computed value is x: these change
    it by a factor of at least (1 - U)^100 > 1 / SAFE, and by underflows below TINY."""
    if not (math.isfinite(x) and x >= 0):
        raise ValueError("a radius that is not a number")
    return x * SAFE + TINY


def gamma(K):
    if K * U > 0.01:
        raise ValueError("a sum too long for its error bound")
    return up(K * U / (1 - K * U))


def norm(M):
    """>= the Frobenius norm: the computed sum s of squares has s >= (1 - g(K)) (sum) - K 2^-1074, K entries."""
    K = max(M.size, 1)
    x = M.ravel()
    return up(math.sqrt(up(float(x @ x)) / (1 - gamma(K))))


def above(x):
    """A float >= a ball or a fraction."""
    if isinstance(x, Fr):
        y = float(x)
        return y if Fr(y) >= x else math.nextafter(y, math.inf)
    y = float(x.upper())                                                     # rounded to nearest or toward 0
    while not arb(y) >= x:
        y = math.nextafter(y, math.inf)
    return y


def nearest(x):
    """(float, radius) of a ball."""
    y = float(x.mid())
    return y, up(above(abs(x - arb(y))))


@dataclass
class Mat:
    M: np.ndarray
    e: float = 0.0

    @staticmethod
    def balls(table):
        """From rows of balls (the root of the sum of the squared radii is at most their sum)."""
        pairs = [[nearest(x) for x in row] for row in table]
        M = np.array([[p[0] for p in row] for row in pairs])
        # fsum is correctly rounded
        return Mat(M, up(math.fsum(p[1] for row in pairs for p in row)))

    def __add__(self, other):
        """|fl(x + y) - (x + y)| <= U |fl(x + y)|."""
        M = self.M + other.M
        return Mat(M, up(self.e + other.e + U * norm(M)))

    def times(self, s):
        """The product with a ball s."""
        y, r = nearest(s)
        M = y * self.M
        return Mat(M, up(abs(y) * self.e + r * (norm(self.M) + self.e) + U * norm(M)))

    def __matmul__(self, other):
        """|| |A||B| ||_F <= ||A||_F ||B||_F, by Cauchy's inequality in every entry."""
        M = self.M @ other.M
        a, b = norm(self.M), norm(other.M)
        return Mat(M, up(gamma(self.M.shape[1]) * a * b + a * other.e + self.e * b + self.e * other.e))

    @property
    def T(self):
        return Mat(self.M.T, self.e)


def diagonal(balls):
    """The diagonal matrix of a list of balls."""
    pairs = [nearest(x) for x in balls]
    return Mat(np.diag([p[0] for p in pairs]), up(math.fsum(p[1] for p in pairs)))


def positive(F, shift):
    """A number > 0 below the lowest eigenvalue of every symmetric matrix in F, or None. shift is a free choice, > 0.

    Proof. L is a guess, any real matrix. F = shift + L L^T + R with ||R||_F <= the norm computed here, and L L^T >= 0, so
    F >= shift - ||R||_F. Only a symmetric F is asked for: its float matrix need not be symmetric, the radius covers it."""
    n = len(F.M)
    try:
        L = np.linalg.cholesky(F.M - shift * np.eye(n))
    except np.linalg.LinAlgError:
        return None
    if not np.isfinite(L).all():
        return None
    L = Mat(np.tril(L))
    P = L @ L.T
    R = F + Mat(-P.M, P.e) + Mat(np.diag(np.full(n, -shift)))
    rest = up(norm(R.M) + R.e)
    low = (shift - rest) * (1 - 2.0**-40)
    return low if low > 0 else None
