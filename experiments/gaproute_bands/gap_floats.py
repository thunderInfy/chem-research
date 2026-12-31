"""Matrices with an error radius: a float64 matrix M and a number e, for every real matrix X with ||X - M||_F <= e.

Assumed of the machine:

(A1) IEEE binary64, rounding to nearest, gradual underflow (no flush to zero). One operation + - * / sqrt, in Python or for each entry in
     numpy, is correctly rounded, and nothing changes the precision silently.
(A2) A matrix product or a sum of K products is computed from the K products and K - 1 additions in some order, with or without fused
     operations (as conventional BLAS does; no Strassen). With U = 2^-53 (Higham, Accuracy and Stability of Numerical Algorithms, ch. 3) it
     then differs from the exact one by at most g(K) sum |a_i b_i| + K 2^-1074, g(K) = K U / (1 - K U), in any order, for K U <= 0.01.
(A3) math.fsum of floats >= 2^-901 returns at least (1 - 8 U) times the exact sum.
(A4) math.nextafter; arb(y) is exactly the float y; comparisons of balls are true only if they hold for all points.
(A5) numpy's integers and indices are right as long as nothing leaves int64 (tested where a user can choose the sizes).

numpy.linalg.cholesky, eigh and solve only make guesses.
"""
import math
from dataclasses import dataclass
from fractions import Fraction as Fr

import numpy as np
from flint import arb

U = 2.0**-53
TINY = 2.0**-900                                                            # see `up`
SAFE = 1 + 2.0**-40                                                         # see `up`


def up(x):
    """A float >= t for every real t >= 0 with

        x >= (1 - 2^-41) t - 2^-901.                                                                                                      (*)

    Proof. The product with SAFE and the sum with TINY are rounded, each by a factor >= 1 - U (a subnormal product: by at most 2^-1075). So the
    result is at least (1 - U)^2 ((1 + 2^-40) x + 2^-900) - 2^-1075, and with (*) at least
    (1 - U)^2 (1 + 2^-41 - 2^-81) t + (1 - U)^2 (2^-900 - (1 + 2^-40) 2^-901) - 2^-1075 >= t. QED

    (*) is a condition on how x was computed. It is NOT true for every short expression of numbers >= 0: for x = sqrt(y * y), y = 2^-600, the
    product is 0. It holds if t is a sum of a few products, each rounding costs a factor >= 1 - U, and what underflow loses is not made larger
    afterwards. Every use, with t and the reason ("few": at most 10 roundings; every norm() is >= 2^-451, by its last step):

    gamma        t = g(K). K U and 1 - K U are exact for K U <= 0.01; one division.
    norm, inside t = s + K 2^-1074, s >= 0 the computed sum of squares: (*) is K 2^-1074 <= 2^-901.
    norm, last   t = sqrt(s' / (1 - gamma)), s' >= 2^-901 the inner `up`: few, and nothing is subnormal.
    nearest      t = x, a float: no operation.
    Mat.balls, diagonal   t = a sum of results of `nearest`, all >= 2^-901: (A3).
    __add__      t = e + e' + U |M|: few; U |M| >= 2^-504.
    times        t = |y| e + r (|A| + e) + U |yA| + sqrt(entries) 2^-1075, the last for products that underflow: few; each lost at most 2^-1075.
    __matmul__   t = g |A||B| + |A| e' + e |B| + e e' + sqrt(entries) K 2^-1074: few; g |A||B| >= 2^-955 is normal, the others lose 2^-1075 each.
    positive     t = |R| + e: one addition.
    lemma7       t = e / 2 + n 2^-1075, halving an n x n matrix: exact but for underflow.
    gap.py       t = n r, for n x n entries each wrong by at most r >= 2^-901: one product."""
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
        return Mat(M, up(math.fsum(p[1] for row in pairs for p in row)))

    def __add__(self, other):
        """|fl(x + y) - (x + y)| <= U |fl(x + y)|; a subnormal sum is exact."""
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
