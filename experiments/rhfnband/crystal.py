"""What belongs to the lattice: exact metric A, operations with signs, forced zeros, N. Section 1 of notes/nband-zone.md.

Row vectors z on the primitive reciprocal vectors b_i, |K|^2 = z A z' in units of u. The imported code (rhfhcp, rhfblock) writes a
reciprocal vector as an integer triple G = n B; B is 1 for hcp and sc, and the usual matrix for fcc. All tests are made at run time, also for
the crystals of this file.
"""
from fractions import Fraction as Fr
from itertools import permutations, product as cartesian

import numpy as np


class NotProven(Exception):
    """A condition that is not proven. The message starts with its tag in conditions.md."""


def need(condition, tag, message):
    if not condition:
        raise NotProven(f"({tag}) {message}")


# --- exact 3 x 3 matrices -----------------------------------------------------------------------------------------------------------

def times(P, Q):
    return tuple(tuple(sum(a * b for a, b in zip(row, column)) for column in zip(*Q)) for row in P)


def turn(P):
    return tuple(zip(*P))


def det(P):
    (a, b, c), (d, e, f), (g, h, i) = P
    return a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g)


def inverse(P):
    (a, b, c), (d, e, f), (g, h, i) = P
    D = Fr(det(P))
    return tuple(tuple(x / D for x in row) for row in ((e * i - f * h, c * h - b * i, b * f - c * e),
                                                       (f * g - d * i, a * i - c * g, c * d - a * f),
                                                       (d * h - e * g, b * g - a * h, a * e - b * d)))


def form(z, A, w=None):
    """z A w'."""
    w = z if w is None else w
    return sum(z[i] * A[i][k] * w[k] for i in range(3) for k in range(3))


ONE = ((1, 0, 0), (0, 1, 0), (0, 0, 1))


def is_matrix(P):
    return type(P) is tuple and len(P) == 3 and all(type(row) is tuple and len(row) == 3 for row in P)


# --- the crystal ----------------------------------------------------------------------------------------------------------------------

class Crystal:
    """operations: (S, f) with f(G S) = (-1)^(f . G) f(G) for W, rho and every w, G and S in primitive coordinates."""

    def __init__(self, name, block, lattice, A, operations, B=ONE):
        self.name, self.block, self.lattice, self.B = name, block, lattice, B
        self.A = tuple(tuple(Fr(x) for x in row) for row in A)
        self.operations = tuple(operations)
        self.check_metric()
        self.check_group()
        self.check_signs()
        self.check_isometry()
        self.check_inversion()
        B_inverse = inverse(B)
        codes = [times(times(B_inverse, S), B) for S, _ in self.operations]
        need(all(Fr(x).denominator == 1 for M in codes for row in M for x in row), "group", "an operation does not act on the triples")
        self.codes = np.array([[[int(x) for x in row] for row in M] for M in codes], np.int64)
        self.signs = np.array([f for _, f in self.operations], np.int64)
        self.inverse = inverse(self.A)

    def check_metric(self):
        A = self.A
        need(is_matrix(A) and A == turn(A) and A[0][0] > 0 and A[0][0] * A[1][1] > A[0][1]**2 and det(A) > 0,
             "Z4d-A", "A is not a symmetric positive definite 3 x 3 matrix")

    def check_group(self):
        """A finite set closed under products that holds the identity and only invertible matrices is a group."""
        found = {S: f for S, f in self.operations}
        need(self.operations and all(is_matrix(S) and len(f) == 3 and all(type(x) is int for row in (*S, f) for x in row) for S, f in self.operations),
             "group", "an operation is not an integer matrix with an integer vector of signs")
        need(len(found) == len(self.operations), "group", "an operation is listed twice")
        need(all(det(S) in (1, -1) for S in found), "group", "an operation has a determinant other than +-1")
        need(ONE in found, "group", "the identity is not in the list")
        need(all(times(S, T) in found for S in found for T in found), "group", "the operations are not closed under products")

    def check_signs(self):
        """(Z4a). chi_g(G) = (-1)^(f.G) is a character by its form. chi_gh(G) = chi_g(G) chi_h(G S_g) for all G is f_gh = f_g + S_g f_h mod 2."""
        found = dict(self.operations)
        need(not any(x % 2 for x in found[ONE]), "Z4a", "the identity has a sign")
        for S, f in self.operations:
            for T, g in self.operations:
                need(all((found[times(S, T)][i] - f[i] - sum(S[i][k] * g[k] for k in range(3))) % 2 == 0 for i in range(3)),
                     "Z4a", "the signs do not obey the group law")

    def check_isometry(self):
        """(Z4d) for the very A of T_K and D_eps."""
        for S, _ in self.operations:
            need(times(times(S, self.A), turn(S)) == self.A, "Z4d", f"S A S' = A fails for S = {S}")

    def check_inversion(self):
        """x -> -x, without translation or phase, is an operation. So W_-G = W_G and rho_-G = rho_G: V is real and H real symmetric."""
        f = dict(self.operations).get(tuple(tuple(-x for x in row) for row in ONE))
        need(f is not None and not any(x % 2 for x in f), "even", "x -> -x without a sign is not among the operations: W_-G = W_G and rho_-G = rho_G are not proven")

    # - triples -

    def primitive(self, G):
        """Primitive coordinates of triples."""
        return self.lattice.coordinates(G)

    def norms(self, G):
        """|G|^2 of triples as (integers, denominator)."""
        n, d = self.primitive(G), np.lcm.reduce([x.denominator for row in self.A for x in row])
        A = np.array([[int(x * int(d)) for x in row] for row in self.A], np.int64)
        need(len(n) == 0 or 9 * int(abs(n).max())**2 * int(abs(A).max()) < 2**62, "Z4d-A", "|G|^2 may not fit into 64 bits")
        return np.einsum("ij,jk,ik->i", n, A, n), int(d)

    def kinetic(self, G, t, z):
        """The t = m^2 |K|^2 of the imported wave lists is z_K A z_K' with this A: T_K and D_eps belong to one metric. Returns z_K = Z/L."""
        j, m, L = self.point(z)
        Z = L * self.primitive(G) + np.array([int(x * L) for x in z], np.int64)
        d = int(np.lcm.reduce([x.denominator for row in self.A for x in row]))
        A = np.array([[int(x * d) for x in row] for row in self.A], np.int64)
        need(9 * int(abs(Z).max())**2 * int(abs(A).max()) * (m // L)**2 < 2**62, "Z4d-A", "|K|^2 may not fit into 64 bits")
        need((np.einsum("ij,jk,ik->i", Z, A, Z) * (m // L)**2 == d * t).all(), "Z4d-A", "T_K of the wave list is not z A z' with the A of the crystal")
        return Z, L

    def point(self, z):
        """(j, m, L) with k = j/m in triples, L the denominator of z and m = 12 L, so that 12 | m and 12 | j."""
        L = int(np.lcm.reduce([x.denominator for x in z]))
        return tuple(int(sum(12 * L * z[i] * self.B[i][k] for i in range(3))) for k in range(3)), 12 * L, L

    def symmetry(self, G):
        """For every triple: representative (the largest image in lexicographic order), sign, and whether the value 0 is forced."""
        if not len(G):
            return G, np.ones(0, np.int64), np.zeros(0, bool)
        images = np.stack([G @ M for M in self.codes])
        h = int(abs(images).max())
        key = ((images[..., 0] + h) * (2 * h + 1) + images[..., 1] + h) * (2 * h + 1) + images[..., 2] + h
        signs = 1 - 2 * ((self.primitive(G) @ self.signs.T) % 2).T
        best, rows = key.argmax(0), np.arange(len(G))
        zero = ((key == key[best, rows]) & (signs != signs[best, rows])).any(0)
        return images[best, rows], signs[best, rows], zero

    def symmetric(self, G, W, name="W"):
        """The integer table W on the triples G has every relation f(G S) = chi(G) f(G) exactly, and G is a union of orbits."""
        need(W.dtype in (np.int64, object) and W.ndim == 1 and all(type(x) is int for x in W.tolist()), "real-W", f"the coefficients of {name} are not real integers")
        h = int(abs(G @ self.codes).max()) if len(G) else 0
        code = lambda x: ((x[:, 0] + h) * (2 * h + 1) + x[:, 1] + h) * (2 * h + 1) + x[:, 2] + h
        keys = code(G)
        order = np.argsort(keys)
        need((np.diff(keys[order]) > 0).all(), "sym-W", f"a vector of {name} is listed twice")
        n = self.primitive(G)
        for M, f in zip(self.codes, self.signs):
            at = np.searchsorted(keys[order], code(G @ M)).clip(0, max(len(G) - 1, 0))
            need((keys[order][at] == code(G @ M)).all(), "sym-W", f"the vectors of {name} are not a union of orbits")
            need((W[order][at] == (1 - 2 * ((n @ f) % 2)) * W).all(), "sym-W", f"{name} does not have the symmetry")


# --- the three crystals -------------------------------------------------------------------------------------------------------------

FCC_B = ((-1, 1, 1), (1, -1, 1), (1, 1, -1))


def hcp():
    """Target: two atoms at +-(1/3, 2/3, 1/4), ideal c/a, u = 4 pi^2/a^2, 24 operations."""
    kp = LOADER.get("rhfhcp/kpoint.py")
    A = ((Fr(4, 3), Fr(2, 3), 0), (Fr(2, 3), Fr(4, 3), 0), (0, 0, Fr(3, 8)))
    operations = [(tuple(tuple(row) for row in S.tolist()), (0, 0, int(flip))) for S, flip in kp.GROUP]
    return Crystal("hcp", kp.block, kp.HCP, A, operations)


def cubic():
    """The 48 signed permutations."""
    out = []
    for p in permutations(range(3)):
        for s in cartesian((1, -1), repeat=3):
            out.append(tuple(tuple(s[i] * (p[i] == k) for k in range(3)) for i in range(3)))
    return out


def sc():
    block = LOADER.get("rhfblock/kpoint.py")
    return Crystal("sc", block, block.SC, ONE, [(S, (0, 0, 0)) for S in cubic()])


def fcc():
    block = LOADER.get("rhfblock/kpoint.py")
    back = inverse(FCC_B)
    operations = [(tuple(tuple(int(x) for x in row) for row in times(times(FCC_B, S), back)), (0, 0, 0)) for S in cubic()]
    return Crystal("fcc", block, block.FCC, times(FCC_B, turn(FCC_B)), operations, FCC_B)


CRYSTALS = {"hcp": hcp, "sc": sc, "fcc": fcc}
