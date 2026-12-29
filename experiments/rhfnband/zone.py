"""The zone: grid and orbits, directions, complete lists, box and aliasing, c_w, density, alpha, and the final sum.

Equations: notes/nband-zone.md. Everything is in scaled units (energies in u, wave vectors in sqrt(u)) and stays so until
`enclosure`. `up` and `down` give a rational bound of a ball on the side they name. Whatever is not marked is exact or a ball.
"""
from fractions import Fraction as Fr
from math import isqrt, lcm

import numpy as np
from flint import arb, ctx, fmpq

crystal = LOADER.get("crystal")
need, form, inverse, det = crystal.need, crystal.form, crystal.inverse, crystal.det
PREC, FINE, DENSITY_BITS = 128, 80, 60


# --- balls ----------------------------------------------------------------------------------------------------------------------------

def ball(x):
    if isinstance(x, arb):
        return x
    ctx.prec = PREC
    x = Fr(x)
    return arb(fmpq(x.numerator, x.denominator))


def up(x):
    """A rational number >= x, a multiple of 2^-80."""
    x = ball(x)
    need(x.is_finite(), "up", "a number is not finite")
    man, exp = x.upper().man_exp()
    x = Fr(int(man)) * Fr(2)**int(exp)
    return Fr(-((-x.numerator * 2**FINE) // x.denominator), 2**FINE)


def down(x):
    """A rational number <= x."""
    return -up(-ball(x))


def pi():
    ctx.prec = PREC
    return arb.pi()


def root(x):
    """Ball around sqrt(x); its upper end is above the root."""
    y = ball(x).sqrt()
    need(y.is_finite(), "up", "the root of a number that is not proven >= 0")
    return y


# --- covering radii ---------------------------------------------------------------------------------------------------------------------

def covering2(Q):
    """Square of a covering radius of the lattice with Gram matrix Q (z -> z Q z'), rational and an upper bound, exact for the first two forms.
    Hexagonal and a line: R^2 = (a^2/3) + c^2/4. fcc and bcc: known deep holes. Otherwise (Z5) with Gram-Schmidt."""
    (a, b, c), (_, d, e), (_, _, f) = Q
    if a == d and 2 * abs(b) == a and c == e == 0:
        return Fr(a) / 3 + Fr(f) / 4                                          # (Z6), (Z7), (Z8)
    if a == d == f and b == c == e == -Fr(a) / 3:
        return Fr(5 * a) / 12                                                 # l (3, -1, -1): bcc with cube edge 2 sqrt(l), radius^2 = 5/4 l
    if a == d == f and b == c == e == Fr(a) / 2:
        return Fr(a) / 2                                                      # l (2, 1, 1): fcc, half the cube edge, radius^2 = l
    first, second = Fr(a), Fr(d) - Fr(b)**2 / a
    return (first + second + det(Q) / (first * second)) / 4                   # (Z5)


# --- directions: (T1) to (T3) -----------------------------------------------------------------------------------------------------------

class Polytope:
    """Vertices (primitive coordinates, rational) and triangles that prove: every |eps| <= 1 is sum c_i v_i with three vertices of one
    triangle, c_i >= 0, sum c_i <= 1. The strip tests are made at `half`, the same rational vertices, one of each pair +-v of the list."""

    def __init__(self, vertices, triples, A):
        self.vertices = tuple(tuple(Fr(x) for x in v) for v in vertices)
        self.triples = tuple(tuple(t) for t in triples)
        need(len(self.triples) > 0, "T0", "the list of triples is empty")
        need(len(set(self.vertices)) == len(self.vertices), "T0", "a vertex is listed twice")
        need(all(len(t) == 3 and all(type(i) is int and 0 <= i < len(self.vertices) for i in t) for t in self.triples), "T0", "a triple is not three vertices of the list")
        need({i for t in self.triples for i in t} == set(range(len(self.vertices))), "T0", "a vertex is in no triple")
        edges = {(t[i], t[(i + 1) % 3]) for t in self.triples for i in range(3)}
        need(all((j, i) in edges for i, j in edges), "T1", "an edge has no triangle on its other side")
        for t in self.triples:
            P = tuple(self.vertices[i] for i in t)
            need(det(P) > 0, "T2", f"det <= 0 for the triple {t}")
            n = tuple(sum(row) for row in inverse(P))                         # P n = (1, 1, 1)'
            need(form(n, A) <= 1, "T3", f"n A n' > 1 for the triple {t}: the unit ball is not inside")
        known, self.half = set(), []
        for v in self.vertices:
            if tuple(-x for x in v) not in known:
                self.half.append(v)
                known.add(v)


# --- complete lists of lattice points -----------------------------------------------------------------------------------------------------

def _scaled(Q, z, bound):
    """Integers: (n + z) Q (n + z)' <= bound  <=>  (L n + Z) q (L n + Z)' <= top."""
    L = lcm(*(Fr(x).denominator for x in z))
    d = lcm(*(Fr(x).denominator for row in Q for x in row))
    q = [[int(x * d) for x in row] for row in Q]
    return L, [int(x * L) for x in z], q, (Fr(bound) * d * L * L).__floor__(), d


def count(Q, z, bound):
    """Number of n in Z^3 with (n + z) Q (n + z)' <= bound: for every n_1, n_2 an interval of n_3, by an integer square root."""
    L, Z, q, top, _ = _scaled(Q, z, bound)
    back, total = inverse(Q), 0
    reach = [isqrt((Fr(bound) * back[i][i]).__floor__()) + 2 + abs(Z[i]) // L for i in range(2)]
    for n1 in range(-reach[0], reach[0] + 1):
        x = L * n1 + Z[0]
        for n2 in range(-reach[1], reach[1] + 1):
            y = L * n2 + Z[1]
            b, c = q[0][2] * x + q[1][2] * y, q[0][0] * x * x + 2 * q[0][1] * x * y + q[1][1] * y * y
            D = b * b - q[2][2] * (c - top)                                   # (q33 w + b)^2 <= D for w = L n_3 + Z_3
            if D >= 0:
                s, step, off = isqrt(D), q[2][2] * L, q[2][2] * Z[2] + b
                total += (s - off) // step + (s + off) // step + 1
    return total


def points(Q, z, bound):
    """All n with (n + z) Q (n + z)' <= bound: int64 rows n, integers p and a denominator with value p/denominator. Proven complete."""
    need(bound >= 0, "count-K", "a negative radius")
    L, Z, q, top, d = _scaled(Q, z, bound)
    back = inverse(Q)
    r = [np.arange(-k, k + 1) for k in (isqrt((Fr(bound) * back[i][i]).__floor__()) + 1 + abs(Z[i]) // L for i in range(3))]
    n = np.stack(np.meshgrid(*r, indexing="ij"), -1).reshape(-1, 3)
    w = L * n + np.array(Z)
    need(9 * int(abs(w).max())**2 * max(abs(x) for row in q for x in row) < 2**62, "count-K", "a square may not fit into 64 bits")
    p = np.einsum("ij,jk,ik->i", w, np.array(q, np.int64), w)
    keep = p <= top
    n, p = n[keep], p[keep]
    complete(Q, z, bound, n, p, d * L * L)
    return n, p, d * L * L


def complete(Q, z, bound, n, p, denominator, tag="count-K"):
    """The list has every point once, with its right square, and as many as `count` says."""
    L, Z, q, top, d = _scaled(Q, z, bound)
    need(len(np.unique(n, axis=0)) == len(n), tag, "a vector is in the list twice")
    w = L * n + np.array(Z)
    need(denominator == d * L * L and (np.einsum("ij,jk,ik->i", w, np.array(q, np.int64), w) == p).all() and (p <= top).all(), tag, "a wrong vector in the list")
    need(len(n) == count(Q, z, bound), tag, "the list of lattice vectors is not complete")


# --- the grid: (A0) ---------------------------------------------------------------------------------------------------------------------

class Grid:
    """k = (n_i + d_i)/m_i. The one place where m is kept: points, h, c_m, V_m and Lambda_m are all computed from it."""

    def __init__(self, crystal_, m, d=(0, 0, 0)):
        self.crystal, self.m, self.d = crystal_, tuple(m), tuple(d)
        need(len(self.m) == 3 and all(type(x) is int and x >= 1 for x in self.m), "grid+", "m must be three integers >= 1")
        need(len(self.d) == 3 and all(type(x) in (int, Fr) for x in self.d), "grid+", "the shift must be rational")
        self.shift = tuple(Fr(x) / k for x, k in zip(self.d, self.m))
        for S, _ in crystal_.operations:
            need(all(Fr(S[i][k] * self.m[k], self.m[i]).denominator == 1 for i in range(3) for k in range(3)), "Z4b", f"Lambda S = Lambda fails for S = {S}")
            moved = [sum(self.shift[i] * S[i][k] for i in range(3)) - self.shift[k] for k in range(3)]
            need(all((x * k).denominator == 1 for x, k in zip(moved, self.m)), "Z4b", f"d S - d is not in the grid for S = {S}; for hcp this is (Z4c)")
        A, back = crystal_.A, crystal_.inverse
        self.total = self.m[0] * self.m[1] * self.m[2]
        self.h2 = covering2(tuple(tuple(A[i][k] / (self.m[i] * self.m[k]) for k in range(3)) for i in range(3)))                        # (Z7)
        self.h = up(root(self.h2))
        self.dual = tuple(tuple(back[i][k] * self.m[i] * self.m[k] for k in range(3)) for i in range(3))                                # |R|^2 = 4 pi^2 n dual n'
        self.c_m = 2 * pi() * root(covering2(self.dual))                                                                               # (Z8), a ball
        self.V_m = (2 * pi())**3 * self.total / root(det(A))                                                                           # (Z21), a ball
        self.V_r, self.c = root(det(A)), root(covering2(A))                                                                            # cell and covering radius of Lambda*

    def z(self, n):
        return tuple((Fr(x) + s) / k for x, s, k in zip(n, self.d, self.m))

    def images(self, n):
        """The distinct points of the grid, modulo Lambda*, in the orbit of n."""
        z, out = self.z(n), set()
        for S, _ in self.crystal.operations:
            y = [sum(z[i] * S[i][k] for i in range(3)) * self.m[k] - self.d[k] for k in range(3)]
            need(all(Fr(x).denominator == 1 for x in y), "orbit-1", f"an image of {n} is not in the grid")
            out.add(tuple(int(x) % k for x, k in zip(y, self.m)))
        return out

    def orbits(self, listed):
        """listed: [(n, weight)]. Disjoint orbits, weight = number of distinct images, all of the grid."""
        seen = set()
        for n, weight in listed:
            need(len(n) == 3 and all(type(x) is int for x in n), "orbit-1", "a point needs three integers")
            images = self.images(n)
            need(not images & seen, "orbit-2", f"the orbit of {n} is counted twice")
            need(weight == len(images), "orbit-3", f"the weight of {n} is {weight}, the orbit has {len(images)} points")
            seen |= images
        need(len(seen) == self.total, "orbit-4", f"{len(seen)} of {self.total} points of the grid are covered: an orbit is missing")
        return [(tuple(n), int(weight)) for n, weight in listed]

    def find(self):
        """The orbits, for whoever writes a certificate."""
        seen, out = set(), []
        for n in np.ndindex(*self.m):
            if n not in seen:
                images = self.images(n)
                seen |= images
                out.append((tuple(int(x) for x in n), len(images)))
        return out


# --- box and aliasing: (Z17) to (Z21) -----------------------------------------------------------------------------------------------------

def box(h, a, b, mu, eta, rel, t):
    """R_box of (Z17), a ball that contains a valid upper bound: half the diagonal. h and b upper bounds, a T - b <= H."""
    left = Fr(a) - Fr(rel)                                                    # a'
    need(left > 0, "Z17", "a - rel > 0 fails")
    need(rel >= 0 and h > 0, "rel", "rel >= 0 or h > 0 fails")
    M = Fr(mu) + Fr(b)
    under = h * h + left * (M + eta * eta + rel * t)
    need(under >= 0, "Z17", "mu lies below the box")
    R1 = (ball(h) + root(under)) / ball(left)
    imaginary = 2 * ball(eta) * R1 + 2 * ball(h * eta) + ball(rel) * (R1 * R1 + ball(t))
    width = M + eta * eta + rel * t + h * h / left                            # Re from -b - eta^2 - rel t - h^2/a' to mu
    need(width >= 0, "Z17", "mu lies below the box")
    return root(ball(width)**2 / 4 + imaginary * imaginary)


def lattice_sum(grid, eta, reach, listed=None):
    """S(eta) = sum over 0 != R in Lambda_m of e^(-eta |R|): all n with n dual n' <= reach, then the tail (Z20) beyond r = 2 pi sqrt(reach)."""
    need(eta > 0, "eta>0", "eta > 0 fails")
    n, p, d = points(grid.dual, (0, 0, 0), reach) if listed is None else listed
    complete(grid.dual, (0, 0, 0), reach, n, p, d, "count-R")
    total = arb(0)
    values, times = np.unique(p, return_counts=True)
    for x, k in zip(values.tolist(), times.tolist()):
        if x:
            total += k * (-ball(eta) * 2 * pi() * root(Fr(x, d))).exp()
    r, e = 2 * pi() * root(reach), ball(eta)
    rho = r - grid.c_m
    need(rho >= 0, "Z20", "r >= c_m fails: the list of R is too short")
    return total + 4 * pi() / grid.V_m * (e * (grid.c_m - rho)).exp() * (rho * rho / e + 2 * rho / e**2 + 2 / e**3)


def aliasing(grid, N, pair, mu, eta, reach, rel=0, t=1, c_w=None):
    """A_f of (Z18) for c_w = None (rel = 0), else B of (Z19). One eta for the box and the sum, one rel and t. pair = (a, b). Rounded up."""
    if c_w is None:
        need(rel == 0, "Z18", "the energy has rel = 0")
        return up(N * box(grid.h, *pair, mu, eta, Fr(0), Fr(1)) * lattice_sum(grid, eta, reach))
    need(rel > 0, "Z19", "rel > 0 fails")
    need(t > 0 and c_w > 0, "t>0", "t > 0 and c_w > 0 fail")
    return up(ball(c_w) / ball(rel) * N * box(grid.h, *pair, mu, eta, rel, t) * lattice_sum(grid, eta, reach))


# --- c_w: (Z22) to (Z24) --------------------------------------------------------------------------------------------------------------------

def short(crystal_, g0, taken=None):
    """The list of (Z24): triples and |G|^2 of one of each pair +-G with 0 < |G|^2 < g0 that is not a forced zero. `taken`: a list to test."""
    n, p, d = points(crystal_.A, (0, 0, 0), g0)
    n, p = n[(p > 0) & (p < g0 * d)], p[(p > 0) & (p < g0 * d)]
    G = n @ np.array(crystal_.B, np.int64)
    zero = crystal_.symmetry(G)[2] if len(G) else np.zeros(0, bool)
    wanted = {tuple(x): Fr(y, d) for x, y, z in zip(n.tolist(), p.tolist(), zero) if not z}
    chosen = [x for x in wanted if x > tuple(-i for i in x)] if taken is None else taken
    both = {tuple(s * i for i in x) for x in chosen for s in (1, -1)}
    need(both == set(wanted), "Z24-0", f"a vector with 0 < |G|^2 < {g0} is missing in the list, or one does not belong there")
    return [(x, wanted[x]) for x in chosen]


def pair_sum(p, p_moved, D, t):
    """Upper bound of sum 1/((T + t)(T' + t)), T = p/D, by integers floor(2^26 t/(T + t)) + 1."""
    a, b = Fr(t).numerator, Fr(t).denominator
    need(a * D * 2**26 < 2**62 and b * max(int(p.max()), int(p_moved.max())) + a * D < 2**62, "Z24", "t has too many digits for 64 bits")
    x, y = (2**26 * a * D // (b * v + a * D) + 1 for v in (p, p_moved))
    total = sum(int((x[i:i + 1024] * y[i:i + 1024]).sum()) for i in range(0, len(x), 1024))                                           # each product <= (2^26 + 1)^2
    return Fr(total, 2**52) / Fr(t)**2


def weight(grid, n, t, g0, r2, kappa, claims=None):
    """c_k of (Z24) at the grid point n for each t in the list, rounded up; the sums run over |K|^2 <= r2. claims: {t: c_w} to prove."""
    C, z = grid.crystal, grid.z(n)
    need(all(x > 0 for x in t), "t>0", "t > 0 fails")
    need(g0 > 0, "Z24-0", "g_0 > 0 fails")
    G = short(C, g0)
    waves, p, D = points(C.A, z, r2)
    L, r, c, factor = _scaled(C.A, z, r2)[0], root(r2), grid.c, 4 * pi() / grid.V_r
    d = D // L**2
    A = np.array([[int(x * d) for x in row] for row in C.A], np.int64)
    w = L * waves + np.array([int(x * L) for x in z])
    best = {x: arb(0) for x in t}
    for vector, square in [((0, 0, 0), None), *G]:
        length = root(square or 0)
        s = r - 2 * c - length
        need(s > 0, "Z23", f"s > 0 fails for G = {vector}: the radius of the sum over K is too small")
        c1 = c + length
        tail = factor * (1 / s + c1 / s**2 + c1**2 / (3 * s**3))
        moved = w + L * np.array(vector)
        q = np.einsum("ij,jk,ik->i", moved, A, moved)
        for x in t:
            value = (ball(pair_sum(p, q, D, x)) + tail) / ball(g0 if square is None else square)
            best[x] = best[x].max(value)
    out = {x: up(root(ball(kappa) * y)) for x, y in best.items()}
    for x, bound in (claims or {}).items():
        need(x in out, "t-4", f"no c_w was computed at t = {x}")
        need(out[x] <= bound, "Z24", f"c_k <= c_w fails at k = {n}, t = {float(x):.6g}: {float(out[x]):.8g} > {float(bound):.8g}")
    return out


def claim(claims, t):
    """The claimed c_w at THIS t."""
    need(t in claims, "t-4", f"no c_w is claimed at t = {t}")
    need(claims[t] > 0, "t-4", "a c_w must be > 0")
    return claims[t]


# --- section 4 -----------------------------------------------------------------------------------------------------------------------------

def alpha(l, ubar, U, nu, pair, t, c_w):
    """alpha_k of (Z12), rounded up. `middle` is the mu' of section 4; the mu of the strip is another number and does not enter."""
    a, b = pair
    need(0 < a < 1, "a<1", "0 < a < 1 fails for the pair of section 4")
    need(t > 0, "t>0", "t > 0 fails")
    g, middle = (Fr(nu) - Fr(U)) / 2, (Fr(nu) + Fr(U)) / 2
    need(g > 0, "g>0", "U < nu fails")
    e = Fr(ubar) - Fr(l)
    need(e >= 0, "e>=0", f"ubar < l, by {float(-e):.3g}: two proven numbers contradict each other")
    M = middle + b
    beta, tau_o = ((g + M) / a + t) / g, (M - g) / a + t
    need(beta >= 0 and tau_o >= 0, "Z12", "beta or tau_o is negative")
    return up(2 * ball(c_w) * (ball(beta * e) + 2 * root(beta * tau_o * e)))


# --- the density: (Z9) to (Z11) ------------------------------------------------------------------------------------------------------------

class Cutoff:
    """The set S of (Z11): all G with |G|^2 <= cut, without 0, in orbits. A ball is a union of whole orbits because S A S' = A."""

    def __init__(self, crystal_, cut, rho):
        self.crystal, self.cut = crystal_, Fr(cut)
        n, p, d = points(crystal_.A, (0, 0, 0), cut)
        keep = p > 0
        self.G = n[keep] @ np.array(crystal_.B, np.int64)
        self.rep, self.sign, zero = crystal_.symmetry(self.G)
        orbits, first, self.orbit, self.sizes = np.unique(self.rep, axis=0, return_index=True, return_inverse=True, return_counts=True)
        self.orbit, self.zero = self.orbit.ravel(), zero[first]
        self.orbits = [tuple(x) for x in orbits.tolist()]
        self.norm = [Fr(int(x), d) for x in p[keep][first]]
        place = {G: i for i, G in enumerate(self.orbits)}
        need(all(G in place for G in rho), "Z11-S", "a coefficient of rho is outside the set S, or not at a representative")
        need(all(not self.zero[place[G]] for G in rho), "sym-W", "rho has a coefficient at a forced zero")
        self.rho = [Fr(rho.get(G, 0)) for G in self.orbits]
        self.inverse_sum = sum((int(s) / x for s, x in zip(self.sizes, self.norm)), Fr(0))                                             # sum over S of 1/|G|^2

    def square(self, values):
        """sum over G in S of |f_G|^2/|G|^2 for one value per orbit."""
        return sum((int(s) * Fr(v)**2 / x for s, v, x in zip(self.sizes, values, self.norm)), Fr(0))

    def fold(self, at, values):
        """Mean over ALL operations with their signs, of values given on S: one Fraction per orbit, 0 at the forced zeros."""
        total = np.zeros(len(self.orbits), object)
        np.add.at(total, self.orbit[at], self.sign[at] * values)
        return [Fr(0) if z else Fr(int(x), int(s)) for x, s, z in zip(total, self.sizes, self.zero)]


def columns(X, N, waves):
    need(X.dtype == np.int64 and X.ndim == 2, "X-N", "X must be a real integer array")
    need(X.shape == (len(waves), N), "X-N", f"X needs N = {N} columns on the waves of its list")
    need(-2**40 < int(X.min(initial=0)) and int(X.max(initial=0)) < 2**40, "X-N", "an entry of X is too large")
    return X


def locate(G, wanted):
    """Positions in G (distinct triples) of the triples `wanted`, -1 where there is none."""
    if not len(G):
        return np.full(len(wanted), -1)
    h = max(int(abs(G).max(initial=0)), int(abs(wanted).max(initial=0)))
    code = lambda x: ((x[:, 0] + h) * (2 * h + 1) + x[:, 1] + h) * (2 * h + 1) + x[:, 2] + h
    keys = code(G)
    order = np.argsort(keys)
    at = np.searchsorted(keys[order], code(wanted)).clip(0, len(G) - 1)
    return np.where(keys[order][at] == code(wanted), order[at], -1)


def check_inverse(C, Gamma):
    n = len(Gamma)
    need([[sum(C[i][s] * Gamma[s][k] for s in range(n)) for k in range(n)] for i in range(n)] == [[int(i == k) for k in range(n)] for i in range(n)],
         "inverse", "C Gamma = 1 fails")


def density(cutoff, block, G, X, C, pot):
    """rho~ of (Z9) by the N(N+1)/2 convolutions (Z10), for the columns X (integers, any length) and C = (X'X)^-1.

    Returns `values`, one integer per orbit in units of 2^-60 (folded over the operations, then rounded to nearest), `far` >= sum over G not
    in S of |rho~_G|^2/|G|^2 with the sum over i, j inside the square, and P = X' W X in units of 2^-WBITS, exactly, from the same convolutions."""
    N, lattice = X.shape[1], cutoff.crystal.lattice
    Gamma = block.gram(X.astype(object), X.astype(object))
    check_inverse(C, Gamma)
    scale = lcm(*(Fr(x).denominator for row in C for x in row))
    parts, P = [], [[0] * N for _ in range(N)]
    for i in range(N):
        for k in range(i, N):
            D, c = block.convolve(lattice, G, X[:, i], -G, X[:, k])           # c_ik(D) = sum_K x_i(K + D) x_k(K)
            at = locate(D, pot.G)
            P[i][k] = P[k][i] = int((c[at[at >= 0]] * pot.W[at >= 0].astype(object)).sum())
            f = 2 * int(C[i][k] * scale)
            parts.append((D, f * c))
            if i != k:
                parts.append((-D, f * c))
    D = np.unique(np.concatenate([x for x, _ in parts]), axis=0)              # every difference of two waves that has a value
    total = np.zeros(len(D), object)
    for x, c in parts:
        np.add.at(total, locate(D, x), c)                                     # the sum over i, j, before any square
    zero = (D == 0).all(1)
    need(int(total[zero].sum()) == 2 * N * scale, "X-N", "rho~_0 = 2 N fails")
    at = locate(cutoff.G, D)
    inside = at >= 0
    values = [round(x * 2**DENSITY_BITS / scale) for x in cutoff.fold(at[inside], total[inside])]
    outside = ~inside & ~zero
    norms, d = cutoff.crystal.norms(D[outside])
    x = [-(-abs(int(v)) * 2**DENSITY_BITS // scale) for v in total[outside]]  # up
    far = sum(-(-v * v * d // p) for v, p in zip(x, norms.tolist()))          # up
    return {"values": values, "far": Fr(far, 4**DENSITY_BITS), "P": P, "Gamma": Gamma, "outside": int(outside.sum())}


def distance(cutoff, mean, F, kappa, rounded=True):
    """Upper bound of |rho~ - rho| in the norm of D (Z11). mean: averaged values, one Fraction per orbit; F = <F_k>, an upper bound.
    2^-61 is the error of a coefficient rounded to nearest at every k, and of any mean of such coefficients."""
    near = ball(kappa) * ball(cutoff.square([x - y for x, y in zip(mean, cutoff.rho)]))
    out = root(near + ball(F)**2)
    return up(out + root(ball(kappa) * ball(cutoff.inverse_sum)) / 2**(DENSITY_BITS + 1)) if rounded else up(out)


# --- (Z27) ----------------------------------------------------------------------------------------------------------------------------------

def self_energy(cutoff, kappa):
    """D(rho, rho), a ball, scaled."""
    return ball(kappa) * ball(cutoff.square(cutoff.rho))


def enclosure(N, l, ubar, A_f, D, tau, error, alpha_, B, unit):
    """(Z27) for E_inf in Ry per cell. l lower, ubar, A_f, tau, error = |rho~ - rho|, alpha, B upper bounds, scaled; D a ball or a pair of bounds."""
    low, high = (down(D), up(D)) if isinstance(D, arb) else D
    need(low <= high, "D-side", "the bounds of D are exchanged")
    lower = 2 * Fr(l) - 2 * A_f - high / 2 - 2 * N * tau                      # D from above
    upper = 2 * Fr(ubar) + 2 * A_f - low / 2 + (error + alpha_ + 2 * B)**2 / 2 + 2 * N * tau                                          # D from below
    need(lower <= upper, "e>=0", "the enclosure is empty: two proven numbers contradict each other")
    return down(ball(lower) * unit), up(ball(upper) * unit)
