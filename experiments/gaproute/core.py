"""The trusted arithmetic of the gap route: integers (numpy int64, Python, FLINT) and balls (python-flint). Theory: notes/gap-route.md.

Nothing here is shared with experiments/rhf*/ or experiments/onestate/. Numbers of numpy's floating-point linear algebra are used in two
ways only: matrix products of integers so small that every partial sum is an exact float64 (gram: this bound is the proof, for ordinary
binary64 dot products; the test modulo 2^64 after it is a safeguard only); and guesses that are then verified in balls (check.positive).

Fixed-width integers: numpy's int64 wraps without a word, and -(-2^63) = -2^63 = abs(-2^63). So sizes are taken with largest(), never
with np.abs, and every array that is negated, shifted or summed has a bound tested before.
"""
import itertools
import math
import os

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

from dataclasses import dataclass  # noqa: E402
from fractions import Fraction as Fr  # noqa: E402

import numpy as np  # noqa: E402
from flint import arb, arb_mat, ctx, fmpq, fmpz  # noqa: E402

ctx.prec = 128
C1, C2, RLOC, ZION = Fr("-9.11202340"), Fr("1.69836797"), Fr("0.2"), 2
U_BITS, V_BITS, W_BITS = 34, 56, 58        # columns, v and v*column are integers times 2^-bits
SLOT = 96                                  # bits for one coefficient in a Kronecker product
LIMB, CHUNK = 21, 8192                     # 2 (LIMB - 1) + log2 CHUNK = 53


class Bad(Exception):
    """The certificate does not pass. Nothing is proved."""


def need(condition, text):
    if not bool(condition):
        raise Bad(text)


def largest(x):
    """max |x| of an integer array as a Python integer; 0 if empty. Right for -2^63 too, where np.abs is not."""
    return max(int(x.max()), -int(x.min())) if x.size else 0


def ball(x):
    """A fraction or an integer as a ball."""
    return arb(fmpq(x.numerator, x.denominator)) if isinstance(x, Fr) else arb(x)


def half_power(bits):
    return arb(2)**(-bits)


def upper(x):
    """An exact number >= |x|. Squares of balls around 0 are written x * x: x**2 can be nan in FLINT."""
    need(x.is_finite(), "not a number")
    return x.abs_upper()


# --- crystals ---------------------------------------------------------------------------------------------------------------------------

@dataclass(frozen=True)
class Crystal:
    """|G|^2 = kappa g M g^T for integers g, kappa = pi^2 kappa_pi2. Points k have reduced coordinates xi: k = xi B. A wedge is a tuple
    of vertices: O, A, B, C of a tetrahedron, or O, A, B of a triangle, to be multiplied with the segment from 0 to top."""
    name: str
    atoms: int
    omega: Fr
    kappa_pi2: Fr
    metric: tuple
    twelfths: tuple          # the structure factor is sum over the atoms of cos(2 pi (twelfths . g) / 12)
    wedges: tuple
    top: tuple | None

    @property
    def kappa(self):
        return ball(self.kappa_pi2) * arb.pi()**2

    @property
    def m(self):
        return np.array(self.metric, dtype=np.int64)


def from_cube(x, y, z):
    """Reduced coordinates of the point (x, y, z) 2 pi / 7.4 for B = (2 pi / 7.4) ((-1, 1, 1), (1, -1, 1), (1, 1, -1))."""
    x, y, z = Fr(x), Fr(y), Fr(z)
    return ((y + z) / 2, (x + z) / 2, (x + y) / 2)


ORIGIN = (Fr(0),) * 3
_X, _W, _L, _K, _U = (from_cube(*p) for p in ((1, 0, 0), (1, "1/2", 0), ("1/2",) * 3, ("3/4", "3/4", 0), (1, "1/4", "1/4")))
FCC = Crystal("fcc", 1, Fr("101.306"), 4 / Fr("54.76"), ((3, -1, -1), (-1, 3, -1), (-1, -1, 3)), (0, 0, 0),
              ((ORIGIN, _L, _K, _W), (ORIGIN, _L, _U, _W), (ORIGIN, _X, _U, _W)), None)
HCP = Crystal("hcp", 2, Fr("202.612"), 1 / (6 * Fr("27.38")), ((32, 16, 0), (16, 32, 0), (0, 0, 9)), (4, 8, 3),
              ((ORIGIN, (Fr(1, 2), Fr(0), Fr(0)), (Fr(2, 3), Fr(-1, 3), Fr(0))),), (Fr(0), Fr(0), Fr(1, 2)))
CRYSTALS = {"fcc": FCC, "hcp": HCP}


def det3(a):
    return (a[0][0] * (a[1][1] * a[2][2] - a[1][2] * a[2][1]) - a[0][1] * (a[1][0] * a[2][2] - a[1][2] * a[2][0])
            + a[0][2] * (a[1][0] * a[2][1] - a[1][1] * a[2][0]))


def norm(cr, a, b=None):
    """a M b^T for two triples of rational numbers."""
    b = a if b is None else b
    return sum(a[i] * cr.metric[i][j] * b[j] for i in range(3) for j in range(3))


def group(cr):
    """All integer matrices T with entries -1, 0, 1 and T M T^T = M."""
    m = cr.m
    rows = [np.array(r) for r in itertools.product((-1, 0, 1), repeat=3)]
    fit = [[r for r in rows if r @ m @ r == m[i, i]] for i in range(3)]
    return [np.array((a, b, c)) for a in fit[0] for b in fit[1] if a @ m @ b == m[0, 1]
            for c in fit[2] if a @ m @ c == m[0, 2] and b @ m @ c == m[1, 2]]


def shares(cr, wedges=None):
    """The volume of each wedge times the order of the group, in cells. They must add up to 1: this notices a wedge left out, not a
    misplaced wedge of the right volume. That the wedges of FCC and HCP above are the right ones is Lemmas 4 and 5 of the note."""
    out = []
    for w in cr.wedges if wedges is None else wedges:
        body = Fr(1, 6) if cr.top is None else Fr(1, 2)
        out.append(abs(det3(w[1:] if cr.top is None else (*w[1:], cr.top))) * body * len(group(cr)))
    need(sum(out) == 1, f"the wedges do not fill the zone: {sum(out)}")
    return out


def lattice(cr, bound):
    """All g with N = g M g^T <= bound, by N and then lexicographically, with N. |g_i|^2 <= N (M^-1)_ii."""
    m = [[Fr(x) for x in r] for r in cr.metric]
    d = det3(m)
    reach = []
    for i in range(3):
        a, b = [j for j in range(3) if j != i]
        inverse = (m[a][a] * m[b][b] - m[a][b] * m[b][a]) / d
        k = 0
        while (k + 1)**2 <= inverse * bound:
            k += 1
        reach.append(k)
    g = np.stack(np.meshgrid(*[np.arange(-k, k + 1) for k in reach], indexing="ij"), -1).reshape(-1, 3)
    n = np.einsum("ij,jk,ik->i", g, cr.m, g)
    g, n = g[n <= bound], n[n <= bound]
    order = np.lexsort((g[:, 2], g[:, 1], g[:, 0], n))
    return g[order], n[order]


class Box:
    """A box of integers g that holds a given list, for looking up values."""

    def __init__(self, reach):
        self.reach = np.array(reach)
        self.shape = tuple(int(x) for x in 2 * self.reach + 1)

    @classmethod
    def of(cls, g):
        return cls(np.abs(g).max(axis=0))

    def index(self, g):
        a = g + self.reach
        need(np.all((a >= 0) & (a < self.shape)), "a vector outside its box")
        return (a[..., 0] * self.shape[1] + a[..., 1]) * self.shape[2] + a[..., 2]

    def fill(self, g, x):
        a = np.zeros(int(np.prod(self.shape)), dtype=np.int64)
        a[self.index(g)] = x
        return a.reshape(self.shape)


def characters(cr, g, v):
    """For each T of the group: 1 or 2 for the character chi(g) = 1 or (-1)^g3 with v_{gT} = chi(g) v_g for every g of the list. Exact.
    Bad if neither fits. This is the hypothesis of Lemma 3. |v| < 2^62 is tested first, so sign * v below is the true product."""
    need(largest(v) < 1 << 62, "v or s is too large")
    box = Box.of(g)
    a = box.fill(g, v).ravel()
    sign = 1 - 2 * (g[:, 2] % 2)
    out = []
    for t in group(cr):
        image = a[box.index(g @ t)]
        if np.array_equal(image, v):
            out.append((t, 1))
        elif np.array_equal(image, sign * v):
            out.append((t, 2))
        else:
            raise Bad("v or s has not the symmetry of the crystal")
    return out


def same_as_star(g, first, sign, rep, x, name):
    """The array x as it is stored against what it should be, in Python integers: x_g = sign(g) rep(first of the star of g) for every g,
    which is 0 where the sign is 0, and x_{-g} = x_g (x real and even, so v(r) is a real function: a hypothesis of the note)."""
    values = x.tolist()
    need(values == [e * r for e, r in zip(sign.tolist(), rep[first].tolist(), strict=True)], f"{name} is not its star with signs")
    box = Box.of(g)
    need(values == box.fill(g, x).ravel()[box.index(-g)].tolist(), f"{name} is not even")


# --- the potential ----------------------------------------------------------------------------------------------------------------------

def structure(cr):
    """The 12 values of the structure factor by (twelfths . g) mod 12."""
    return [arb(1)] * 12 if cr.atoms == 1 else [2 * arb.cos_pi_fmpq(fmpq(j, 6)) for j in range(12)]


# 2 cos(2 pi j / 12) = a + b sqrt 3 for the pair (a, b), j = 0 ... 11. Equal numbers have equal pairs, as sqrt 3 is irrational.
COSINES = np.array([(2, 0), (0, 1), (1, 0), (0, 0), (-1, 0), (0, -1), (-2, 0), (0, -1), (-1, 0), (0, 0), (1, 0), (0, 1)])


def exact_structure(cr):
    """structure(cr) as integer pairs (a, b), the number a + b sqrt 3."""
    return np.array([(1, 0)] * 12) if cr.atoms == 1 else COSINES


def glide(cr, t):
    """True if sf(g T) = (-1)^g3 sf(g), False if sf(g T) = sf(g), found on small g. A guess: potential() tests signs and symmetry on all g."""
    g = np.array(list(itertools.product(range(-2, 3), repeat=3)))
    size, d = exact_structure(cr), np.array(cr.twelfths)
    return not np.array_equal(size[(g @ t @ d) % 12], size[(g @ d) % 12])


def radial(cr, n):
    """V_G without the structure factor, for |G|^2 = kappa n."""
    x = cr.kappa * int(n)
    q2 = x * ball(RLOC**2)
    return (2 / ball(cr.omega) * (-q2 / 2).exp()
            * (-4 * arb.pi() * ZION / x + (2 * arb.pi())**arb("1.5") * ball(RLOC**3) * (ball(C1) + ball(C2) * (3 - q2))))


def coulomb(cr, n):
    """h_G for |G|^2 = kappa n."""
    return 8 * arb.pi() / (ball(cr.omega) * cr.kappa * int(n))


def tail(cr, inner, outer):
    """An upper bound of the sum of |V_G| over N > inner: term by term up to N <= outer, then by shells (note, section 6)."""
    g, n = lattice(cr, outer)
    far = n > inner
    values, counts = np.unique(np.stack((n[far], (g[far] @ np.array(cr.twelfths)) % 12)), axis=1, return_counts=True)
    s, total, last, f = structure(cr), arb(0), None, None
    for (m, j), count in zip(values.T, counts, strict=True):
        if m != last:
            last, f = m, upper(radial(cr, m))
        total += f * upper(s[j]) * int(count)
    r = (cr.kappa * int(outer)).sqrt()
    need(r > 45, "the shells begin too early")
    # the cell of the reciprocal lattice has a diameter <= the sum of the lengths of its three edges
    diameter = sum((cr.kappa * cr.metric[i][i]).sqrt() for i in range(3))
    density = ball(cr.omega) / (2 * arb.pi())**3
    count = 4 * arb.pi() / 3 * (r + 1 + diameter)**3 * density
    q0, q1 = r * ball(RLOC), (r + 1) * ball(RLOC)
    size = 2 * cr.atoms / ball(cr.omega) * (-q0**2 / 2).exp() * (4 * arb.pi() * ZION / r**2 + (2 * arb.pi())**arb("1.5") * ball(RLOC**3)
                                                             * (abs(ball(C1)) + ball(C2) * (3 + q1**2)))
    return upper(total + 2 * count * size)


@dataclass
class Potential:
    g: np.ndarray
    n: np.ndarray
    s: np.ndarray            # integers, times 2^-V_BITS
    v: np.ndarray            # integers, times 2^-V_BITS
    chi: list
    tau: arb
    s_norm2: arb             # |s|_h^2
    b: arb                   # sum of |v_G|


def potential(cr, bound, stars, factor=1, outer=None):
    """v = V + h s for one g of each star, rounded, copied to the star with the signs of the symmetry operations; then the symmetry of v and s
    is tested on all g. stars: int64 array, s_G 2^V_BITS for the first g of each star in the order of lattice(). factor is for tests."""
    g, n = lattice(cr, bound)
    g, n = g[1:], n[1:]
    need(len(g) > 0, "no nonzero vector of the potential: nq is too small")
    box = Box.of(g)
    place = box.fill(g, np.arange(len(g))).ravel()
    ops, phases = group(cr), (g @ np.array(cr.twelfths)) % 12
    first = np.min([place[box.index(g @ t)] for t in ops], axis=0)
    reps = np.flatnonzero(first == np.arange(len(g)))
    need(len(stars) == len(reps), "the number of stars is wrong")
    need(largest(stars) < 1 << 62, "s is too large")
    # v and s at g are sign(g) times their value at the first g of the star: sign(g) = chi_T(g) for a T with g T = first. If two such T
    # disagree, v and s are 0 on the star (sign 0). V alone can be 0 on other stars too (hcp: g1 - g2 divisible by 3, g3 odd), s not.
    sf = structure(cr)
    plus, minus, odd = np.zeros(len(g), dtype=bool), np.zeros(len(g), dtype=bool), g[:, 2] % 2 == 1
    for t in ops:
        hits = place[box.index(g @ t)] == first
        flips = odd if glide(cr, t) else np.zeros(len(g), dtype=bool)
        plus |= hits & ~flips
        minus |= hits & flips
    sign = plus.astype(np.int64) - minus
    s_rep, v_rep = np.zeros(len(g), dtype=np.int64), np.zeros(len(g), dtype=np.int64)
    counts = np.bincount(first, minlength=len(g))
    tau, s2, unit = arb(0), arb(0), half_power(V_BITS)
    for i, si in zip(reps, stars, strict=True):
        si = int(si)
        absent = sign[i] == 0
        need(not absent or si == 0, "s is not zero where the structure factor is")
        if absent:
            continue
        h, s = coulomb(cr, n[i]), arb(si) * unit
        exact = radial(cr, n[i]) * sf[phases[i]] + factor * h * s
        v = int(((exact.mid() / unit) + arb("0.5")).floor().unique_fmpz())
        need(abs(v) < 1 << 62, "v is too large")
        # the balls below hold for the whole star: h and the radial part depend on n only, and the sign is the same for s and v
        tau += upper(exact - arb(v) * unit) * int(counts[i])
        s2 += h * s * s * int(counts[i])
        s_rep[i], v_rep[i] = si, v
    s, v = s_rep[first] * sign, v_rep[first] * sign        # no wrap: both are below 2^62
    same_as_star(g, first, sign, s_rep, s, "s")
    same_as_star(g, first, sign, v_rep, v, "v")
    chi = characters(cr, g, v)
    need([c for _, c in characters(cr, g, s)] == [c for _, c in chi] or not s.any(), "s and v differ in symmetry")
    # The sign must be right for the structure factor, sf(g) = sign(g) sf(first), 0 for sign 0: tested exactly for all pairs that occur.
    pairs = exact_structure(cr)
    for a, b, e in {(int(a), int(b), int(e)) for a, b, e in zip(phases, phases[first], sign, strict=True)}:
        need(np.array_equal(pairs[a], e * pairs[b]), "the sign rule of the structure factor")
    tau += tail(cr, bound, outer or int(Fr(56**2) / (cr.kappa_pi2 * 10)) + 1)
    return Potential(g, n, s, v, chi, upper(tau), s2, arb(sum(abs(int(x)) for x in v)) * unit)


# --- exact convolutions -----------------------------------------------------------------------------------------------------------------

def _pack(a, shape, words):
    """The integer sum of a_ijk 2^(32 words index), index the place of (i, j, k) in shape."""
    def part(x):
        out = np.zeros((*shape, words), dtype="<u4")
        i, j, k = x.shape
        out[:i, :j, :k, 0] = x & 0xFFFFFFFF
        out[:i, :j, :k, 1] = x >> np.uint64(32)
        return int.from_bytes(out.tobytes(), "little")
    return part(np.where(a > 0, a, 0).astype(np.uint64)) - part(np.where(a < 0, -a, 0).astype(np.uint64))


def square_sum(a):
    return sum(x * x for x in a.ravel()[np.flatnonzero(a)].tolist())


class Convolver:
    """Exact products of three-dimensional integer arrays by one product of long integers."""

    def __init__(self, a, other_shape, words=3):
        self.words, self.bits = words, 32 * words
        self.shape = tuple(x + y - 1 for x, y in zip(a.shape, other_shape, strict=True))
        self.size = int(np.prod(self.shape))
        self.l2 = square_sum(a)
        self.a = fmpz(_pack(a, self.shape, words))
        self.other = tuple(other_shape)
        self.bias = int.from_bytes((b"\0" * (4 * words - 1) + b"\x80") * self.size, "little")

    def words_of(self, b, add=0):
        """The digits of the product, plus add and plus 2^(bits-1) in every slot, as an array (slots, words) of 32-bit numbers."""
        need(b.shape == self.other, "shape")
        # Cauchy-Schwarz: a coefficient is at most |a| |b|
        need(self.l2 * square_sum(b) < 1 << (2 * self.bits - 4), "a coefficient may not fit its slot")
        c = int(self.a * fmpz(_pack(b, self.shape, self.words))) + self.bias
        if add:
            c += int.from_bytes(int(add).to_bytes(4 * self.words, "little") * self.size, "little")
        need(0 <= c < 1 << (self.bits * self.size), "overflow")
        return np.frombuffer(c.to_bytes(4 * self.words * self.size, "little"), dtype="<u4").reshape(self.size, self.words)

    def rounded(self, b):
        """The product times 2^-32, rounded to integers (three words): error at most 1/2 for each."""
        need(self.words == 3, "words")
        w = self.words_of(b, 1 << 31)
        top = w[:, 1].astype(np.uint64) | (w[:, 2].astype(np.uint64) << np.uint64(32))
        return (top ^ np.uint64(1 << 63)).view(np.int64)

    def exact(self, b, where):
        """The coefficients at the given places, Python integers."""
        w = self.words_of(b)[where].astype(object)
        return sum(w[..., i] << (32 * i) for i in range(self.words)) - (1 << (self.bits - 1))


# --- exact Gram matrices ----------------------------------------------------------------------------------------------------------------

def _limbs(x, count):
    """Signed digits of base 2^LIMB, |digit| <= 2^(LIMB-1), as floats."""
    out, half, x = [], 1 << (LIMB - 1), x.copy()
    for _ in range(count - 1):
        d = ((x + half) & ((1 << LIMB) - 1)) - half
        out.append(d.astype(np.float64))
        x = (x - d) >> LIMB
    need(largest(x) <= half, "a limb is too large")
    out.append(x.astype(np.float64))
    return out


def gram(columns, rng):
    """columns: function of a slice of G that gives an integer array (families, G), with |entries| < 2^62; count: number of G.
    Returns the matrix of inner products in Python integers.

    Proof that the float products are exact: the limbs are integers of size <= 2^(LIMB-1) = 2^20, so a product is <= 2^40 and any partial
    sum of at most CHUNK = 2^13 of them is an integer <= 2^53, which binary64 holds exactly, in every order of summation, with or without
    fused multiply-add. This assumes that the BLAS forms ordinary dot products (no Strassen-like differences of sums) and is not broken.
    The test modulo 2^64 is a safeguard against a broken one, not a proof: a wrong entry that is off by a multiple of a high power of 2
    passes it with a noticeable chance."""
    take, count = columns
    total = None
    need(count <= CHUNK * 256, "too many vectors for the accumulators")
    for start in range(0, count, CHUNK):
        x = take(slice(start, min(start + CHUNK, count)))
        need(largest(x) < 1 << 62, "an entry is too large")
        lim = np.concatenate(_limbs(x, 3))
        p = (lim @ lim.T)
        q = p.astype(np.int64)
        # the safeguard (Freivalds): q r = lim (lim^T r) modulo 2^64, with integer arithmetic that does not go through BLAS
        r = rng.integers(0, 1 << 63, size=(len(q), 1), dtype=np.uint64)
        li = lim.astype(np.int64).view(np.uint64)
        need(np.array_equal(q.view(np.uint64) @ r, li @ (li.T @ r)), "a matrix product is wrong")
        total = q if total is None else total + q
    f = len(total) // 3
    out = np.zeros((f, f), dtype=object)
    for i in range(3):
        for j in range(3):
            out += total[i * f:(i + 1) * f, j * f:(j + 1) * f].astype(object) << (LIMB * (i + j))
    return out


def to_mat(a, bits):
    """An array of Python integers times 2^-bits as a matrix of balls."""
    unit = half_power(bits)
    return arb_mat(a.shape[0], a.shape[1], [arb(int(x)) * unit for x in a.ravel()])


def widen(m, radii):
    """The matrix with entry (i, j) widened by radii(i, j)."""
    r, c = m.nrows(), m.ncols()
    return arb_mat(r, c, [m[i, j] + arb(0, radii(i, j)) for i in range(r) for j in range(c)])


@dataclass
class Grams:
    """r x r matrices of balls for the columns u: S = <u,u>, k0 = <u, P u>, a[i] = <u, g_i u>, pp = <P u, P u>, pg[i] = <P u, g_i u>,
    gg[i, j] = <g_i u, g_j u>, with P = kappa N + v*, the operator H(0)."""
    s: arb_mat
    k0: arb_mat
    a: list
    pp: arb_mat
    pg: list
    gg: dict


def grams(cr, pot, g, n, u, inside=False, log=lambda *_: None):
    """Exact inner products. u: integers (columns, g) times 2^-U_BITS. inside=True drops v*u beyond the sphere of u: wrong, for tests."""
    r, nk = u.shape
    need(largest(u) <= 1 << (U_BITS + 1), "a column is too large")
    box_u, box_v = Box.of(g), Box.of(pot.g)
    conv = Convolver(box_v.fill(pot.g, pot.v), box_u.shape)
    big = Box(box_u.reach + box_v.reach)
    # sqrt(N) of a sum is at most the sum: N <= n1 + n2 + 2 sqrt(n1 n2)
    n1, n2 = int(n.max()), int(pot.n.max())
    reach = n1 + n2 + 2 * (math.isqrt(n1 * n2) + 1)        # isqrt(x) + 1 > sqrt(x), in integers
    gw, _ = lattice(cr, reach)
    need(np.array_equal(gw[:nk], g), "order of the plane waves")
    keep = np.all(np.abs(gw) <= big.reach, axis=1)
    keep = np.flatnonzero(keep)
    need(np.array_equal(keep[:nk], np.arange(nk)), "order of the plane waves")
    place = big.index(gw[keep])
    w = np.empty((r, len(place)), dtype=np.int64)
    for j in range(r):
        full = conv.rounded(box_u.fill(g, u[j]))
        w[j] = full[place]
        need(np.count_nonzero(full) == np.count_nonzero(w[j]), "v*u outside its sphere")
        if j % 16 == 0:
            log(f"convolution {j} of {r}")
    rng = np.random.default_rng()
    omega = half_power(W_BITS + 1) * arb(len(place)).sqrt()
    log(f"{len(place)} coefficients of v*u")

    def family(sl):
        a = u[:, sl]
        return np.concatenate((w[:, sl], n[sl] * a, *(g[sl, i] * a for i in range(3)), a))
    whole = gram((family, nk), rng)
    ww = whole[:r, :r].copy()
    if not inside:
        ww += gram((lambda sl: w[:, nk + sl.start:nk + sl.stop], len(place) - nk), rng)
    del w

    def block(i, j):
        return whole[i * r:(i + 1) * r, j * r:(j + 1) * r]
    keep_prec, ctx.prec = ctx.prec, 192
    k = cr.kappa
    size = [[upper(arb(int(block(i, i)[j, j])).sqrt() * half_power(U_BITS)) for j in range(r)] for i in range(6)]
    size[0] = [upper(arb(int(ww[j, j])).sqrt() * half_power(W_BITS)) for j in range(r)]
    mix = U_BITS + W_BITS
    m_ww = widen(to_mat(ww, 2 * W_BITS), lambda i, j: upper(omega * (size[0][i] + size[0][j] + omega)))

    def with_w(i):
        return widen(to_mat(block(0, i), mix), lambda a, b: upper(omega * size[i][b]))
    wn = with_w(1)
    pp = m_ww + (wn + wn.transpose()) * k + to_mat(block(1, 1), 2 * U_BITS) * (k * k)
    out = Grams(to_mat(block(5, 5), 2 * U_BITS), with_w(5).transpose() + to_mat(block(5, 1), 2 * U_BITS) * k,
                [to_mat(block(5, 2 + i), 2 * U_BITS) for i in range(3)], pp,
                [with_w(2 + i) + to_mat(block(1, 2 + i), 2 * U_BITS) * k for i in range(3)],
                {(i, j): to_mat(block(2 + i, 2 + j), 2 * U_BITS) for i in range(3) for j in range(i, 3)})
    ctx.prec = keep_prec
    return out


# --- polynomials in the cube ------------------------------------------------------------------------------------------------------------

def chebyshev(x, degree):
    """T_0(x) ... T_degree(x)."""
    out = [arb(1), x]
    while len(out) <= degree:
        out.append(2 * x * out[-1] - out[-2])
    return out[:degree + 1]


def wedge_point(cr, wedge, t):
    """Reduced coordinates of the point with cube coordinates (1 + t)/2."""
    u, v, w = ((1 + x) / 2 for x in t)
    if cr.top is None:
        _, a, b, c = wedge
        f = (u * (1 - v), u * v * (1 - w), u * v * w)
        p = (a, b, c)
    else:
        _, a, b = wedge
        f = (u * (1 - v), u * v, w)
        p = (a, b, cr.top)
    return [sum((f[i] * ball(p[i][j]) for i in range(3)), arb(0)) for j in range(3)]


def jacobian(cr, t):
    """The density of the mean over the wedge in the cube coordinates."""
    u, v = (1 + t[0]) / 2, (1 + t[1]) / 2
    return 6 * u * u * v if cr.top is None else 2 * u


class Frame:
    """c(k) = sum of coefficients times T_i T_j T_l in t. coefficients: float64 (exact numbers) of shape (d1, d2, d3, atoms, columns)."""

    def __init__(self, coefficients):
        self.shape = coefficients.shape
        d1, d2, d3, n, r = self.shape
        self.a = arb_mat(d1, d2 * d3 * n * r, [arb(float(x)) for x in coefficients.ravel()])

    def slices(self, axes):
        """For each t1 the matrix of c at (t1, t2, t3), rows (band, point), columns of u."""
        d1, d2, d3, n, r = self.shape
        t1 = arb_mat([chebyshev(x, d1 - 1) for x in axes[0]])
        t2, t3 = ([chebyshev(x, d - 1) for x in ax] for ax, d in zip(axes[1:], (d2, d3), strict=True))
        two = arb_mat([[p * q for p in a for q in b] for a in t2 for b in t3])
        first = t1 * self.a
        for i in range(len(axes[0])):
            row = [first[i, j] for j in range(first.ncols())]
            bands = []
            for band in range(n):
                block = arb_mat(d2 * d3, r, [x for q in range(d2 * d3) for x in row[(q * n + band) * r:(q * n + band + 1) * r]])
                bands.append(two * block)
            yield bands


def row_dots(a, b):
    """The inner product of each row of a with the same row of b."""
    c = a.ncols()
    x, y = a.entries(), b.entries()
    return [sum((x[i] * y[i] for i in range(o, o + c)), arb(0)) for o in range(0, len(x), c)]


def small_forms(cr, gr, bands, points, products=None):
    """S and M = U* H U at each point, as lists by pairs (i, j), i <= j. points: (z1, z2, z3, t) from momenta()."""
    n = len(bands)
    pairs = [(i, j) for i in range(n) for j in range(i, n)]
    s, m = {}, {}
    for j in range(n):
        images = [bands[j] * x for x in (gr.s, gr.k0.transpose(), *gr.a)]
        for i in range(j + 1):
            f = [row_dots(im, bands[i]) for im in images]
            s[i, j] = f[0]
            m[i, j] = [f[1][p] + z[0] * f[2][p] + z[1] * f[3][p] + z[2] * f[4][p] + z[3] * f[0][p] for p, z in enumerate(points)]
    return pairs, s, m


def momenta(cr, xi):
    """z_a with 2 k.G = sum g_a z_a, and |k|^2."""
    k = cr.kappa
    row = [sum((xi[i] * cr.metric[i][a] for i in range(3)), arb(0)) for a in range(3)]
    return (*(2 * k * x for x in row), k * sum((row[a] * xi[a] for a in range(3)), arb(0)))
