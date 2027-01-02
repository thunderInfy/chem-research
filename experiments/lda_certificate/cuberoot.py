"""Bounds for a trigonometric polynomial p near the cube root of a density rho~: section 5 of notes/lda-certificate.md, non-polynomial terms.

    nice -n 10 uv run experiments/lda_certificate/cuberoot.py DENSITY.json Q [-m GRID] [-o RECORD.json]

DENSITY.json comes from cuberoot_input.py. Q cuts p at |G| <= Q (1/bohr). The bounds hold for the declared rho~, not for a density of a
crystal, and only under the assumptions that are printed. Everything that decides is an integer, a fraction or a ball of python-flint (core.py
of ../gaproute); floats propose p and the weight w, and give the values printed next to the bounds.

Conventions, used everywhere below.
  Points: x in reduced coordinates, in the unit cube; G = integer triple g, G.r = 2 pi g.x, |G|^2 = kappa g M g^T (core.Crystal).
  Coefficients are mean values, f(x) = sum_g f_g exp(2 pi i g.x), f_g = (1/Omega) int f exp(-iG.r) dr. All our f are real and even: f_g = f_-g.
  Integrals int run over one primitive cell of volume Omega (bohr^3): int f = Omega f_0, int f h = Omega sum_g f_g h_g. rho in bohr^-3, p in 1/bohr.
  Energies are in Hartree. Only r^2 is in Ry^2: 4 times the square in Hartree. N = pairs per cell, int rho = 2 N.
  c = (3/4)(3/pi)^(1/3): the exchange energy is -c int rho^(4/3) Hartree.

1. Bounds of p between the points of a grid (bend). Let f = sum f_g cos(2 pi g.x), and I f the function that agrees with f at the points j/m and is
linear in each variable between them. I f is a mean of grid values, so it lies between their minimum and maximum. In one variable, on an interval
of length h, |f - I_i f| <= (h^2/8) max |d_i^2 f|. I = I_1 I_2 I_3, and 1 - I = (1 - I_1) + I_1 (1 - I_2) + I_1 I_2 (1 - I_3), where I_i does not
increase the maximum. So |f - I f| <= (1/(8 m^2)) sum_i max |d_i^2 f| <= (1/(8 m^2)) sum_i 4 pi^2 sum_g g_i^2 |f_g| = bend.

2. d~ = p^3 - rho~. p^3 is one exact product of long integers. |d~| <= sum_g |d~_g|. The input may carry an error |rho~ - declared polynomial| <= sup.
Split d~ = r + e: r has int64 coefficients and |G| <= 2 Q or so, |e| <= s, where s holds the rounding, the dropped waves and sup.

3. The density weight. With eta = max|d~| / p_min^3: rho~ = p^3 - d~ <= (1 + eta) p^3, so rho~/p^4 <= (1 + eta)/p. Let w be any polynomial with
t = (pw)_0 - sum_{g != 0} |(pw)_g| > 0. Then p w >= t, so 1/p <= w/t, and int r^2/p <= (1/t) int w r^2 = (Omega/t) sum_g (w r)_g r_g, exactly. w comes from
1/p in floats. This replaces bounds of the weight cell by cell: w follows 1/p through the cell, and the integral of w r^2 is exact.

4. rho~ >= p_min^3 - max|d~|. With rho >= rho~ (section 5) the same number is a lower bound of rho.

5. The three lists of section 5, by the inequalities written there. Also used: rho <= rho~/(1 - eps^2) <= (1 + eta) p^3/(1 - eps^2);
int p^5 <= (int p^4 int p^6)^(1/2); R^3 = max rho.
"""
import argparse
import hashlib
import json
import os
import random
import resource
import sys
import time
from dataclasses import dataclass
from decimal import ROUND_CEILING, ROUND_FLOOR, Context, Decimal
from fractions import Fraction as Fr
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "1")
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "gaproute"))
import numpy as np  # noqa: E402
from core import CRYSTALS, Bad, Box, Convolver, arb, arb_mat, ball, fmpz, group, half_power, lattice, need, upper  # noqa: E402
from flint import fmpq  # noqa: E402

P_BITS, W_BITS = 44, 34                      # p and w are integers times 2^-bits
SLOT_WORDS = 5                               # 160 bits for one coefficient of p^3
PRIME = 2**61 - 1
LIMIT = Fr(1, 10**9)                         # Ry^2, for the contribution of p to r^2
BUDGET = Fr(1, 10**7)                        # Ry^2, for omega^2 in all
START = time.time()


@dataclass
class Density:
    cr: object
    pairs: int
    g: np.ndarray
    n: list                  # Python integers; the coefficient is n * unit
    unit: Fr
    sup: Fr                  # |rho~ - sum| at every point
    source: str = ""


def log(text):
    print(f"{time.time() - START:7.1f} s  {text}", flush=True)


def load(path):
    raw = Path(path).read_bytes()
    data = json.loads(raw)
    cr = CRYSTALS[data["crystal"]]
    g, _ = lattice(cr, data["bound"])
    box = Box.of(g)
    place = box.fill(g, np.arange(len(g))).ravel()
    first = np.min([place[box.index(g @ t)] for t in group(cr)], axis=0)
    reps = np.flatnonzero(first == np.arange(len(g)))
    need(len(reps) == len(data["stars"]), "the number of stars is wrong")
    value = dict(zip(reps.tolist(), map(int, data["stars"]), strict=True))
    return Density(cr, int(data["pairs"]), g, [value[i] for i in first.tolist()], Fr(data["unit"]), Fr(data["sup_error"]),
                   data["source"]), hashlib.sha256(raw).hexdigest()


# --- floats that propose ----------------------------------------------------------------------------------------------------------------

def on_grid(g, values, m):
    """Floats: the polynomial at the points j/m. Waves beyond the grid are folded back, which is right at these points."""
    a = np.zeros((m,) * 3, dtype=complex)
    np.add.at(a, tuple((g % m).T), values)
    return np.fft.fftn(a).real               # even coefficients: the sign of the exponent does not matter


def cut(values, g, bits):
    a = (np.fft.ifftn(values).real)[tuple((g % values.shape[0]).T)]
    half = Box.of(g)
    a = (a + half_turn(half, g, a)) / 2
    return np.rint(np.ldexp(a, bits)).astype(np.int64)


def half_turn(box, g, a):
    """The array a at -g."""
    place = box.fill(g, np.arange(len(g))).ravel()
    return a[place[box.index(-g)]]


def propose(rho, g, m=128):
    m = max(m, 2 * int(np.abs(rho.g).max()) + 2, 2 * int(np.abs(g).max()) + 2)
    values = on_grid(rho.g, np.array([float(x * rho.unit) for x in rho.n]), m)
    return cut(np.cbrt(np.maximum(values, 1e-12)), g, P_BITS)


# --- step 1: p between its bounds ------------------------------------------------------------------------------------------------------

def need_even(g, a):
    need(np.array_equal(half_turn(Box.of(g), g, a), a), "p is not even")


def grid_range(g, a, m):
    """Exact numbers below and above all values of sum a_g cos(2 pi g.j/m), j in Z^3. a: even integers."""
    box = Box.of(g)
    s1, s2, s3 = box.shape
    table = [(arb.cos_pi_fmpq(fmpq(2 * j, m)), arb.sin_pi_fmpq(fmpq(2 * j, m))) for j in range(m)]

    def trig(reach, rows, part):
        return [table[(j * k) % m][part] for j in range(rows) for k in range(-reach, reach + 1)]
    r1, r2, r3 = (int(x) for x in box.reach)
    planes = m // 2 + 1                      # f(-x) = f(x): the other planes repeat these
    waves = arb_mat(s1, s2 * s3, box.fill(g, a).ravel().tolist())
    first = [(arb_mat(planes, s1, trig(r1, planes, k)) * waves).entries() for k in (0, 1)]
    c2, d2 = (arb_mat(m, s2, trig(r2, m, k)) for k in (0, 1))
    c3, d3 = (arb_mat(m, s3, trig(r3, m, k)).transpose() for k in (0, 1))
    low, high = None, None
    for j in range(planes):
        u, v = (arb_mat(s2, s3, x[j * s2 * s3:(j + 1) * s2 * s3]) for x in first)
        plane = (c2 * (u * c3 - v * d3) - d2 * (u * d3 + v * c3)).entries()
        need(all(x.is_finite() for x in plane), "not a number")
        a0, a1 = min(x.lower() for x in plane), max(x.upper() for x in plane)
        low, high = a0 if low is None else min(low, a0), a1 if high is None else max(high, a1)
    return low, high


def bend(g, a, m):
    """(1/(8 m^2)) sum_i 4 pi^2 sum_g g_i^2 |a_g|: point 1 above."""
    total = sum(s * abs(x) for s, x in zip((g * g).sum(axis=1).tolist(), a.tolist(), strict=True))
    return 4 * arb.pi()**2 * total / (8 * m * m)


def bounds_of_p(g, a, m):
    low, high = grid_range(g, a, m)
    b, unit = bend(g, a, m), half_power(P_BITS)
    low, high, b = ((low - b) * unit).lower(), ((high + b) * unit).upper(), upper(b * unit)
    need(low > 0, f"p > 0 is not proved: the lower bound is {float(low):.4g}, the allowance between grid points {float(b):.3g}")
    return low, high, b


# --- step 2: p^2, p^3 and d~ ------------------------------------------------------------------------------------------------------------

def powers(cr, g, a):
    """(places, coefficients) of p^2 and p^3, Python integers times 2^-2b and 2^-3b, by products of long integers."""
    box = Box.of(g)
    need(sum(abs(x) for x in a.tolist())**3 < 1 << (32 * SLOT_WORDS - 2), "a coefficient of p^3 may not fit its slot")
    shape = tuple(int(3 * (s - 1) + 1) for s in box.shape)
    size, width = int(np.prod(shape)), 4 * SLOT_WORDS
    spots = ((g[:, 0] + box.reach[0]) * shape[1] + g[:, 1] + box.reach[1]) * shape[2] + g[:, 2] + box.reach[2]

    def pack(x):
        out = np.zeros((size, SLOT_WORDS), dtype="<u4")
        out[spots, 0], out[spots, 1] = x & 0xFFFFFFFF, x >> np.uint64(32)
        return fmpz(int.from_bytes(out.tobytes(), "little"))
    one = pack(np.where(a > 0, a, 0).astype(np.uint64)) - pack(np.where(a < 0, -a, 0).astype(np.uint64))
    bias = int.from_bytes((b"\0" * (width - 1) + b"\x80") * size, "little")
    largest_n = int(np.einsum("ij,jk,ik->i", g, cr.m, g).max())
    out, product = [], one
    for k in (2, 3):
        product = product * one
        total = int(product) + bias
        need(0 <= total < 1 << (8 * width * size), "overflow")
        digits = np.frombuffer(total.to_bytes(width * size, "little"), dtype="<u4").reshape(size, SLOT_WORDS)
        h, _ = lattice(cr, k * k * largest_n)                 # |G1 + ... + Gk| <= k max|G|
        h = h[np.all(np.abs(h) <= k * box.reach, axis=1)]
        where = ((h[:, 0] + k * box.reach[0]) * shape[1] + h[:, 1] + k * box.reach[1]) * shape[2] + h[:, 2] + k * box.reach[2]
        full = np.any(digits != np.array([0] * (SLOT_WORDS - 1) + [1 << 31], dtype="<u4"), axis=1)
        need(np.count_nonzero(full) == np.count_nonzero(full[where]), "a wave of a power of p outside its sphere")
        w = digits[where].astype(object)
        out.append((h, (sum(w[:, i] << (32 * i) for i in range(SLOT_WORDS)) - (1 << (8 * width - 1))).tolist()))
    return out


def residue(g, values, z):
    """sum values_g z^g modulo PRIME, for three nonzero residues z."""
    total = np.array([x % PRIME for x in values], dtype=object)
    for i in range(3):
        k = int(np.abs(g[:, i]).max())
        table = np.array([pow(z[i], j, PRIME) for j in range(-k, k + 1)], dtype=object)
        total = total * table[g[:, i] + k] % PRIME
    return sum(total.tolist()) % PRIME


def need_powers(g, a, square, cube, seed=1):
    """p^2 and p^3 against powers of values of p, modulo a prime at random places. This guards the code of powers(); the proof is the exact product."""
    draw = random.Random(seed)
    z = [draw.randrange(2, PRIME) for _ in range(3)]
    p = residue(g, a.tolist(), z)
    need(residue(*square, z) == p * p % PRIME, "p^2 is wrong")
    need(residue(*cube, z) == p * p * p % PRIME, "p^3 is wrong")


def difference(cube, rho):
    """(places, d~ as integers times 2^-3b, extra error at every point): p^3 - rho~."""
    h, c = cube
    box = Box(np.maximum(np.abs(h).max(axis=0), np.abs(rho.g).max(axis=0)))
    at = {i: x for i, x in zip(box.index(h).tolist(), c, strict=True)}
    place = {i: k for k, i in enumerate(box.index(h).tolist())}
    extra, scale, lost = [], rho.unit * 2**(3 * P_BITS), Fr(0)
    for i, x, v in zip(box.index(rho.g).tolist(), rho.n, rho.g.tolist(), strict=True):
        exact = x * scale
        y = exact.numerator if exact.denominator == 1 else round(exact)
        lost += abs(exact - y)
        if i not in place:
            place[i] = len(place)
            extra.append(v)
        at[i] = at.get(i, 0) - y
    places = np.concatenate([h, np.array(extra, dtype=np.int64).reshape(-1, 3)])
    return places, list(at.values()), rho.sup + lost / 2**(3 * P_BITS)


def split(g, d, limit, metric):
    """r and the error: d~ = r 2^-bits + e, r int64 on |G|^2 <= kappa limit, |e| <= sum of what is lost."""
    top = max((abs(x) for x in d), default=0)
    shift = max(top.bit_length() - 50, 0)
    near = (np.einsum("ij,jk,ik->i", g, metric, g) <= limit).tolist()
    r = [((x + (1 << shift >> 1)) >> shift) if ok else 0 for x, ok in zip(d, near, strict=True)]
    lost = sum(abs(x - (y << shift)) for x, y in zip(d, r, strict=True))
    keep = np.array(near)
    return g[keep], np.array(r, dtype=np.int64)[keep], 3 * P_BITS - shift, Fr(lost, 2**(3 * P_BITS))


# --- step 3: the weight 1/p -------------------------------------------------------------------------------------------------------------

def weight(g, a, m=128):
    """(w, t): integers times 2^-W_BITS and an exact t > 0 with p w >= t everywhere."""
    m = max(m, 2 * int(np.abs(g).max()) + 2)
    w = cut(1 / on_grid(g, np.ldexp(a.astype(float), -P_BITS), m), g, W_BITS)
    box = Box.of(g)
    product = Convolver(box.fill(g, a), box.shape)
    c = product.exact(box.fill(g, w), np.arange(product.size)).tolist()
    middle = product.size // 2
    t = Fr(c[middle] - sum(abs(x) for x in c[:middle] + c[middle + 1:]), 2**(P_BITS + W_BITS))
    need(t > 0, "the weight w does not bound 1/p")
    return w, t


def weighted_square(g, w, h, r, bits):
    """sum_g (w r)_g r_g, a fraction: the mean value of w r^2."""
    one, two = Box.of(g), Box.of(h)
    product = Convolver(two.fill(h, r), one.shape)
    shape, reach = product.shape, one.reach + two.reach
    where = ((h[:, 0] + reach[0]) * shape[1] + h[:, 1] + reach[1]) * shape[2] + h[:, 2] + reach[2]
    c = product.exact(one.fill(g, w), where).tolist()
    return Fr(sum(x * y for x, y in zip(c, r.tolist(), strict=True)), 2**(W_BITS + 2 * bits))


# --- steps 4 and 5 ----------------------------------------------------------------------------------------------------------------------

def inverse_fourth(cr, outer=3000):
    """An upper bound of S_0 = sum_{G != 0} |G|^-4. Waves with N > outer: give each G the cell G + {sum t_i b_i, 0 <= t_i < 1}, whose points s have
    ||s| - |G|| <= D, D the sum of the edge lengths. So |G|^-4 <= (|s| - D)^-4 there and |s| >= r - D for |G| >= r. The cells have volume (2 pi)^3/Omega:
    the rest is at most Omega/(2 pi)^3 int_{t >= r - 2D} 4 pi (t + D)^2 t^-4 dt, and the integral is 4 pi (1/t + D/t^2 + D^2/(3 t^3)) at t = r - 2D."""
    _, n = lattice(cr, outer)
    values, counts = np.unique(n[1:], return_counts=True)
    total = sum(int(c) / (cr.kappa * int(v))**2 for v, c in zip(values, counts, strict=True))
    d = sum((cr.kappa * cr.metric[i][i]).sqrt() for i in range(3))
    t = (cr.kappa * outer).sqrt() - 2 * d
    need(t > 0, "the shells begin too early")
    return total + ball(cr.omega) / (2 * arb.pi())**3 * 4 * arb.pi() * (1 / t + d / t**2 + d**2 / (3 * t**3))


@dataclass
class Bounds:
    """What the lists of section 5 need, as balls or exact numbers; only upper ends are used, for p_min and rho_low the lower ends."""
    cr: object
    pairs: int
    p_min: arb
    p_max: arb
    between: arb             # the allowance between grid points
    d_max: arb               # of |d~|
    d_square: arb            # int d~^2
    eta: arb
    rho_low: arb
    residual_crude: arb      # int rho~ d~^2/p^4 with max rho~/p_min^4
    residual_flat: arb       # ... with (1 + eta)/p_min
    residual: arb            # ... with the weight w
    energy: arb              # int d~^2/p^2
    p4: arb                  # int p^4
    p6: arb
    s0: arb
    t: Fr

    def constants(self):
        return 3 * (3 / arb.pi()).root(3) / 4, self.cr.kappa * int(lattice(self.cr, 20)[1][1])

    def lists(self, eps):
        """Hartree. {name: (part of p alone, all with eps)}; eps is a fraction."""
        c, g2 = self.constants()
        n, e2, vol = self.pairs, ball(eps)**2, ball(self.cr.omega)
        need(e2 < 1, "eps is not below 1")
        up = (1 + self.eta) / (1 - e2)                                       # rho <= up p^3
        big = (self.p_max**3 + self.d_max) / (1 - e2)                        # R^3
        p5 = (self.p4 * self.p6).sqrt()
        of_p = 4 * c / 3 * (self.residual / 2).sqrt()
        residual = of_p / (1 - e2).sqrt() + 4 * c / 3 * e2 * (up**3 * p5 / 2).sqrt() + 4 * arb.pi() / g2 * arb(n).sqrt() * big * e2
        k = ball(Fr(20, 9)) * c / self.p_min**2
        operator = k * (self.d_max + e2 * big) + 4 * arb.pi() * (self.s0 / vol).sqrt() * e2 * (big * 2 * n).sqrt()
        energy = c * ((self.energy.sqrt() + e2 * up * self.p4.sqrt())**2 / 3 + ball(Fr(8, 3)) * self.p_max * n * e2)
        return {"residual": (upper(of_p), upper(residual)), "operator": (upper(k * self.d_max), upper(operator)),
                "energy": (upper(c * self.energy / 3), upper(energy))}

    def largest_eps(self, share):
        """The largest eps of two digits for which the residual list stays below share * omega, omega^2 = BUDGET (Ry^2)."""
        room = ball(share) * ball(BUDGET).sqrt() / 2
        best = None
        for k in range(1, 7):
            for j in range(99, 9, -1):
                eps = Fr(j, 10**(k + 1))
                if best is None and eps < Fr(1, 2) and self.lists(eps)["residual"][1] < room:
                    best = eps
        return best


def square_of_ry(x):
    """A residual in Hartree as r^2 in Ry^2."""
    return upper(4 * x * x)


def prove(rho, g, a, m=128, limit=LIMIT, say=lambda text: None):
    """All bounds for the polynomial p with even integers a (times 2^-P_BITS) at g. Bad if a step fails."""
    cr = rho.cr
    need_even(g, a)
    need_even_list(rho.g, rho.n)
    low, high, between = bounds_of_p(g, a, m)
    say("p is bounded")
    square, cube = powers(cr, g, a)
    need_powers(g, a, square, cube)
    say("p^2 and p^3 are done")
    vol = ball(cr.omega)
    p4 = vol * ball(Fr(sum(x * x for x in square[1]), 2**(4 * P_BITS)))
    p6 = vol * ball(Fr(sum(x * x for x in cube[1]), 2**(6 * P_BITS)))
    h, d, sup = difference(cube, rho)
    unit = half_power(3 * P_BITS)
    d_max = upper(ball(Fr(sum(abs(x) for x in d))) * unit + ball(sup))
    d_norm = (vol * sum(x * x for x in d)).sqrt() * unit + ball(sup) * vol.sqrt()
    rho_low = (low**3 - d_max).lower()
    need(rho_low > 0, "rho~ > 0 is not proved")
    eta = upper(d_max / low**3)
    hr, r, bits, lost = split(h, d, 4 * int(np.einsum("ij,jk,ik->i", g, cr.m, g).max()), cr.m)
    w, t = weight(g, a)
    mean = weighted_square(g, w, hr, r, bits)
    need(mean >= 0, "a negative square")
    rest = ball(lost + sup) * (vol / low).sqrt()                             # the norm of e/p^(1/2) is at most this
    over_p = ((vol * ball(mean / t)).sqrt() + rest)**2                       # int d~^2/p
    say("the weighted integral is done")
    out = Bounds(cr, rho.pairs, low, high, between, d_max, upper(d_norm**2), eta, rho_low,
                 upper((high**3 + d_max) / low**4 * d_norm**2), upper((1 + eta) / low * d_norm**2), upper((1 + eta) * over_p),
                 upper(over_p / low), upper(p4), upper(p6), upper(inverse_fourth(cr)), t)
    size = square_of_ry(out.lists(Fr(0))["residual"][0])
    need(size <= ball(limit), f"the part of p in r^2 is {float(size):.3g} Ry^2, over the limit {float(limit):.3g}")
    return out


def need_even_list(g, values):
    box = Box.of(g)
    at = dict(zip(box.index(g).tolist(), values, strict=True))
    need(all(at.get(i) == x for i, x in zip(box.index(-g).tolist(), values, strict=True)), "rho~ is not even")


# --- output -----------------------------------------------------------------------------------------------------------------------------

def up(x, digits=4):
    """An upper bound in decimals, rounded up."""
    return decimal(upper(x), digits, ROUND_CEILING)


def down(x, digits=4):
    return decimal(x.lower(), digits, ROUND_FLOOR)


def decimal(x, digits, way):
    m, e = x.man_exp()
    f = Fr(int(m)) * Fr(2)**int(e)
    return float(Context(prec=digits, rounding=way).divide(Decimal(f.numerator), Decimal(f.denominator)))


def floats(rho, g, a):
    """The same quantities on a grid, without error bounds."""
    m = max(160, 2 * int(np.abs(rho.g).max()) + 2)
    p = on_grid(g, np.ldexp(a.astype(float), -P_BITS), m)
    r = on_grid(rho.g, np.array([float(x * rho.unit) for x in rho.n]), m)
    d, vol, c = p**3 - r, float(rho.cr.omega), 0.75 * (3 / np.pi)**(1 / 3)
    weighted = vol * np.mean(r * d**2 / p**4)
    return {"p_min": p.min(), "p_max": p.max(), "d_max": np.abs(d).max(), "int_d2": vol * np.mean(d**2), "rho_min": r.min(), "rho_max": r.max(),
            "int_rho_d2_over_p4": weighted, "residual": 4 * c / 3 * np.sqrt(weighted / 2), "r2_ry2": 4 * (4 * c / 3)**2 * weighted / 2,
            "r2_true_root_ry2": 4 * (4 * c / 3)**2 * vol * np.mean(r * (p - np.cbrt(r))**2) / 2,
            "operator": 20 / 9 * c * np.max(np.abs(d)) / p.min()**2, "energy": c * vol * np.mean(d**2 / p**2) / 3}


def record(rho, b, f):
    lists = {str(float(e)): {k: {"p_alone": up(v[0]), "with_eps": up(v[1])} for k, v in b.lists(e).items()}
             for e in (Fr(1, 10**3), Fr(1, 10**4), Fr(1, 10**5))}
    own = b.lists(Fr(0))
    return {"proved": {
        "p_min_lower": down(b.p_min), "p_max_upper": up(b.p_max), "between_grid_points": up(b.between), "d_max": up(b.d_max), "int_d2": up(b.d_square),
        "rho_min_lower": down(b.rho_low), "eta": up(b.eta), "weight_t_lower": down(ball(b.t)),
        "int_rho_d2_over_p4": {"weight_w": up(b.residual), "one_over_p_min": up(b.residual_flat), "rho_max_over_p_min_4": up(b.residual_crude)},
        "residual": up(own["residual"][0]), "r2_ry2": up(square_of_ry(own["residual"][0])), "operator": up(own["operator"][0]), "energy": up(own["energy"][0]),
        "S0": up(b.s0)}, "float": {k: float(f"{v:.4g}") for k, v in f.items()}, "lists_hartree": lists,
        "largest_eps": {name: float(e) if (e := b.largest_eps(s)) is not None else None
                        for name, s in (("whole omega", Fr(1)), ("1/6 of omega", Fr(1, 6)), ("1/10 of omega", Fr(1, 10)))}}


ASSUMPTIONS = (
    "the input is the declared rho~: nothing here says that it is the density of a crystal, or near one",
    "rho~ is the density of U(1-F)U*, with sup|F| <= eps and N pairs per cell (only for the lines with eps, and for rho itself)",
    "the inequalities of section 5 of notes/lda-certificate.md; potential and energy parts other than exchange and the Hartree term are not covered",
)


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("density")
    ap.add_argument("q", type=float)
    ap.add_argument("-m", type=int, default=128, help="grid points in each direction for p")
    ap.add_argument("-e", "--eps", type=Fr, default=Fr(1, 1000), help="the frame defect sup|F|")
    ap.add_argument("-o", "--out")
    args = ap.parse_args()
    rho, sha = load(args.density)
    g, _ = lattice(rho.cr, int(args.q**2 / float(rho.cr.kappa.mid())))
    a = propose(rho, g)
    log(f"p has {len(g)} waves, rho~ {len(rho.g)}")
    b = prove(rho, g, a, args.m, say=log)
    f = floats(rho, g, a)
    out = record(rho, b, f)
    p = out["proved"]
    print("\nbounds for the declared rho~. Assumptions:")
    for line in ASSUMPTIONS:
        print("  -", line)
    print(f"input: {rho.source}\n\n{'':44s}{'bound':>12s}{'float':>12s}")
    for name, x, y in (("p from below, 1/bohr", p["p_min_lower"], f["p_min"]), ("p from above, 1/bohr", p["p_max_upper"], f["p_max"]),
                       ("rho~ and rho from below, bohr^-3", p["rho_min_lower"], f["rho_min"]), ("max |d~|, bohr^-3", p["d_max"], f["d_max"]),
                       ("int d~^2, bohr^-3", p["int_d2"], f["int_d2"]),
                       ("int rho~ d~^2/p^4, weight w", p["int_rho_d2_over_p4"]["weight_w"], f["int_rho_d2_over_p4"]),
                       ("   the same with (1 + eta)/p_min", p["int_rho_d2_over_p4"]["one_over_p_min"], f["int_rho_d2_over_p4"]),
                       ("   the same with max rho~/p_min^4", p["int_rho_d2_over_p4"]["rho_max_over_p_min_4"], f["int_rho_d2_over_p4"]),
                       ("residual, p alone, Hartree", p["residual"], f["residual"]), ("   as r^2, Ry^2", p["r2_ry2"], f["r2_ry2"]),
                       ("operator error, p alone, Hartree", p["operator"], f["operator"]),
                       ("exchange energy error, p alone, Hartree", p["energy"], f["energy"])):
        print(f"{name:44s}{x:12.4g}{y:12.4g}")
    print("\nwith eps, Hartree           residual    (r^2, Ry^2)    operator      energy")
    for e in sorted({args.eps, Fr(1, 10**3), Fr(1, 10**4), Fr(1, 10**5)}, reverse=True):
        v = {k: x[1] for k, x in b.lists(e).items()}
        print(f"eps = {float(e):<10g}{up(v['residual']):22.4g}{up(square_of_ry(v['residual'])):15.4g}{up(v['operator']):12.4g}{up(v['energy']):12.4g}")
    print(f"largest eps for omega^2 <= 1e-7 Ry^2 when p and eps may use this part of omega: {out['largest_eps']}")
    out = {"program": "experiments/lda_certificate/cuberoot.py", "statement": "bounds for the declared rho~", "assumptions": ASSUMPTIONS,
           "input": {"sha256": sha, "source": rho.source, "sup_error": float(rho.sup)}, "q": args.q, "grid": args.m, "waves_of_p": len(g), **out,
           "units": "bohr, Hartree; r2 in Ry^2", "seconds": round(time.time() - START, 1),
           "peak_GB": round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6, 2)}
    log(f"peak memory {out['peak_GB']} GB")
    if args.out:
        Path(args.out).write_text(json.dumps(out, indent=1) + "\n")


if __name__ == "__main__":
    try:
        main()
    except Bad as error:
        sys.exit(f"no bounds: {error}")
