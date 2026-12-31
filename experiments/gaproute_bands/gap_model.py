"""The crystal and the pseudopotential of the gap check, in one place: fcc argon in reduced Hartree-Fock (no exchange, no correlation),
GTH-PADE-q8, and the potential of one fixed trial density. Units Ry and bohr. Reciprocal vectors are integer triples of equal parity,
times u = 2 pi / a; k-points are triples of fractions in the same unit.

Source of the table: CP2K, data/GTH_POTENTIALS, master branch, entry `Ar GTH-PADE-q8`, read 2026-12-31 at
https://raw.githubusercontent.com/cp2k/cp2k/master/data/GTH_POTENTIALS :  2 6 | 0.40000000 1 -7.10000000 | 2 |
0.31738081 2 10.24948699 -2.16984522 / 5.60251627 | 0.35161921 1 4.97880101   (Hartree; the upper triangle of h by rows).
The projector part and the lattice constant are imported from ../gaproute_projectors/bounds.py. The form of the local part is that of
../gaproute/core.py (`radial`), with other numbers.
"""
import importlib.util
import os
import sys
from dataclasses import dataclass
from fractions import Fraction as Fr
from pathlib import Path

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

import numpy as np  # noqa: E402
from flint import arb, arb_mat, ctx  # noqa: E402


def program(name, path):
    """Another program of this repository, under a name of its own."""
    if name not in sys.modules:
        spec = importlib.util.spec_from_file_location(name, path)
        sys.modules[name] = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(sys.modules[name])
    return sys.modules[name]


HERE = Path(__file__).resolve().parent
bounds = program("gaproute_projectors_bounds", HERE.parent / "gaproute_projectors" / "bounds.py")
ball, upper = bounds.ball, bounds.upper
PREC = 128
ctx.prec = PREC

ZION, RLOC, CLOC = 8, Fr("0.4"), Fr("-7.1")                                  # valence charge, r_loc (bohr), C1 (Hartree); C2 = C3 = C4 = 0
BANDS = bounds.BANDS
C2 = Fr("1.9124496")                                                        # Theorem 1 of the projector note; bounds.curvature() proves it
V_BITS, RHO_BITS = 40, 50                                                   # v_G and rho_G are integers times 2^-bits


class Bad(Exception):
    """A hypothesis that was not verified: its name and the number. Nothing is proved."""


def need(condition, text):
    if not bool(condition):
        raise Bad(text)


def floor_ball(x):
    """The integer nearest to a ball's midpoint (any integer near it is allowed where this is used)."""
    return int((x.mid() + arb(1) / 2).floor().unique_fmpz())


# --- lattice ------------------------------------------------------------------------------------------------------------------------------

def lattice(bound):
    """All reciprocal vectors (integer triples of equal parity) with |m|^2 <= bound, by |m|^2 and then lexicographically."""
    side = int(np.sqrt(float(bound))) + 1
    r = np.arange(-side, side + 1)
    m = np.stack(np.meshgrid(r, r, r, indexing="ij"), -1).reshape(-1, 3)
    m = m[((m[:, 0] - m[:, 1]) % 2 == 0) & ((m[:, 0] - m[:, 2]) % 2 == 0)]
    n = (m * m).sum(1)
    m, n = m[n <= bound], n[n <= bound]
    order = np.lexsort((m[:, 2], m[:, 1], m[:, 0], n))
    return m[order]


def stars(m):
    """For every row the index of its star under the 48 signed permutations, and the representatives x >= y >= z >= 0 of the stars.
    Two triples are in one star exactly if their sorted absolute values agree."""
    rep = np.sort(np.abs(m), axis=1)[:, ::-1]
    names, where = np.unique(rep, axis=0, return_inverse=True)
    return where.ravel(), names


class Box:
    """Integers on the triples with |m_i| <= reach, 0 where nothing was put."""

    def __init__(self, reach):
        self.reach, self.side = int(reach), 2 * int(reach) + 1

    def index(self, m):
        need(np.abs(m).max(initial=0) <= self.reach, "a vector outside its box")
        return ((m[..., 0] + self.reach) * self.side + m[..., 1] + self.reach) * self.side + m[..., 2] + self.reach

    def fill(self, m, values):
        out = np.zeros(self.side**3, np.int64)
        out[self.index(m)] = values
        return out


# --- density and local potential ------------------------------------------------------------------------------------------------------------

def read_density(path):
    """rho_G of an npz of ../argon_float/scf.py (untrusted), as {m: float}: arrays of vectors and values on |G| <= Q.

    The array is indexed by n with G = sum n_i B_i, B the dual basis of a/2 (0,1,1), a/2 (1,0,1), a/2 (1,1,0), so n_1 = (m_2 + m_3)/2 etc.
    A wrong reading of the file could only make the check fail or prove the statement for the density that was read, which is printed."""
    with np.load(path, allow_pickle=False) as z:
        rho, Q = np.array(z["rho"], float), Fr(float(z["Q"]))
    need(rho.ndim == 3 and np.isfinite(rho).all(), "the density is not an array of numbers")
    bound = (ball(Q) / bounds.unit())**2
    m = lattice(int(bound.floor().unique_fmpz()))
    n = np.stack([(m[:, 1] + m[:, 2]) // 2, (m[:, 0] + m[:, 2]) // 2, (m[:, 0] + m[:, 1]) // 2], 1)
    need(2 * np.abs(n).max(0).max() < min(rho.shape), "the sphere of the density does not fit its array")
    return m, rho[tuple((n % np.array(rho.shape)).T)]


def symmetric_density(m, rho):
    """The exact rule: every star gets the value of its member with x >= y >= z >= 0, rounded to a multiple of 2^-50; rho_0 = 8 exactly.
    Integers, one per star, and the largest change of an entry (a float, printed only)."""
    where, names = stars(m)
    first = np.lexsort((np.arange(len(m)), (m != names[where]).any(1), where))
    first = first[np.r_[True, np.diff(where[first]) > 0]]                    # in each star the member equal to its representative
    need((m[first] == names).all(), "a star without its representative: the set of vectors is not symmetric")
    values = np.array([round(Fr(float(x)) * 2**RHO_BITS) for x in rho[first]], dtype=np.int64)
    values[(names == 0).all(1)] = ZION << RHO_BITS
    return where, names, values, float(np.abs(rho - values[where] / 2.0**RHO_BITS).max())


def local(n):
    """The local part at |G|^2 = n u^2, n > 0, in Ry: (2/Omega) exp(-q^2 r^2/2) (-4 pi Z / q^2 + (2 pi)^(3/2) r^3 C1)."""
    q2, r = bounds.unit()**2 * n, ball(RLOC)
    return 2 / bounds.omega() * (-q2 * r * r / 2).exp() * (-4 * arb.pi() * ZION / q2 + (2 * arb.pi()).sqrt()**3 * r**3 * ball(CLOC))


def local_tail(n0, far=8000):
    """>= the sum of |V_G| of the local part over all reciprocal vectors with |G|^2 > n0 u^2.

    Proof. Both terms of `local` have one sign (Z > 0, C1 < 0), so |V_G| = f(n) with f(n) exp(g n), g = u^2 r^2 / 2, decreasing in n. There
    are at most 2 (2 sqrt(n) + 1)^2 integer triples with |m|^2 = n: x and y lie in [-sqrt n, sqrt n], and z = +- one number. The sum for
    n0 < n <= far is taken term by term. Beyond, a term is at most rho = exp(-g) (far + 1)/far times the one before it, because
    (2 sqrt(n+1) + 1) / (2 sqrt(n) + 1) <= sqrt((n+1)/n); the geometric series with the term n = far + 1 bounds the rest."""
    need(CLOC < 0 < ZION and 0 < n0 < far, "the signs of the local part")

    def term(n):
        return 2 * (2 * arb(n).sqrt() + 1)**2 * abs(local(n))
    ratio = (-(bounds.unit() * ball(RLOC))**2 / 2).exp() * (far + 1) / far
    need(ratio < 1, "the tail of the local part does not decrease")
    return upper(sum((term(n) for n in range(n0 + 1, far + 1)), arb(0)) + term(far + 1) / (1 - ratio))


@dataclass
class Potential:
    """v on the vectors m: integers times 2^-V_BITS, with v_0 = 0, v_G = v_-G and the symmetry of the cube. tau >= the norm of (the exact
    local part of all G + the Hartree potential of the symmetrised density) - v, as an operator, at every k."""
    m: np.ndarray
    v: np.ndarray
    tau: arb
    b: arb


def potential(m, where, names, density):
    """v from one integer per star. tau: a convolution has norm at most the sum of the moduli of its coefficients, so the rounding errors
    of all vectors plus `local_tail` bound the difference; b = sum |v_G| >= ||v|| >= ||v_QQ|| for every set Q, for the same reason."""
    need((names[where] == np.sort(np.abs(m), axis=1)[:, ::-1]).all(), "the table of the stars")
    size = np.bincount(where)
    norm = (names * names).sum(1)
    out, tau = np.zeros(len(names), np.int64), arb(0)
    known = {}
    for i, n in enumerate(norm.tolist()):
        # 48 / |stabiliser| members: the star has to be complete in m
        x, y, z = sorted(names[i].tolist())
        full = (1 if (x, y, z) == (0, 0, 0) else 2**sum(t > 0 for t in (x, y, z)) * {1: 1, 2: 3, 3: 6}[len({x, y, z})])
        need(size[i] == full, "an incomplete star")
        if n == 0:
            need(density[i] == ZION << RHO_BITS, "the charge of the density")
            continue
        if n not in known:
            known[n] = local(n), 8 * arb.pi() / (bounds.omega() * bounds.unit()**2 * n)
        exact = known[n][0] + known[n][1] * arb(int(density[i])) * arb(2)**(-RHO_BITS)
        out[i] = floor_ball(exact * 2**V_BITS)
        tau += full * upper(exact - arb(int(out[i])) * arb(2)**(-V_BITS))
    need(np.abs(out).max() < 2**52, "a coefficient of the potential too large for a float")
    # every star with |m|^2 <= last is in m, so local_tail(last) has all the rest
    last = int(norm.max())
    need(len(m) == len(lattice(last)), "vectors are missing below the largest one")
    v = out[where]
    return Potential(m, v, arb(upper(tau + local_tail(last))), arb(int(sum(map(abs, v.tolist())))) * arb(2)**(-V_BITS))


def squares(pot, names):
    """(v^2)_G = sum over ALL G' of v_G' v_(G-G'), exactly, as Python integers times 2^(-2 V_BITS), for the triples `names`.
    v is written as low + 2^21 high with |low| <= 2^20, |high| <= 2^31; sums of n products stay below 2^63 as tested."""
    limb = 21
    low = ((pot.v + 2**(limb - 1)) & (2**limb - 1)) - 2**(limb - 1)
    high = (pot.v - low) >> limb
    size = max(int(np.abs(low).max()), int(np.abs(high).max()))
    need(size * size * len(pot.v) < 2**63 and (high * 2**limb + low == pot.v).all(), "the products of the convolution are too large")
    box = Box(np.abs(pot.m).max() + np.abs(names).max(initial=0))
    parts = [box.fill(pot.m, x) for x in (low, high)]
    out = []
    for g in names:
        at = box.index(g - pot.m)
        a, b = parts[0][at], parts[1][at]
        out.append(int(low @ a) + ((int(low @ b) + int(high @ a)) << limb) + (int(high @ b) << 2 * limb))
    return out


# --- projectors -------------------------------------------------------------------------------------------------------------------------------

def root_of_h():
    """C (balls) with C C^T = h, by Cholesky. It exists only if h > 0, and then h_- = 0, V_- = 0 and V_+ = (P C)(P C)^T."""
    _, h = bounds.columns()
    try:
        return bounds.cholesky(arb_mat(len(h), len(h), [ball(x) for row in h for x in row]))
    except bounds.Bad:
        raise Bad("h is not positive definite: V_- is not zero") from None


def radial(l, i, r, q2):
    """F_i(q) = Y_lm(q) times this at |q|^2 = q2, the transform of p_i without its factor (-i)^l, Y_1m(q) = sqrt(3 / 4 pi) q_m."""
    x, r = ball(r * r) * q2, ball(r)
    poly = {(0, 0): 4 * (2 * r**3).sqrt(), (0, 1): 8 * (2 * r**3 / 15).sqrt() * (3 - x), (1, 0): 8 * (r**5 / 3).sqrt()}[l, i]
    return arb.pi() * arb.pi().sqrt().sqrt() * poly * (-x / 2).exp()


def rows(m, k):
    """P(k): one list of five balls for each wave of m, exact up to the arithmetic (no polynomial). The column order is that of
    bounds.columns(): s_1, s_2, p_x, p_y, p_z. The factor (-i)^l is left out: h joins no two l, so it cancels in V_nl."""
    order = [(l, q, i) for l, q, i, _ in bounds.columns()[0]]
    radius = {l: r for l, r, _ in bounds.CHANNELS}
    den = int(np.lcm.reduce([x.denominator for x in k]))
    q = np.asarray(m) * den + np.array([int(x * den) for x in k])
    norm = (q * q).sum(1)
    u, table = bounds.unit(), {}
    y0, y1 = (1 / (4 * arb.pi())).sqrt(), (3 / (4 * arb.pi())).sqrt() * u / den
    scale = 1 / bounds.omega().sqrt()
    for n in np.unique(norm).tolist():
        q2 = u * u * n / den**2
        table[n] = [radial(l, i, radius[l], q2) * scale * (y0 if l == 0 else y1) for l, _, i in order]
    return [[f * (1 if l == 0 else x[c]) for f, (l, c, _) in zip(table[n], order)] for n, x in zip(norm.tolist(), q.tolist())]


def gram_of_all_rows():
    """P(k)^T P(k) summed over ALL reciprocal vectors, in balls that hold for every k (Lemma 1 of the projector note): the overlaps of the
    functions, plus the images, |sum over R != 0| <= sigma |p_i|_alpha |p_j|_alpha. As in bounds.curvature()."""
    cols, sigma = bounds.columns()[0], bounds.images()
    f = [c[3] for c in cols]
    size = [bounds.inner(x, x, bounds.ALPHA).sqrt() for x in f]
    n = len(f)
    return arb_mat(n, n, [bounds.inner(x, y) + arb(0, upper(sigma * size[i] * size[j])) for i, x in enumerate(f) for j, y in enumerate(f)])


def outer_norm(PC, C, gram):
    """>= || (V_+)_QQ || for Q = every wave that is not a row of PC = P(k) C, C C^T = h: no tail is left out.

    Proof. (V_+)_QQ = R R^T with R the rows Q of P C; R R^T and R^T R have the same norm, and R^T R = C^T (all rows) C - (PC)^T (PC).
    `bounds.top_level` proves a fraction above the largest eigenvalue."""
    PC = arb_mat(len(PC), len(PC[0]), [x for row in PC for x in row]) if isinstance(PC, list) else PC
    return bounds.top_level(C.transpose() * gram * C - PC.transpose() * PC)
