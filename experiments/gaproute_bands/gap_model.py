"""The crystal and the pseudopotential of the gap check, in one place: fcc argon in reduced Hartree-Fock (no exchange, no correlation),
GTH-PADE-q8, and the potential of one fixed trial density. Units Ry and bohr. Reciprocal vectors are integer triples of equal parity,
times u = 2 pi / a; k-points are triples of fractions in the same unit.

Source of the table: CP2K, data/GTH_POTENTIALS, master branch, entry `Ar GTH-PADE-q8`, read 2026-12-31 at
https://raw.githubusercontent.com/cp2k/cp2k/master/data/GTH_POTENTIALS :  2 6 | 0.40000000 1 -7.10000000 | 2 |
0.31738081 2 10.24948699 -2.16984522 / 5.60251627 | 0.35161921 1 4.97880101   (Hartree; the upper triangle of h by rows).
The projector part and the lattice constant are imported from ../gaproute_projectors/bounds.py. The form of the local part is that of
../gaproute/core.py (`radial`), with other numbers.
"""
import hashlib
import importlib.util
import os
import sys
from dataclasses import dataclass
from fractions import Fraction as Fr
from pathlib import Path

for _name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):     # read when numpy is loaded; no effect if it is loaded already
    os.environ[_name] = "1"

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
check = program("gaproute_check", HERE.parent / "gaproute" / "check.py")       # the reader of the files, and the lattice of the certificates
core = check.core
ball, upper = bounds.ball, bounds.upper
PREC = 128
ctx.prec = PREC

ZION, RLOC, CLOC = 8, Fr("0.4"), Fr("-7.1")                                  # valence charge, r_loc (bohr), C1 (Hartree); C2 = C3 = C4 = 0
BANDS = bounds.BANDS
C2 = Fr("1.9124496")                                                        # Theorem 1 of the projector note; bounds.curvature() proves it
V_BITS, RHO_BITS = 40, core.V_BITS                                          # v_G and the s_G of a trial file (56) are integers times 2^-bits
RECIPROCAL = ((-1, 1, 1), (1, -1, 1), (1, 1, -1))                             # m = g RECIPROCAL for the reduced coordinates g of core.lattice


class Bad(Exception):
    """A hypothesis that was not verified, by name, and with its number where there is one. Nothing is proved."""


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

FIELDS = {"crystal", "nk", "nq", "columns", "s", "shift", "u", "c0", "c1", "c2"}                 # of a trial file; used here: crystal, nq, s
NQ = 8000                                                                   # nq has to be below it: `local_tail` sums up to there


@dataclass
class Trial:
    """The trial density as it is used: nq, one integer s_G 2^56 for each star in the order of the file, and the sha256 of these integers.
    `sha` is the sha256 of the bytes they were read from, for information."""
    nq: int
    s: np.ndarray
    sha: str = ""

    def __post_init__(self):
        need(type(self.nq) is int and 0 < self.nq < NQ, f"0 < nq < {NQ}")
        need(isinstance(self.s, np.ndarray) and self.s.dtype == np.int64 and self.s.ndim == 1 and self.s.size, "s: one int64 for each star")
        need(core.largest(self.s) < 1 << 62, "s: a value of 2^62 or more")
        self.s = self.s.copy()
        self.s.flags.writeable = False

    @property
    def digest(self):
        """sha256 of nq and the integers of s as little-endian int64: the density_digest of the energy checker."""
        return hashlib.sha256(np.concatenate(([self.nq], self.s)).astype("<i8").tobytes()).hexdigest()


def read_trial(path):
    """The density of a trial file of the energy checker (untrusted). The file is read once: `check.load` hashes and decodes the same bytes, and
    refuses pickles and two entries of one name. The names have to be those of FIELDS. Type, shape and range are tested for what the proof uses:
    crystal, nq and s. Of the other seven fields nothing is tested but that they are there and can be decoded.
    The byte planes of s are put together in the machine's order (`check.unshuffle`), so only a little-endian machine is allowed."""
    need(sys.byteorder == "little", "trial file: it is read on little-endian machines only")
    try:
        data, sha = check.load(path)
        need(set(data) == FIELDS, "the fields are not those of a trial file of argon")
        name = data["crystal"]
        need(isinstance(name, np.ndarray) and name.dtype.kind == "U" and name.shape == () and str(name) == "ar", "crystal: not ar")
        nq = int(check.field(data, "nq", np.int64))
        s = check.unshuffle(check.field(data, "s", np.uint8, 8, range(1, 1 << 30)), (-1,))
    except (core.Bad, OSError) as x:
        raise Bad(f"trial file: {x}") from x
    return Trial(nq, s, sha)


def spread(trial):
    """The vectors with |m|^2 <= nq, the star of each, the names of the stars, and the integer s_G 2^56 of each star.

    The file has one integer for each star but G = 0, in the order in which the stars begin in core.lattice (by |G|^2, then lexicographically in
    reduced coordinates g; m = g RECIPROCAL). The stars there are the orbits of the integer matrices that keep the metric; for this lattice they
    are the 48 signed permutations of m."""
    g, n = core.lattice(core.FCC, trial.nq)
    m = g @ np.array(RECIPROCAL)
    need(((m * m).sum(1) == n).all() and not n[0], "the two forms of the lattice")
    where, names = stars(m)
    begin = np.unique(where, return_index=True)[1]                           # the first member of each star
    place = np.empty(len(names), np.int64)
    place[np.argsort(begin)] = np.arange(len(names))                         # G = 0 has place 0 and no integer
    need(len(trial.s) == len(names) - 1, f"s: {len(trial.s)} integers for {len(names) - 1} stars")
    return m, where, names, np.concatenate(([0], trial.s))[place]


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
    """v on the vectors m: integers times 2^-V_BITS, with v_0 = 0, v_G = v_-G and the symmetry of the cube. Let w0 be the potential of the
    trial density: w0_0 = 0, w0_G = V_G + h_G s_G for 0 < |G|^2 <= nq u^2 and w0_G = V_G (the local part) for all larger G.
    tau >= ||w - v||, as an operator at every k, for EVERY potential w with

        w_-G = conj(w_G) for all G,   w_0 = 0,   |w_G - w0_G| <= 2^-56 for 0 < |G|^2 <= nq u^2,   w_G = w0_G or w_G = 0 for each larger G.   (W)

    The first condition makes H self-adjoint; without it lambda_5 has no meaning. The bound of the norm does not need it.
    Two of them matter: w0 itself, and the potential of the energy checker (w0 rounded to the nearest multiples of 2^-56 and cut at nq). Rounding
    some approximation of w0 to that grid is not enough; an error of at most 2^-57 before the rounding is (GAP.md)."""
    m: np.ndarray
    v: np.ndarray
    tau: arb
    b: arb


def potential(m, where, names, density):
    """v from one integer s_G 2^56 per star (`spread`), h_G = 8 pi / (Omega |G|^2).

    tau: a convolution has norm at most the sum of the moduli of its coefficients. For |G|^2 <= nq u^2, |w_G - v_G| <= |w0_G - v_G| + 2^-56 by (W); for
    larger G, v_G = 0 and |w_G| <= |V_G|. So tau = sum |w0_G - v_G| + (their number) 2^-56 + `local_tail`. b = sum |v_G| >= ||v|| >= ||v_QQ||
    for every set Q, for the same reason."""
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
            continue
        if n not in known:
            known[n] = local(n), 8 * arb.pi() / (bounds.omega() * bounds.unit()**2 * n)
        exact = known[n][0] + known[n][1] * arb(int(density[i])) * arb(2)**(-RHO_BITS)
        near = floor_ball(exact * 2**V_BITS)
        need(abs(near) < 2**52, "a coefficient of the potential too large for a float")
        out[i] = near
        tau += full * (upper(exact - arb(near) * arb(2)**(-V_BITS)) + arb(2)**(-RHO_BITS))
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
    """C (balls) with C C^T = h, by Cholesky. If every pivot is proved positive, then h > 0, h_- = 0, V_- = 0 and
    V_+ = (P C)(P C)^T. If not, nothing follows about V_-."""
    _, h = bounds.columns()
    try:
        return bounds.cholesky(arb_mat(len(h), len(h), [ball(x) for row in h for x in row]))
    except bounds.Bad:
        raise Bad("h > 0 is not proved: a pivot is not positive, or not decided") from None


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
