"""The crystal, the pseudopotential, the symmetry and the trial file of the gap check of diamond: reduced Hartree-Fock (no exchange, no
correlation), GTH-PADE-q4, a = 3.566810 angstrom, and the potential of one fixed trial density. Units Ry and bohr. Reciprocal vectors are
integer triples m of equal parity, times u = 2 pi / a; k-points are triples of fractions in the same unit. The origin is the middle of a bond
and the atoms are at +-(1, 1, 1) a / 8. Proofs: notes/gap-route-diamond-symmetry.md (Lemmas D1 to D3).

The numbers of the local part are those of ../gaproute_general/floats.py (GTH-PADE-q4 of carbon, in Hartree). The projector part and a are
imported from ../diamond_projectors/bounds.py. What does not depend on the crystal is imported from ../gaproute_bands/gap_model.py, the argon
program. Its functions `local`, `local_tail`, `potential`, `read_trial`, `spread`, `root_of_h`, `rows`, `gram_of_all_rows` and `outer_norm`
are for argon; those that are needed have a diamond version here.
"""
import hashlib
import sys
from dataclasses import dataclass
from fractions import Fraction as Fr
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "gaproute_bands"))
import gap_model as gm  # noqa: E402

import numpy as np  # noqa: E402
from flint import arb, arb_mat, ctx  # noqa: E402

Bad, need, ball, upper, lattice, check, core = gm.Bad, gm.need, gm.ball, gm.upper, gm.lattice, gm.check, gm.core
proj = gm.program("diamond_projectors_bounds", HERE.parent / "diamond_projectors" / "bounds.py")
unit, omega = proj.g.unit, proj.g.omega                                     # 2 pi / a and the volume of the cell of diamond, as balls
PREC, V_BITS, RHO_BITS = gm.PREC, gm.V_BITS, gm.RHO_BITS
ctx.prec = PREC

ZION, RLOC, C1LOC, C2LOC = 4, Fr("0.34883045"), Fr("-8.51377110"), Fr("1.22843203")
BANDS, H = proj.BANDS, proj.H                                               # 4; the one number h of the s projector, in Ry
C2 = Fr("1.7665430")                                                        # Theorem 1 of the projector note; proj.curvature() proves it
NQ = 8000                                                                   # nq has to be below it: `local_tail` sums up to there


# --- the sign of an operation, and the stars --------------------------------------------------------------------------------------------------

def sign(m):
    """epsilon(m), the value at m over the value at the representative x >= y >= z >= 0 of its star: the product of (-1)^(|m_i|/2) over E, with E
    the negative components if their number is even, and the other components if it is odd."""
    m = np.asarray(m)
    minus = m < 0
    E = np.where((minus.sum(-1) % 2 == 0)[..., None], minus, ~minus)
    total = (np.abs(m) * E).sum(-1)
    need((total % 2 == 0).all(), "a triple whose components have not the same parity")
    return 1 - total % 4                                                    # total = 0 or 2 modulo 4


def check_signs(m, names, signs):
    """Lemma D1 at each row of m against its representative, in exact numbers: cos goes to sign cos, sin to +-sign sin, - if the number of negative
    components is odd. One of the two is not 0 and the other component signs are given, so this leaves one value of the sign only."""
    def table(sigma):                                                        # cos(pi sigma / 4) = a + b / sqrt(2) as the integer 2 a + b
        return np.array([2, 1, 0, -1, -2, -1, 0, 1])[sigma % 8]
    at, rep, odd = m.sum(1), names.sum(1), 1 - 2 * ((m < 0).sum(1) % 2)
    need((np.abs(signs) == 1).all() and (table(at) == signs * table(rep)).all() and (table(at - 2) == odd * signs * table(rep - 2)).all(),
         "the signs inside a star are not those of the two atoms")


def killed(names):
    """Lemma D2: the stars on which the symmetry allows 0 only."""
    return (names.sum(-1) % 4 == 2) & (names == 0).any(-1)


def representatives(nq):
    """The stars of a trial file: x >= y >= z >= 0 of equal parity, 0 < |m|^2 <= nq, by |m|^2 and then lexicographically."""
    names = gm.stars(lattice(nq))[1]
    norm = (names * names).sum(1)
    return names[np.lexsort((names[:, 2], names[:, 1], names[:, 0], norm))][1:]


def eighths(sigma):
    """cos(pi sigma / 4) and sin(pi sigma / 4)."""
    half = 1 / arb(2).sqrt()
    table = [arb(1), half, arb(0), -half, arb(-1), -half, arb(0), half]
    return table[int(sigma) % 8], table[(int(sigma) - 2) % 8]


# --- the trial file ---------------------------------------------------------------------------------------------------------------------------

FIELDS = gm.FIELDS | {"stars"}


@dataclass
class Trial:
    """nq, the representatives and the integer s_G 2^56 of each. `sha` is the sha256 of the bytes they were read from, for information."""
    nq: int
    stars: np.ndarray
    s: np.ndarray
    sha: str = ""

    def __post_init__(self):
        need(type(self.nq) is int and 3 <= self.nq < NQ, f"3 <= nq < {NQ}")
        need(all(isinstance(x, np.ndarray) and x.dtype == np.int64 for x in (self.stars, self.s)), "stars and s: int64")
        want = representatives(self.nq)
        need(self.stars.shape == want.shape, f"stars: shape {self.stars.shape} and not {want.shape}")
        wrong = np.flatnonzero((self.stars != want).any(1))
        need(not wrong.size, f"stars: row {wrong[:1]} is not the representative that belongs there")
        need(self.s.shape == (len(want),), f"s: {self.s.shape} integers for {len(want)} stars")
        need(core.largest(self.s) < 1 << 62, "s: a value of 2^62 or more")
        wrong = np.flatnonzero(killed(want) & (self.s != 0))
        need(not wrong.size, f"s: not 0 on a star where the symmetry allows 0 only, {want[wrong[:1]].tolist()}")
        self.stars, self.s = self.stars.copy(), self.s.copy()
        self.stars.flags.writeable = self.s.flags.writeable = False

    @property
    def digest(self):
        """sha256 of nq, the representatives (by rows) and the integers of s, as little-endian int64. The energy half has to print the same."""
        return hashlib.sha256(np.concatenate(([self.nq], self.stars.ravel(), self.s)).astype("<i8").tobytes()).hexdigest()


def read_trial(path):
    """The density of a trial file (untrusted; the format is in the README). Proofs here use crystal, nq, stars and s. Of the other seven fields,
    which belong to the energy half, type, shape, range and finiteness are tested, and that is all."""
    need(sys.byteorder == "little", "trial file: it is read on little-endian machines only")
    try:
        data, sha = check.load(path)
        need(set(data) == FIELDS, "the fields are not those of a trial file of diamond")
        name = data["crystal"]
        need(isinstance(name, np.ndarray) and name.dtype.kind == "U" and name.shape == () and str(name) == "diamond", "crystal: not diamond")
        nq, nk, r = (int(check.field(data, x, np.int64)) for x in ("nq", "nk", "columns"))
        need(0 < nq < NQ and 0 <= nk < 100000 and 0 <= r < 1000 and (nk > 0) == (r > 0), "sizes")
        stars = check.field(data, "stars", np.int64, range(1, 1 << 30), 3)
        s = check.unshuffle(check.field(data, "s", np.uint8, 8, range(1, 1 << 30)), (-1,))
        shift = check.field(data, "shift", np.int64, r)
        need(((0 <= shift) & (shift <= core.U_BITS)).all(), "shift")
        check.field(data, "u", np.uint8, 8, r * len(lattice(nk)) if r else 0)
        for x in ("c0", "c1", "c2"):
            need(np.isfinite(check.field(data, x, np.float64, *[range(1, 65)] * 3, BANDS, r)).all(), f"{x}: not finite")
    except (core.Bad, OSError) as x:
        raise Bad(f"trial file: {x}") from x
    return Trial(nq, stars, s, sha)


# --- the local potential ------------------------------------------------------------------------------------------------------------------------

def local(n):
    """The local part of one atom at |G|^2 = n u^2, n > 0, in Ry, without its phase:
    (2/Omega) exp(-q^2 r^2/2) (-4 pi Z / q^2 + (2 pi)^(3/2) r^3 (C1 + C2 (3 - q^2 r^2))). The crystal has this times 2 cos(pi sigma / 4)."""
    q2, r = unit()**2 * n, ball(RLOC)
    x = q2 * r * r
    short = (2 * arb.pi()).sqrt()**3 * r**3 * (ball(C1LOC) + ball(C2LOC) * (3 - x))
    return 2 / omega() * (-x / 2).exp() * (-4 * arb.pi() * ZION / q2 + short)


def local_tail(n0, far=NQ):
    """>= the sum of |V_G| of the local part of the crystal over all reciprocal vectors with |G|^2 > n0 u^2 (Lemma D3)."""
    need(C1LOC + 3 * C2LOC <= 0 <= C2LOC and ZION > 0 and 0 < n0 < far, "the signs of the local part")

    def term(n):
        return 2 * (2 * arb(n).sqrt() + 1)**2 * 2 * abs(local(n))
    ratio = (-(unit() * ball(RLOC))**2 / 2).exp() * ((arb(far) + 1) / far)**2
    need(ratio < 1, "the tail of the local part does not decrease")
    return upper(sum((term(n) for n in range(n0 + 1, far + 1)), arb(0)) + term(far + 1) / (1 - ratio))


def members(x, y, z):
    """The number of triples in the star of x >= y >= z >= 0: signs times orders."""
    return 2**sum(t > 0 for t in (x, y, z)) * (1, 3, 6)[len(set((x, y, z))) - 1]


def potential(trial):
    """v from the trial density, as `gm.Potential`, whose docstring has the condition (W) on w. With w0_G = V_G + 8 pi s_G / (Omega |G|^2), V_G the
    local part of the crystal, tau and b are bounds for the same reasons as in gm.potential: a convolution has norm at most the sum of the moduli
    of its coefficients. v is made at the representatives and taken to the star with `sign`, so (S) of the note holds exactly; w0 has it too."""
    m = lattice(trial.nq)
    where, names = gm.stars(m)
    size = np.bincount(where)
    value = dict(zip(map(tuple, trial.stars.tolist()), trial.s.tolist(), strict=True))
    out, tau, known = np.zeros(len(names), np.int64), arb(0), dict()
    for i, name in enumerate(names.tolist()):
        n = sum(x * x for x in name)
        full = members(*name)
        need(size[i] == full, "an incomplete star")
        if n == 0:
            continue
        if n not in known:
            known[n] = local(n), 8 * arb.pi() / (omega() * unit()**2 * n)
        exact = known[n][0] * 2 * eighths(sum(name))[0] + known[n][1] * arb(value.pop(tuple(name))) * arb(2)**(-RHO_BITS)
        near = gm.floor_ball(exact * 2**V_BITS)
        need(abs(near) < 2**52, "a coefficient of the potential too large for a float")
        out[i] = near
        tau += full * (upper(exact - arb(near) * arb(2)**(-V_BITS)) + arb(2)**(-RHO_BITS))
    need(not value, "a star of the trial density was not used")
    need(not out[killed(names)].any(), "v is not 0 on a star where the symmetry allows 0 only")
    signs = sign(m)
    check_signs(m, names[where], signs)
    v = out[where] * signs
    # every vector with |m|^2 <= nq is in m, so local_tail(nq) has all the rest
    return gm.Potential(m, v, arb(upper(tau + local_tail(trial.nq))), arb(int(sum(map(abs, v.tolist())))) * arb(2)**(-V_BITS))


# --- the two projector columns ------------------------------------------------------------------------------------------------------------------

def rows(m, k):
    """P(k): for each wave the two balls sqrt(2/Omega) F(|k+G|) cos(G.r1) and sqrt(2/Omega) F(|k+G|) sin(G.r1), with F^2 = `proj.density`."""
    den = int(np.lcm.reduce([x.denominator for x in k]))
    q = np.asarray(m) * den + np.array([int(x * den) for x in k])
    norm = (q * q).sum(1)
    u2, scale = unit()**2, (2 / omega()).sqrt()
    table = dict((n, scale * proj.density(u2 * n / den**2).sqrt()) for n in np.unique(norm).tolist())
    return [[table[n] * x for x in eighths(s)] for n, s in zip(norm.tolist(), np.asarray(m).sum(1).tolist(), strict=True)]


def gram_of_all_rows():
    """P(k)^T P(k) summed over ALL reciprocal vectors, in balls that hold for every k (section 4 of the note)."""
    f = proj.moment(0)
    images = arb(0, upper(arb(proj.spread(f, f, proj.same)) + arb(proj.spread(f, f, proj.between))))
    own = proj.g.inner(f, f)
    return arb_mat(2, 2, [own + images, images, images, own + images])


def outer_norm(P, gram):
    """>= || (V_+)_QQ || for Q = every wave that is not a row of P = P(k): the largest eigenvalue of h (all rows - these rows), 2 x 2."""
    return proj.top_level((gram - P.transpose() * P) * ball(H))
