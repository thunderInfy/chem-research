"""The sodium model of ../nogap_float in exact numbers and balls, and what is computed at one k-point.

bcc sodium, a = 4.2906 angstrom, one atom at the origin, half a pair per cell, reduced Hartree-Fock (no exchange, no correlation, no
smearing), GTH-PADE-q1. Units Ry and bohr. Reciprocal vectors are integer triples m with an even sum, times u = 2 pi / a; the k-points of the
grid are K / L in the same unit, K an integer triple with an even sum. Proofs: notes/no-gap-sodium.md.

Imported: matrices with an error radius and the test `positive` (../gaproute_bands/gap_floats.py), v_PQ v_QP (`leak`, gap_lemma7.py), the
stars, the exact square of v and the radial projectors (gap_model.py), Cholesky and the largest eigenvalue in balls
(../gaproute_projectors/bounds.py), the projectors' overlaps and the proof of C2 (../nogap_curvature/curvature.py).
"""
import json
import math
import sys
from dataclasses import dataclass
from fractions import Fraction as Fr
from itertools import permutations, product
from pathlib import Path

HERE = Path(__file__).resolve().parent
for name in ("nogap_curvature", "gaproute_bands"):
    sys.path.insert(0, str(HERE.parent / name))
import curvature as cv  # noqa: E402
import gap_floats as gf  # noqa: E402
import gap_lemma7 as lemma  # noqa: E402
import gap_model as gm  # noqa: E402
import numpy as np  # noqa: E402
from flint import arb, arb_mat, ctx  # noqa: E402
from scipy.linalg import eigh  # noqa: E402

Bad, need, ball, Mat = gm.Bad, gm.need, gm.ball, gf.Mat
FAULTS = (Bad, gm.bounds.Bad, cv.Refused, ValueError, KeyError, TypeError, OverflowError, OSError, np.linalg.LinAlgError)
PREC, V_BITS, S_BITS = 128, 40, 48
A = 2 * cv.CASES["na"]["step"]                              # the cubic edge in bohr, a fraction
ZION, RLOC, C1LOC = 1, Fr("0.88550938"), Fr("-1.23886713")   # GTH-PADE-q1, Hartree
C2 = Fr("1.38603")                                          # notes/no-gap-curvature.md; proved again in every run
PAIRS = Fr(1, 2)
NV = 150                                                    # v is kept for |m|^2 <= NV
TOP = Fr(2)                                                 # Ry; every level threshold alpha is below it
SLACK = 2.0**-23                                            # Ry, given away in every level: far above the rounding
OPERATIONS = [(p, s) for p in permutations(range(3)) for s in product((1, -1), repeat=3)]


def unit():
    return 2 * arb.pi() / ball(A)


def omega():
    return ball(A)**3 / 2


def below(x):
    return -gf.above(-x)


# --- lattice and grid --------------------------------------------------------------------------------------------------------------------

def dual(bound):
    """All integer triples with an even sum and |m|^2 <= bound."""
    r = np.arange(-math.isqrt(bound), math.isqrt(bound) + 1)
    m = np.stack(np.meshgrid(r, r, r, indexing="ij"), -1).reshape(-1, 3)
    return m[(m.sum(1) % 2 == 0) & ((m * m).sum(1) <= bound)]


def members(name):
    """Number of triples in the star of x >= y >= z >= 0."""
    return 2**sum(t > 0 for t in name) * (1, 3, 6)[len(set(name)) - 1]


def orbits(L):
    """The grid (1/L) dual / dual under the 48 operations: [(K, size)], K a shortest member with x >= y >= z >= 0."""
    need(type(L) is int and 1 <= L <= 256, "1 <= L <= 256")
    i = np.stack(np.meshgrid(*[np.arange(L)] * 3, indexing="ij"), -1).reshape(-1, 3)
    K = np.stack([i[:, 1] + i[:, 2], i[:, 0] + i[:, 2], i[:, 0] + i[:, 1]], -1)
    least = np.arange(L**3)
    for p, s in OPERATIONS:
        g = K[:, p] * np.array(s)
        j = (g.sum(1)[:, None] - 2 * g) // 2 % L             # the inverse of K(i); g has an even sum
        least = np.minimum(least, (j[:, 0] * L + j[:, 1]) * L + j[:, 2])
    first, size = np.unique(least, return_counts=True)
    shifts = L * dual(12)
    out = []
    for f, n in zip(first, size.tolist()):
        near = np.sort(np.abs(K[f] + shifts), axis=1)[:, ::-1]
        out.append((tuple(min(near.tolist(), key=lambda t: (sum(x * x for x in t), t))), n))
    need(sum(n for _, n in out) == L**3, "the orbits do not fill the grid")
    return out


def mesh(L):
    """<S>, S_max, <|delta|^2> of the grid, in Ry (b = 4 pi / (a L); notes/no-gap-route.md)."""
    b2 = (2 * unit() / L)**2
    return b2 / 6, b2 / 4, 3 * b2 / 32


# --- the trial density -------------------------------------------------------------------------------------------------------------------

def star_list(last):
    r = range(math.isqrt(last) + 1)
    rows = [(x * x + y * y + z * z, x, y, z) for x in r for y in r[:x + 1] for z in r[:y + 1] if (x + y + z) % 2 == 0]
    return [t[1:] for t in sorted(rows) if t[0] <= last]


@dataclass
class Sigma:
    """One integer per star: sigma_G 2^48 in electrons per cell. The list has to be complete and in order, and sigma_0 = 2N exactly. With one
    value for each star sigma is real, even and unchanged by the 48 operations."""
    stars: list
    value: list

    def __post_init__(self):
        need(all(type(x) is int for t in self.stars for x in t) and all(type(x) is int for x in self.value), "sigma: integers")
        need(len(self.stars) == len(self.value) > 1, "sigma: one integer per star")
        last = sum(x * x for x in self.stars[-1])
        need(0 < last <= NV and list(map(tuple, self.stars)) == star_list(last), "sigma: the stars are not the complete list in order")
        need(self.value[0] == 2 * PAIRS * 2**S_BITS, "sigma: the number of electrons is not 2N")
        need(max(map(abs, self.value)) <= 2**S_BITS, "sigma: a coefficient above 1")

    def table(self):
        return {tuple(t): Fr(x, 2**S_BITS) for t, x in zip(self.stars, self.value)}


def read_sigma(path):
    data = json.loads(Path(path).read_text())
    need(data["bits"] == S_BITS, "sigma: bits")
    return Sigma([row[:3] for row in data["stars"]], [row[3] for row in data["stars"]])


def local(n):
    """The local part at |G|^2 = n u^2 > 0 in Ry: (2/Omega) exp(-q^2 r^2/2) (-4 pi Z/q^2 + (2 pi)^(3/2) r^3 C1)."""
    q2, r = unit()**2 * n, ball(RLOC)
    return 2 / omega() * (-q2 * r * r / 2).exp() * (-4 * arb.pi() * ZION / q2 + (2 * arb.pi()).sqrt()**3 * r**3 * ball(C1LOC))


def local_tail(n0, far=400):
    """>= sum |V_G| over |m|^2 > n0. At most 2 (2 sqrt(n) + 1)^2 triples have |m|^2 = n. |local(n)| exp(n u^2 r^2/2) falls with n because both
    terms have one sign, so beyond `far` the bounds fall at least by `ratio` each time."""
    need(C1LOC <= 0 < ZION, "the signs of the local part")

    def term(n):
        return 2 * (2 * arb(n).sqrt() + 1)**2 * abs(local(n))
    ratio = (-(unit() * ball(RLOC))**2 / 2).exp() * (arb(far) + 1) / far
    need(ratio < 1, "the tail of the local part does not decrease")
    return sum((term(n) for n in range(n0 + 1, far + 1)), arb(0)) + term(far + 1) / (1 - ratio)


def hartree(n):
    """8 pi / (Omega |G|^2) at |G|^2 = n u^2."""
    return 8 * arb.pi() / (omega() * unit()**2 * n)


def potential(sigma):
    """gm.Potential with integers v 2^40 for |m|^2 <= NV; tau >= the sum of |v_exact - v| over all G, b = the sum of |v|."""
    m = dual(NV)
    where, names = gm.stars(m)
    size, rho = np.bincount(where), sigma.table()
    out, tau = np.zeros(len(names), np.int64), arb(0)
    for i, name in enumerate(map(tuple, names.tolist())):
        n = sum(x * x for x in name)
        need(size[i] == members(name), "an incomplete star")
        if n == 0:
            continue
        exact = local(n) + hartree(n) * ball(rho.get(name, Fr(0)))
        out[i] = gm.floor_ball(exact * 2**V_BITS)
        need(abs(int(out[i])) < 2**52, "a coefficient of v too large for a float")
        tau += int(size[i]) * abs(exact - arb(int(out[i])) * arb(2)**-V_BITS)
    v = out[where]
    return gm.Potential(m, v, arb(gm.upper(tau + local_tail(NV))), arb(int(np.abs(v).sum())) * arb(2)**-V_BITS)


# --- projectors -------------------------------------------------------------------------------------------------------------------------

ATOM = cv.atom("na")


def rows(q, n2, L):
    """P(k) for the waves q / L (integer triples, |q|^2 = n2): columns s1, s2, px, py, pz in balls."""
    u, (rs, _, rp) = unit() / L, ATOM.r
    y0, y1, scale = (1 / (4 * arb.pi())).sqrt(), (3 / (4 * arb.pi())).sqrt() * u, 1 / omega().sqrt()
    table = {}
    for n in set(n2):
        q2 = u * u * n
        table[n] = [scale * y * gm.radial(l, i, r, q2) for l, i, r, y in ((0, 0, rs, y0), (0, 1, rs, y0), (1, 0, rp, y1))]
    return [[t[0], t[1], t[2] * x[0], t[2] * x[1], t[2] * x[2]] for x, t in zip(q, (table[n] for n in n2))]


def gram_above(atom):
    """5 x 5 balls G with P(k)* P(k) <= G for every k, all waves included: the overlaps on one atom plus a diagonal for the other atoms. The
    argument is that of curvature.allowances with weights 1, for the three groups without a power of z."""
    counts, groups = cv.shells(atom.member), [(0, g) for g in range(3)]
    more = []
    for a in groups:
        more.append(5 * cv.TINY + sum(cv.tail(atom, a, b, cv.SHELLS) + sum(c * cv.overlap(atom, a, b, n * atom.step**2) for n, c in counts.items())
                                       for b in groups))
    own = cv.gram(atom)
    return arb_mat(5, 5, [ball(own[i][j]) + (ball(more[cv.GROUP[i]]) if i == j else 0) for i in range(5) for j in range(5)])


# --- one k-point ------------------------------------------------------------------------------------------------------------------------

def negative_part(X, extra=0.0):
    """A number >= Tr(X)_- for every symmetric matrix in the Mat X. If X + T T^T > 0 then Tr(X)_- <= Tr T T^T = |T|_F^2."""
    e, Y = np.linalg.eigh((X.M + X.M.T) / 2)
    slack = max(1e-12, 8 * X.e, 1e-13 * np.abs(e).max()) + extra
    keep = e < 2 * slack
    if not keep.any():
        need(gf.positive(X, slack / 2) is not None, "a small matrix > 0")
        return 0.0
    T = Y[:, keep] * np.sqrt(np.maximum(-e[keep], 0) + 2 * slack)
    need(gf.positive(X + Mat(T) @ Mat(T).T, slack / 2) is not None, "the negative part of a small matrix")
    return gf.up(gf.norm(T)**2)


class Sodium:
    def __init__(self, sigma, cut=40.0, eta=Fr(1, 10**5), c2=C2, atom=ATOM):
        """cut: the block P has the waves with |G+k|^2 below about `cut` Ry."""
        ctx.prec = PREC
        need(1 < cut <= 200 and 0 < eta < 1, "1 < cut <= 200 and 0 < eta < 1")
        self.sigma, self.cut, self.eta, self.c2 = sigma, float(cut), Fr(eta), Fr(c2)
        need(cv.accepts(atom, self.c2), f"C2 = {c2} bounds the curvature of V_nl")
        self.pot, self.u2, self.gram = potential(sigma), unit()**2, gram_above(atom)
        h11, h12, h22, hp = atom.h                          # Ry
        h = [[h11, h12, 0, 0, 0], [h12, h22, 0, 0, 0], [0, 0, hp, 0, 0], [0, 0, 0, hp, 0], [0, 0, 0, 0, hp]]
        self.C = gm.bounds.cholesky(arb_mat(5, 5, [ball(Fr(x)) for row in h for x in row]))     # C C^T = h > 0: V_nl = (PC)(PC)^T
        m = dual(max(NV, int(4 * self.cut / float(self.u2.mid())) + 2))       # every difference of two waves of P
        where, names = gm.stars(m)
        self.box = gm.Box(int(np.abs(m).max()))
        self.v = np.full(self.box.side**3, np.nan)          # a difference that is not in the table spoils the check
        self.v2, self.star = self.v.copy(), np.full(self.box.side**3, -1)
        at = self.box.index(m)
        self.v[at] = 0.0
        self.v[self.box.index(self.pot.m)] = self.pot.v * 2.0**-V_BITS
        pairs = [gf.nearest(arb(x) * arb(2)**(-2 * V_BITS)) for x in gm.squares(self.pot, names)]
        self.v2[at], self.v2_radius = np.array([p[0] for p in pairs])[where], max(p[1] for p in pairs)
        self.star[at], self.names = where, [tuple(t) for t in names.tolist()]

    def block(self, K, L):
        """The waves of P as triples m, q = L m + K, |q|^2, and a lower bound of |q|^2 outside P."""
        K = np.array(K)
        need(K.sum() % 2 == 0 and np.abs(K).max() <= L, "a k-point of the grid")
        last = int(self.cut / float(self.u2.mid()) * L * L)
        side = math.isqrt(last) // L + 2                    # |L m_i + K_i| <= sqrt(last) needs |m_i| < sqrt(last)/L + 1
        m = dual(3 * side**2)
        n2 = ((L * m + K)**2).sum(1)
        m, n2 = m[n2 <= last], n2[n2 <= last]
        order = np.lexsort((m[:, 2], m[:, 1], m[:, 0], n2))
        return m[order], (L * m + K)[order], n2[order].tolist(), last + 1

    def matrices(self, K, L):
        """H_PP and the matrix F of Proposition 1, with the cut potential v: H(k) - alpha >= (F - alpha) + 0 on P + Q for alpha <= TOP."""
        m, q, n2, outside = self.block(K, L)
        n, scale = len(m), self.u2 / L**2
        diff = self.box.index(m[:, None] - m[None])
        v = Mat(self.v[diff])
        E = lemma.leak(v, Mat(self.v2[diff], gf.up(n * self.v2_radius)))
        need(np.isfinite(E.M).all(), "a difference of two waves is missing")
        P = arb_mat(rows(q.tolist(), n2, L))
        PC = P * self.C
        missing = self.gram - P.transpose() * P             # >= P_Q* P_Q
        r = (1 / ball(self.eta) - 1) * ball(gm.bounds.top_level(self.C.transpose() * missing * self.C))
        c = below(scale * outside - self.pot.b - ball(TOP) - r)
        need(c > 0, f"c > 0 (c = {c:.4g})")
        PC = Mat.balls([[PC[a, b] for b in range(5)] for a in range(n)])
        Vnl = PC @ PC.T
        H = v + gf.diagonal([scale * x for x in n2]) + Vnl
        F = H + Vnl.times(-ball(self.eta)) + E.times(-1 / arb(c))
        return dict(m=m, diff=diff, H=H, F=F, E=E, P=P, PC=PC, missing=missing, c=c, r=gf.above(r))

    def levels(self, F, floor, most=20):
        """(Y, alpha, low): floats with lambda_i(H(k)) >= low_i for i <= len(low) and lambda_i >= alpha for larger i (Proposition 1). H has the
        exact potential here: tau is subtracted. alpha >= `floor`, inside a step between two levels."""
        e, Y = eigh((F.M + F.M.T) / 2, subset_by_index=[0, min(most, len(F.M)) - 1])
        r = next((i for i in range(1, len(e)) if e[i] > floor + 0.02 and e[i] - e[i - 1] > 0.01), None)
        need(r is not None and e[r] < TOP, "a step between two levels above the threshold")
        alpha = float(np.float32(max((e[r] + e[r - 1]) / 2, e[r] - 0.1, floor + 0.01)))
        Y, e = Y[:, :r], e[:r]
        D = alpha - e + SLACK
        need((D > 0).all(), "D > 0")
        T = Y * np.sqrt(D)
        need(self.holds(F, alpha, T), f"F - alpha + T T^T > 0 (alpha = {alpha:.6g})")
        # the nonzero eigenvalues of T T^T are those of T^T T, and T^T T <= diag(t_i) + |off|_F
        S = Mat(T).T @ Mat(T)
        t = np.diag(S.M)
        off = gf.up(gf.norm(S.M - np.diag(t)) + S.e)
        tau = ball(self.pot.tau)
        low = [below(arb(alpha) - arb(x) - arb(off) - tau) for x in np.sort(t)[::-1].tolist()]
        return Y, below(arb(alpha) - tau), low

    def holds(self, F, alpha, T):
        """F - alpha + T T^T > 0 on P, for floats alpha <= TOP and T. Then H >= alpha - T T^T in the infinite basis (Proposition 1)."""
        need(alpha <= TOP, "alpha <= TOP")
        X = F + Mat(np.diag(np.full(len(F.M), -alpha))) + Mat(T) @ Mat(T).T
        return gf.positive(X, SLACK / 4) is not None

    def occupied(self, Y, H, diff):
        """For the columns Y made orthonormal by (Y^T Y)^(-1/2), and occupations f: Tr H gamma <= sum f_i up_i, and the density of gamma summed
        over star s is sum f_i dens[i, s], with an error of at most sum f_i err_i in each single coefficient (section 4 of the note)."""
        n, r = Y.shape
        S = Mat(Y).T @ Mat(Y)
        delta = gf.up(gf.norm(S.M - np.eye(r)) + gf.up(S.e + 2.0**-53 * r))
        need(delta <= 0.25, f"the columns are far from orthonormal ({delta:.2g})")
        M = Mat(Y).T @ (H @ Mat(Y))
        turn = gf.up((2 + delta) * delta)
        slip = gf.up(M.e + gf.up(turn * gf.up(gf.norm(M.M) + M.e)))
        up = [gf.above(arb(x) + arb(slip) + self.pot.tau) for x in np.diag(M.M).tolist()]
        star = self.star[diff]
        need((star >= 0).all(), "a difference of two waves is missing")
        dens = np.array([np.bincount(star.ravel(), (y[:, None] * y).ravel(), len(self.names)) for y in Y.T])
        one = [gf.up(float(np.abs(y).sum()) * (1 + n * 2.0**-50)) for y in Y.T]
        err = [gf.up(gf.up(gf.gamma(n * n) * x * x) + gf.up(turn * (1 + delta))) for x in one]
        return delta, up, dens, err

    def point(self, K, L, floor):
        """All that the assembly needs of one k-point."""
        x = self.matrices(K, L)
        Y, alpha, low = self.levels(x["F"], floor)
        delta, up, dens, err = self.occupied(Y, x["H"], x["diff"])
        return dict(K=list(K), waves=len(x["m"]), c=x["c"], r=x["r"], alpha=alpha, low=low, up=up, err=err, defect=delta, dens=dens.tolist())
