"""The nonlocal part of diamond as a polynomial with binary coefficients, and its inner products with the columns.

V_nl(k) = h (C C^T + S S^T), h = `dm.H` > 0, rows G = u m, with

    C(G) = (2/Omega)^(1/2) F(|k+G|) cos(pi sigma(m) / 4),     S(G) = (2/Omega)^(1/2) F(|k+G|) sin(pi sigma(m) / 4),     sigma(m) = m_1 + m_2 + m_3.

The origin is the middle of a bond. P~(k) is the Taylor polynomial of the two columns P = (C, S) of total degree d about W/2 on the rows
|G| <= K_p, and 0 on the others. P^(k) is P~(k) with every coefficient replaced by an integer times 2^-Q_BITS. The proved bound of
|(P - P~) h^(1/2)| is imported from ../diamond_projectors/bounds.py; table() bounds |(P~ - P^) h^(1/2)|. Proofs: PROOFS.md, section 2.

Imported from the argon program ../gaproute_bands/taylor.py: what does not depend on the crystal. `table`, `operator_error`, `overlaps` and `forms`
are changed copies: there the number of columns is five and the atom is at the origin.
"""
import sys
from dataclasses import dataclass
from fractions import Fraction as Fr
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent / "diamond_gap"), str(HERE.parent / "gaproute_bands"), str(HERE.parent / "gaproute")]
import core  # noqa: E402
import diamond_model as dm  # noqa: E402
import numpy as np  # noqa: E402
from core import ball, half_power, largest, need, upper  # noqa: E402
from flint import arb, arb_mat, ctx  # noqa: E402
from taylor import CENTRE, Q_BITS, RECIPROCAL, cartesian, monomials, nearest, powers, root_of_squares, taylor_1d  # noqa: E402

sys.path.insert(0, str(HERE))                                     # in front of ../gaproute_bands again, which has another energy.py
bounds = dm.proj.g                                            # the argon rules for e with the constants and the two atoms of diamond
COLUMNS = 2
# The reduced coordinates of the wedges are those of any fcc crystal. `twelfths` is the structure factor of another origin: None, so that no
# function of core.py that uses it can be called with this crystal.
CRYSTAL = core.Crystal("diamond", 2, bounds.A**3 / 4, 4 / bounds.A**2, core.FCC.metric, None, core.FCC.wedges, None)


@dataclass
class Table:
    d: int
    reach: int
    g: np.ndarray            # rows |G| <= reach, in the order of core.lattice
    n: np.ndarray
    alpha: list              # the monomials
    q: np.ndarray            # integers times 2^-Q_BITS, shape (2, monomials, rows)
    h: Fr                    # Ry: the matrix h is this number times the identity of the two columns
    eta: arb                 # >= |(P~ - P^) h^(1/2)| for every k of the wedges


def amplitude():
    """(2/Omega)^(1/2) F(0), with F(q) = 8^(1/2) pi^(3/4) R^(3/2) exp(-R^2 q^2 / 2) the transform of the normalised s projector."""
    return (2 / ball(CRYSTAL.omega)).sqrt() * arb(8).sqrt() * arb.pi()**arb("0.75") * ball(dm.proj.R)**arb("1.5")


def table(cr, d, reach):
    """The coefficients of P^ and eta.

    A coefficient is one product c x y z: c = amplitude() times the cosine or the sine of the row, x, y, z Taylor coefficients of exp(-y^2/2)
    in one coordinate. The factor (2/Omega)^(1/2) and the eighth turns are irrational: they are inside c, one ball for each sigma mod 8, and c is
    rounded once like the other three factors, by nearest(). The bound of the error is that of the argon program for a product of four
    factors, with one product in place of four: PROOFS.md, section 2. The constants 16 * 2^-52 and 2^-140 are kept."""
    keep, ctx.prec = ctx.prec, bounds.PREC
    need(cr == CRYSTAL and dm.H > 0, "the projectors are those of diamond")
    need([{tuple(cartesian(x)) for x in w} for w in cr.wedges] == [{tuple(map(Fr, x)) for x in w} for w in bounds.WEDGES.values()],
         "the wedges are not those of the proved bound")
    most = len(bounds.shell_counts(reach)) - 1                  # |G|^2 = N u^2 <= reach^2 exactly for N <= most
    g, n = core.lattice(cr, most)
    cart = g @ RECIPROCAL
    need(np.array_equal((cart**2).sum(axis=1), n) and len(g) == bounds.waves(reach), "the reciprocal lattice")
    alpha = monomials(d)
    index = np.array(alpha).T
    t = ball(dm.proj.R) * bounds.unit()
    x = []
    for i in range(3):
        low, high = int(cart[:, i].min()), int(cart[:, i].max())
        axis = np.array([[nearest(c) for c in taylor_1d(t, t * ball(CENTRE[i] + v), d)[0]] for v in range(low, high + 1)])
        x.append(axis[cart[:, i] - low][:, index[i]])                                    # rows, monomials
    size = amplitude()
    phase = [[nearest(size * f) for f in dm.eighths(s)] for s in range(8)]
    factor = np.array(phase)[cart.sum(axis=1) % 8]                                       # rows, columns
    q, square = np.empty((COLUMNS, len(alpha), len(g)), dtype=np.int64), np.zeros(len(alpha))
    for c in range(COLUMNS):
        value = factor[:, c, None] * x[0] * x[1] * x[2]
        need(np.isfinite(value).all() and np.abs(value).max() < 16, "a coefficient of the projectors is too large")
        q[c] = np.rint(np.ldexp(value, Q_BITS)).astype(np.int64).T
        square += (value**2).sum(axis=0)
    corners = [[abs(x - c) for x, c in zip(k, CENTRE, strict=True)] for w in bounds.WEDGES.values() for k in w]
    x_max = [max(c[i] for c in corners) for i in range(3)]
    flat = (half_power(Q_BITS + 1) + half_power(140)) * arb(COLUMNS * len(g)).sqrt()
    total = arb(0)
    for (a, b, c), s in zip(alpha, square, strict=True):
        # 2 len(g) squares and no more than 2 len(g) + 2 additions in all. Their sum is the count, more than root_of_squares() needs
        total += ball(x_max[0]**a * x_max[1]**b * x_max[2]**c) * (flat + 16 * half_power(52) * root_of_squares(s, 4 * len(g) + 2))
    eta = upper(total * ball(dm.H).sqrt())
    ctx.prec = keep
    return Table(d, reach, g, n, alpha, q, dm.H, eta)


def operator_error(d, reach, eta):
    """(e, the parts): e >= |V_nl(k) - P^ h P^*| for all k of the three wedges: PROOFS.md, section 2. The three numbers near_part, tail and norm2
    are those of Theorem 2 of the projector note for diamond, with both atoms."""
    keep, ctx.prec = ctx.prec, bounds.PREC
    b = arb(bounds.norm2()).sqrt()
    delta = bounds.most(arb(upper(bounds.near_part(w, d)**2 + bounds.tail(reach))).sqrt() for w in bounds.WEDGES)
    whole = arb(upper(delta + eta))
    e = upper(whole * (2 * b + whole))
    ctx.prec = keep
    return e, {"delta": upper(delta), "eta": eta, "|P h^1/2|": upper(b)}


@dataclass
class Overlaps:
    """Inner products over the rows |G| <= reach, in balls. Lines: monomials; columns: 2 r, projector c and column j at c r + j."""
    table: Table
    u: arb_mat
    gu: list                 # with g_a u
    hu: arb_mat              # with H_loc(0) u = v*u + kappa N u
    beta: list               # the monomials of P^* P^
    qq: arb_mat              # a line for each of them, a column for each pair c <= c'
    pairs: list


def overlaps(cr, pot, g, n, u, tab, log=lambda *_: None):
    """Exact inner products as in core.grams. The product v*u is rounded to 2^-W_BITS at each row, an error of at most
    omega = 2^-(W_BITS+1) sqrt(rows) in norm, so <Q, v*u> moves by at most omega |Q|."""
    r, rows = len(u), len(tab.g)
    box_u, box_v = core.Box.of(g), core.Box.of(pot.g)
    conv = core.Convolver(box_v.fill(pot.g, pot.v), box_u.shape)
    big = core.Box(box_u.reach + box_v.reach)
    inside = np.flatnonzero(np.all(np.abs(tab.g) <= big.reach, axis=1))         # v*u is exactly 0 on the other rows
    place = big.index(tab.g[inside])
    w = np.zeros((r, rows), dtype=np.int64)
    for j in range(r):
        w[j, inside] = conv.rounded(box_u.fill(g, u[j]))[place]
    # the columns on the rows |G| <= reach: the shorter list is the beginning of the longer one
    m = min(rows, len(g))
    need(np.array_equal(tab.g[:m], g[:m]), "order of the plane waves")
    long = np.zeros((r, rows), dtype=np.int64)
    long[:, :m] = u[:, :m]
    q = tab.q.reshape(-1, rows)
    count = len(tab.alpha)

    def family(sl):
        a = long[:, sl]
        return np.concatenate((w[:, sl], tab.n[sl] * a, *(tab.g[sl, i] * a for i in range(3)), a, q[:, sl]))
    need(largest(tab.q) < 1 << (Q_BITS + 4), "a coefficient of the projectors is too large")
    whole = core.gram((family, rows), np.random.default_rng())
    log(f"inner products with {len(q)} coefficients on {rows} rows")
    s = 6 * r
    cross = [whole[s:, i * r:(i + 1) * r].reshape(COLUMNS, count, r).transpose(1, 0, 2).reshape(count, COLUMNS * r) for i in range(6)]
    square = whole[s:, s:]
    omega = half_power(core.W_BITS + 1) * arb(rows).sqrt()
    norms = [upper(arb(int(square[i, i])).sqrt() * half_power(Q_BITS)) for i in range(len(q))]
    bits = Q_BITS + core.U_BITS
    hu = core.widen(core.to_mat(cross[0], Q_BITS + core.W_BITS), lambda a, j: upper(omega * norms[(j // r) * count + a]))
    hu += core.to_mat(cross[1], bits) * cr.kappa
    pairs = [(a, b) for a in range(COLUMNS) for b in range(a, COLUMNS)]
    beta = monomials(2 * tab.d)
    where = {x: i for i, x in enumerate(beta)}
    exps = np.array(tab.alpha)
    target = np.array([[where[tuple(x)] for x in (exps + y).tolist()] for y in exps])
    qq = np.zeros((len(beta), len(pairs)), dtype=object)
    for i, (a, b) in enumerate(pairs):
        np.add.at(qq[:, i], target.ravel(), square[a * count:(a + 1) * count, b * count:(b + 1) * count].ravel())
    return Overlaps(tab, core.to_mat(cross[5], bits), [core.to_mat(cross[2 + i], bits) for i in range(3)], hu, beta, core.to_mat(qq, 2 * Q_BITS), pairs)


def forms(ov, bands, cart, z, full=True):
    """For each point: with y = P^* U (2 x n), the additions to M = U* H U and to Tr U* H^2 U, H = H_loc(k) + P^ h P^*: h y^T y, and
    h Tr (2 P^* H_loc U + h (P^* P^) y)^T y. cart: the points in units of 2 pi / a, z: core.momenta. full=False leaves out the second."""
    n, r, points = len(bands), bands[0].ncols(), len(cart)
    x = [[p[i] - ball(CENTRE[i]) for i in range(3)] for p in cart]
    v, h, columns = powers(x, ov.table.alpha, ov.table.d), ball(ov.table.h), range(COLUMNS)
    zero = (v * ov.u).entries()
    if full:
        parts = [(v * a).entries() for a in ov.gu]
        whole = (v * ov.hu).entries()
        width, image = COLUMNS * r, []
        for p, (z1, z2, z3, t) in enumerate(z):
            o = p * width
            image += [whole[i] + z1 * parts[0][i] + z2 * parts[1][i] + z3 * parts[2][i] + t * zero[i] for i in range(o, o + width)]
        pp = (powers(x, ov.beta, 2 * ov.table.d) * ov.qq).entries()
    c = [b.entries() for b in bands]

    def contract(e, p, a, band):
        o, q = (p * COLUMNS + a) * r, p * r
        f = c[band]
        return sum((e[o + j] * f[q + j] for j in range(r)), arb(0))
    m, square = [], []
    for p in range(points):
        y = arb_mat(COLUMNS, n, [contract(zero, p, a, b) for a in columns for b in range(n)])
        m.append(y.transpose() * y * h)
        if not full:
            continue
        gram = arb_mat(COLUMNS, COLUMNS)
        for i, (a, b) in enumerate(ov.pairs):
            gram[a, b] = gram[b, a] = pp[p * len(ov.pairs) + i]
        lh = arb_mat(COLUMNS, n, [contract(image, p, a, b) for a in columns for b in range(n)])
        rest = 2 * lh + gram * y * h
        square.append(h * sum((s * t for s, t in zip(rest.entries(), y.entries(), strict=True)), arb(0)))
    return m, square
