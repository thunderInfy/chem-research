"""The nonlocal part of argon as a polynomial with binary coefficients, and its inner products with the columns.

V_nl(k) = P(k) h P(k)*, rows G, five columns (s1, s2, p_x, p_y, p_z). The factors (-i)^l are left out: h does not join different l, so they
cancel. P~(k) is the Taylor polynomial of P of total degree d about W/2 on the rows |G| <= K_p, and 0 on the others. P^(k) is P~(k) with every
coefficient replaced by an integer times 2^-Q_BITS. The proved bound of |(P - P~) h^(1/2)| is imported from ../gaproute_projectors/bounds.py;
table() bounds |(P~ - P^) h^(1/2)|.
"""
import importlib.util
import itertools
import sys
from dataclasses import dataclass
from fractions import Fraction as Fr
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "gaproute"))
import core  # noqa: E402
import numpy as np  # noqa: E402
from core import ball, half_power, largest, need, upper  # noqa: E402
from flint import arb, arb_mat, ctx  # noqa: E402

_spec = importlib.util.spec_from_file_location("gaproute_projector_bounds", HERE.parent / "gaproute_projectors" / "bounds.py")
bounds = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(bounds)

Q_BITS = 56
CENTRE = (Fr(1, 2), Fr(1, 4), Fr(0))                             # W / 2 in units of 2 pi / a
RECIPROCAL = np.array(((-1, 1, 1), (1, -1, 1), (1, 1, -1)))       # G = g RECIPROCAL, in units of 2 pi / a


def cartesian(xi):
    """The point with reduced coordinates xi in units of 2 pi / a."""
    return [sum((xi[i] * int(RECIPROCAL[i, j]) for i in range(3)), xi[0] * 0) for j in range(3)]


def monomials(d):
    """All (a, b, c) with a + b + c <= d."""
    return [x for x in itertools.product(range(d + 1), repeat=3) if sum(x) <= d]


def powers(points, exponents, top):
    """The matrix of x^alpha: a row for each point x, a column for each alpha."""
    out = []
    for x in points:
        p = [[arb(1)] for _ in range(3)]
        for i in range(3):
            for _ in range(top):
                p[i].append(p[i][-1] * x[i])
        two = {(a, b): p[0][a] * p[1][b] for a in range(top + 1) for b in range(top + 1 - a)}
        out.append([two[a, b] * p[2][c] for a, b, c in exponents])
    return arb_mat(out)


def taylor_1d(t, y0, d):
    """[Taylor coefficients in x, degree 0 to d, of y^j exp(-y^2/2) at y = y0 + t x, for j = 0, 1, 2]. With y = y0 + s the function
    f = exp(-y^2/2) has f' = -(y0 + s) f, so (a + 1) f_{a+1} = -y0 f_a - f_{a-1}; a factor y shifts the list; s^a = t^a x^a."""
    f = [(-y0 * y0 / 2).exp()]
    for a in range(d):
        f.append((-y0 * f[a] - (f[a - 1] if a else 0)) / (a + 1))
    out = [f]
    for _ in range(2):
        f = [y0 * f[a] + (f[a - 1] if a else 0) for a in range(d + 1)]
        out.append(f)
    return [[c * t**a for a, c in enumerate(row)] for row in out]


def nearest(x):
    """A float a near the ball x with |a - x| <= 2^-52 |a| + 2^-180 and |a| <= 2^8 (tested)."""
    a = float(x.mid())
    need(upper(x - arb(a)) <= arb(abs(a)) * half_power(52) + half_power(180) and abs(a) <= 256, "a factor of a Taylor coefficient")
    return a


def root_of_squares(square, count):
    """A bound of (sum of x^2)^(1/2) from square, the float sum of the float squares. count: any number that is at least the number of squares
    and at least 1 + the number of additions that any one square goes through. The squares and additions must be those of binary64.

    With u = 2^-53 a float square is x^2 (1 + d) + z, |d| <= u, |z| <= 2^-1075 (underflow), and a sum of floats is exact or has relative error
    <= u, also below the normal range. All terms are >= 0, so the exact sum is at most (1 - u)^-count (square + count 2^-1075): PROOFS.md,
    section 4. For count <= 10^12 (tested) the factor is below 1.0002; 1.01 is used."""
    need(0 < count <= 10**12, "too many operations in a sum of squares")
    return ((arb(float(square)) + count * half_power(1075)) * arb("1.01")).sqrt()


@dataclass
class Table:
    d: int
    reach: int
    g: np.ndarray            # rows |G| <= reach, in the order of core.lattice
    n: np.ndarray
    alpha: list              # the monomials
    q: np.ndarray            # integers times 2^-Q_BITS, shape (5, monomials, rows)
    h: list                  # 5 x 5 fractions, Ry
    eta: arb                 # >= |(P~ - P^) h^(1/2)| for every k of the wedges


def table(cr, d, reach):
    """The coefficients of P^ and eta.

    A coefficient is a sum of at most four products c x y z: c a constant of the column, x, y, z Taylor coefficients in one coordinate
    (3 - |y|^2 times the Gaussian is 3 e e e - e2 e e - e e2 e - e e e2). Each factor is a float a with |a - exact| <= 2^-52 |a| + 2^-180
    and |a| <= 2^8, tested in nearest(). The error of the float result is bounded in PROOFS.md, section 3, where the underflow of each
    multiplication is carried through the later ones: a float product p of four factors is within 12 * 2^-53 |p| + 2^-150 of the exact one,
    and a float sum of four within 16 * 2^-53 A + 2^-145 of the exact sum, A the float sum of the |p|. The program uses twice the first
    factor and 2^-140. Rounding to an integer times 2^-Q_BITS adds 2^-(Q_BITS+1).
    The binary64 operations are assumed to be those of IEEE 754 with rounding to nearest.

    eta: |x_i| <= X_i on all wedges, the maximum over the corners. The Frobenius norm of (P~ - P^)(k) is at most the sum over alpha of
    X^alpha times the Frobenius norm of the errors of the coefficients alpha, and |A h^(1/2)| <= |A|_F |h|^(1/2)."""
    keep, ctx.prec = ctx.prec, bounds.PREC
    need(cr.atoms == 1 and Fr(4) / cr.kappa_pi2 == bounds.A**2 and cr.omega == bounds.A**3 / 4, "the projectors are for one atom in the fcc cell of argon")
    need([{tuple(cartesian(x)) for x in w} for w in cr.wedges] == [{tuple(map(Fr, x)) for x in w} for w in bounds.WEDGES.values()],
         "the wedges are not those of the proved bound")
    labels, h = bounds.columns()
    need([(l, m, i) for l, m, i, _ in labels] == [(0, 0, 0), (0, 0, 1), (1, 0, 0), (1, 1, 0), (1, 2, 0)], "order of the projectors")
    most = len(bounds.shell_counts(reach)) - 1                  # |G|^2 = N (2 pi / a)^2 <= reach^2 exactly for N <= most
    g, n = core.lattice(cr, most)
    cart = g @ RECIPROCAL
    need(np.array_equal((cart**2).sum(axis=1), n) and len(g) == bounds.waves(reach), "the reciprocal lattice")
    alpha = monomials(d)
    index = np.array(alpha).T
    radius, unit, pi = {l: r for l, r, _ in bounds.CHANNELS}, bounds.unit(), arb.pi()
    lookup, axis = {}, {}
    for l, r in radius.items():
        for i in range(3):
            low, high = int(cart[:, i].min()), int(cart[:, i].max())
            t = ball(r) * unit
            rows = [taylor_1d(t, t * ball(CENTRE[i] + v), d) for v in range(low, high + 1)]
            axis[l, i] = np.array([[[nearest(c) for c in row] for row in value] for value in rows])     # value, power of y, degree
            lookup[i] = cart[:, i] - low
    norm = pi**arb("1.25") / ball(cr.omega).sqrt()
    c_s, c_p = norm / (4 * pi).sqrt(), norm * (3 / (4 * pi)).sqrt()
    r0, r1 = ball(radius[0]), ball(radius[1])
    first = nearest(c_s * 4 * (2 * r0**3).sqrt())
    second = nearest(c_s * 8 * (2 * r0**3 / 15).sqrt())
    third = nearest(3 * c_s * 8 * (2 * r0**3 / 15).sqrt())
    p = nearest(c_p * 8 * (r1**5 / 3).sqrt() / r1)              # q_m = y_m / r

    def product(c, l, js):
        x = [axis[l, i][:, js[i]][lookup[i]][:, index[i]] for i in range(3)]            # rows, monomials
        return c * x[0] * x[1] * x[2]
    terms = [[product(first, 0, (0, 0, 0))],
             [product(third, 0, (0, 0, 0))] + [product(-second, 0, tuple(2 * (i == a) for i in range(3))) for a in range(3)],
             *([product(p, 1, tuple(int(i == a) for i in range(3)))] for a in range(3))]
    q, square = np.empty((5, len(alpha), len(g)), dtype=np.int64), np.zeros(len(alpha))
    for c, parts in enumerate(terms):
        value, size = sum(parts), sum(np.abs(x) for x in parts)
        need(np.isfinite(size).all() and size.max() < 16, "a coefficient of the projectors is too large")
        q[c] = np.rint(np.ldexp(value, Q_BITS)).astype(np.int64).T
        square += (size**2).sum(axis=0)
    corners = [[abs(x - c) for x, c in zip(k, CENTRE, strict=True)] for w in bounds.WEDGES.values() for k in w]
    x_max = [max(c[i] for c in corners) for i in range(3)]
    flat = (half_power(Q_BITS + 1) + half_power(140)) * arb(5 * len(g)).sqrt()
    total = arb(0)
    for (a, b, c), s in zip(alpha, square, strict=True):
        # 5 len(g) squares and no more than 5 len(g) + 5 additions in all. Their sum is the count, more than root_of_squares() needs
        total += ball(x_max[0]**a * x_max[1]**b * x_max[2]**c) * (flat + 16 * half_power(52) * root_of_squares(s, 10 * len(g) + 5))
    size_h = bounds.most(bounds.size_of(block) for _, _, block in bounds.CHANNELS)
    eta = upper(total * arb(size_h).sqrt())
    ctx.prec = keep
    return Table(d, reach, g, n, alpha, q, h, eta)


def operator_error(d, reach, eta):
    """(e, the parts): e >= |V_nl(k) - P^ h P^*| for all k of the three wedges. With D = (P - P^) h^(1/2), |D| <= delta + eta, and B = P h^(1/2):
    V_nl - P^ h P^* = B B* - (B - D)(B - D)* = B D* + D B* - D D*, so its norm is <= |D| (2 |B| + |D|)."""
    keep, ctx.prec = ctx.prec, bounds.PREC
    b = arb(bounds.norm2()).sqrt()
    delta = bounds.most(arb(upper(bounds.near_part(w, d)**2 + bounds.tail(reach))).sqrt() for w in bounds.WEDGES)
    whole = arb(upper(delta + eta))
    e = upper(whole * (2 * b + whole))
    ctx.prec = keep
    return e, {"delta": upper(delta), "eta": eta, "|P h^1/2|": upper(b)}


@dataclass
class Overlaps:
    """Inner products over the rows |G| <= reach, in balls. Lines: monomials; columns: 5 r, projector c and column j at c r + j."""
    table: Table
    u: arb_mat
    gu: list                 # with g_a u
    hu: arb_mat              # with H_loc(0) u = v*u + kappa N u
    beta: list               # the monomials of P^* P^
    qq: arb_mat              # a line for each of them, a column for each pair c <= c'
    pairs: list
    h: arb_mat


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
    cross = [whole[s:, i * r:(i + 1) * r].reshape(5, count, r).transpose(1, 0, 2).reshape(count, 5 * r) for i in range(6)]
    square = whole[s:, s:]
    omega = half_power(core.W_BITS + 1) * arb(rows).sqrt()
    norms = [upper(arb(int(square[i, i])).sqrt() * half_power(Q_BITS)) for i in range(len(q))]
    bits = Q_BITS + core.U_BITS
    hu = core.widen(core.to_mat(cross[0], Q_BITS + core.W_BITS), lambda a, j: upper(omega * norms[(j // r) * count + a]))
    hu += core.to_mat(cross[1], bits) * cr.kappa
    pairs = [(a, b) for a in range(5) for b in range(a, 5)]
    beta = monomials(2 * tab.d)
    where = {x: i for i, x in enumerate(beta)}
    exps = np.array(tab.alpha)
    target = np.array([[where[tuple(x)] for x in (exps + y).tolist()] for y in exps])
    qq = np.zeros((len(beta), len(pairs)), dtype=object)
    for i, (a, b) in enumerate(pairs):
        np.add.at(qq[:, i], target.ravel(), square[a * count:(a + 1) * count, b * count:(b + 1) * count].ravel())
    h = arb_mat(5, 5, [ball(x) for row in tab.h for x in row])
    return Overlaps(tab, core.to_mat(cross[5], bits), [core.to_mat(cross[2 + i], bits) for i in range(3)], hu, beta, core.to_mat(qq, 2 * Q_BITS), pairs, h)


def forms(ov, bands, cart, z, full=True):
    """For each point: y = P^* U (5 x n) and the additions to M = U* H U and to Tr U* H^2 U, H = H_loc(k) + P^ h P^*:
    y^T h y, and 2 Tr (P^* H_loc U)^T h y + Tr y^T h (P^* P^) h y. cart: the points in units of 2 pi / a, z: core.momenta.
    full=False leaves out the second."""
    n, r, points = len(bands), bands[0].ncols(), len(cart)
    x = [[p[i] - ball(CENTRE[i]) for i in range(3)] for p in cart]
    v = powers(x, ov.table.alpha, ov.table.d)
    zero = (v * ov.u).entries()
    if full:
        parts = [(v * a).entries() for a in ov.gu]
        whole = (v * ov.hu).entries()
        width, image = 5 * r, []
        for p, (z1, z2, z3, t) in enumerate(z):
            o = p * width
            image += [whole[i] + z1 * parts[0][i] + z2 * parts[1][i] + z3 * parts[2][i] + t * zero[i] for i in range(o, o + width)]
        pp = (powers(x, ov.beta, 2 * ov.table.d) * ov.qq).entries()
    c = [b.entries() for b in bands]

    def contract(e, p, a, band):
        o, q = (p * 5 + a) * r, p * r
        f = c[band]
        return sum((e[o + j] * f[q + j] for j in range(r)), arb(0))
    m, square = [], []
    for p in range(points):
        y = arb_mat(5, n, [contract(zero, p, a, b) for a in range(5) for b in range(n)])
        hy = ov.h * y
        m.append(y.transpose() * hy)
        if not full:
            continue
        gram = arb_mat(5, 5)
        for i, (a, b) in enumerate(ov.pairs):
            gram[a, b] = gram[b, a] = pp[p * len(ov.pairs) + i]
        lh = arb_mat(5, n, [contract(image, p, a, b) for a in range(5) for b in range(n)])
        rest = 2 * lh + gram * hy
        square.append(sum((s * t for s, t in zip(rest.entries(), hy.entries(), strict=True)), arb(0)))
    return m, square
