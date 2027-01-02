"""fcc helium with LDA exchange and a stored trial frame: three bounds for the whole zone and the infinite basis, in ball arithmetic.

    uv run experiments/lda_certificate/residual_bound.py propose FRAME P.json [--q 30]
    uv run experiments/lda_certificate/residual_bound.py prove FRAME P.json --record OUT.json [--nu 0] [--kappa-ha K --beta-ha B [--s S]]
    uv run experiments/lda_certificate/residual_bound.py omega OUT.json --margin MARGIN.json [--s S] [--record OMEGA.json]
    uv run experiments/lda_certificate/residual_bound.py omega OUT.json --kappa-ha K --beta-ha B [--s S] [--record OMEGA.json]
    uv run experiments/lda_certificate/residual_bound.py time FRAME P.json

`prove` encloses, for the projector P(k) on the span of the frame and its own operator H(k) (note: notes/lda-certificate.md):
  1. omega by (6), Lemma 2. CONDITIONAL on condition (1) of the note with the numbers kappa and beta that are given; they are not proved here.
  2. E(P) by (7). Not conditional.
  3. sup over k of ||Q H P||. Not conditional.
`propose` makes the polynomial p in floats. It is a hint: `prove` takes p as declared and bounds its distance from the density it encloses itself.
`omega` evaluates (6) again for other kappa, beta, s from the squared row norms in a record of `prove`, in which kappa, beta and s do not occur.
With --margin it takes them from a record of margin.py, in Ry, if that record says that it is proved, is of the same frame and has no condition left
open. `omega` checks the form of both records, not their numbers: it trusts them as they are read, and its own record says so.
`prove` reads two files, each once: the frame, and p, which is a hint. It computes everything else itself and keeps no intermediate results.
Nothing here says that P is, or is near, a ground state.

Units: Rydberg and bohr, as in ../gaproute. The note and cuberoot.py use Hartree. An energy passes between the two in ry() and
hartree() only.

What is done, for one band, R = H_p U - U L, L = X + nu' a declared symmetric polynomial in the cube coordinates t of a wedge:
  - H_p = |G+k|^2 + v + x0. v has the local potential, the Hartree potential of the trial density s and the waves G != 0 of -(4/3) C_X p, all
    rounded to 2^-56. What v leaves out (rounding, the tail of the ionic potential) has an operator norm <= tau. x0 = -(4/3) C_X p_0 is the
    constant of the exchange potential. It is put into the level: H_p - nu = (|G+k|^2 + v) - nu' with nu' = nu - x0. B has 2 N nu with the
    full nu, so x0 is in the energy.
  - Row G of R is sum_j (w_Gj c_j + kappa_g |G|^2 u_Gj c_j + sum_a g_a u_Gj z_a c_j + u_Gj ((|k|^2 - nu') c_j - sum_b c_jb X_b)), w = v * u: six
    families of integer columns times polynomials y(t). The integral of |R_G|^2 over a set of G is Tr (Gram matrix of the set) Y, Y = mean of
    y y^T over the zone. deg y <= deg c + max(2, deg X). The Gauss rule is exact for y y^T times the Jacobian: rule() tests that.
  - Rows: every G where v * u or u has an entry (tested), so T u, u L, p u and V_H[s] u vanish outside.
  - 1/D_G is largest where |G+k|^2 is smallest. |G+k| >= |G| - max_k(-G.k)/|G|, and a linear function of k has its maximum at a corner.
  - Independent sum: |R|^2 over all G has to agree with the one that energy.integrals forms from U*H^2 U, U*HU and U*U.
  - sup_k: R = sum_q R_q P_q1(t1) P_q2(t2) P_q3(t3), Legendre, R_q exact by the same rule, and |P_q| <= 1: ||R(k)|| <= sum_q |R_q|.
"""
import argparse
import hashlib
import json
import math
import resource
import sys
import time
from fractions import Fraction as Fr
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent / "gaproute"), str(HERE.parent / "gaproute_bands")]
import core  # noqa: E402
import cuberoot  # noqa: E402
import cuberoot_input  # noqa: E402
import energy  # noqa: E402
import numpy as np  # noqa: E402
import wedges  # noqa: E402
from check import decimal, ends, frobenius, identity, log  # noqa: E402
from core import Bad, arb, arb_mat, ball, half_power, largest, need, upper  # noqa: E402
from flint import ctx  # noqa: E402

PREC = 128
FAMILIES = 6
SINGLE, GROWTH = 200, Fr(51, 50)         # shells |G|^2 = kappa_g N are bins of their own up to N = SINGLE, then the bins grow by 2%
WRONG = {"one Gauss point fewer", "row dropped", "exchange factor", "constant dropped", "exchange from p in E"}
OTHER = ("(1/2 int rho X^2)^(1/2) of cuberoot.py: p against rho, eps^2, Hartree potential of rho - rho~",
         "the same for the Hartree potential of rho~ - s", "N^(1/2) tau")           # the parts of the second term of (6)
PROGRAM, UNITS = "experiments/lda_certificate/residual_bound.py", "Ry and bohr; names that end in _Ha are in Hartree"
CONDITION = "conditional on condition (1) of notes/lda-certificate.md with kappa = {} Ha and beta = {} Ha, which this program does not prove"


def ry(hartree):
    """An energy, or a root of a mean square of energies, from Hartree to Rydberg. Only here and in hartree() the units change."""
    return 2 * hartree


def hartree(rydberg):
    """A fraction from Rydberg to Hartree: for the record of margin.py, which is in Ry."""
    return rydberg / 2


def c_x():
    """C_X of E_x = -C_X int rho^(4/3) in Ry: (3/4)(3/pi)^(1/3) Ha."""
    return ry(3 * (3 / arb.pi()).root(3) / 4)


def above(x, bits=100):
    """A fraction >= x, with few digits."""
    return Fr(int((upper(x) * arb(2)**bits).ceil().unique_fmpz()), 2**bits)


def text_up(x, digits=5):
    return cuberoot.up(x, digits)


# --- the polynomial p ---------------------------------------------------------------------------------------------------------------------

def read_hint(path):
    raw = Path(path).read_bytes()
    try:
        return json.loads(raw), hashlib.sha256(raw).hexdigest()
    except ValueError as e:
        raise Bad(f"the file of p cannot be decoded: {e}") from e


def polynomial(cr, hint, nq):
    """(g, n, integers times 2^-P_BITS) of p from a hint {"crystal", "q", "bits", "stars"}: one integer for each star of |G| <= q in the order
    of core.lattice."""
    need(isinstance(hint, dict) and set(hint) == {"crystal", "q", "bits", "stars"}, "p: the fields are not those of a hint")
    need(hint["crystal"] == cr.name and hint["bits"] == cuberoot.P_BITS, "p: crystal or unit")
    g = cuberoot.waves_within(cr, cuberoot.number(hint["q"], "q"))
    n = np.einsum("ij,jk,ik->i", g, cr.m, g)
    need(int(n.max()) <= nq, "p has waves beyond those of the potential: take a smaller q")
    first = cuberoot_input.first_of_star(g, core.group(cr))
    reps = np.flatnonzero(first == np.arange(len(g)))
    stars = hint["stars"]
    need(isinstance(stars, list) and len(stars) == len(reps), "p: the number of stars is wrong")
    need(all(type(x) is int and abs(x) < 1 << 60 for x in stars), "p: a coefficient is not an integer in range")
    rep = np.zeros(len(g), dtype=np.int64)
    rep[reps] = stars
    a = rep[first]
    cuberoot.need_even(g, a.tolist(), "p")
    return g, n, a


def with_exchange(cr, pot, g, a, factor):
    """(the potential with the waves G != 0 of factor * p added and rounded, factor * p_0). The rounding goes into tau."""
    unit = half_power(core.V_BITS)
    need(not g[0].any() and np.array_equal(pot.g[:len(g) - 1], g[1:]), "order of the waves of p")
    v, rounding, most, known = pot.v.copy(), arb(0), arb(0), {}
    for i, x in enumerate(a[1:].tolist()):
        if x not in known:
            exact = factor * x * half_power(cuberoot.P_BITS)
            k = int((exact.mid() / unit + arb("0.5")).floor().unique_fmpz())
            known[x] = k, upper(exact - k * unit)
        k, off = known[x]
        v[i] += k
        rounding, most = rounding + off, most.max(off)
    need(largest(pot.v) < 1 << 61 and largest(v) < 1 << 61, "v is too large")
    chi = core.characters(cr, pot.g, v)
    need([c for _, c in chi] == [c for _, c in pot.chi], "exchange changes the symmetry of the potential")
    size = arb(sum(abs(x) for x in v.tolist())) * unit
    return (energy.Potential(pot.g, pot.n, pot.s, v, chi, upper(pot.tau + rounding), pot.s_norm2, size, upper(pot.rounding + most)),
            factor * int(a[0]) * half_power(cuberoot.P_BITS))


# --- rows ---------------------------------------------------------------------------------------------------------------------------------

def bins(n, nk):
    """Cuts of the sorted list n into slices that hold whole shells, none across the end nk of the sphere of u."""
    edges, last = [], int(n[-1])
    level = Fr(0)
    while level <= last:
        edges.append(int(level))
        level = level + 1 if level < SINGLE else Fr(math.ceil(level * GROWTH))
    edges.append(last + 1)
    places = sorted({0, nk, len(n), *(int(x) for x in np.searchsorted(n, edges))})
    return [slice(a, b) for a, b in zip(places[:-1], places[1:], strict=True) if b > a]


def lowest_kinetic(cr, g, n, cuts):
    """For each slice a fraction f with |G+k|^2 >= kappa_g f for its G and every k of every wedge.

    |G+k| >= (|G|^2 + G.k)/|G| and G.k = kappa_g g M xi^T. A wedge is the hull of its corners, so -g M xi^T <= m, its maximum over the corners
    of the wedges; the same m is used for a whole shell. For N > m the bound is (N - m)^2/N, otherwise 0."""
    corners = [p for w in cr.wedges for p in w]
    scale = math.lcm(*(Fr(x).denominator for p in corners for x in p), *(Fr(x).denominator for row in cr.metric for x in row))
    rows = np.array([[int(sum(Fr(cr.metric[i][j]) * Fr(p[j]) for j in range(3)) * scale**2) for i in range(3)] for p in corners], dtype=np.int64)
    need(largest(rows) * 3 * largest(g) < 1 << 62, "a product may overflow")
    m = np.full(len(g), 0, dtype=np.int64)
    for row in rows:
        m = np.maximum(m, -(g @ row))
    starts = np.flatnonzero(np.r_[True, n[1:] != n[:-1]])
    shells = list(zip(starts.tolist(), n[starts].tolist(), np.maximum.reduceat(m, starts).tolist(), strict=True))
    out, j = [], 0
    for cut in cuts:
        low = None
        while j < len(shells) and shells[j][0] < cut.stop:
            _, size, most = shells[j]
            most = Fr(most, scale**2)
            f = (size - most)**2 / size if size > most else Fr(0)
            low, j = f if low is None else min(low, f), j + 1
        need(low is not None, "a bin without a shell")
        out.append(low)
    need(j == len(shells), "a shell without a bin")
    return out


def row_grams(cr, pot, g, n, u, wrong=()):
    """(slices, lowest |G+k|^2/kappa_g of each, number of rows of each, integer Gram matrices of each). Families: v*u times 2^-W_BITS, |G|^2 u/kappa_g,
    g_a u and u times 2^-U_BITS. Beyond the sphere of u only v*u is there. The convolution and its tests are those of core.grams."""
    r, nk = u.shape
    box_u, box_v = core.Box.of(g), core.Box.of(pot.g)
    conv = core.Convolver(box_v.fill(pot.g, pot.v), box_u.shape)
    big = core.Box(box_u.reach + box_v.reach)
    n1, n2 = int(n.max()), int(pot.n.max())
    gw, nw = core.lattice(cr, n1 + n2 + 2 * (math.isqrt(n1 * n2) + 1))
    need(np.array_equal(gw[:nk], g), "order of the plane waves")
    keep = np.flatnonzero(np.all(np.abs(gw) <= big.reach, axis=1))
    need(np.array_equal(keep[:nk], np.arange(nk)), "order of the plane waves")
    gw, nw = gw[keep], nw[keep]
    place = big.index(gw)
    w = np.empty((r, len(place)), dtype=np.int64)
    for j in range(r):
        full = conv.rounded(box_u.fill(g, u[j]))
        w[j] = full[place]
        need(np.count_nonzero(full) == np.count_nonzero(w[j]), "v*u has a row outside the finite set")
    del full, conv
    if "row dropped" in wrong:
        w[:, nk + int(np.abs(w[:, nk:]).sum(0, dtype=float).argmax())] = 0
    rng = np.random.default_rng()
    cuts = bins(nw, nk)

    def family(start):
        def take(sl):
            sl = slice(start + sl.start, start + sl.stop)
            if sl.start >= nk:
                return w[:, sl]
            a = u[:, sl]
            return np.concatenate((w[:, sl], n[sl] * a, *(g[sl, i] * a for i in range(3)), a))
        return take
    out = [core.gram((family(c.start), c.stop - c.start), rng) for c in cuts]
    return cuts, lowest_kinetic(cr, gw, nw, cuts), [c.stop - c.start for c in cuts], out


def as_balls(gram, r):
    """A Gram matrix of row_grams with its units."""
    b = gram.shape[0] // r
    bits = [core.W_BITS if i < r else core.U_BITS for i in range(b * r)]
    unit = {k: half_power(k) for k in (2 * core.W_BITS, core.W_BITS + core.U_BITS, 2 * core.U_BITS)}
    return arb_mat(b * r, b * r, [arb(int(x)) * unit[bits[i] + bits[j]] for i, row in enumerate(gram) for j, x in enumerate(row)])


def inner(a, b):
    return sum((x * y for x, y in zip(a.entries(), b.entries(), strict=True)), arb(0))


def block(a, k):
    return arb_mat(k, k, [a[i, j] for i in range(k) for j in range(k)])


# --- the quadrature ------------------------------------------------------------------------------------------------------------------------

def rule(cr, shape, kept, fewer=0):
    """(degree of y in each coordinate, orders) of the Gauss rules: 2 N - 1 >= 2 deg y + degree of the Jacobian is tested, not assumed.

    Only this test protects against a missing point: on a small frame one point less changes the sum of |R|^2 by 1e-19 of itself, far less than
    the comparison with the inner products can see."""
    degree = [(d - 1) + max(2, k - 1) for d, k in zip(shape[:3], kept, strict=True)]
    need_degree = [2 * d + j for d, j in zip(degree, energy.rise(cr), strict=True)]
    orders = [d // 2 + 1 - fewer for d in need_degree]
    need(all(2 * k - 1 >= d for k, d in zip(orders, need_degree, strict=True)), "the Gauss rule is not exact for |R|^2")
    return degree, orders


def legendre(x, degree):
    """P_0(x), ..., P_degree(x)."""
    p = [arb(1), x]
    for k in range(1, degree):
        p.append(((2 * k + 1) * x * p[k] - k * p[k - 1]) / (k + 1))
    return p[:degree + 1]


def vectors(cr, wedge, bands, t, x, nu, orders_offset):
    """The matrix with the rows y(t), one for each point and band, and the same factor order as the families of row_grams."""
    count, r = len(t), bands[0].ncols()
    nb = len(bands)
    entries = [b.entries() for b in bands]
    z = [core.momenta(cr, core.wedge_point(cr, wedge, p)) for p in t]
    out = []
    for b in range(nb):
        rows = []
        for p in range(count):
            c = entries[b][p * r:(p + 1) * r]
            z1, z2, z3, t2 = z[p]
            last = [(t2 - nu) * y for y in c]
            for a in range(nb):
                f = x[min(a, b), max(a, b)][orders_offset + p]
                last = [y - f * e for y, e in zip(last, entries[a][p * r:(p + 1) * r], strict=True)]
            rows += [*c, *(cr.kappa * y for y in c), *(z1 * y for y in c), *(z2 * y for y in c), *(z3 * y for y in c), *last]
        out.append(arb_mat(count, FAMILIES * r, rows))
    return out


def moments(cr, wedge, frame, floats, nu, name, fewer=0, only=None):
    """(Y, [for each band the Legendre coefficients of y as rows of a matrix]) of one wedge. only: this many slices, to measure the time."""
    kept = energy.x_sizes(frame.shape)
    degree, orders = rule(cr, frame.shape, kept, fewer)
    rules = [[arb.legendre_p_root(k, j, weight=True) for j in range(k)] for k in orders]
    axes = [[x for x, _ in one] for one in rules]
    if only:
        rules[0], axes[0] = rules[0][:only], axes[0][:only]
    x = energy.values_of_x(floats, frame.shape, axes)
    nb, width = frame.shape[3], FAMILIES * frame.shape[4]
    tables = [[[(2 * q + 1) * y * w / 2 for q, y in enumerate(legendre(s, d))] for s, w in one] for one, d in zip(rules, degree, strict=True)]
    size = (degree[1] + 1) * (degree[2] + 1)
    inside = arb_mat([[p * q for p in a for q in b] for a in tables[1] for b in tables[2]]).transpose()
    y2, mass, partial = arb_mat(width, width), arb(0), [[] for _ in range(nb)]
    points = len(axes[1]) * len(axes[2])
    for i, bands in enumerate(frame.slices(axes)):
        t = [(axes[0][i], b, c) for b in axes[1] for c in axes[2]]
        w = [rules[0][i][1] * b[1] * c[1] / 8 * core.jacobian(cr, s) for (b, c), s in zip(((b, c) for b in rules[1] for c in rules[2]), t, strict=True)]
        mass += sum(w, arb(0))
        for b, m in enumerate(vectors(cr, wedge, bands, t, x, nu, i * points)):
            e = m.entries()
            y2 += arb_mat(width, points, [e[p * width + j] * w[p] for j in range(width) for p in range(points)]) * m
            partial[b] += (inside * m).entries()
        if i % 5 == 0:
            log(f"{name}: rows, slice {i + 1} of {len(axes[0])}")
    if not only:
        need(abs(mass - 1) < arb("1e-25"), "the weights do not add up to 1")
    outer = arb_mat(tables[0]).transpose()
    out = []
    for b in range(nb):
        flat = outer * arb_mat(len(axes[0]), size * width, partial[b])
        out.append(arb_mat((degree[0] + 1) * size, width, flat.entries()))
    return y2, out


def size_c(coeffs, r):
    """>= |c(t)| (Frobenius) for all t of the cube, from its Legendre coefficients: the first family."""
    e, width = coeffs.entries(), coeffs.ncols()
    return upper(sum((upper(sum((x * x for x in e[i:i + r]), arb(0))).sqrt() for i in range(0, len(e), width)), arb(0)))


def sup_residual(coeffs, total, rows, r):
    """>= ||R(k)|| for all k of the wedge; total: the Gram matrix of all rows, in balls."""
    square = arb(0)
    for one in coeffs:
        norms = core.row_dots(one * total, one)
        need(all(x.upper() >= 0 for x in norms), "a negative square")
        v = sum((upper(x).sqrt() for x in norms), arb(0)) + half_power(core.W_BITS + 1) * (arb(rows) * r).sqrt() * size_c(one, r)
        square += upper(v)**2
    return upper(square.sqrt())


# --- the run -------------------------------------------------------------------------------------------------------------------------------

def setup(data, hint, nu, wrong=()):
    """The tested inputs, the potential of H_p with its constant x0, and p."""
    trial = energy.read(data)
    cr = trial.system.crystal
    need(cr.name == "fcc" and trial.system.bands == 1 and not trial.system.projectors, "only fcc helium")
    need(isinstance(nu, Fr), "nu is not a fraction")
    wedges.of_crystal(core, cr)
    pot = energy.potential(cr, trial.system.ion, trial.nq, trial.stars)
    need(all(c == 1 for _, c in pot.chi), "characters")
    if hint is None:
        return trial, pot, arb(0), None
    g, n, a = polynomial(cr, hint, trial.nq)
    factor = -ball(Fr(4, 3)) * c_x() * (2 if "exchange factor" in wrong else 1)
    pot, x0 = with_exchange(cr, pot, g, a, factor)
    return trial, pot, x0, (g, a)


def enclose(data, hint, nu=Fr(0), steps=40, limit=cuberoot.LIMIT, grid=128, wrong=()):
    """All that does not depend on kappa, beta and s, as balls and fractions in a dictionary. hint None: no exchange, for a comparison with
    energy.py; then only the parts that energy.py has are there. wrong: names from WRONG, for tests; then "test_only" is set."""
    ctx.prec = PREC
    wrong = set(wrong)
    need(wrong <= WRONG, "no such switch")
    trial, pot, x0, p = setup(data, hint, nu, wrong)
    cr, g, n, u, r, nb = trial.system.crystal, trial.g, trial.n, trial.u, len(trial.u), 1
    level = ball(nu) - (arb(0) if "constant dropped" in wrong else x0)
    log(f"{len(g)} waves, {r} columns, {len(pot.g)} waves of the potential, tau = {pot.tau.str(4)} Ry, x0 = {x0.str(8)} Ry")
    cuts, low, rows, grams_of = row_grams(cr, pot, g, n, u, wrong)
    log(f"{sum(rows)} rows in {len(cuts)} bins")
    grams = core.grams(cr, pot, g, n, u, False, lambda *_: None)
    log("inner products done")
    op = energy.Operator(trial.system, grams, None, level, 0)
    store = energy.Store(None, "")                                           # no directory: nothing is read from an earlier run
    whole = FAMILIES * r
    total = np.zeros((whole, whole), dtype=object)
    for m in grams_of:
        total[:len(m), :len(m)] += m
    total = as_balls(total, r)
    eps, mbar, parts, sup = arb(0), arb(0), [arb(0)] * 3, arb(0)
    dens, y2 = arb_mat(r, r), arb_mat(whole, whole)
    for i, (wedge, share, c) in enumerate(zip(cr.wedges, core.shares(cr), trial.frames, strict=True)):
        frame, name, w = core.Frame(c), f"wedge{i}", ball(share)
        e1, _, m2, coefficients = energy.frame_bounds(op, wedge, frame, store, name, steps)
        need(e1 < 1, f"the frame is far from orthonormal, eps = {e1.str(4)}")
        eps, mbar = eps.max(e1), mbar.max(m2)
        got = energy.integrals(op, wedge, frame, coefficients, store, name)
        parts = [a + w * b for a, b in zip(parts, got[:3], strict=True)]
        dens += got[3] * w
        floats, _ = store.polynomial(name, lambda k=coefficients, f=frame: energy.choose_x(k, f.shape))
        y1, coeffs = moments(cr, wedge, frame, floats, level, name, int("one Gauss point fewer" in wrong))
        y2 += y1 * w
        here = sup_residual(coeffs, total, sum(rows), r)
        sup = sup.max(here)
        log(f"{name}: eps {e1.str(3)}, sup ||R|| <= {here.str(4)} Ry")
    need(not store.used, "a part was read, not computed")
    half, q, res = parts
    # rows: the squares of the norms of each bin, with the rounding of v*u, at most 2^-(W_BITS+1) for each of the entries
    yw = upper(sum((y2[i, i] for i in range(r)), arb(0)))
    squares, norms = arb(0), []
    for m, count in zip(grams_of, rows, strict=True):
        x = inner(as_balls(m, r), y2 if len(m) == whole else block(y2, r))
        need(x.upper() >= 0, "a negative square")
        squares += x
        norms.append(upper((upper(x).sqrt() + half_power(core.W_BITS + 1) * (arb(count * r) * yw).sqrt())**2))
    gap = half_power(core.W_BITS + 1) * (arb(sum(rows) * r) * yw).sqrt()          # the rounding of w changes the root of the sum by at most gap
    change = gap * (2 * upper(squares).sqrt() + gap)
    need((squares + arb(0, upper(change))).overlaps(res + arb(0, upper(change))),
         f"the rows add up to |R|^2 = {squares.str(12)}, the inner products to {res.str(12)}: a row is missing")
    a, ck = energy.density_distance(cr, pot, g, n, u, dens, upper(frobenius(grams.s - identity(r)) + 1).sqrt())
    e = above(eps, 60)
    b0 = 2 * nb * ball(nu) + 2 * half - pot.s_norm2 / 2
    out = {"trial": trial, "pot": pot, "x0": x0, "bands": nb, "eps": e, "mbar": mbar, "q": q, "R2": res, "squares": squares, "sup_R": sup, "a": a, "c_K": ck,
           "B0": b0, "bins": list(zip(low, [above(x) for x in norms], rows, strict=True)), "bounds": None, "rho": None, "test_only": bool(wrong)}
    if p is None:
        return out
    # the density of the frame, and p against its cube root
    mean, unit, error, _ = cuberoot_input.coefficients(cr, [t for t, _ in pot.chi], dens, u, g, n, upper(frobenius(grams.s - identity(r)) + 1).sqrt())
    rho = cuberoot.Density(cr, nb, core.lattice(cr, 4 * int(n.max()))[0], list(mean), unit, error, "this run")
    bounds = cuberoot.prove(rho, *p, m=grid, limit=limit, say=log)
    (_, square), _ = cuberoot.powers(cr, *p)
    p4 = ball(cr.omega) * sum(x * x for x in square) * half_power(4 * cuberoot.P_BITS)
    need(p4 <= bounds.p4 or p4.overlaps(bounds.p4), "int p^4 differs from that of cuberoot.py")
    return out | {"bounds": bounds, "rho": rho, "p4": p4, "lists": bounds.lists(e)}


def energy_interval(x, wrong=()):
    """(7), in Ry per cell: (lower end, upper end, B, the remainders)."""
    lists, nb, eps = x["lists"], x["bands"], ball(x["eps"])
    b = x["B0"] + c_x() * x["p4"] / 3 * (0 if "exchange from p in E" in wrong else 1)
    terms = {"frame, 2 mbar q/(1-eps), each end": upper(2 * x["mbar"] * upper(x["q"]) / (1 - eps)),
             "potential, 2 N tau, each end": upper(2 * nb * x["pot"].tau),
             "exchange, c int (|d| + eps^2 rho)^2/(3 p^2), below": upper(ry(lists["energy_square"][1])),
             "Hartree, (a + 2 c_K q)^2/2, above": upper((x["a"] + 2 * x["c_K"] * upper(x["q"]))**2 / 2)}
    frame, tau, exchange, hartree = terms.values()
    lo, hi = ends(b - frame - tau - exchange)[0], ends(b + frame + tau + hartree)[1]
    need(lo <= hi, "an empty interval: the program is wrong")
    return lo, hi, b, terms


def hartree_of_difference(x):
    """(bound of (1/2 int rho V^2)^(1/2), bound of sup |V|), V the Hartree potential of rho~ - s, |rho~ - s|_h <= a.

    V_G = h_G f_G with sum h_G |f_G|^2 <= a^2, so int V^2 <= Omega h_1 a^2 with h_1 at the shortest G, and |V| <= (sum of h_G)^(1/2) a over the
    support of f: |G| <= 2K for rho~, the waves of the potential for s."""
    trial, bounds = x["trial"], x["bounds"]
    cr = trial.system.crystal
    _, n = core.lattice(cr, max(4 * int(trial.n.max()), trial.nq))
    sizes, counts = np.unique(n[1:], return_counts=True)
    h1 = core.coulomb(cr, sizes[0])
    summed = sum((core.coulomb(cr, k) * int(m) for k, m in zip(sizes, counts, strict=True)), arb(0))
    rho = (bounds.p_max**3 + bounds.d_max) / (1 - ball(x["eps"])**2)
    return upper((rho * ball(cr.omega) * h1 / 2).sqrt() * x["a"]), upper(summed.sqrt() * x["a"])


def sup_bound(x):
    """||Q H P|| <= sup||R||/(1-eps)^(1/2) + tau + sup|H - H_p|, in Ry, at every k."""
    terms = {"R": upper(x["sup_R"] / (1 - ball(x["eps"])).sqrt()), "tau": x["pot"].tau,
             "exchange of p against rho, and eps^2 of the Hartree potential": upper(ry(x["lists"]["operator"][1])),
             "Hartree potential of rho~ - s": hartree_of_difference(x)[1]}
    return upper(sum(terms.values(), arb(0))), terms


# --- (6) for given kappa, beta, s ---------------------------------------------------------------------------------------------------------------

def needs(x):
    """What omega_bound reads, as strings of fractions: kappa, beta and s do not occur in it."""
    return {"eps": str(x["eps"]), "bands": x["bands"],
            "bins": [[str(low), str(square)] for low, square, _ in x["bins"]],
            "other_Ry": dict(zip(OTHER, (str(above(y)) for y in (ry(x["lists"]["residual"][1]), hartree_of_difference(x)[0],
                                                                 arb(x["bands"]).sqrt() * x["pot"].tau)), strict=True))}


def omega_bound(part, kappa_ha, beta_ha, s=None):
    """(6) in Ry: (fraction >= omega, its two terms, s), for omega^2 in Ry^2 under condition (1) with these numbers, fractions in Hartree.

    part: needs(). With D(T) = (1-s) kappa + s (T - beta), 0 <= s < kappa/(kappa + beta), D(0) > 0 and D grows with T, so 1/D at the lowest |G+k|^2
    of a bin times the mean of sum |R_G|^2 over the bin is an upper bound: for each kappa, beta, s from the same bins. s None: the best of 64."""
    need(all(isinstance(x, Fr) for x in (kappa_ha, beta_ha)) and kappa_ha > 0 and kappa_ha + beta_ha > 0, "kappa > 0 and kappa + beta > 0 are needed")
    kappa, beta, geo, eps = ry(kappa_ha), ry(beta_ha), core.CRYSTALS["fcc"].kappa, Fr(part["eps"])
    need(0 <= eps < 1 and len(part["bins"]) > 0, "eps or the bins")
    top = min(kappa / (kappa + beta), Fr(1))
    tries = [top * j / 64 for j in range(64)] if s is None else [s]
    squares = [(Fr(a), Fr(b)) for a, b in part["bins"]]
    need(all(a >= 0 and b >= 0 for a, b in squares), "a bin")
    best = None
    for one in tries:
        need(isinstance(one, Fr) and 0 <= one < top, "s is not in [0, kappa/(kappa+beta))")
        total = arb(0)
        for low, square in squares:
            d = ball((1 - one) * kappa - one * beta) + ball(one) * geo * ball(low)
            need(d > 0, "a weight D is not positive")
            total += ball(square) / d
        first = upper((ball(kappa) * total / (1 - ball(eps))).sqrt())
        if best is None or first < best[0]:
            best = first, one
    other = sum((Fr(x) for x in part["other_Ry"].values()), Fr(0))
    return above(best[0] + ball(other)), {"first term": above(best[0]), "second term": other}, best[1]


def from_margin(margin, frame_sha):
    """(kappa, kappa_P, beta) in Hartree from a record of margin.py in Ry, for the frame with this hash."""
    try:
        said = {k: margin[k] for k in ("program", "units", "frame_sha256", "proved", "conditional_on")}
        texts = [margin["proved_Ry"][k] for k in ("kappa_lower", "kappa_P_lower", "beta_upper", "nu")]
        need(all(isinstance(x, str) for x in texts), "the margin record: a number is not text")
        kappa, kappa_p, beta, _ = (Fr(x) for x in texts)
    except (KeyError, TypeError, ValueError, ZeroDivisionError) as e:
        raise Bad(f"this is no margin record with proved numbers: {e!r}") from e
    need(said["program"] == "experiments/lda_certificate/margin.py" and said["units"] == "Ry, bohr", "the margin record: program or units")
    need(isinstance(frame_sha, str) and said["frame_sha256"] == frame_sha, "the margin record and the residual record are of different frames")
    need(said["proved"] is True, "the margin record does not say that its numbers are proved")
    need(said["conditional_on"] == [], f"the margin record is conditional on {said['conditional_on']}")
    need(kappa > 0 and kappa_p >= 0 and beta >= 0, "the margin record: (1) needs kappa > 0, kappa_P >= 0, beta >= 0")
    return hartree(kappa), hartree(kappa_p), hartree(beta)


def from_residual(data):
    """needs() from a record of `prove`. The form is checked; that the numbers are those of a run is trusted."""
    need(isinstance(data, dict) and "for_omega" in data, "this is no record of a run that ended")
    need(data.get("program") == PROGRAM and data.get("units") == UNITS, "the residual record: program or units")
    need(isinstance(data.get("frame_sha256"), str), "the residual record does not name its frame")
    need(data.get("parts_read_from_state", []) == [], "the residual record is of a run that read parts from an earlier one")
    part = data["for_omega"]
    try:
        texts = [part["eps"], *part["other_Ry"].values(), *(x for low, square in part["bins"] for x in (low, square))]
        need(all(isinstance(x, str) for x in texts), "the residual record: a number is not text")
        need(all(Fr(x) >= 0 for x in texts), "the residual record: a negative number")
        need(set(part["other_Ry"]) == set(OTHER) and type(part["bands"]) is int and part["bands"] > 0, "the residual record: a part is missing")
    except (AttributeError, KeyError, TypeError, ValueError, ZeroDivisionError) as e:
        raise Bad(f"the residual record has not the numbers of (6): {e!r}") from e
    return part


# --- records ------------------------------------------------------------------------------------------------------------------------------------

def programs():
    files = [HERE / x for x in ("residual_bound.py", "cuberoot.py", "cuberoot_input.py")] + [HERE.parent / "gaproute" / "wedges.py"]
    return energy.programs() | {f"{f.parent.name}/{f.name}": hashlib.sha256(f.read_bytes()).hexdigest() for f in files}


def omega_record(part, kappa_ha, beta_ha, s=None):
    omega, terms, s = omega_bound(part, kappa_ha, beta_ha, s)
    say = {k: text_up(ball(v)) for k, v in terms.items()}
    return {"condition": CONDITION.format(kappa_ha, beta_ha), "kappa_Ha": str(kappa_ha), "beta_Ha": str(beta_ha), "s": str(s),
            "omega_Ry_at_most": text_up(ball(omega)), "omega2_Ry2_at_most": text_up(ball(omega)**2), "terms_Ry": say, "omega_exact": str(omega)}


def omega_of_files(file, margin, numbers, s):
    """The command omega: omega_record from the record in file, with kappa and beta from the margin record or as given."""
    def load(path):
        raw = Path(path).read_bytes()
        try:
            return json.loads(raw), {"name": Path(path).name, "sha256": hashlib.sha256(raw).hexdigest()}
        except ValueError as e:
            raise Bad(f"{path} cannot be decoded: {e}") from e
    data, source = load(file)
    part = from_residual(data)
    head = {"program": "experiments/lda_certificate/residual_bound.py omega", "units": "Ry; names that end in _Ha are in Hartree",
            "frame_sha256": data["frame_sha256"], "residual_record": source,
            "trusted": "the numbers of the residual record" + (", and of the margin record," if margin is not None else "")
            + " as read: this command computes none of them again"}
    more = {}
    if margin is not None:
        read, head["margin_record"] = load(margin)
        kappa, kappa_p, beta = from_margin(read, data["frame_sha256"])
        numbers = kappa, beta
        more = {"kappa_Ry": str(ry(kappa)), "kappa_P_Ry": str(ry(kappa_p)), "beta_Ry": str(ry(beta)), "nu_Ry": read["proved_Ry"]["nu"],
                "what": "condition (1) with these numbers is what the margin record says is proved; kappa_P and nu do not enter omega. Nothing about a ground state"}
    return head | omega_record(part, *numbers, s) | more | {"residual_bound_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}


def record(x, hashes, nu):
    lo, hi, b, terms = energy_interval(x)
    sup, sup_terms = sup_bound(x)
    need(not x["test_only"], "a run with a planted fault proves nothing")
    digits = 12
    return {
        "program": PROGRAM, **hashes, "program_sha256": programs(), "crystal": "fcc helium, LDA exchange, no correlation",
        "units": UNITS, "nu_Ry": str(nu),
        "waves": len(x["trial"].g), "columns": len(x["trial"].u), "rows": sum(k for *_, k in x["bins"]), "bins": len(x["bins"]),
        "eps_at_most": text_up(ball(x["eps"])), "tau_Ry_at_most": text_up(x["pot"].tau),
        "residual2_Ry2_at_most": text_up(x["R2"]),
        "energy": {"conditional": False, "lower_Ry": decimal(lo, digits, False), "upper_Ry": decimal(hi, digits, True),
                   "B_Ry": b.str(16), "terms_Ry_at_most": {k: text_up(v) for k, v in terms.items()}, "lower_exact": str(lo), "upper_exact": str(hi),
                   "what": energy.LEFT_OUT + ". The exchange energy is complete: the constant of the exchange potential is in B."},
        "sup_QHP": {"conditional": False, "Ry_at_most": text_up(sup), "terms_Ry_at_most": {k: text_up(v) for k, v in sup_terms.items()}, "exact": str(above(sup))},
        "for_omega": needs(x),
    }


# --- floats that propose p -----------------------------------------------------------------------------------------------------------------------

def propose(data, q):
    """A hint for p: the cube root of the density of the frame. The density matrix is a sum in floats, nothing here is proved."""
    ctx.prec = PREC
    trial = energy.read(data)
    cr, r = trial.system.crystal, len(trial.u)
    f = np.ldexp(trial.u.astype(float), -core.U_BITS)
    s = f @ f.T
    dens = np.zeros((r, r))
    for wedge, share, c in zip(cr.wedges, core.shares(cr), trial.frames, strict=True):
        shape = c.shape[:3]
        rules = [np.polynomial.legendre.leggauss(2 * (d - 1) + 2) for d in shape]
        t = np.stack(np.meshgrid(*[x for x, _ in rules], indexing="ij"), -1).reshape(-1, 3)
        w = np.einsum("i,j,k->ijk", *[x for _, x in rules]).ravel() / 8 * 6 * ((1 + t[:, 0]) / 2)**2 * (1 + t[:, 1]) / 2
        tables = [np.polynomial.chebyshev.chebvander(x, d - 1) for (x, _), d in zip(rules, shape, strict=True)]
        y = np.einsum("ai,bj,ck,ijkr->abcr", *tables, c[:, :, :, 0]).reshape(-1, r)
        dens += float(share) * (y.T * (w * (2 - np.einsum("pi,ij,pj->p", y, s, y)))) @ y
    ops = core.group(cr)
    mean, unit, _, _ = cuberoot_input.coefficients(cr, ops, arb_mat(r, r, [arb(float(x)) for x in ((dens + dens.T) / 2).ravel()]), trial.u, trial.g, trial.n, arb(2))
    rho = cuberoot.Density(cr, 1, core.lattice(cr, 4 * int(trial.n.max()))[0], list(mean), unit, Fr(0))
    g = cuberoot.waves_within(cr, q)
    a = cuberoot.propose(rho, g)
    first = cuberoot_input.first_of_star(g, ops)
    sums = np.bincount(first, weights=a.astype(float)) / np.maximum(np.bincount(first), 1)
    reps = np.flatnonzero(first == np.arange(len(g)))
    return {"crystal": cr.name, "q": str(q), "bits": cuberoot.P_BITS, "stars": [int(round(sums[i])) for i in reps]}


# --- time of a full run --------------------------------------------------------------------------------------------------------------------------

def measure(data, hint):
    """Times of the parts on one slice of points of each kind, and the time of a full run that follows from them. Nothing is proved."""
    ctx.prec = PREC
    spent, start = {}, time.time()

    def done(name, times=1):
        nonlocal start
        spent[name] = (time.time() - start) * times
        log(f"{name}: {time.time() - start:.1f} s, in a full run {spent[name]:.0f} s")
        start = time.time()
    trial, pot, x0, _ = setup(data, hint, Fr(0))
    cr, r = trial.system.crystal, len(trial.u)
    done("inputs and potential")
    _, _, rows, grams_of = row_grams(cr, pot, trial.g, trial.n, trial.u)
    done("rows and Gram matrices")
    grams = core.grams(cr, pot, trial.g, trial.n, trial.u)
    done("inner products of core.py")
    total = as_balls(grams_of[0], r)
    frame, wedge, k = core.Frame(trial.frames[0]), cr.wedges[0], len(cr.wedges)
    shape, kept = frame.shape, energy.x_sizes(frame.shape)
    degree, orders = rule(cr, shape, kept)
    floats = {(0, 0): [0.0] * int(np.prod(kept))}
    start = time.time()
    _, coeffs = moments(cr, wedge, frame, floats, -x0, "time", only=1)
    done("moments of the rows", orders[0] * k)
    one = arb_mat(256, FAMILIES * r, coeffs[0].entries()[:256 * FAMILIES * r])
    core.row_dots(one * total, one)
    done("sup of R", k * math.prod(d + 1 for d in degree) / 256)
    op = energy.Operator(trial.system, grams, None, -x0, 0)
    points = energy.gauss_orders(cr, shape[:3], 0)
    t = [(arb(0), ball(Fr(i, points[1])), ball(Fr(j, points[2]))) for i in range(points[1]) for j in range(points[2])]
    bands = next(iter(frame.slices([[arb(0)], [ball(Fr(i, points[1])) for i in range(points[1])], [ball(Fr(j, points[2])) for j in range(points[2])]])))
    energy.at_points(op, wedge, bands, t, True)
    done("integrals of energy.py, at most", 2 * points[0] * k)
    for m in grams_of[:3]:
        inner(as_balls(m, r), total)
    done("norms of the bins", len(grams_of) / 3)
    use = resource.getrusage(resource.RUSAGE_SELF)
    log(f"{sum(rows)} rows, {len(grams_of)} bins, Gauss orders {orders}; without frame_bounds, density and cuberoot.prove: {sum(spent.values()) / 60:.1f} min; peak {use.ru_maxrss / 2**20:.2f} GiB")


# --- command line ------------------------------------------------------------------------------------------------------------------------------------

def main():
    top = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = top.add_subparsers(dest="do", required=True)
    for name in ("propose", "prove", "time"):
        p = sub.add_parser(name)
        p.add_argument("frame")
        p.add_argument("p")
    sub.choices["propose"].add_argument("--q", type=Fr, default=Fr(30))
    sub.choices["prove"].add_argument("--record", required=True)
    sub.choices["prove"].add_argument("--nu", type=Fr, default=Fr(0), help="Ry")
    sub.add_parser("omega").add_argument("file")
    sub.choices["omega"].add_argument("--margin", help="a record of margin.py: kappa and beta are read from it, in Ry")
    sub.choices["omega"].add_argument("--record")
    for name in ("prove", "omega"):
        for flag in ("--kappa-ha", "--beta-ha", "--s"):
            sub.choices[name].add_argument(flag, type=Fr)
    args = top.parse_args()
    numbers = getattr(args, "kappa_ha", None), getattr(args, "beta_ha", None)
    margin = getattr(args, "margin", None)
    if (numbers[0] is None) != (numbers[1] is None) or (args.do == "omega" and (numbers[0] is None) == (margin is None)):
        top.error("give --kappa-ha and --beta-ha" + (", or --margin without them" if args.do == "omega" else ""))
    for name, used in (("record", ("frame", "p", "file", "margin")), ("p", ("frame",))):   # "p" is read by prove and written by propose
        for other in used:
            if all(getattr(args, x, None) for x in (name, other)) and Path(getattr(args, name)).resolve() == Path(getattr(args, other)).resolve():
                top.error(f"{name} and {other} are the same file")
    for name in ("file", "frame", "margin") + (("p",) if args.do != "propose" else ()):
        if getattr(args, name, None) is not None and not Path(getattr(args, name)).is_file():
            top.error(f"no such file: {getattr(args, name)}")
    ctx.prec, kept = PREC, False
    try:
        if args.do == "omega":
            text = json.dumps(omega_of_files(args.file, margin, numbers, args.s), indent=1)
            if args.record:
                Path(args.record).write_text(text + "\n")
            print(text)
            return 0
        data, sha = energy.helium.load(args.frame)
        if args.do == "propose":
            Path(args.p).write_text(json.dumps(propose(data, args.q)) + "\n")
            return 0
        hint, p_sha = read_hint(args.p)
        if args.do == "time":
            measure(data, hint)
            return 0
        energy.start_record(top, args.frame, args.record)
        x = enclose(data, hint, args.nu)
        out = record(x, {"frame_sha256": sha, "p_sha256": p_sha}, args.nu)
        Path(args.record).write_text(json.dumps(out, indent=1) + "\n")
        kept = True                                                          # margin numbers that are refused do not cost the run
        if numbers[0] is not None:
            out["omega"] = omega_record(out["for_omega"], *numbers, args.s)
    except Bad as e:
        log("NOT PROVED:", e)
        if args.do == "prove" and not kept:
            Path(args.record).write_text(json.dumps({"verdict": f"NOT PROVED: {e}"}) + "\n")
        return 1
    use = resource.getrusage(resource.RUSAGE_SELF)
    out |= {"cpu_seconds": round(use.ru_utime + use.ru_stime), "peak_GiB": round(use.ru_maxrss / 2**20, 2)}
    Path(args.record).write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps({k: v for k, v in out.items() if k not in ("for_omega", "program_sha256")}, indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
