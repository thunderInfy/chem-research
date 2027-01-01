"""Checks trial data and prints an interval for the energy per cell of a crystal in this model: the restricted Hartree-Fock energy functional
WITHOUT exchange and without correlation, GTH pseudopotential, one volume, all k of the zone. Rounding is included.

    uv run experiments/gaproute_bands/energy.py TRIAL [--gap FRACTION] [--nu FRACTION] [--degree 9] [--reach 28] [--state DIR] [--record out.json]

TRIAL is untrusted: a wrong file may cause a refusal, never a wrong interval. For argon --gap is beta', and lambda_5(H(k)) >= beta' is ASSUMED
here. For fcc and hcp helium beta' is the beta of the file and the gap check of ../gaproute/check.py proves it. nu is a level in the gap.
E is the electronic energy with the G = 0 coefficients of the Hartree and of the local ionic potential set to zero: LEFT_OUT below names the two
constants that are not in it.
Exit code 0: an interval. 1: UNKNOWN, with the hypothesis and the number that failed. 2: usage.

Proposition 1 and Proposition 3 of notes/gap-route-general.md are used; README.md lists what the interval rests on.
"""
import argparse
import hashlib
import json
import resource
import sys
from dataclasses import dataclass
from fractions import Fraction as Fr
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent / "gaproute")]
import check as helium  # noqa: E402
import core  # noqa: E402
import numpy as np  # noqa: E402
import taylor  # noqa: E402
from check import along, ends, frobenius, guess, identity, log, root, squares, transform  # noqa: E402
from core import Bad, ball, half_power, largest, need, upper  # noqa: E402
from flint import arb, arb_mat, ctx, fmpq  # noqa: E402

PREC = 128


# --- crystals ---------------------------------------------------------------------------------------------------------------------------

@dataclass(frozen=True)
class Ion:
    """Local part of a GTH pseudopotential, bohr and hartree: charge, r_loc, C1, C2 (C3 = C4 = 0)."""
    charge: int
    radius: Fr
    c1: Fr
    c2: Fr


@dataclass(frozen=True)
class System:
    """2 bands electrons in each cell of the crystal; projectors: whether there is a nonlocal part (that of argon in taylor.py)."""
    crystal: core.Crystal
    ion: Ion
    bands: int
    projectors: bool


HELIUM = Ion(core.ZION, core.RLOC, core.C1, core.C2)
ARGON = Ion(8, Fr("0.4"), Fr("-7.1"), Fr(0))
A = taylor.bounds.A
# the reduced coordinates of the wedges are those of the other fcc crystal: they do not depend on the lattice constant
AR = core.Crystal("ar", 1, A**3 / 4, 4 / A**2, core.FCC.metric, (0, 0, 0), core.FCC.wedges, None)
SYSTEMS = {"fcc": System(core.FCC, HELIUM, 1, False), "hcp": System(core.HCP, HELIUM, 2, False), "ar": System(AR, ARGON, 4, True)}


# --- the potential: copied from core.py, with the ion as an argument ---------------------------------------------------------------------

@dataclass
class Potential(core.Potential):
    rounding: arb            # >= |V_G + h_G s_G - v_G| for each 0 < |G|^2 <= kappa nq; it is <= 2^-V_BITS


def radial(cr, ion, n):
    """V_G without the structure factor in Ry, for |G|^2 = kappa n."""
    x = cr.kappa * int(n)
    q2 = x * ball(ion.radius**2)
    return (2 / ball(cr.omega) * (-q2 / 2).exp()
            * (-4 * arb.pi() * ion.charge / x + (2 * arb.pi())**arb("1.5") * ball(ion.radius**3) * (ball(ion.c1) + ball(ion.c2) * (3 - q2))))


def tail(cr, ion, inner, outer):
    """An upper bound of the sum of |V_G| over N > inner: term by term up to N <= outer, then by shells.

    Shells rho < |G| <= rho + 1 for rho = r, r + 1, ..., r^2 = kappa outer. The cells around the G of a shell are disjoint and lie in the ball
    of radius rho + 1 + D, D the diameter of a cell, so there are at most
        count(rho) = (4 pi / 3) (rho + 1 + D)^3 Omega / (2 pi)^3
    of them, and |V_G| <= size(rho) = (2 atoms / Omega) exp(-rho^2 r_l^2 / 2) (4 pi Z / rho^2 + (2 pi)^(3/2) r_l^3 (|C1| + |C2| (3 + (rho+1)^2 r_l^2))).
    From rho to rho + 1 the count grows by the factor ((rho+2+D)/(rho+1+D))^3, the bracket by at most ((rho+2)/(rho+1))^2 (its first term
    falls, the second is constant, the third grows by this factor), and the exponential by exp(-(2 rho + 1) r_l^2 / 2). All three factors
    fall with rho. If their product at rho = r is < 1/2 (tested), the sum over the shells is at most 2 count(r) size(r).
    With Z < 0 the bracket in |V_G| <= size(rho) would have the wrong sign, and with r_l <= 0 nothing falls: both are refused."""
    need(ion.charge >= 0 and ion.radius > 0, "the tail of V needs a charge Z >= 0 and a radius r_loc > 0")
    g, n = core.lattice(cr, outer)
    far = n > inner
    values, counts = np.unique(np.stack((n[far], (g[far] @ np.array(cr.twelfths)) % 12)), axis=1, return_counts=True)
    s, total, last, f = core.structure(cr), arb(0), None, None
    for (m, j), count in zip(values.T, counts, strict=True):
        if m != last:
            last, f = m, upper(radial(cr, ion, m))
        total += f * upper(s[j]) * int(count)
    r, r_l = (cr.kappa * int(outer)).sqrt(), ball(ion.radius)
    diameter = sum((cr.kappa * cr.metric[i][i]).sqrt() for i in range(3))
    ratio = ((r + 2 + diameter) / (r + 1 + diameter))**3 * ((r + 2) / (r + 1))**2 * (-(2 * r + 1) * r_l**2 / 2).exp()
    need(ratio < 0.5, f"the shells of the tail of V begin too early: ratio {ratio.str(4)}")
    count = 4 * arb.pi() / 3 * (r + 1 + diameter)**3 * ball(cr.omega) / (2 * arb.pi())**3
    size = 2 * cr.atoms / ball(cr.omega) * (-(r * r_l)**2 / 2).exp() * (
        4 * arb.pi() * ion.charge / r**2 + (2 * arb.pi())**arb("1.5") * r_l**3 * (abs(ball(ion.c1)) + abs(ball(ion.c2)) * (3 + ((r + 1) * r_l)**2)))
    return upper(total + 2 * count * size)


def potential(cr, ion, bound, stars, outer=None):
    """core.potential with the ion as an argument. Every step and its reason are described there.

    One test is added: each rounded v_G is within one unit 2^-V_BITS of V_G + h_G s_G, upper end of the ball. tau alone bounds the sum of the
    differences; the gap check (gap_model.py) assumes at most one unit for each coefficient, so that beta' holds for the operator with v."""
    g, n = core.lattice(cr, bound)
    g, n = g[1:], n[1:]
    need(len(g) > 0, "no nonzero vector of the potential: nq is too small")
    box = core.Box.of(g)
    place = box.fill(g, np.arange(len(g))).ravel()
    ops, phases = core.group(cr), (g @ np.array(cr.twelfths)) % 12
    first = np.min([place[box.index(g @ t)] for t in ops], axis=0)
    reps = np.flatnonzero(first == np.arange(len(g)))
    need(len(stars) == len(reps), "the number of stars is wrong")
    need(largest(stars) < 1 << 62, "s is too large")
    sf = core.structure(cr)
    plus, minus, odd = np.zeros(len(g), dtype=bool), np.zeros(len(g), dtype=bool), g[:, 2] % 2 == 1
    for t in ops:
        hits = place[box.index(g @ t)] == first
        flips = odd if core.glide(cr, t) else np.zeros(len(g), dtype=bool)
        plus |= hits & ~flips
        minus |= hits & flips
    sign = plus.astype(np.int64) - minus
    s_rep, v_rep = np.zeros(len(g), dtype=np.int64), np.zeros(len(g), dtype=np.int64)
    counts = np.bincount(first, minlength=len(g))
    tau, s2, unit, most = arb(0), arb(0), half_power(core.V_BITS), arb(0)
    for i, si in zip(reps, stars, strict=True):
        si = int(si)
        absent = sign[i] == 0
        need(not absent or si == 0, "s is not zero where the structure factor is")
        if absent:
            continue
        h, s = core.coulomb(cr, n[i]), arb(si) * unit
        exact = radial(cr, ion, n[i]) * sf[phases[i]] + h * s
        v = int(((exact.mid() / unit) + arb("0.5")).floor().unique_fmpz())
        need(abs(v) < 1 << 62, "v is too large")
        off = upper(exact - arb(v) * unit)
        need(off <= unit, f"v is more than one unit from V + h s at |G|^2 = {int(n[i])} kappa: {(off / unit).str(5)} units")
        most = most.max(off)
        tau += off * int(counts[i])
        s2 += h * s * s * int(counts[i])
        s_rep[i], v_rep[i] = si, v
    s, v = s_rep[first] * sign, v_rep[first] * sign
    core.same_as_star(g, first, sign, s_rep, s, "s")
    core.same_as_star(g, first, sign, v_rep, v, "v")
    chi = core.characters(cr, g, v)
    need([c for _, c in core.characters(cr, g, s)] == [c for _, c in chi] or not s.any(), "s and v differ in symmetry")
    pairs = core.exact_structure(cr)
    for a, b, e in {(int(a), int(b), int(e)) for a, b, e in zip(phases, phases[first], sign, strict=True)}:
        need(np.array_equal(pairs[a], e * pairs[b]), "the sign rule of the structure factor")
    tau += tail(cr, ion, bound, outer or int(Fr(56**2) / (cr.kappa_pi2 * 10)) + 1)
    return Potential(g, n, s, v, chi, upper(tau), s2, arb(sum(abs(int(x)) for x in v)) * unit, upper(most))


def nonlocal_symmetry(cr, h, chi):
    """The hypotheses under 'Symmetry' for a crystal with projectors: one atom at the origin, no sign characters, inversion among the
    operations, and h equal for all m of one l and 0 between different (l, m). Then V_nl(kT) is V_nl(k) with its rows permuted."""
    need(cr.atoms == 1 and cr.twelfths == (0, 0, 0), "Symmetry: the projectors need one atom at the origin")
    need(all(c == 1 for _, c in chi), "Symmetry: v has a character, and the projectors have none")
    need(any(np.array_equal(t, -np.eye(3, dtype=int)) for t, _ in chi), "Symmetry: no inversion")
    s, p = [0, 1], [2, 3, 4]
    need(all(h[i][j] == h[j][i] for i in range(5) for j in range(5)), "h is not symmetric")
    need(all(h[i][j] == 0 for i in s for j in p) and all(h[i][j] == (h[2][2] if i == j else 0) for i in p for j in p),
         "Symmetry: h is not a multiple of 1 on the p channel")


# --- polynomials in the cube: degrees and points -------------------------------------------------------------------------------------------

def degrees(m, d):
    """For a coordinate in which U has degree m, with projectors of total degree d (0: none): the degrees of M = U* H U, of X, and of
    |H U - U X|^2 without the Jacobian. Derived in README.md, 'Degrees'."""
    h = max(2, 2 * d)
    return {"M": 2 * m + h, "X": 2 * m + 2, "integrand": max(6 * m + 4, 2 * m + 2 * h)}


def rise(cr):
    """Degrees of core.jacobian in the coordinates u, v, w."""
    return (2, 1, 0) if cr.top is None else (1, 0, 0)


def gauss_orders(cr, shape, d):
    """The smallest N with 2 N - 1 >= the degree of the integrand times the Jacobian, for each coordinate."""
    return [(degrees(size - 1, d)["integrand"] + j) // 2 + 1 for size, j in zip(shape, rise(cr), strict=True)]


# --- results of parts of the work on disk -----------------------------------------------------------------------------------------------------

def pack(x):
    """A ball as integers [m, e, m', e']: midpoint m 2^e, radius m' 2^e'."""
    if isinstance(x, arb_mat):
        return {"shape": [x.nrows(), x.ncols()], "entries": [pack(y) for y in x.entries()]}
    return [str(int(y)) for y in (*x.mid().man_exp(), *x.rad().man_exp())]


def unpack(x):
    """A ball that contains the packed one. The integers have at most PREC bits, so the products with powers of 2 are exact."""
    if isinstance(x, dict):
        return arb_mat(*x["shape"], [unpack(y) for y in x["entries"]])
    m, e, m1, e1 = map(int, x)
    keep, ctx.prec = ctx.prec, 256
    out = arb(m) * arb(2)**e
    if m1:
        out += arb(0, 1) * (arb(m1) * arb(2)**e1)
    ctx.prec = keep
    return out


def run_key(data, *settings):
    """The digest that names the directory of a run: name, type, shape and bytes of every array, the settings and the programs."""
    arrays = [[k, x.dtype.str, list(x.shape), hashlib.sha256(np.ascontiguousarray(x).tobytes()).hexdigest()] for k, x in sorted(data.items())]
    return hashlib.sha256(json.dumps([arrays, *settings, programs()]).encode()).hexdigest()


class Store:
    """Finished parts, one file each, in a directory named by run_key(). The files are written by this program and are part of the
    computation: they are trusted, unlike the trial data. Without a directory nothing is kept.

    unpack(pack(x)) is a little wider than x. Every part takes this way, also when it was just computed, so that an interrupted run and one
    in a single piece go on with the same balls. used: the names of the parts that were read and not computed."""

    def __init__(self, folder, key):
        self.folder, self.used = None if folder is None else Path(folder) / key[:24], []
        if self.folder:
            self.folder.mkdir(parents=True, exist_ok=True)

    def path(self, name):
        return self.folder / f"{name}.json"

    def read(self, name):
        """The content of a finished part, or None."""
        if self.folder is None or not self.path(name).exists():
            return None
        self.used.append(name)
        return json.loads(self.path(name).read_text())

    def write(self, name, content):
        if self.folder:
            part = self.path(name).with_suffix(".part")
            part.write_text(json.dumps(content))
            part.replace(self.path(name))

    def get(self, name, make, x_digest=None):
        """The balls of a part. x_digest: that of the polynomial X with which the part is computed; a stored part made with another X is refused."""
        got = self.read(name)
        if got is None:
            got = {"X": x_digest, "balls": [pack(x) for x in make()]}
            self.write(name, got)
        need(got["X"] == x_digest, f"the stored part {name} was computed with another X")
        return [unpack(x) for x in got["balls"]]

    def polynomial(self, name, make):
        """(X, its digest). X is one polynomial on a wedge, so its floats are chosen once, stored exactly before any integral, and read again
        when the run goes on. They are not chosen a second time: if they are missing and an integral of this wedge is there, refused."""
        got = self.read(f"{name}-x")
        if got is None:
            need(self.folder is None or not any(self.folder.glob(f"{name}-gauss*.json")), f"the stored X of {name} is missing, but not its integrals")
            got = [[*p, [x.hex() for x in row]] for p, row in make().items()]
            self.write(f"{name}-x", got)
        x = {(a, b): [float.fromhex(y) for y in row] for a, b, row in got}
        need(all(np.isfinite(row).all() for row in x.values()), "X is not finite")
        return x, hashlib.sha256(json.dumps(got).encode()).hexdigest()


# --- S, M and H U at points ---------------------------------------------------------------------------------------------------------------------

@dataclass
class Operator:
    """H(k) = H_loc(k) + P^ h P^*, by its inner products with the columns, and the level nu."""
    system: System
    grams: core.Grams
    overlaps: taylor.Overlaps | None
    nu: arb
    d: int


def at_points(op, wedge, bands, t, full):
    """For the points t of the cube: pairs, S, M_nu = U* (H - nu) U and, if full, Tr U* (H - nu)^2 U = Tr U* H^2 U - 2 nu Tr M + nu^2 Tr S."""
    cr, n = op.system.crystal, len(bands)
    xi = [core.wedge_point(cr, wedge, x) for x in t]
    z = [core.momenta(cr, x) for x in xi]
    pairs, s, m = core.small_forms(cr, op.grams, bands, z)
    hh = squares(op.grams, bands, z, s, m) if full else None
    if op.overlaps:
        dm, dh = taylor.forms(op.overlaps, bands, [taylor.cartesian(x) for x in xi], z, full)
        for i, j in pairs:
            m[i, j] = [x + y[i, j] for x, y in zip(m[i, j], dm, strict=True)]
        if full:
            hh = [x + y for x, y in zip(hh, dh, strict=True)]
    nu = op.nu
    if full:
        hh = [h - 2 * nu * sum((m[a, a][p] for a in range(n)), arb(0)) + nu * nu * sum((s[a, a][p] for a in range(n)), arb(0))
              for p, h in enumerate(hh)]
    m = {q: [x - nu * y for x, y in zip(m[q], s[q], strict=True)] for q in pairs}
    return pairs, s, m, hh


def top_level(a):
    """A number >= the largest eigenvalue of every symmetric matrix in the ball matrix a (list of rows). One row: the upper end of the ball,
    which can be the eigenvalue itself. More rows: a guess x in floats, then a proof by elimination that x - a is positive definite: all
    pivots are positive, in balls."""
    n = len(a)
    if n == 1:
        need(a[0][0].is_finite(), "not a number")
        return a[0][0].upper()
    mid = np.array([[float(x.mid()) for x in row] for row in a])
    need(np.isfinite(mid).all(), "M is not finite")
    x = float(guess(np.linalg.eigvalsh, mid)[-1])
    for slack in (1e-13, 1e-11, 1e-9, 1e-6, 1e-3):
        b = [[(arb(x) + arb(slack) if i == j else arb(0)) - a[i][j] for j in range(n)] for i in range(n)]
        good = True
        for i in range(n):
            if not b[i][i] > 0:
                good = False
                break
            for j in range(i + 1, n):
                f = b[j][i] / b[i][i]
                for k in range(i + 1, n):
                    b[j][k] -= f * b[i][k]
        if good:
            return (arb(x) + arb(slack)).upper()
    raise Bad(f"no bound of the largest eigenvalue of M near {x}")


def frame_bounds(op, wedge, frame, store, name, steps):
    """(eps, mu, mbar, coefficients) on one wedge: |S - 1| <= eps, M_nu <= -mu, |M_nu| <= mbar, and the Chebyshev coefficients of M_nu.

    In the angles t = cos theta each entry is a cosine polynomial, sum_q c_q cos(j1 th1) cos(j2 th2) cos(j3 th3). For a unit vector x the
    function f(theta) = x* M x has |d^2 f / d theta_i^2| <= sum_q j_i^2 |C_q|, C_q the n x n matrix of coefficients. On a cell of a grid of
    step h = pi / steps, trilinear interpolation of f is at most the largest value at a corner, and f differs from it by at most
    (h^2 / 8) sum_i max |f_ii| (one coordinate after the other). So the largest eigenvalue of M is at most its maximum over the grid plus
    (h^2 / 8) sum_q |j|^2 |C_q|. This is main's argument for n = 2, with a proved top eigenvalue for every n."""
    n = frame.shape[3]
    sizes = [degrees(size - 1, op.d)["M"] + 1 for size in frame.shape[:3]]
    axes = [[arb.cos_pi_fmpq(fmpq(j, size - 1)) for j in range(size)] for size in sizes]
    pairs = [(i, j) for i in range(n) for j in range(i, n)]
    s, m = {p: [] for p in pairs}, {p: [] for p in pairs}
    for i, bands in enumerate(frame.slices(axes)):
        def make(i=i, bands=bands):
            _, a, b, _ = at_points(op, wedge, bands, [(axes[0][i], y, z) for y in axes[1] for z in axes[2]], False)
            return [x for p in pairs for x in (*a[p], *b[p])]
        got, points = store.get(f"{name}-grid{i}", make), sizes[1] * sizes[2]
        for k, p in enumerate(pairs):
            s[p] += got[2 * k * points:(2 * k + 1) * points]
            m[p] += got[(2 * k + 1) * points:(2 * k + 2) * points]
    cs, cm = ({p: transform(x[p], sizes) for p in pairs} for x in (s, m))
    for i in range(n):
        cs[i, i][0] -= 1

    def size_of(c, q):
        return root(sum((c[p][q] * c[p][q] * (1 if p[0] == p[1] else 2) for p in pairs), arb(0)))
    total = int(np.prod(sizes))
    eps = sum((size_of(cs, q) for q in range(total)), arb(0))
    sm = [size_of(cm, q) for q in range(total)]
    mbar = sum(sm, arb(0))
    j = np.stack(np.unravel_index(np.arange(total), sizes))
    bend = sum((sm[q] * int((j[:, q]**2).sum()) for q in range(total)), arb(0))
    cosines = [arb_mat(steps + 1, size, [arb.cos_pi_fmpq(fmpq(i * k, steps)) for i in range(steps + 1) for k in range(size)]) for size in sizes]
    values = {}
    for p in pairs:
        a, now = cm[p], list(sizes)
        for axis in range(3):
            a = along(a, cosines[axis], now, axis)
            now[axis] = steps + 1
        values[p] = a
    highest = max(top_level([[values[min(a, b), max(a, b)][q] for b in range(n)] for a in range(n)]) for q in range((steps + 1)**3))
    top = highest + (arb.pi() / steps)**2 / 8 * bend
    return upper(eps), -arb(top.upper()), upper(mbar), (pairs, sizes, cm)


def x_sizes(shape):
    """The number of coefficients of X in each coordinate."""
    return [degrees(size - 1, 0)["X"] + 1 for size in shape[:3]]


def choose_x(coefficients, shape):
    """The Chebyshev coefficients of X, floats, by pairs: those of M_nu of degree <= 2 m + 2 in each coordinate, rounded. Any X is allowed;
    this one makes |H U - U X| small."""
    pairs, sizes, cm = coefficients
    kept = x_sizes(shape)
    pick = np.arange(int(np.prod(sizes))).reshape(sizes)[:kept[0], :kept[1], :kept[2]].ravel()
    return {p: [float(cm[p][i].mid()) for i in pick] for p in pairs}


def values_of_x(floats, shape, axes):
    """X at the points of a grid, by pairs. The floats are exact data."""
    kept = x_sizes(shape)
    tables = [arb_mat([core.chebyshev(x, k - 1) for x in ax]) for ax, k in zip(axes, kept, strict=True)]
    out = {}
    for p, row in floats.items():
        need(len(row) == int(np.prod(kept)), "the number of coefficients of X")
        a, now = [arb(x) for x in row], list(kept)
        for axis in range(3):
            a = along(a, tables[axis], now, axis)
            now[axis] = len(axes[axis])
        out[p] = a
    return out


def integrals(op, wedge, frame, coefficients, store, name, fewer=(0, 0, 0)):
    """Means over one wedge of Tr (2 - S) M_nu, |S - 1|^2, |(H - nu) U - U X|^2 and of the matrix c (2 - S) c*. Exact quadrature, in balls.

    |(H - nu) U - U X|^2 = Tr U* (H - nu)^2 U - 2 Tr X M_nu + Tr X S X, for real symmetric X. fewer: fewer points, for tests."""
    cr = op.system.crystal
    orders = [k - less for k, less in zip(gauss_orders(cr, frame.shape[:3], op.d), fewer, strict=True)]
    rules = [[arb.legendre_p_root(k, j, weight=True) for j in range(k)] for k in orders]
    axes = [[x for x, _ in rule] for rule in rules]
    n, r = frame.shape[3:]
    floats, x_digest = store.polynomial(name, lambda: choose_x(coefficients, frame.shape))
    need(sorted(floats) == sorted(coefficients[0]), "the entries of X")
    x = values_of_x(floats, frame.shape, axes)
    points = orders[1] * orders[2]
    energy, q, res, mass, density = arb(0), arb(0), arb(0), arb(0), arb_mat(r, r)

    def part(i, bands):
        t = [(axes[0][i], b, c) for b in axes[1] for c in axes[2]]
        w = [rules[0][i][1] * b[1] * c[1] / 8 for b in rules[1] for c in rules[2]]
        w = [y * core.jacobian(cr, z) for y, z in zip(w, t, strict=True)]
        _, s, m, hh = at_points(op, wedge, bands, t, True)
        e1, q1, r1, d1 = arb(0), arb(0), arb(0), arb_mat(r, r)
        for p, wp in enumerate(w):
            sm, mm, xm = ([[a[min(i, j), max(i, j)][q] for j in range(n)] for i in range(n)] for a, q in ((s, p), (m, p), (x, i_offset + p)))
            all_pairs = [(a, b) for a in range(n) for b in range(n)]
            e1 += wp * sum((((2 if a == b else 0) - sm[a][b]) * mm[b][a] for a, b in all_pairs), arb(0))
            q1 += wp * sum(((sm[a][b] - (a == b)) * (sm[a][b] - (a == b)) for a, b in all_pairs), arb(0))
            xsx = sum((xm[a][b] * xm[a][c] * sm[b][c] for a, b in all_pairs for c in range(n)), arb(0))
            r1 += wp * (hh[p] - 2 * sum((xm[a][b] * mm[a][b] for a, b in all_pairs), arb(0)) + xsx)
        entries = [b.entries() for b in bands]
        for a in range(n):
            left = arb_mat(len(w), r)
            for b in range(n):
                f = [wp * ((2 if a == b else 0) - s[min(a, b), max(a, b)][p]) for p, wp in enumerate(w)]
                left += arb_mat(len(w), r, [entries[b][p * r + c] * f[p] for p in range(len(w)) for c in range(r)])
            d1 += left.transpose() * bands[a]
        return [e1, q1, r1, sum(w, arb(0)), d1]
    for i, bands in enumerate(frame.slices(axes)):
        i_offset = i * points
        got = store.get(f"{name}-gauss{i}", lambda i=i, bands=bands: part(i, bands), x_digest)
        energy, q, res, mass, density = energy + got[0], q + got[1], res + got[2], mass + got[3], density + got[4]
        if i % 5 == 0:
            log(f"{name}: slice {i + 1} of {orders[0]}")
    need(abs(mass - 1) < arb("1e-25"), "the weights do not add up to 1")
    return energy, q, res, density


# --- the density of the trial state ---------------------------------------------------------------------------------------------------------

def density_distance(cr, pot, g, n, u, c, u_norm, bits=44):
    """(a, c_K): a >= |sigma - s|_h, and c_K^2 >= the sum of h_G over 0 < |G| <= 2K, where the error eta of the coefficients of sigma lives
    (over all G the sum diverges). Note, section 6, 'The density'.

    Copied from ../gaproute/check.py with one change: the sum over the group is taken in two halves. For 48 elements and a charge near 4 of
    one spin it reaches about 48 * 4 * 2^56, beyond 64 bits, and the test there refuses such a density."""
    r = len(u)
    mid = np.array([float(x.mid()) for x in c.entries()]).reshape(r, r)
    need(np.isfinite(mid).all(), "the density matrix is not finite")
    e, z = guess(np.linalg.eigh, (mid + mid.T) / 2)
    z = np.ldexp(np.rint(np.ldexp(z[:, e > 1e-22] * np.sqrt(e[e > 1e-22]), 62)), -62)
    need(z.size and np.isfinite(z).all() and np.abs(z).max() < 2, "the root of the density matrix is out of range")
    zz = arb_mat(r, z.shape[1], [arb(float(x)) for x in z.ravel()])
    defect = frobenius(c - zz * zz.transpose())
    # b is u Z rounded. The float product is a guess: err = |b - u Z| (Frobenius) is measured in integers
    b = np.ldexp(np.ldexp(u.T.astype(np.float64), -core.U_BITS) @ z, bits)
    need(np.isfinite(b).all() and np.abs(b).max() < 2.0**50, "the orbitals of the density are out of range")
    b = np.rint(b).astype(np.int64)
    err = arb(helium.residual_square(b, u, np.ldexp(z, 62).astype(np.int64), 62 + core.U_BITS - bits)).sqrt() * half_power(62 + core.U_BITS)
    b_f = arb(sum(int(x)**2 for x in b.ravel())).sqrt() * half_power(bits)
    eta = 2 * u_norm**2 * arb(r).sqrt() * defect + 2 * (2 * b_f * err + err**2)
    box = core.Box.of(g)
    big = core.Box(2 * box.reach)
    nmax = int(n.max())
    gd, nd = core.lattice(cr, 4 * nmax)
    hit = np.all(np.abs(gd) <= big.reach, axis=1)          # elsewhere the products are exactly 0
    place = big.index(gd[hit])
    # The slots of 96 bits are wide enough: Convolver tests that with Cauchy-Schwarz.
    # No sum below wraps. A coefficient of column j is at most sum_i b_ij^2 2^-32 by Cauchy-Schwarz, rounded: an integer <= most[j]. So
    # |total| <= sum_j most[j] < 2^62. With total = 2^24 high + low, 0 <= low < 2^24 and |high| <= 2^38, the sums of at most 2^10 terms +-high
    # and +-low are at most 2^48 and below 2^34 in size, and 2^24 (sum of high) + (sum of low) is formed in Python integers.
    most = [(sum(x * x for x in col.tolist()) + (1 << 31)) >> 32 for col in b.T]
    need(sum(most) < 1 << 62 and len(pot.chi) <= 1 << 10, "the density is too large for its integers")
    total = np.zeros(len(gd), dtype=np.int64)
    for j in range(b.shape[1]):
        x = box.fill(g, b[:, j])
        full = core.Convolver(x, x.shape).rounded(x[::-1, ::-1, ::-1])
        need(np.count_nonzero(full) == np.count_nonzero(full[place]), "a density outside its sphere")
        total[hit] += full[place]
    scale = 2 * bits - 32
    need(scale == core.V_BITS, "scales")
    eta += 2 * b.shape[1] * half_power(scale + 1)
    # sigma = 2 total 2^-scale, then the mean over the group with characters, as an integer over the order
    lookup = core.Box.of(gd)
    where = np.full(int(np.prod(lookup.shape)), -1, dtype=np.int64)
    where[lookup.index(gd)] = np.arange(len(gd))
    sign = 1 - 2 * (gd[:, 2] % 2)
    high, low = np.zeros(len(gd), dtype=np.int64), np.zeros(len(gd), dtype=np.int64)
    for t, chi in pot.chi:
        x, factor = total[where[lookup.index(gd @ t)]], 1 if chi == 1 else sign
        high += (x >> 24) * factor
        low += (x & ((1 << 24) - 1)) * factor
    mean = high.astype(object) * (1 << 24) + low.astype(object)
    order = len(pot.chi)
    near = nd <= int(pot.n.max())
    m = near.sum()
    need(np.array_equal(gd[1:m], pot.g[:m - 1]) and len(pot.g) >= m - 1, "order of the density")
    diff = 2 * mean[1:]
    diff[:m - 1] -= order * pot.s[:m - 1].astype(object)
    sums = {}
    for k, d in zip(nd[1:], diff, strict=True):
        sums[int(k)] = sums.get(int(k), 0) + int(d)**2
    counts = np.bincount(nd)
    ck2 = sum((core.coulomb(cr, k) * int(counts[k]) for k in sums), arb(0))
    a2 = sum((core.coulomb(cr, k) * x for k, x in sums.items()), arb(0)) * half_power(scale)**2 / order**2
    # s beyond 2K
    for k, x in zip(pot.n[m - 1:], pot.s[m - 1:], strict=True):
        a2 += core.coulomb(cr, k) * (int(x) * half_power(core.V_BITS))**2
    ck = ck2.sqrt()
    charge = 2 * arb(int(total[0])) * half_power(scale)
    log(f"|sigma - s|_h^2 = {a2.str(6)}, eta = {upper(eta).str(3)}, charge of sigma {charge.str(15)}")
    return upper(root(a2) + ck * eta), upper(ck)


# --- all together -----------------------------------------------------------------------------------------------------------------------

FIELDS = {"crystal", "nk", "nq", "columns", "s", "shift", "u"}


@dataclass
class Trial:
    system: System
    nq: int
    stars: np.ndarray
    g: np.ndarray
    n: np.ndarray
    u: np.ndarray
    beta: Fr | None          # only the helium certificates hold one
    frames: list


def read(data):
    """The trial data. As check.read of ../gaproute, with the number of bands in place of the number of atoms, and beta1024 for helium only."""
    field = helium.field
    need(set(data) >= FIELDS, "a field is missing")
    need(isinstance(data["crystal"], np.ndarray) and data["crystal"].dtype.kind == "U" and data["crystal"].shape == (), "crystal")
    name = str(data["crystal"])
    need(name in SYSTEMS, "crystal")
    system = SYSTEMS[name]
    cr = system.crystal
    names = [f"c{i}" for i in range(len(cr.wedges))]
    need(set(data) == FIELDS | set(names) | (set() if system.projectors else {"beta1024"}), "the fields are not those of trial data")
    nk, nq, r = (int(field(data, k, np.int64)) for k in ("nk", "nq", "columns"))
    need(0 < nk < 100000 and 0 < nq < 100000 and 0 < r < 1000, "sizes")
    beta = None if system.projectors else int(field(data, "beta1024", np.int64))
    need(beta is None or 0 < beta <= 1 << 20, "beta")
    g, n = core.lattice(cr, nk)
    shift = field(data, "shift", np.int64, r)
    need(shift.min() >= 0 and shift.max() <= core.U_BITS, "shift")
    u = helium.unshuffle(field(data, "u", np.uint8, 8, r * len(g)), (r, len(g)))
    need(all(largest(row) << int(k) <= 1 << (core.U_BITS + 1) for row, k in zip(u, shift, strict=True)), "a column is too large")
    frames = [field(data, k, np.float64, *[range(1, 65)] * 3, system.bands, r) for k in names]
    need(all(np.isfinite(c).all() for c in frames), "a frame is not finite")
    stars = helium.unshuffle(field(data, "s", np.uint8, 8, range(1, 1 << 30)), (-1,))
    return Trial(system, nq, stars, g, n, u << shift[:, None], None if beta is None else Fr(beta, 1024), frames)


def density_digest(nq, stars):
    """sha256 of nq and of the integers s_G 2^V_BITS at the first G of each star in the order of core.lattice, little-endian int64."""
    return hashlib.sha256(np.concatenate(([nq], stars)).astype("<i8").tobytes()).hexdigest()


WRONG = {"2 atoms for 2 n", "one end", "wedge", "h", "no gap"}


def exact(x):
    """The two ends of a ball, midpoint - radius and midpoint + radius, as strings of fractions, without rounding."""
    mid, radius = helium.fraction(x.mid()), helium.fraction(x.rad())
    return [str(mid - radius), str(mid + radius)]


def check(data, *, gap=None, nu=Fr(0), degree=9, reach=28, steps=40, state=None, wrong=()):
    """The interval, a dictionary with exact ends "lower" and "upper"; "exact" holds the ends of the balls that they are made of.
    gap: beta' of argon. wrong: names from WRONG that break the program on
    purpose, for tests: then the dictionary has "test_low" and "test_high" instead and nothing is proved."""
    ctx.prec = PREC
    wrong = set(wrong)
    need(wrong <= WRONG, "no such switch")
    trial = read(data)
    system, cr, r, n = trial.system, trial.system.crystal, len(trial.u), trial.system.bands
    shares = core.shares(cr)
    pot = potential(cr, system.ion, trial.nq, trial.stars)
    digest = density_digest(trial.nq, trial.stars)
    log(f"{cr.name}: {n} bands, {len(pot.g)} coefficients of v, {len(trial.g)} plane waves, {r} columns; tau = {pot.tau.str(4)}, trial density {digest}")
    log(f"largest rounding error of a coefficient of v: {(pot.rounding / half_power(core.V_BITS)).str(5)} units of 2^-{core.V_BITS}")
    out = {"crystal": cr.name, "bands": n, "columns": r, "plane_waves": len(trial.g), "nu": str(nu), "trial_density_sha256": digest,
           "largest_rounding_of_v": f"{(pot.rounding / half_power(core.V_BITS)).str(5)} units of 2^-{core.V_BITS}; at most 1 is tested"}
    need(isinstance(nu, Fr), "nu is not a fraction")
    if system.projectors:
        # H(k) of the hypothesis: kinetic energy, the dyadic field v of potential() and the exact projectors, not their Taylor polynomial
        need(gap is not None, "beta' is missing")
        prime = Fr(gap)
        out |= {"assumed": f"ASSUMED, not proved here: lambda_{n + 1}(H(k)) >= beta' = {prime} for all k", "degree": degree, "reach": reach}
        tab = taylor.table(cr, degree, reach)
        if "h" in wrong:
            tab.h[0][1], tab.h[1][0] = -tab.h[0][1], -tab.h[1][0]
        nonlocal_symmetry(cr, tab.h, pot.chi)
        e, parts = taylor.operator_error(degree, reach, tab.eta)
        out |= {"e": e.str(5), "e_parts": {k: x.str(5) for k, x in parts.items()}}
        log(f"projectors: |V_nl - V~| <= {e.str(4)}, of which rounding {tab.eta.str(3)}")
        ov, d = taylor.overlaps(cr, pot, trial.g, trial.n, trial.u, tab, log), degree
    else:
        need(gap is None, "the gap of helium is proved, not given")
        prime, e, ov, d = trial.beta, arb(0), None, 0
        if "no gap" not in wrong:
            helium.gap(cr, pot, prime, sizes=out)
    beta = ball(prime) - e - ball(nu)
    need(beta > 0, f"beta = beta' - e - nu = {beta.str(5)} is not positive")
    out["beta_prime"] = str(prime)
    grams = core.grams(cr, pot, trial.g, trial.n, trial.u, False, log)
    op = Operator(system, grams, ov, ball(nu), d)
    log("inner products done")
    store = Store(state, run_key(data, str(nu), degree, reach, steps, sorted(wrong)))
    u_norm = upper(frobenius(grams.s - identity(r)) + 1).sqrt()
    eps, mu, mbar = arb(0), None, arb(0)
    energy, q, res, dens = arb(0), arb(0), arb(0), arb_mat(r, r)
    for i, (wedge, share, c) in enumerate(zip(cr.wedges, shares, trial.frames, strict=True)):
        if "wedge" in wrong and i == 1:
            continue
        frame = core.Frame(c)
        e1, m1, m2, coefficients = frame_bounds(op, wedge, frame, store, f"wedge{i}", steps)
        need(e1 < 1, f"(H2): the frame is far from orthonormal, eps = {e1.str(4)}")
        need(m1 > 0, f"(H3): M_nu is not negative on wedge {i}, mu = {m1.str(5)}")
        eps, mu, mbar = eps.max(e1), m1 if mu is None else mu.min(m1), mbar.max(m2)
        log(f"wedge {i}: eps {e1.str(3)}, M_nu <= -{m1.str(5)}, |M_nu| <= {m2.str(5)}")
        x = integrals(op, wedge, frame, coefficients, store, f"wedge{i}")
        w = ball(share)
        energy, q, res, dens = energy + w * x[0], q + w * x[1], res + w * x[2], dens + x[3] * w
        log(f"wedge {i}: share {share}, energy {x[0].str(18)}, R {x[2].str(6)}, q {x[1].str(4)}")
    a, ck = density_distance(cr, pot, trial.g, trial.n, trial.u, dens, u_norm)
    electrons = 2 * (cr.atoms if "2 atoms for 2 n" in wrong else n)
    b0 = electrons * ball(nu) + 2 * energy - pot.s_norm2 / 2
    delta = beta + mu / (1 + eps)
    need(delta > 0, "delta is not positive")
    terms = {"residual 2R/(delta(1-eps)), below": 2 * upper(res) / (delta * (1 - eps)),
             "frame 2 mbar q/(1-eps), each end": 2 * mbar * upper(q) / (1 - eps),
             "density (a + 2 c_K q)^2/2, above": (a + 2 * ck * upper(q))**2 / 2,
             "potential 2 n tau, each end": electrons * pot.tau,
             "projectors 2 n e, each end": electrons * e}
    residual, frame_loss, density, theta, loss = terms.values()
    low = b0 - residual - frame_loss - theta - loss
    high = b0 + frame_loss + density + theta + (0 if "one end" in wrong else loss)
    need(low.is_finite() and high.is_finite(), "the ends are not finite")
    lo, hi = ends(low)[0], ends(high)[1]
    need(lo <= hi, "an empty interval: the program is wrong")
    if wrong:
        out |= {"test_only": "nothing is proved", "test_low": float(lo), "test_high": float(hi)}
    else:
        out |= {"lower": str(lo), "upper": str(hi), "lower_decimal": helium.decimal(lo, 14, False), "upper_decimal": helium.decimal(hi, 14, True)}
    out |= {"width": float(hi - lo), "terms": {k: x.str(5) for k, x in terms.items()}, "B0": b0.str(20), "R": res.str(8), "q": q.str(12), "eps": eps.str(4),
            "mu": mu.str(6), "mbar": mbar.str(5), "delta": delta.str(6), "a": a.str(5), "c_K": ck.str(5),
            "exact": {k: exact(x) for k, x in {**terms, "B0": b0, "R": res, "q": q, "eps": eps, "mu": mu, "mbar": mbar, "delta": delta, "a": a,
                                               "c_K": ck, "e": e, "tau": pot.tau}.items()},
            "gauss_points": gauss_orders(cr, trial.frames[0].shape[:3], d), "parts_read_from_state": store.used}
    return out


def programs():
    """sha256 of the programs that the interval rests on, read once when this module is loaded."""
    return dict(PROGRAMS)


def _programs():
    files = [HERE / "energy.py", HERE / "taylor.py", HERE.parent / "gaproute" / "check.py", HERE.parent / "gaproute" / "core.py",
             HERE.parent / "gaproute_projectors" / "bounds.py"]
    return {f"{f.parent.name}/{f.name}": hashlib.sha256(f.read_bytes()).hexdigest() for f in files}


PROGRAMS = _programs()
MODEL = "restricted Hartree-Fock energy functional without exchange and without correlation, GTH pseudopotential, one volume, all k of the zone"
LEFT_OUT = ("E is the electronic energy per primitive cell with the G = 0 coefficients of the Hartree potential and of the local ionic potential set to zero. "
            "NOT in it: the ion-ion (Ewald) energy and the finite G = 0 constant of the local pseudopotential")


def start_record(p, trial, record):
    """Before the computation: a record that would overwrite the trial file, or cannot be written, is an error of usage (exit code 2).
    The record then says that the run did not end, until the result replaces it."""
    path = Path(record)
    try:
        if path.resolve() == Path(trial).resolve() or (path.exists() and path.samefile(trial)):
            p.error(f"the record would overwrite the trial file: {record}")
        path.write_text(json.dumps({"verdict": "none: the run did not end"}) + "\n")
    except (OSError, RuntimeError) as e:
        p.error(f"the record cannot be written: {e}")


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("trial")
    p.add_argument("--gap", type=Fr, help="beta' for argon, as a fraction or decimal")
    p.add_argument("--nu", type=Fr, default=Fr(0))
    p.add_argument("--degree", type=int, default=9)
    p.add_argument("--reach", type=int, default=28)
    p.add_argument("--steps", type=int, default=40)
    p.add_argument("--state")
    p.add_argument("--record")
    args = p.parse_args()
    if not Path(args.trial).is_file():
        p.error(f"no such file: {args.trial}")
    if args.record:
        start_record(p, args.trial, args.record)
    try:
        data, sha = helium.load(args.trial)
        out = check(data, gap=args.gap, nu=args.nu, degree=args.degree, reach=args.reach, steps=args.steps, state=args.state)
    except (Bad, taylor.bounds.Bad) as e:
        log("UNKNOWN:", e)
        if args.record:
            Path(args.record).write_text(json.dumps({"verdict": f"UNKNOWN: {e}"}) + "\n")
        return 1
    use = resource.getrusage(resource.RUSAGE_SELF)
    out |= {"model": MODEL, "energy": LEFT_OUT, "trial_sha256": sha, "cpu_seconds_of_this_run": round(use.ru_utime + use.ru_stime),
            "peak_GiB": round(use.ru_maxrss / 2**20, 2), "program_sha256": programs()}
    print(f"Model: {MODEL}.\n{LEFT_OUT}.")
    print(f"{out['lower_decimal']} <= E({out['crystal']}) <= {out['upper_decimal']} Ry per primitive cell, rounding included; width {out['width']:.4g} Ry")
    if "assumed" in out:
        print(out["assumed"])
    for k, x in out["terms"].items():
        print(f"  {k:40s} {x}")
    print(f"B0 = {out['B0']}, delta = {out['delta']}, mu = {out['mu']}, eps = {out['eps']}, mbar = {out['mbar']}, R = {out['R']}, q = {out['q']}")
    print(f"largest rounding error of v: {out['largest_rounding_of_v']}")
    read_back = out["parts_read_from_state"]
    print(f"parts read from the state directory and not computed in this run: {', '.join(read_back) if read_back else 'none'}")
    print(f"{out['cpu_seconds_of_this_run']} s CPU in this run, {out['peak_GiB']} GiB; trial density sha256 {out['trial_density_sha256']}")
    if args.record:
        Path(args.record).write_text(json.dumps(out, indent=1) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
