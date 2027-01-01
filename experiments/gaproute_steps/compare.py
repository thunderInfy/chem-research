"""What experiments/gaproute/check.py does after the operator, against steps_from_definition.py, which was written from the definitions alone.
README.md says what is compared, how the conventions are translated, and what is not covered.

    uv run python experiments/gaproute_steps/compare.py [fcc] [hcp] [--faults]

Inputs are small, random (fixed seeds) and dyadic, so both programs get the same exact numbers. check.py and core.py run as they are:
check.check() and check.gap() are called, and their local matrices are read through replaced log functions, in memory. Ours are balls: a
value of the second program must lie in the ball. Exit code 1 if anything disagrees, or if with --faults an error is not reported.
"""
import argparse
import contextlib
import hashlib
import inspect
import itertools
import json
import sys
import textwrap
import time
import types
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace
from fractions import Fraction as Fr
from functools import cached_property, lru_cache
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
GAPROUTE = HERE.parent / "gaproute"
BLIND = HERE / "steps_from_definition.py"
SEEDS = (1, 2, 3)
SLIP = Fr(1, 10**60)        # allowed for the second program: it works with 80 digits and has no enclosures
ZERO = (0, 0, 0)


# --- the two programs -------------------------------------------------------------------------------------------------------------------

@contextlib.contextmanager
def clean_imports():
    """Puts sys.modules (these names), sys.path and the bytecode switch back."""
    names = "check", "core", "flint", "mpmath"
    held = {k: sys.modules[k] for k in names if k in sys.modules}
    path, switch = list(sys.path), sys.dont_write_bytecode
    sys.dont_write_bytecode = True
    try:
        yield
    finally:
        sys.path[:], sys.dont_write_bytecode = path, switch
        for k in names:
            sys.modules.pop(k, None)
        sys.modules.update(held)


def blind_program():
    """A fresh copy of the second program. mpmath is blocked, so that it uses `decimal` everywhere, whatever is installed."""
    raw = BLIND.read_bytes()
    want = json.loads(BLIND.with_name(BLIND.name + ".clean.json").read_text())["output_sha256"]
    if hashlib.sha256(raw).hexdigest() != want:
        raise SystemExit("steps_from_definition.py is not the file of the manifest")
    module = types.ModuleType("steps_from_definition")
    with clean_imports():
        sys.modules["mpmath"] = None
        exec(compile(raw.decode(), str(BLIND), "exec"), module.__dict__)
    assert module.mp is None
    return module


def core_program():
    """Fresh copies of core.py and check.py. Their import sets the precision of FLINT, which is put back."""
    with clean_imports():
        for name in ("check", "core"):
            sys.modules.pop(name, None)
        sys.path.insert(0, str(GAPROUTE))
        from flint import ctx
        old = ctx.prec
        try:
            import check
            import core
        finally:
            ctx.prec = old
    assert Path(core.__file__).parent == GAPROUTE and check.core is core
    return core, check


@contextlib.contextmanager
def precision(core, bits=128):
    old, core.ctx.prec = core.ctx.prec, bits
    try:
        yield
    finally:
        core.ctx.prec = old


@contextlib.contextmanager
def replaced(module, **new):
    """Other functions in a module for one call."""
    old = {k: getattr(module, k) for k in new}
    try:
        for k, f in new.items():
            setattr(module, k, f)
        yield
    finally:
        for k, f in old.items():
            setattr(module, k, f)


# --- exact numbers ----------------------------------------------------------------------------------------------------------------------

def dyadic(x):
    m, e = x.man_exp()
    return int(m) * Fr(2)**int(e)


def middle(x):
    return dyadic(x.mid()), dyadic(x.rad())


def top(x):
    m, r = middle(x)
    return m + r


def square(m):
    """A matrix of balls as nested lists."""
    e, c = m.entries(), m.ncols()
    return [e[i:i + c] for i in range(0, len(e), c)]


# --- the inputs -------------------------------------------------------------------------------------------------------------------------

def monomials(blind, coefficients):
    """Our frame (Chebyshev products in t) as c[j][i] of the second program (dicts of monomials in x, y, z). T_0 = 1, T_1 = t,
    T_n+1 = 2 t T_n - T_n-1 with t = 2x - 1, because the cube coordinate of core.wedge_point is (1 + t)/2. All in fractions."""
    cheb = [{0: Fr(1)}, {0: Fr(-1), 1: Fr(2)}]
    while len(cheb) < max(coefficients.shape[:3]):
        new = {}
        for e, a in cheb[-1].items():
            new[e] = new.get(e, 0) - 2 * a
            new[e + 1] = new.get(e + 1, 0) + 4 * a
        for e, a in cheb[-2].items():
            new[e] = new.get(e, 0) - a
        cheb.append(new)
    *d, n, r = coefficients.shape
    out = [[{} for _ in range(n)] for _ in range(r)]
    for i, j, k in itertools.product(*map(range, d)):
        for (a, x), (b, y), (c, z) in itertools.product(cheb[i].items(), cheb[j].items(), cheb[k].items()):
            for band, col in itertools.product(range(n), range(r)):
                f = out[col][band]
                f[a, b, c] = f.get((a, b, c), 0) + x * y * z * Fr(float(coefficients[i, j, k, band, col]))
    return out


# sizes: bound of the plane waves, columns, shape of the frame, bound of v and s. All bounds are values of N
SIZES = {"fcc": [(3, 3, (2, 2, 2), 8), (3, 2, (3, 2, 2), 16), (4, 3, (2, 3, 1), 8)],
         "hcp": [(9, 3, (2, 2, 2), 100), (32, 4, (3, 2, 1), 36), (9, 3, (2, 1, 2), 68)]}


class Input:
    """One random input in the form of both programs, and the results of the second program, each computed once.

    Seed 1 goes through the real core.potential: s is random on the stars, v = V + h s. For the other seeds v and s are random and even, without
    the symmetry of the crystal: a formula that is right for symmetric input only would show."""

    def __init__(self, kind, seed):
        self.kind, self.seed, self.real = kind, seed, seed == 1
        core, check = core_program()            # unchanged copies, also when the comparison runs on changed ones
        self.blind = blind = blind_program()
        self.cr = cr = core.CRYSTALS[kind]
        rng = np.random.default_rng([seed, cr.atoms])
        nk, r, shape, self.nq = SIZES[kind][SEEDS.index(seed)]
        self.beta = Fr(int(rng.integers(200, 400)), 1024)
        g, n = core.lattice(cr, nk)
        self.g, self.nmax = g, int(n.max())
        ops = blind.operations(kind)
        gv, nv = (x[1:] for x in core.lattice(cr, self.nq))
        place = {tuple(x): i for i, x in enumerate(gv.tolist())}
        with precision(core):
            if self.real:
                # the first vector of each star, and whether s must vanish there: from the operations of the second program
                images = [[place[blind.transform(x, o["T"])] for o in ops] for x in place]
                firsts = [i for i, im in enumerate(images) if min(im) == i]
                absent = [any(j == i and blind.dot(tuple(gv[i].tolist()), o["chi"]) % 2 for j, o in zip(images[i], ops, strict=True)) for i in firsts]
                self.stars = np.rint(rng.uniform(-.4, .4, len(firsts)) * ~np.array(absent) * 2.0**56).astype(np.int64)
                self.pot = core.potential(cr, self.nq, self.stars)
            else:
                self.stars = np.ones(1, dtype=np.int64)
                chi = self.characters(core)
                minus = np.array([place[tuple(x)] for x in (-gv).tolist()])
                s, v = (self.even(rng.uniform(-a, a, len(gv)), minus) for a in (.4, .8 / len(gv)))
                unit = core.half_power(core.V_BITS)
                norm2 = sum((core.coulomb(cr, m) * (int(x) * unit)**2 for m, x in zip(nv, s, strict=True)), core.arb(0))      # as core.potential
                self.pot = core.Potential(gv, nv, s, v, chi, core.arb(0), norm2, core.arb(sum(abs(int(x)) for x in v)) * unit)
        # columns near orthonormal ones, so that F = S - 1 is of order 0.1 and 1 - F is positive
        ortho = np.linalg.qr(rng.normal(size=(len(g), r)))[0].T
        self.u = np.rint((ortho + .05 * rng.normal(size=ortho.shape)) * 2.0**34).astype(np.int64)
        self.frames = []
        for _ in cr.wedges:
            c = .04 * rng.normal(size=(*shape, cr.atoms, r))
            c[0, 0, 0] += np.linalg.qr(rng.normal(size=(r, cr.atoms)))[0].T
            self.frames.append(np.rint(c * 2**20) / 2**20)
        self.data = {"crystal": np.array(kind), "nk": np.int64(nk), "nq": np.int64(self.nq), "columns": np.int64(r),
                     "beta1024": np.int64(self.beta * 1024), "s": check.shuffle(self.stars), "shift": np.zeros(r, dtype=np.int64),
                     "u": check.shuffle(self.u), **{f"c{i}": c for i, c in enumerate(self.frames)}}
        self.data = {k: np.asarray(x) for k, x in self.data.items()}
        # the same for the second program
        ubits, vbits = Fr(1, 2**core.U_BITS), Fr(1, 2**core.V_BITS)
        self.bu = {tuple(x): [int(y) * ubits for y in self.u[:, i]] for i, x in enumerate(g.tolist())}
        self.bv, self.bs = ({x: int(a[i]) * vbits for x, i in place.items()} for a in (self.pot.v, self.pot.s))
        self.bc = [monomials(blind, c) for c in self.frames]
        self.points = [tuple(Fr(int(a), 16) for a in rng.integers(1, 16, 3)) for _ in cr.wedges] + [(Fr(1), Fr(0), Fr(1, 2))]
        self.thresholds()

    def characters(self, core):
        """core.characters for V itself on many vectors. On few vectors V can fit both characters of an operation (hcp: if it is 0 at every
        vector with odd g3 that the operation does not flip), and then core.py takes the first."""
        g, n = (y[1:] for y in core.lattice(self.cr, SIZES[self.kind][0][3]))
        sf, d = core.structure(self.cr), np.array(self.cr.twelfths)
        v = [round(float((core.radial(self.cr, m) * sf[y @ d % 12]).mid()) * 2**30) for y, m in zip(g, n, strict=True)]
        return core.characters(self.cr, g, np.array(v, dtype=np.int64))

    @staticmethod
    def even(x, minus):
        x = np.rint(x * 2.0**56).astype(np.int64)
        i = np.arange(len(x))
        return np.where(i < minus, x, x[minus])

    def thresholds(self):
        """far and near (integers, in units of kappa): c_Q at least 0.5 Ry, and a vector with x_G exactly at each of the two, so that the
        edge of P and of J is tested. corners: the vertices of every wedge, for both programs."""
        blind, cr, kind = self.blind, self.cr, self.kind
        three = {h for w in cr.wedges for h in w}
        self.corners = sorted(three | {blind.add(h, cr.top) for h in three} if cr.top else three)
        unit = float(cr.kappa_pi2) * np.pi**2
        least = int((float(top(self.pot.b)) + float(self.beta) + .5) / unit) + 1
        reach = cr.kappa_pi2 * (least + 60)
        x = {(blind.norm(kind, g) + 2 * min(blind.inner(kind, g, h) for h in self.corners)) / cr.kappa_pi2
             for g in itertools.product(range(-4, 5), repeat=3) if blind.norm(kind, g) <= 4 * reach}
        whole = sorted(int(y) for y in x if y.denominator == 1)
        self.far = next(y for y in whole if y >= least)
        self.near = next(y for y in whole if y >= self.far / 2)

    # results of the second program

    @cached_property
    def means(self):
        return self.blind.means(self.kind, self.bv, self.bu, self.bc)           # with 80 digits, as inside energy()

    @cached_property
    def energy(self):
        with replaced(self.blind, means=lambda *_: self.means):                 # energy() asks for the same means: not twice
            return self.blind.energy(self.kind, self.bv, self.bu, self.bc, self.bs)

    @cached_property
    def density(self):
        return self.blind.density(self.kind, self.bu, self.bc)

    @cached_property
    def distance(self):
        # K^2 = kappa nmax is |G|^2 of the longest plane wave, and the second program wants K^2/pi^2
        return self.blind.distance(self.kind, self.density["sym"], self.bs, self.cr.kappa_pi2 * self.nmax)

    @lru_cache(None)        # noqa: B019  (inputs live as long as the program)
    def forms(self, w, xyz):
        return self.blind.forms(self.kind, self.bv, self.bu, self.bc, w, xyz), self.blind.hu(self.kind, self.bv, self.bu, self.bc, w, xyz)

    @cached_property
    def products(self):
        """v*u_j and |G|^2/pi^2 u_j, exact: apply_h at k = 0, by powers of pi^2."""
        return self.blind.apply_h(self.kind, self.bv, {g: [self.blind.poly(x) for x in row] for g, row in self.bu.items()}, ZERO)

    @lru_cache(None)        # noqa: B019
    def schur(self, k):
        blind = self.blind
        phase = {g: 2 * np.pi * (int(np.dot(g, self.cr.twelfths)) % 12) / 12 for g in itertools.product(range(-9, 10), repeat=3)}
        t = {g: [Fr(float(f(p))) for f in (np.cos, np.sin)[:self.cr.atoms]] for g, p in phase.items()}
        # kappa far with the operations and the digits of schur(): a vector exactly at the edge is a tie there too. schur() takes the digits
        # of its caller if they are more than 80, so the call is inside: another module may have set `decimal` for the whole process.
        with blind.precision(80):
            far, near = (blind.kinetic(self.cr.kappa_pi2 * y) for y in (self.far, self.near))
            return blind.schur(self.kind, self.bv, self.beta, far, near, self.corners, t, k)


# --- the comparison ---------------------------------------------------------------------------------------------------------------------

class Comparison:
    """One crystal. table: item -> [numbers compared, largest |difference|, largest radius]. bad: every disagreement as text."""

    def __init__(self, kind, program=core_program, say=print):
        self.kind, self.out = kind, say
        self.core, self.check = program()
        self.cr = self.core.CRYSTALS[kind]
        self.bad, self.table, self.notes = [], {}, {}

    def fail(self, item, text):
        self.bad.append(f"{item}: {text}")
        if len(self.bad) <= 20:
            self.out(f"{self.kind} DISAGREE {self.bad[-1]}")

    def count(self, item, difference=0, radius=0, number=1):
        row = self.table.setdefault(item, [0, Fr(0), Fr(0)])
        row[:] = row[0] + number, max(row[1], abs(difference)), max(row[2], radius)

    def look(self, item, where, ours, theirs, extra=0):
        """ours: a ball, or an exact fraction. extra: a proved bound of the error that the ball does not hold."""
        m, r = (ours, Fr(0)) if isinstance(ours, Fr) else middle(ours)
        r += extra
        d = m - Fr(theirs)
        self.count(item, d, r)
        if abs(d) > r + SLIP:
            self.fail(item, f"{where}: check.py {float(m):.17g}, second program {float(theirs):.17g}, difference {float(d):.3e}, radius {float(r):.1e}")

    def same(self, item, a, b, text):
        self.count(item, number=len(a))
        if a != b:
            self.fail(item, f"{text}: {len(a)} and {len(b)}, for example {sorted(a ^ b, key=str)[:2]}")

    def note(self, name, value):
        self.notes.setdefault(name, []).append(value)

    # the runs of check.py

    def run_check(self, x):
        """check.check() on a certificate made of x, without the gap. Returns the local variables at its log lines."""
        core, check, seen = self.core, self.check, {}

        def log(*_):
            f = sys._getframe(1)
            seen.setdefault(f.f_code.co_name, []).append(dict(f.f_locals))
        bounds = check.frame_bounds

        def frame_bounds(cr, wedge, gr, frame):
            """The real bounds on a coarser grid are kept. check() gets numbers that let it go on: B0 and the integrals do not use them."""
            seen.setdefault("bounds", []).append(bounds(cr, wedge, gr, frame, steps=6))
            return core.arb(0.5), core.arb(1), core.arb(1)
        # the characters are a result of core.py: for random v they are those of V, from the program under test
        new = {} if x.real else {"potential": lambda *_: replace(x.pot, chi=x.characters(core))}
        with replaced(check, log=log, frame_bounds=frame_bounds), replaced(core, **new):
            seen["result"] = check.check(x.data, skip_gap=True)
        return seen

    def everything(self, x):
        try:
            seen = self.run_check(x)
            self.products(x, seen)
            self.integrals(x, seen)
            self.symmetry(x, seen)
            self.density(x, seen)
            self.gap(x)
            self.levels(x)
        except self.core.Bad as e:
            self.fail("refused", f"check.py stops: {e}")

    def products(self, x, seen):
        """Item 1: v*u at every vector, then H U, S, M and N at points."""
        core, check, cr, blind = self.core, self.check, self.cr, x.blind
        loc = next(y for y in seen["grams"] if "place" in y and "omega" in y)
        vectors, w, n = loc["gw"][loc["keep"]], loc["w"], loc["n"]
        theirs, zero = x.products, blind.poly(0)
        where = {tuple(g): i for i, g in enumerate(vectors.tolist())}
        for g, row in theirs.items():
            if g not in where and any(f.a for f in row):
                self.fail("v*u", f"{g} is missing in core.py")
        unit = Fr(1, 2**core.W_BITS)
        for g, i in where.items():
            row = theirs.get(g, [zero] * len(w))
            for j, f in enumerate(row):
                self.look("v*u", (g, j), int(w[j, i]) * unit, blind.poly(f).a.get((0, 0, 0, 0), 0), unit / 2)
        gr = seen["check"][-1]["gr"]
        for w_, xyz in zip([*range(len(cr.wedges)), 0], x.points, strict=True):
            t = [core.ball(2 * a - 1) for a in xyz]
            k = core.wedge_point(cr, cr.wedges[w_], t)
            for a, b in zip(k, blind.point(x.kind, w_, xyz), strict=True):
                self.look("k", xyz, a, b)
            z = [core.momenta(cr, k)]
            bands = next(iter(core.Frame(x.frames[w_]).slices([[a] for a in t])))
            forms, hu = x.forms(w_, xyz)
            c = [b.entries() for b in bands]
            unit_u, unit_w = core.half_power(core.U_BITS), core.half_power(core.W_BITS)
            for g, i in where.items():
                kin = core.ball(0)
                if i < x.u.shape[1]:
                    kin = cr.kappa * int(n[i]) + sum((z[0][a] * g[a] for a in range(3)), core.arb(0)) + z[0][3]
                for band in range(cr.atoms):
                    ours = sum((c[band][j] * (int(w[j, i]) * unit_w + (kin * int(x.u[j, i]) * unit_u if i < x.u.shape[1] else 0))
                                for j in range(len(w))), core.arb(0))
                    self.look("H U", (xyz, g, band), ours, hu.get(g, [0] * cr.atoms)[band], sum(abs(middle(y)[0]) + middle(y)[1] for y in c[band]) * unit / 2)
            pairs, s, m = core.small_forms(cr, gr, bands, z)
            for a, b in pairs:
                for name, ours in (("S", s), ("M", m)):
                    for p, q in {(a, b), (b, a)}:
                        self.look(name, (xyz, p, q), ours[a, b][0], forms[name][p][q])
            self.look("Tr N", xyz, check.squares(gr, bands, z, s, m)[0], blind.trace(forms["N"]))

            def quadratic(band):
                _, s1, m1 = core.small_forms(cr, gr, [band], z)
                return check.squares(gr, [band], z, s1, m1)[0]
            for a, b in pairs:          # N by polarization: squares() gives the trace only
                one = quadratic(bands[a])
                ours = one if a == b else (quadratic(bands[a] + bands[b]) - one - quadratic(bands[b])) / 2
                self.look("N", (xyz, a, b), ours, forms["N"][a][b])
            self.note("|F| at the points", float(np.linalg.norm(np.array(forms["S"], dtype=float) - np.eye(cr.atoms))))
            # (H2), (H3): bounds over the wedge, here against values at one point of it
            eps, mu, mbar = (float(y) for y in seen["bounds"][w_])
            s_, m_ = (np.array(forms[y], dtype=float) for y in "SM")
            self.count("bounds of (H2), (H3) at the points", number=3)
            for name, high, value in (("eps", eps, np.linalg.norm(s_ - np.eye(len(s_)))), ("-mu", -mu, np.linalg.eigvalsh(m_)[-1]), ("mbar", mbar, np.linalg.norm(m_))):
                if value > high + 1e-12:
                    self.fail("bounds of (H2), (H3) at the points", f"{name} at {xyz}: {high} is below {value}")

    def integrals(self, x, seen):
        """Item 2."""
        runs = [y for y in seen["check"] if "x" in y and "e1" in y]
        wedges = {id(y["wedge"]): y for y in runs}              # the last line of check() has the locals of the last wedge again
        assert len(wedges) == len(self.cr.wedges)
        for i, (wedge, theirs) in enumerate(zip(self.cr.wedges, x.means["wedges"], strict=True)):
            loc = wedges[id(wedge)]
            self.look("shares", i, loc["share"], x.means["shares"][i])
            for name, key, ours in zip(("Tr (1-F)M, wedge", "|F|^2, wedge", "|HU-UM|^2, wedge"), ("trace", "defect2", "residual2"), loc["x"], strict=False):
                self.look(name, i, ours, theirs[key])
        end = seen["check"][-1]
        for name, key, ours in (("Tr (1-F)M, zone", "trace", "energy"), ("|F|^2, zone", "defect2", "q"), ("|HU-UM|^2, zone", "residual2", "res")):
            self.look(name, "", end[ours], x.means["zone"][key])
        self.look("B0", "", end["b0"], x.energy)
        self.note("zone mean of |F|^2", float(x.means["zone"]["defect2"]))
        self.note("zone mean of |HU-UM|^2", float(x.means["zone"]["residual2"]))
        with x.blind.precision(80):
            self.note("Hartree term of B0", float(Fr(x.energy) - 2 * Fr(x.means["zone"]["trace"])))

    def symmetry(self, x, seen):
        """Item 3: the operations with their characters. e of the second program means (-1)^(g.e); ours 1 and 2 mean 1 and (-1)^g3."""
        code = {ZERO: 1, (0, 0, 1): 2}
        theirs = {(tuple(map(tuple, o["T"])), code.get(o["chi"], o["chi"])) for o in x.blind.operations(x.kind)}
        ours = [(tuple(map(tuple, t.tolist())), c) for t, c in seen["check"][0]["pot"].chi]
        self.same("operations with characters", set(ours), theirs, "the sets differ")
        if len(ours) != len(theirs):
            self.fail("operations with characters", "a different number")

    def density(self, x, seen):
        """Item 4. total and mean are integers: sigma = 2 total 2^-56, and the mean over the group is 2 mean 2^-56 / order. eta bounds the
        error at every vector (note, section 6)."""
        loc, = seen["density_distance"]
        unit, eta = Fr(2, 2**self.core.V_BITS), top(loc["eta"])
        vectors = list(map(tuple, loc["gd"].tolist()))
        sigma = {**x.density["sigma"], ZERO: x.density["sigma0"]}
        for name, ours, theirs in (("sigma", [int(y) * unit for y in loc["total"]], sigma),
                                   ("sigma, mean over the group", [int(y) * unit / loc["order"] for y in loc["mean"]], {**x.density["sym"], ZERO: x.density["sigma0"]})):
            for g in theirs.keys() - set(vectors):
                if theirs[g]:
                    self.fail(name, f"{g} is missing in check.py")
            for g, y in zip(vectors, ours, strict=True):
                self.look(name, g, y, theirs.get(g, 0), eta)
        end = seen["check"][-1]
        a, ck = (dyadic(end[k]) for k in ("a", "ck"))
        with x.blind.precision(80):
            dist, cks = Fr(x.distance["distance"]), Fr(x.blind.root(x.blind.real(Fr(x.distance["h_sum"]))))
        width = middle(loc["ck2"])[1] * 2 + Fr(1, 10**25)
        # a = |sigma' - s| + c_K eta for the rounded sigma', which is within c_K eta of the exact one: the excess is between 0 and 2 c_K eta
        for name, ours, exact, room in (("a >= |sigma - s|", a, dist, 2 * ck * eta + width), ("c_K", ck, cks, width)):
            self.count(name, ours - exact, room)
            if not -SLIP <= ours - exact <= room:
                self.fail(name, f"{float(ours)!r} against {float(exact)!r}: excess {float(ours - exact):.3e}, explained {float(room):.3e}")
        self.note("|sigma - s|", float(dist))
        self.note("excess of a / (c_K eta)", float((a - dist) / (ck * eta)))

    def gap(self, x):
        """Item 5. check.gap() runs with a mesh of m = 2 thinned out to one point for each wedge, and two points that are not in the mesh."""
        core, check, cr, blind = self.core, self.check, self.cr, x.blind
        seen, calls = {}, []

        def log(text, *_):
            seen[text] = dict(sys._getframe(1).f_locals)

        def positive(m, slack):
            calls.append((m, dict(sys._getframe(1).f_locals)))
            if len(calls) == 1:         # the middle block must be above its floor; W need not be positive here
                self.count("A - floor is positive")
                if not test(m, slack):
                    self.fail("A - floor is positive", "check.py would stop")
            return True
        test, guess, mesh, chosen = check.positive, check.guess, check.mesh, []

        def few(cr, wedge, m, mz):
            xi, loss = mesh(cr, wedge, m, mz)
            i = cr.wedges.index(wedge)
            pts = {sorted(xi)[(5 * x.seed + 3 * i) % len(xi)]}
            if i == 0:
                pts |= {tuple(blind.point(x.kind, 0, p)) for p in x.points[:1]} | {ZERO}
                assert any(p not in xi for p in pts)
            chosen.extend(pts)
            return pts, loss
        with replaced(check, log=log, positive=positive, mesh=few, guess=lambda f, *a: np.ones(1) if f is np.linalg.eigvalsh else guess(f, *a)):
            check.gap(cr, x.pot, x.beta, far=x.far, near=x.near, floor=0.25, m=2, mz=2)
        (shifted, loc), *rest_ = calls
        first = x.schur(ZERO)
        vectors = list(map(tuple, loc["g"].tolist()))
        nj = loc["nj"]
        mine = {"P": vectors, "J": vectors[:nj], "I": vectors[nj:]}
        for name in "PJI":
            if set(mine[name]) != set(first[name]) or len(mine[name]) != len(first[name]):
                self.same("sets P, J, I", set(mine[name]), set(first[name]), name)
                return
            self.count("sets P, J, I", number=len(mine[name]))
        edges = {blind.norm(x.kind, g) + 2 * min(blind.inner(x.kind, g, h) for h in x.corners) for g in itertools.product(range(-5, 6), repeat=3)}
        assert {x.far * cr.kappa_pi2, x.near * cr.kappa_pi2} <= edges
        self.note("|P|, |J|", (len(vectors), nj))
        self.look("b", "", x.pot.b, first["b"])
        self.look("c_Q", "", loc["cq"], first["c_Q"])
        at = {name: {g: i for i, g in enumerate(first[name])} for name in "PJI"}

        def matrix(item, ours, theirs, rows, cols):
            for i, row in enumerate(square(ours)):
                for j, y in enumerate(row):
                    g, h = mine[rows][i], mine[cols][j]
                    self.look(item, (g, h), y, theirs[at[rows][g]][at[cols][h]])
        matrix("E", seen["gap: v_PP^2 done"]["e"], first["E"], "P", "P")
        matrix("A", loc["aii"], first["A"], "I", "I")
        matrix("A, as tested for its floor", shifted + core.arb(loc["floor"]) * check.identity(len(mine["I"])), first["A"], "I", "I")
        matrix("B", loc["b"], first["B"], "I", "J")
        assert rest_[0][1]["tm"].ncols() == cr.atoms and len(rest_) == len(chosen)
        for m, here in rest_:
            k, loss = here["p"], top(core.upper(here["loss"]))
            # ours is W - |rest|^2/floor - loss + (X - X0)* A (X - X0), X0 the exact solution; the last term is at most |rest|^2/floor
            theirs, room = x.schur(k)["W"], (top(here["rest"])**2 / Fr(float(here["floor"])))
            mid, radius = [], Fr(0)
            for i, row in enumerate(square(m)):
                pairs = [(middle(y), Fr(theirs[at["J"][mine["J"][i]]][at["J"][mine["J"][j]]])) for j, y in enumerate(row)]
                mid.append([t - o - (loss if i == j else 0) for j, ((o, _), t) in enumerate(pairs)])
                radius = max(radius, *(r for (_, r), _ in pairs))
            size = max(abs(y) for row in mid for y in row)
            e = np.linalg.eigvalsh(np.array([[float(y / size) for y in row] for row in mid])) if size else np.zeros(1)
            slip = float(len(mid) * (radius + SLIP) / size) + 1e-12 if size else 0
            self.count("W + loss, below the exact W", size, room + len(mid) * radius, len(mid)**2)
            if size and (e[0] < -slip or e[-1] > float(room / size) + slip):
                self.fail("W + loss, below the exact W", f"k = {tuple(map(str, k))}: exact minus ours has eigenvalues {e[0] * float(size):.3e} to {e[-1] * float(size):.3e}, "
                          f"allowed 0 to {float(room):.3e}, radius {float(radius):.1e}")
        self.note("smallest eigenvalue of the exact A", float(first["min_A"]))

    def levels(self, x):
        """Item 7, floats, a sanity check: the lowest levels in a finite set of plane waves."""
        core, cr = self.core, self.cr
        k = x.blind.point(x.kind, 0, x.points[0])
        cut = Fr(round(float(cr.kappa.mid()) * 1000 * (50 if x.kind == "hcp" else 8)), 1000)
        theirs = x.blind.levels(x.kind, x.bv, k, cut)
        g, n = core.lattice(cr, 200 if x.kind == "hcp" else 40)
        z = [float(y.mid()) for y in core.momenta(cr, [core.ball(y) for y in k])]
        d = float(cr.kappa.mid()) * n + g @ np.array(z[:3]) + z[3]
        g, d = g[d <= float(cut)], d[d <= float(cut)]
        box = core.Box(np.maximum(np.abs(g[:, None] - g[None]).max(axis=(0, 1)), np.abs(x.pot.g).max(axis=0)))
        h = np.ldexp(box.fill(x.pot.g, x.pot.v).ravel()[box.index(g[:, None] - g[None])].astype(float), -core.V_BITS) + np.diag(d)
        self.same("levels (floats)", set(map(tuple, g.tolist())), set(theirs["G"]), "the plane waves differ")
        for i, (a, b) in enumerate(zip(np.linalg.eigvalsh(h), theirs["levels"], strict=False)):
            self.look("levels (floats)", i, Fr(float(a)), Fr(b), Fr(1, 10**12))

    def cover(self, blind, grids):
        """Item 6, for each wedge and mesh. The estimate of the note: on a simplex the variance is at most d/(2(d+1)) times the square of
        its longest edge (d = 3: 3/8, d = 2: 1/3), and h^2/4 on a segment. With the longest edge of the second program's cells this must be our loss."""
        cr, pi2 = self.cr, self.core.arb.pi()**2
        for i, wedge in enumerate(cr.wedges):
            for m, mz in grids:
                xi, loss = self.check.mesh(cr, wedge, m, mz)
                theirs = blind.cover(self.kind, i, m, mz)
                self.same("mesh points", xi, {g for c in theirs["cells"] for g in c}, f"wedge {i}, m = {m}, {mz}")
                exact, (mid, radius) = Fr(theirs["max"]), middle(loss)
                self.count("loss >= exact maximum", (mid - exact), radius)
                if mid - radius < exact:
                    self.fail("loss >= exact maximum", f"wedge {i}, m = {m}, {mz}: {float(mid)!r} is below {float(exact)!r}")
                self.note(f"loss / exact maximum, wedge {i}", (m, mz, round(float(mid / exact), 4)) if cr.top else (m, round(float(mid / exact), 4)))
                flat = [c[:3] if cr.top else c for c in theirs["cells"]]
                long = max(blind.norm(self.kind, blind.sub(a, b)) for c in flat for a, b in itertools.combinations(c, 2))
                bound = long / 3 + blind.norm(self.kind, cr.top) / (4 * mz**2) if cr.top else long * Fr(3, 8)
                mid, radius = middle(loss / pi2)
                self.look("loss = the estimate of the note", (i, m, mz), loss / pi2, bound)

    def report(self):
        for name, (n, d, w) in self.table.items():
            self.out(f"{self.kind} {name:38} {n:6d} numbers, largest difference {float(d):.1e}, largest radius {float(w):.1e}")
        for name, x in self.notes.items():
            self.out(f"{self.kind} {name}: {', '.join(f'{y:.3g}' if isinstance(y, float) else str(y) for y in x)}")
        self.out(f"{self.kind} {'DISAGREE: ' + str(len(self.bad)) if self.bad else 'everything agrees'}")


@lru_cache(None)
def made(kind, seed):
    return Input(kind, seed)


GRIDS = {"fcc": [(1, 1), (2, 1), (3, 1), (5, 1)], "hcp": [(1, 1), (2, 3), (3, 2), (5, 3)]}


def compare(kind, seeds=SEEDS, program=core_program, say=print, grids=None):
    c = Comparison(kind, program, say)
    with precision(c.core):
        for seed in seeds:
            c.everything(made(kind, seed))
        c.cover(blind_program(), GRIDS[kind] if grids is None else grids)
    c.report()
    return c


# --- faults: a changed copy in memory must be reported ----------------------------------------------------------------------------------

def rewrite(module, function, old, new):
    """Replaces one piece of text in one function of a fresh copy of check.py or core.py."""
    source = textwrap.dedent(inspect.getsource(getattr(module, function)))
    assert source.count(old) == 1, (function, old)
    exec(compile(source.replace(old, new), f"<{function}, changed>", "exec"), module.__dict__)


def faults(kind):
    """name -> (function that gives changed copies of core and check, the item that must report it)."""
    def text(module, function, old, new):
        def program():
            core, check = core_program()
            rewrite({"core": core, "check": check}[module], function, old, new)
            return core, check
        return program

    def shares():
        core, check = core_program()
        old = core.shares
        core.shares = lambda cr: [old(cr)[i] for i in (2, 1, 0)]
        return core, check

    def character():
        core, check = core_program()
        old = core.characters

        def characters(cr, g, v):
            chi = old(cr, g, v)
            return [*chi[:5], (chi[5][0], 3 - chi[5][1]), *chi[6:]]
        core.characters = characters
        return core, check

    out = {
        "1 - F replaced by 1, integrals": (text("check", "integrals", "keep = [[(2 if a == b else 0) - sm[a][b]", "keep = [[arb(a == b)"), "Tr (1-F)M, wedge"),
        "1 - F replaced by 1, density": (text("check", "integrals", "((2 if a == b else 0) - s[min(a, b), max(a, b)][p])", "arb(a == b)"), "sigma"),
        "the 1/2 of the Hartree term dropped": (text("check", "check", "b0 = 2 * energy - pot.s_norm2 / 2", "b0 = 2 * energy - pot.s_norm2"), "B0"),
        "E not divided by c_Q": (text("check", "gap", "a = vpp - e * (1 / cq)", "a = vpp - e"), "A"),
        "one sign in B": (text("check", "gap", "    for p, i in enumerate(ii):\n",
                               "    spot = next((i, j) for i in range(b.nrows()) for j in range(nj) if abs(b[i, j]) > 1e-6)\n"
                               "    b[spot] = -b[spot]\n    for p, i in enumerate(ii):\n"), "B"),
        "the loss divided by 2": (text("check", "mesh", *(("Fr(3, 8)", "Fr(3, 16)") if kind == "fcc" else
                                                           ("k2 * ball(Fr(1, 3) * long / m**2 + norm(cr, cr.top) / (4 * mz**2))",
                                                            "k2 * ball(Fr(1, 3) * long / m**2 + norm(cr, cr.top) / (4 * mz**2)) / 2"))), "loss >= exact maximum"),
        "near and far exchanged": (text("check", "gap", "    kappa = cr.kappa\n", "    kappa = cr.kappa\n    far, near = near, far\n"), "refused"),
        "one vector less in J": (text("check", "gap", "nj = int((x < near * den).sum())", "nj = int((x < near * den).sum()) - 1"), "sets P, J, I"),
        "J with its edge": (text("check", "gap", "nj = int((x < near * den).sum())", "nj = int((x <= near * den).sum())"), "sets P, J, I"),
        "P with its edge": (text("check", "gap", "order = order[x[order] < far * den]", "order = order[x[order] <= far * den]"), "sets P, J, I"),
        "the 1/2 of T T* dropped": (text("check", "gap", "w0 += tm * tm.transpose() * (arb(1) / 2)", "w0 += tm * tm.transpose()"), "W + loss, below the exact W"),
        "the loss not subtracted": (text("check", "gap", " - upper(loss))", ")"), "W + loss, below the exact W"),
        "v*u cut off at the sphere of u": (text("core", "grams", "if not inside:", "if False:"), "Tr N"),
    }
    if kind == "fcc":
        out["shares of wedges 0 and 2 exchanged"] = shares, "shares"
    else:
        out["one character flipped"] = character, "operations with characters"
    return out


def caught(kind, program, item=""):
    """The items that report something when check.py or core.py has an error, in order, and the first report. One input is enough; the
    sets P and J take seed 1, where they are larger."""
    seeds = SEEDS[:1] if item.startswith("sets") else SEEDS[1:2]
    c = compare(kind, seeds, program, lambda *_: None, GRIDS[kind][:2])
    return list(dict.fromkeys(x.split(": ")[0] for x in c.bad)), c.bad[:1]


def run(kind, fault_cases):
    """The output for one crystal, and whether all is as it should be."""
    lines, good, start = [], True, time.perf_counter()
    if fault_cases:
        for name, (program, item) in faults(kind).items():
            items, first = caught(kind, program, item)
            good &= item in items
            lines += [f"{kind} {name}: {'reported by ' + '; '.join(items) if item in items else f'NOT REPORTED by {item}, but by {items}'}", *(f"      {x}" for x in first)]
    else:
        good = not compare(kind, say=lines.append).bad
    return "\n".join([*lines, f"{kind} {time.perf_counter() - start:.0f} s"]), good


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("kinds", nargs="*", default=[], metavar="fcc|hcp")
    p.add_argument("--faults", action="store_true", help="show that changed copies are reported")
    a = p.parse_args()
    good = True
    kinds = a.kinds or ["fcc", "hcp"]
    with ProcessPoolExecutor(2) as pool:            # one process for each crystal
        for text, ok in pool.map(run, kinds, [a.faults] * len(kinds)):
            print(text, flush=True)
            good &= ok
    sys.exit(0 if good else 1)


if __name__ == "__main__":
    main()
