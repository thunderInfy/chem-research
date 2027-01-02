"""Direct tests of the second energy checker (experiments/second_checker/second_energy.py).

The program's own tests never reach `energy` or `density`, nor the value of the residual that enters the result. With the residual term
deleted it prints a false lower end for diamond-a, and its own tests pass. The attack on the program (experiments/second_checker/
attack_energy.md, finding F1) found this. The tests here compare each number in the two ends with the quantity it stands for, write the two
ends a second time from SPEC.md, and then damage the program and see that the same comparisons refuse it.

second_energy.py is a clean-room original and is not edited (its sha256 is in second_energy.py.clean.json). Functions are replaced from outside.

What the direct values are. `Direct` evaluates the trial state in floats at Gauss points, from the formulas of SPEC.md. The trial file is read
with float_from_spec.py, which was also written from SPEC.md and shares no code with the program. The projectors are the Taylor polynomials
of SPEC 4.14, summed here as a power series along the line from k0 to k, so the same Ht is meant on both sides and no allowance for the
Taylor error is needed. Sampled values are lower values of a maximum: they can show that a bound is wrong, not that it is right. The
tail of the ion potential and the ends of the formula are computed in balls and in fractions.

The list of damages follows the attack. Its scripts gave the idea of keeping the expensive steps and compiling one damaged function; the
direct evaluation here was written again."""
import ast
import contextlib
import hashlib
import io
import itertools
import json
import subprocess
import sys
from fractions import Fraction as Fr
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest
from flint import arb, ctx, fmpq
from plain_imports import PlainImports

ROOT = Path(__file__).resolve().parent.parent
HERE = ROOT / "experiments" / "second_checker"
with PlainImports(HERE):
    import float_from_spec as spec
    import second_energy as se

SOURCE = (HERE / "second_energy.py").read_text()
BETA = {"argon-a": Fr(3, 5), "diamond-a": Fr(21, 10)}                         # the inputs of expected.md
NU = {name: b - Fr(1, 100) for name, b in BETA.items()}                       # what the program takes by itself
NAMES = list(BETA)
N = 4
SHARES = (Fr(3, 8), Fr(3, 8), Fr(1, 4))                                       # SPEC 3.5
STEP = Fr(1, 10**15)                                                          # the program rounds outwards to 15 decimals
POINTS = {"argon-a": (7, 6), "diamond-a": (8, 7)}                             # Gauss points in each direction of each wedge; for R
DEGREE = 5                                                                    # of the Taylor polynomial: the program says so
# Relative allowance between the program and the direct floats. Measured: with one Gauss point more in each direction q, tr and R change by
# less than 1e-12 of themselves, and with one point less by up to 4e-11. The program agreed with the direct values to 4e-13. R has a narrower
# allowance, because the off-diagonal projector part is only 9e-12 of it on the best wedge of diamond-a.
FLOATS = 1e-11
R_FLOATS = 4e-12


# --- the program, run once for each crystal, with its intermediate results kept -------------------------------------------------------------

class Recorded:
    """One honest run. The results of the slow functions are kept for each wedge; `ends()` runs `energy` again on top of them."""

    def __init__(self, name):
        self.name, self.bp, self.nu = name, BETA[name], NU[name]
        self.d = se.read((HERE / "cases" / f"{name}.xz").read_bytes())
        se.geometry()
        self.m = se.model(self.d)
        self.l, self.e = se.local(self.m), se.errors(self.m)
        taylor = se.Taylor(self.m, self.e.cut)
        basis = se.fixed_basis(self.m, self.l)
        self.fixed = taylor, basis, se.projection(taylor, basis), se.polygram(taylor)
        self.wedge, self.uniform, self.means, self.residual, self.densities = {}, {}, {}, {}, {}
        self.matrices = []
        for w in range(3):
            z = se.wedge(self.m, *self.fixed[:3], w, self.nu)
            self.wedge[w], self.uniform[w], self.means[w] = z, se.uniform(z), se.means(z)
            self.residual[w] = se.residual(z, self.fixed[3])
        self.lower, self.upper = self.ends()
        (self.density,), (self.matrix,) = self.densities.values(), self.matrices

    def kept_density(self, density):
        """`density` of the program, remembered by its argument."""
        def call(m, loc, mat):
            key = tuple((x.l, x.h) for row in mat for x in row)
            if key not in self.densities:
                self.densities[key] = density(m, loc, mat)
                self.matrices.append(mat)
            return self.densities[key]
        return call

    def ends(self, uniform=None, **changes):
        """`energy` on the kept results. `uniform` = (eps, mu, mbar, degree) replaces that result on every wedge."""
        kept = {
            "wedge": lambda m, t, basis, proj, w, nu: self.wedge[w],
            "uniform": lambda z: uniform or self.uniform[z.w],
            "means": lambda z: self.means[z.w],
            "residual": lambda z, pg: self.residual[z.w],
            "density": self.kept_density(se.density),
        }
        with pytest.MonkeyPatch.context() as mp, contextlib.redirect_stdout(io.StringIO()):
            for key, f in kept.items():
                mp.setattr(se, key, f)
            a = {"l": self.l, "e": self.e, "bp": self.bp, "nu": self.nu} | changes
            return se.energy(self.m, a["l"], a["e"], *self.fixed, a["bp"], a["nu"])


RUNS, DIRECT = {}, {}


def recorded(name):
    if name not in RUNS:
        RUNS[name] = Recorded(name)
    return RUNS[name]


# One process can keep the run of one crystal, and another process that of the other one.
@pytest.fixture(params=[pytest.param(name, marks=pytest.mark.xdist_group(f"second_energy_{name}")) for name in NAMES])
def run(request):
    return recorded(request.param)


def compiled(owner, old, new):
    """The function or class `owner` of the program with one place of its source changed. Nothing is written to a file."""
    node = next(n for n in ast.parse(SOURCE).body if isinstance(n, ast.FunctionDef | ast.ClassDef) and n.name == owner)
    text = ast.get_source_segment(SOURCE, node)
    assert text.count(old) == 1, (owner, old)
    place = {}
    exec(compile(text.replace(old, new), "damaged", "exec"), se.__dict__, place)
    return place[owner]


@contextlib.contextmanager
def damaged(owner, old, new):
    """The program with a damaged `owner`. "Poly.mean" changes this one method, because the kept polynomials have the honest class."""
    top, _, method = owner.partition(".")
    value = compiled(top, old, new)
    with pytest.MonkeyPatch.context() as mp:
        if method:
            mp.setattr(getattr(se, top), method, getattr(value, method))
        else:
            mp.setattr(se, top, value)
        yield


# --- the direct values ------------------------------------------------------------------------------------------------------------------------

class Direct:
    def __init__(self, name):
        self.t = spec.Trial(HERE / "cases" / f"{name}.xz")
        self.cr, self.op, self.w, self.u = self.t.cr, self.t.op, self.t.waves, self.t.u
        self.nu = float(NU[name])
        nk, nq = self.t.nk, self.t.nq
        # Rows in the order of |m|^2: first those of U, then those that v reaches, then those where only the projectors are left. Beyond
        # |m|^2 = 1100 the squares of the projector columns are below 1e-18 of the whole.
        self.rows = spec.sphere(1100)
        reached = ((self.rows**2).sum(1) <= (nk**0.5 + nq**0.5) ** 2 + 1).sum()
        assert np.array_equal(self.rows[: len(self.w)], self.w)
        self.v = self.op.block(self.w, self.w)
        self.ion = self.op.block(self.w, self.w, self.op.v_ion)
        self.vu = np.concatenate([self.op.block(part, self.w) @ self.u for part in np.array_split(self.rows[:reached], 40)])
        self.corners = {(w, b): self.small(w, np.array(b, float))["uhu"] for w in range(3) for b in itertools.product((0, 1), repeat=3)}

    def projectors(self, k, rows, taylor=True):
        """The columns at k: exact, or the polynomial of total degree 5 in k - k0. With q(t) = G + k0 + t (k - k0) the polynomial is the power
        series in t of each column, cut after t^5, at t = 1."""
        if not taylor:
            return self.cr.columns(self.cr.u * (rows + k), rows)
        k0 = np.array([0.5, 0.25, 0.0])
        q0, dq = self.cr.u * (rows + k0), self.cr.u * (k - k0)
        b, c = 2 * q0 @ dq, dq @ dq                                          # |q|^2 = |q0|^2 + b t + c t^2
        base = self.cr.columns(q0, rows)

        def gauss(r):                                                        # exp(-r^2 (b t + c t^2) / 2) as a series
            g = [np.ones(len(rows))]
            for j in range(1, DEGREE + 1):
                g.append(-(r**2) / 2 * (b * g[j - 1] + (2 * c * g[j - 2] if j > 1 else 0)) / j)
            return g

        if self.cr.name == "diamond":
            return base * sum(gauss(0.30455321))[:, None]
        r0, r1 = 0.31738081, 0.35161921
        g, out = gauss(r0), np.empty_like(base)
        out[:, 0] = base[:, 0] * sum(g)
        # second column: the first one times a constant times (3 - r0^2 |q|^2)
        poly = (3 - r0**2 * (q0**2).sum(1), -(r0**2) * b, -(r0**2) * c)
        series = sum(x * sum(g[: DEGREE + 1 - j]) for j, x in enumerate(poly))
        out[:, 1] = base[:, 0] * 2 / 15**0.5 * series
        g = gauss(r1)
        envelope = np.exp(-(r1**2) * (q0**2).sum(1) / 2) * np.pi**1.25 * (3 / (4 * np.pi)) ** 0.5 * 8 * (r1**5 / 3) ** 0.5 / self.cr.volume**0.5
        for i in range(3):
            out[:, 2 + i] = envelope * (q0[:, i] * sum(g) + dq[i] * sum(g[:DEGREE]))
        return out

    def small(self, w, x):
        """Everything that needs only the rows of U."""
        k = spec.corner(w, x)
        c = self.t.coefficients(w, x)
        f = self.u @ c
        kinetic = ((self.cr.u * (self.w + k)) ** 2).sum(1)[:, None] * f
        z = self.projectors(k, self.w).T @ f
        uhu = f.T @ (kinetic + self.v @ f) + z.T @ self.cr.h @ z
        s = f.T @ f
        return {"k": k, "c": c, "f": f, "kinetic": kinetic, "z": z, "uhu": uhu, "s": s, "F": s - np.eye(N), "M": uhu - self.nu * s}

    def residual(self, w, x, y):
        """|Ht U - U X|_F^2, with X the trilinear interpolant of U* Ht U between the corners of the cube."""
        cube = itertools.product((0, 1), repeat=3)
        big = sum(np.prod([t if i else 1 - t for t, i in zip(x, b, strict=True)]) * self.corners[w, b] for b in cube)
        out = self.projectors(y["k"], self.rows) @ (self.cr.h @ y["z"])
        out[: len(self.vu)] += self.vu @ y["c"]
        out[: len(self.w)] += y["kinetic"] - y["f"] @ big
        return (out**2).sum()

    def means(self, points, fewer):
        """q, tr, R and the density matrix for each wedge, as means over that wedge, and the energy of the trial state (exact projectors)."""
        size = self.u.shape[1]
        out = [SimpleNamespace(q=0.0, tr=0.0, R=0.0, D=np.zeros((size, size))) for _ in range(3)]
        linear, inverse = 0.0, np.zeros((size, size))
        for w, x, _, weight in spec.gauss(fewer):
            out[w].R += weight / float(SHARES[w]) * self.residual(w, x, self.small(w, x))
        for w, x, _, weight in spec.gauss(points):
            y, z = self.small(w, x), out[w]
            part = weight / float(SHARES[w])
            z.q += part * (y["F"] ** 2).sum()
            z.tr += part * np.trace((np.eye(N) - y["F"]) @ y["M"])
            z.D += part * 2 * y["c"] @ (np.eye(N) - y["F"]) @ y["c"].T
            s1, f = np.linalg.inv(y["s"]), y["f"]
            p = self.projectors(y["k"], self.w, taylor=False).T @ f
            linear += 2 * weight * np.trace(s1 @ (f.T @ (y["kinetic"] + self.ion @ f) + p.T @ self.cr.h @ p))
            inverse += weight * y["c"] @ s1 @ y["c"].T
        rho = self.op.star_mean(self.w, self.u @ inverse @ self.u.T)
        self.energy = linear + (self.op.coulomb * rho**2).sum() / 2
        return out

    def distance(self, matrix, s=None):
        """|sigma - s|_h for the density matrix 2 <c (1-F) c*> of the columns."""
        sigma = self.op.star_mean(self.w, self.u @ matrix @ self.u.T) / 2    # star_mean has the factor 2 inside
        return (self.op.coulomb * (sigma - (self.op.s if s is None else s)) ** 2).sum() ** 0.5

    def samples(self, w):
        """(|F|, smallest eigenvalue of -M, |M|) at the corners, on a grid, and at points with no symmetry."""
        grid = [np.array(x) for x in itertools.product((0, 0.25, 0.5, 0.75, 1), repeat=3)]
        generic = [np.array(x) for x in ((0.37, 0.61, 0.29), (0.83, 0.47, 0.71), (0.93, 0.13, 0.41), (0.71, 0.89, 0.17))]
        out = []
        for x in grid + generic:
            y = self.small(w, x)
            m = np.linalg.eigvalsh(y["M"])
            out.append((np.abs(np.linalg.eigvalsh(y["F"])).max(), -m.max(), np.abs(m).max()))
        return np.array(out)


def direct(name):
    if name not in DIRECT:
        d = Direct(name)
        d.wedges = d.means(*POINTS[name])
        d.sampled = [d.samples(w) for w in range(3)]
        d.matrix = sum(float(s) * z.D for s, z in zip(SHARES, d.wedges, strict=True))
        d.worst = sampled_error(d, recorded(name).e.cut)
        DIRECT[name] = d
    return DIRECT[name]


def real(x):
    """The middle of an interval of the program, or a fraction, as a float."""
    return float(Fr(x.l + x.h, 2 * se.S)) if isinstance(x, se.I) else float(x)


def same(value, wanted, allowance=FLOATS):
    return abs(real(value) - wanted) <= allowance * abs(wanted)


def same_all(value, wanted):
    """For a matrix: the allowance is relative to its largest entry."""
    value = np.array([[real(x) for x in row] for row in value])
    return np.abs(value - wanted).max() <= FLOATS * np.abs(wanted).max()


def span(x):
    """The two ends of an interval of the program, or a fraction twice."""
    return (Fr(x.l, se.S), Fr(x.h, se.S)) if isinstance(x, se.I) else (Fr(x), Fr(x))


# --- the comparisons. Each one returns the names of the numbers that are wrong, so an honest run gives an empty list ------------------------

def two_ends(nu, bp, tr, sn, q, R, a, ck, eps, mu, bar, tau, e, sign):
    """SPEC 4.15, written from there: the lower (sign = -1) or the upper (sign = 1) end."""
    b0 = 2 * nu * N + 2 * tr - sn / 2
    frame, both = 2 * bar * q / (1 - eps), 2 * N * tau + 2 * N * e
    if sign > 0:
        return b0 + frame + (a + 2 * ck * q) ** 2 / 2 + both
    delta = bp - e - nu + mu / (1 + eps)
    return b0 - frame - 2 * R / (delta * (1 - eps)) - both


def formula_faults(run, ends):
    """The printed ends against `two_ends`, in fractions. The wedge means are put together with the shares of SPEC 3.5.

    A printed end must not be inside the exact one. It may be further out, but by no more than the rounding of the program explains: every
    number moved outwards by one unit of the 15th decimal, and the end itself by one unit more."""
    zone = {}
    for key, pick in {"q": lambda w: run.means[w][0], "tr": lambda w: run.means[w][1], "R": lambda w: run.residual[w].T}.items():
        each = [span(pick(w)) for w in range(3)]
        zone[key] = [sum(s * x[side] for s, x in zip(SHARES, each, strict=True)) for side in (0, 1)]
    (a, ck), sn = (span(x)[1] for x in run.density[:2]), span(run.l.sn)
    eps, mu, bar = (f(run.uniform[w][i] for w in range(3)) for i, f in enumerate((max, min, max)))
    faults = []
    for name, printed, sign in (("lower end", ends[0], -1), ("upper end", ends[1], 1)):
        def value(t, sign=sign):
            tr, s = (zone["tr"][1] + t, sn[0] - t) if sign > 0 else (zone["tr"][0] - t, sn[1] + t)
            big = [x + t for x in (zone["q"][1], zone["R"][1], a, ck, eps)]
            return two_ends(run.nu, run.bp, tr, s, *big, mu - t, bar + t, run.l.tau + t, run.e.e + t, sign)
        if not 0 <= sign * (printed - value(Fr(0))) <= sign * (value(STEP) - value(Fr(0))) + STEP:
            faults.append(name)
    return faults


# The constants of SPEC 1.2, as decimals, in Ry.
SPECIES = {
    "argon-a": {"a": Fr("10.04"), "atoms": 1, "Z": 8, "r": Fr("0.4"), "C1": Fr("-7.1"), "C2": Fr(0),
                "h": ((Fr("20.49897398"), Fr("-4.33969044")), (Fr("-4.33969044"), Fr("11.20503254"))), "h1": Fr("9.95760202"),
                "r0": Fr("0.31738081"), "r1": Fr("0.35161921")},
    "diamond-a": {"a": Fr("3.566810") / Fr("0.529177210903"), "atoms": 2, "Z": 4, "r": Fr("0.34883045"), "C1": Fr("-8.51377110"),
                  "C2": Fr("1.22843203"), "h": ((Fr("19.04568358"),),), "h1": None, "r0": Fr("0.30455321"), "r1": None},
}
TINY = arb(10) ** -30                                                           # relative, for two balls of the same expression


def ball(x):
    x = Fr(x)
    return arb(fmpq(x.numerator, x.denominator))


@pytest.fixture(autouse=True)
def bits():
    old, ctx.prec = ctx.prec, 256
    yield
    ctx.prec = old


class Balls:
    """Parts of SPEC 1.4, 4.11, 4.12 and 4.14 a second time, in balls."""

    def __init__(self, name):
        self.c = c = SimpleNamespace(**{k: ball(v) if isinstance(v, Fr) else v for k, v in SPECIES[name].items()})
        self.pi = arb.pi()
        self.u, self.volume = 2 * self.pi / c.a, c.a**3 / 4
        self.row = max(sum(abs(x) for x in row) for row in SPECIES[name]["h"])   # the largest row sum is at least the norm of h
        self.norm = float(np.linalg.eigvalsh(np.array(SPECIES[name]["h"], float)).max())

    def ion(self, n):
        """V1_G of one atom at |m|^2 = n."""
        c, q2 = self.c, self.u**2 * n
        core = (2 * self.pi) ** 1.5 * c.r**3 * (c.C1 + c.C2 * (3 - q2 * c.r**2))
        return 2 / self.volume * (-q2 * c.r**2 / 2).exp() * (-4 * self.pi * c.Z / q2 + core)

    def coulomb(self, n):
        return 8 * self.pi / (self.volume * self.u**2 * n)

    def rest(self, n):
        """Lemma D3 for the sum beyond |m|^2 = n, for one atom."""
        rho = (-(self.u**2) * self.c.r**2 / 2).exp() * ball(Fr(n + 1, n)) ** 2
        return 2 * (2 * arb(n + 1).sqrt() + 1) ** 2 * -self.ion(n + 1) / (1 - rho)

    def images(self, alpha):
        t = (-alpha * self.c.a**2 / 4).exp()
        return 57 * t * (1 + t) / (1 - t) ** 3

    def moment(self, r, power, p_wave, j, alpha):
        """The integral of z^(2j) p^2 exp(2 alpha x^2) for the normalised p = |x|^power exp(-x^2/(2 r^2)) Y.

        The radial part is a Gamma function: int x^(2m) exp(-b x^2) = Gamma(m + 1/2) / (2 b^(m + 1/2)). The mean of cos^(2j) over the
        sphere is 1/(2j + 1), and 3/(2j + 3) with the weight 3 cos^2 of the p wave."""
        def radial(m, b):
            return (arb(m) + 0.5).gamma() / (2 * b ** (arb(m) + 0.5))
        angle = ball(Fr(3, 2 * j + 3) if p_wave else Fr(1, 2 * j + 1))
        return angle * radial(power + 1 + j, 1 / r**2 - 2 * alpha) / radial(power + 1, 1 / r**2)

    def frames(self, j, factor):
        """A (j = DEGREE + 1) or P*^2 (j = 0) of Theorem 2, with Lemma P1. The norm of h is bounded by its largest row sum, and that of the
        Gram matrix by its trace."""
        c = self.c
        alpha = 1 / (4 * (c.r1 if c.atoms == 1 else c.r0) ** 2)
        columns = [(c.r0, 0, False), (c.r0, 2, False)] + [(c.r1, 1, True)] * 3 if c.atoms == 1 else [(c.r0, 0, False)] * 2
        sig = self.images(alpha)
        return ball(self.row) * factor * sum(self.moment(*x, j, arb(0)) + sig * self.moment(*x, j, alpha) for x in columns)

    def far(self, cut):
        """Bt of Lemma 2T with K_p = u cut, and the same bound of h."""
        c, pi = self.c, self.pi
        y = (self.u * cut - self.u * arb(5).sqrt() / 2) ** 2
        b = 3 / (2 * y)
        t = (-(c.a**2) / (8 * b)).exp()
        if c.atoms == 1:
            phi = pi**2.5 * 32 * c.r0**3 / (4 * pi) * (1 + ball(Fr(4, 15)) * (3 - c.r0**2 * y) ** 2) * (-(c.r0**2) * y).exp()
            phi += pi**2.5 * 64 * c.r1**5 / 3 * 3 / (4 * pi) * y * (-(c.r1**2) * y).exp()
        else:
            phi = 2 * 8 * pi**1.5 * c.r0**3 * (-(c.r0**2) * y).exp()
        return ball(self.row) * phi * (b * y).exp() * (pi / b) ** 1.5 * (1 + 57 * t * (1 + t) / (1 - t) ** 3) / (2 * pi) ** 3


def below(x, wanted):
    """The upper end of x is certainly smaller than a number that it has to reach."""
    return bool(ball(span(x)[1]) < wanted * (1 - TINY))


def local_faults(run, out):
    """v, |s|^2 and tau. The sum over 400 < |m|^2 <= 1700 is a part of the tail, so it is a lower value of it. The bound of the remainder by
    Lemma D3 is compared too: a smaller number may still be true, but then the program has not proved it."""
    b, d = Balls(run.name), direct(run.name)
    op, faults = d.op, []
    if not same(out.sn, (op.coulomb * op.s**2).sum()):
        faults.append("|s|^2")
    with spec.lzma.open(HERE / "cases" / f"{run.name}.xz") as f, np.load(io.BytesIO(f.read()), allow_pickle=False) as z:
        stored = [int(x) for x in spec.unplane(z["s"])]
    unit, moved, size = ball(Fr(1, 2**56)), arb(0), np.bincount(op.star)
    two = arb(2).sqrt()
    root = {0: arb(2), 1: two, 2: arb(0), 3: -two, 4: -arb(2), 5: -two, 6: arb(0), 7: two}              # 2 cos(pi j / 4)
    v = np.array([out.v[tuple(m)] if any(m) else 0 for m in op.m.tolist()], object) * op.cr.sign(op.m).astype(int)
    for i, (m, s) in enumerate(zip(op.reps.tolist(), stored, strict=True), 1):
        n = sum(x * x for x in m)
        wanted = b.ion(n) * (root[sum(m) % 8] if b.c.atoms == 2 else 1) + b.coulomb(n) * s * unit
        here = set(v[op.star == i])
        gap = abs(wanted - here.pop() * unit)
        if here or not gap <= unit:
            faults.append(f"v on the star {m}")
        moved += int(size[i]) * gap
    if below(se.I(0, out.tau0), moved):
        faults.append("rounding of v")
    m = spec.sphere(1700)
    n, factor = (m**2).sum(1), np.round(2 * np.cos(np.pi * m.sum(1) / 4) ** 2).astype(int)              # 2, 1, 0 for |2 cos| = 2, sqrt 2, 0
    part, lemma = arb(0), arb(0)
    for j in range(run.d.nq + 1, 1701):
        here, f = n == j, -b.ion(j)
        count = int(here.sum())
        part += f * (count if b.c.atoms == 1 else 2 * int((factor[here] == 2).sum()) + two * int((factor[here] == 1).sum()))
        if j <= 1100:
            lemma += count * f
    lemma = b.c.atoms * (lemma + b.rest(1100))
    if below(out.tail, part):
        faults.append("tail below a part of the sum")
    if below(out.tail, lemma):
        faults.append("tail below Lemma D3")
    if below(out.tau, moved + part):
        faults.append("tau")
    return faults


def sampled_error(d, cut):
    """The largest |V_nl - Vt| at the corners of the wedges and at points with no symmetry. Only |m| <= cut: beyond, Vt is 0."""
    rows, worst = spec.sphere(cut**2), 0
    points = [np.array(x, float) for x in spec.CORNER.values()]
    points += [spec.corner(w, np.array(x)) for w in range(3) for x in ((0.97, 0.83, 0.29), (0.71, 0.37, 0.59))]
    for k in points:
        p, pt = d.projectors(k, rows, taylor=False), d.projectors(k, rows)
        size, h = p.shape[1], d.cr.h
        # P h P* - Pt h Pt* = [P - Pt, Pt] [[h, h], [h, 0]] [P - Pt, Pt]*
        r = np.linalg.qr(np.hstack([p - pt, pt]), mode="r")
        middle = np.block([[h, h], [h, np.zeros((size, size))]])
        worst = max(worst, np.abs(np.linalg.eigvalsh(r @ middle @ r.T)).max())
    return worst


def error_faults(run, out):
    """e and its parts: against the formulas of 4.14, and against |V_nl - Vt| at some points."""
    b, d, faults = Balls(run.name), direct(run.name), []
    rho2 = ball(Fr(5, 16)) * b.u**2
    parts = {
        "norm of h": (out.m.hn, ball(b.row)),
        "A": (out.A, b.frames(DEGREE + 1, rho2 ** (DEGREE + 1) / arb(DEGREE + 2).gamma() ** 2)),
        "P*": (out.Pstar, b.frames(0, 1).sqrt()),
        "Bt": (out.Bt, b.far(out.cut)),
    }
    a, p, t = (parts[x][1] for x in ("A", "P*", "Bt"))
    dl = (a + t).sqrt()
    parts |= {"dl": (out.dl, dl), "e": (out.e, dl * (2 * p + dl))}
    faults += [name for name, (x, wanted) in parts.items() if below(x, wanted)]
    if float(span(out.m.hn)[1]) < b.norm:
        faults.append("the norm of h is larger")
    if d.worst > real(out.e):
        faults.append("|V_nl - Vt| is larger than e")
    return faults


def mean_faults(run, w, values):
    wanted = direct(run.name).wedges[w]
    good = {"q": same(values[0], wanted.q), "tr": same(values[1], wanted.tr), "density matrix": same_all(values[2], wanted.D)}
    return [name for name, ok in good.items() if not ok]


def residual_faults(run, w, value):
    return [] if same(value, direct(run.name).wedges[w].R, R_FLOATS) else ["R"]


def uniform_faults(run, w, values):
    """Sampled values are attained, so eps and mbar are at least, and mu is at most, as large. 1e-12 is for the rounding of the floats."""
    (eps, mu, bar, _), x = values, direct(run.name).sampled[w]
    good = {"eps": eps >= x[:, 0].max() - 1e-12, "mu": mu <= x[:, 1].min() + 1e-12, "mbar": bar >= x[:, 2].max() - 1e-12}
    return [name for name, ok in good.items() if not ok]


def density_faults(run, values):
    d = direct(run.name)
    m = spec.sphere(4 * run.d.nk)[1:]
    ck = (8 * np.pi / d.cr.volume / (d.cr.u**2 * (m**2).sum(1))).sum() ** 0.5
    good = {"a": same(values[0], d.distance(d.matrix)), "c_K": same(values[1], ck)}
    return [name for name, ok in good.items() if not ok]


def centre_faults(run):
    """The Taylor centre is written three times (finding F2 of the attack): CENTER, two literals in `geometry`, and the radius in `errors`.

    `geometry` squares each corner k and then k - k0 with its own literal. Here both are caught and compared with CENTER."""
    seen, honest = [], se.sq
    with pytest.MonkeyPatch.context() as mp:
        mp.setattr(se, "sq", lambda x: seen.append(tuple(x)) or honest(x))
        se.geometry()
    faults = []
    assert len(seen) == 2 * 3 * 4                                                # the four corners of each wedge
    corners = seen[::2]
    if any(moved != tuple(x - c for x, c in zip(k, se.CENTER, strict=True)) for k, moved in zip(corners, seen[1::2], strict=True)):
        faults.append("geometry")
    reach = max(honest([x - c for x, c in zip(k, se.CENTER, strict=True)]) for k in corners)
    u2, rho2 = span(run.m.u2), span(se.errors(run.m).rho2)
    if not reach * u2[0] <= rho2[1] <= reach * u2[1] + Fr(1, 2**150):
        faults.append("rho2")
    return faults


# --- the tests: an honest run ----------------------------------------------------------------------------------------------------------------

def test_the_program_is_the_clean_room_original():
    manifest = json.loads((HERE / "second_energy.py.clean.json").read_text())
    assert hashlib.sha256((HERE / "second_energy.py").read_bytes()).hexdigest() == manifest["output_sha256"]


def test_the_ingredients_are_right(run):
    for w in range(3):
        assert mean_faults(run, w, run.means[w]) == [], w
        assert residual_faults(run, w, run.residual[w].T) == [], w
    assert density_faults(run, run.density) == []


def test_the_bounds_hold_at_sampled_points(run):
    for w in range(3):
        assert uniform_faults(run, w, run.uniform[w]) == [], w
    assert local_faults(run, run.l) == []
    assert error_faults(run, run.e) == []


def test_the_two_ends_follow_the_formula(run):
    assert formula_faults(run, (run.lower, run.upper)) == []


def proved_upper(name):
    """An upper end for the same crystal from another program of ours and a better trial state.

    The record of argon is a result of experiments/gaproute_bands/energy.py, that of diamond of experiments/diamond_energy/energy.py, each run
    by the join.py beside it. The upper end is conditional on that program and the packages that it uses, on its checked bounds |S - 1| < 1 (H2)
    and |M| <= mbar, and on the model of SPEC 1. It does not use GAP and has no residual term: see Theorem B in SPEC 4.3. E is a property of the crystal alone, so the trial state of the record may be another one."""
    path, crystal = {"argon-a": ("gaproute_bands/results/ar-fine-join.json", "ar"), "diamond-a": ("diamond_energy/record.json", "diamond")}[name]
    record = json.loads((ROOT / "experiments" / path).read_text())
    assert record["crystal"] == crystal
    return Fr(record["upper"])


def test_the_interval_is_on_the_right_side_of_trial_energies(run):
    """The energy of the file's own trial state is computed in floats, with the exact projectors. The other one is a proved upper bound."""
    assert run.upper >= direct(run.name).energy
    assert run.lower <= proved_upper(run.name)


def test_without_the_residual_term_the_lower_end_is_false(run):
    """Proved, not only in floats: E <= proved_upper < the damaged lower end. This is the damage that the program's own tests do not see."""
    with damaged("energy", "low=2*R/(delta*(1-eps))", "low=Q(0)"):
        lower, upper = run.ends()
    assert upper == run.upper
    assert lower > proved_upper(run.name)
    assert formula_faults(run, (lower, upper)) == ["lower end"]
    if run.name == "diamond-a":
        assert round(float(lower), 6) == 10.426859


def test_the_three_copies_of_the_taylor_centre_agree(run):
    assert centre_faults(run) == []


# --- damages in `energy` ---------------------------------------------------------------------------------------------------------------------

LOWER, UPPER = ["lower end"], ["upper end"]
BOTH = LOWER + UPPER

# Each term of each end, deleted alone.
DELETED = {
    "8 nu": ("B=8*nu+2*tr", "B=2*tr", BOTH),
    "2 tr": ("+2*tr-l.sn/2", "-l.sn/2", BOTH),
    "|s|^2 / 2": ("-l.sn/2", "", BOTH),
    "lower: 8 tau": ("8*tau,8*tau", "0,8*tau", LOWER),
    "upper: 8 tau": ("8*tau,8*tau", "8*tau,0", UPPER),
    "lower: 8 e": ("8*err,8*err", "0,8*err", LOWER),
    "upper: 8 e": ("8*err,8*err", "8*err,0", UPPER),
    "lower: orthogonality": ("'orthogonality',common,common", "'orthogonality',0,common", LOWER),
    "upper: orthogonality": ("'orthogonality',common,common", "'orthogonality',common,0", UPPER),
    "lower: residual": ("low=2*R/(delta*(1-eps))", "low=Q(0)", LOWER),
    "upper: density": ("high=(a+2*ck*q)**2/2", "high=Q(0)", UPPER),
}
# The other damages of table 3b of the attack that are in `energy`.
CHANGED = {
    "residual halved": ("low=2*R/(delta*(1-eps))", "low=R/(delta*(1-eps))", LOWER),
    "residual without 1/(1-eps)": ("low=2*R/(delta*(1-eps))", "low=2*R/delta", LOWER),
    "delta without /(1+eps)": ("delta=beta+mu/(1+eps)", "delta=beta+mu", LOWER),
    "beta without -e": ("beta=bp-err-nu", "beta=bp-nu", LOWER),
    "largest mu": ("else min(mu,h)", "else max(mu,h)", LOWER),
    "4 nu": ("B=8*nu+2*tr", "B=4*nu+2*tr", BOTH),
    "tr for one spin": ("B=8*nu+2*tr", "B=8*nu+1*tr", BOTH),
    "|s|^2 not halved": ("-l.sn/2", "-l.sn/1", BOTH),
    "|s|^2 added": ("-l.sn/2", "+l.sn/2", BOTH),
    "shares exchanged": ("enumerate(SHARES)", "enumerate((Q(3,8),Q(1,4),Q(3,8)))", BOTH),
    "orthogonality halved": ("common=2*bar*q/(1-eps)", "common=bar*q/(1-eps)", BOTH),
    "orthogonality without 1/(1-eps)": ("common=2*bar*q/(1-eps)", "common=2*bar*q", BOTH),
    "mbar of the last wedge": ("bar=max(bar,b)", "bar=b", BOTH),
    "density term / 4": ("high=(a+2*ck*q)**2/2", "high=(a+2*ck*q)**2/4", UPPER),
    "2 c_K q dropped": ("high=(a+2*ck*q)**2/2", "high=a**2/2", UPPER),
    "2 c_K q halved": ("high=(a+2*ck*q)**2/2", "high=(a+ck*q)**2/2", UPPER),
    "8 tau halved": ("8*tau,8*tau", "4*tau,4*tau", BOTH),
    "8 e halved": ("8*err,8*err", "4*err,4*err", BOTH),
}


@pytest.mark.parametrize("damage", DELETED | CHANGED)
def test_a_damaged_formula_is_noticed(run, damage):
    old, new, wrong = (DELETED | CHANGED)[damage]
    with damaged("energy", old, new):
        ends = run.ends()
    assert formula_faults(run, ends) == wrong


def test_eps_of_the_last_wedge_only(run):
    """For diamond-a the last wedge has the largest eps, so there this damage changes nothing."""
    with damaged("energy", "eps=max(eps,f)", "eps=f"):
        ends = run.ends()
    assert formula_faults(run, ends) == (BOTH if run.name == "argon-a" else [])


def test_the_residual_with_the_wrong_sign_is_refused(run):
    """The program notices this by itself: its lower end is then above its upper end."""
    with damaged("energy", "low=2*R/(delta*(1-eps))", "low=-2*R/(delta*(1-eps))"), pytest.raises(ValueError, match="failed check"):
        run.ends()


# --- damages in the ingredients: only the damaged function runs again ------------------------------------------------------------------------

ARGON, DIAMOND = ["argon-a"], ["diamond-a"]
TAIL = "tail=(1+d.dia)*(part+far)"
LOCAL = {
    "tail: shells dropped": ("local", TAIL, "tail=(1+d.dia)*far", "tail below a part of the sum", NAMES),
    "tail: one atom": ("local", TAIL, "tail=(part+far)*1", "tail below Lemma D3", DIAMOND),
    "tail: remainder dropped": ("local", TAIL, "tail=(1+d.dia)*part", "tail below Lemma D3", NAMES),
    "tail: wrong ratio": ("local", "rho=exp(-m.u2*m.r**2/2)", "rho=exp(-m.u2*m.r**2)", "tail below Lemma D3", NAMES),
    "tail: count halved": ("local", "*2*(2*root(n+1)+1)**2", "*(2*root(n+1)+1)**2", "tail below Lemma D3", NAMES),
    "rounding without multiplicity": ("local", "tau0+=err*len(pts)", "tau0+=err", "rounding of v", NAMES),
    "|s|^2 without multiplicity": ("local", "sn+=len(pts)*H[N]*z*z", "sn+=H[N]*z*z", "|s|^2", NAMES),
    "Hartree constant halved": ("hartree", "return 8*m.p/", "return 4*m.p/", "|s|^2", NAMES),
    "sign of C": ("ion", "m.r**3*(m.C+", "m.r**3*(-m.C+", "v on the star [1, 1, 1]", NAMES),
}


def cases(table):
    """(crystal, damage), each in the process that keeps the run of that crystal."""
    return [pytest.param(name, key, marks=pytest.mark.xdist_group(f"second_energy_{name}"), id=f"{name}-{key}")
            for key, row in table.items() for name in row[-1]]


@pytest.mark.parametrize(("name", "damage"), cases(LOCAL))
def test_a_damaged_local_potential_is_noticed(name, damage):
    run, (owner, old, new, wrong, _) = recorded(name), LOCAL[damage]
    with damaged(owner, old, new):
        try:
            out = se.local(run.m)
        except ValueError:                                                      # the program refuses by itself
            assert damage == "sign of C"
            return
    faults = local_faults(run, out)
    assert wrong in faults or (damage == "sign of C" and any("v on the star" in x for x in faults)), faults


ERRORS = {
    "wrong factorial": ("errors", "/factorial(DEG+1)**2", "/factorial(DEG+2)**2", "A", NAMES),
    "radius^2 halved": ("errors", "rho2=5*m.u2/16", "rho2=5*m.u2/32", "A", NAMES),
    "first-order part halved": ("errors", "e=(dl*(2*Pstar+dl)).up()", "e=(dl*(Pstar+dl)).up()", "e", NAMES),
    "image sum halved": ("errors", "sig=57*t*(1+t)", "sig=28*t*(1+t)", "P*", NAMES),
    "images dropped": ("errors", "return sum(moment(col,j,False)+sig*moment(col,j,True) for col in cols)",
                       "return sum(moment(col,j,False) for col in cols)", "P*", NAMES),
    "A dropped": ("errors", "dl=root(A+Bt)", "dl=root(Bt)", "dl", NAMES),
    "Bt dropped": ("errors", "dl=root(A+Bt)", "dl=root(A)", "dl", NAMES),
    "radius of the far rows": ("errors", "y=(Kp-kmax)**2", "y=Kp**2", "Bt", NAMES),
    "one atom in the far rows": ("errors", "if m.dia: phi=2*phi", "if m.dia: phi=phi*1", "Bt", DIAMOND),
    "norm of h by its diagonal": ("model", "hn=max(sum(map(abs,row)) for row in h)", "hn=max(max(row) for row in h)", "norm of h", ARGON),
    "angular factor of p": ("errors", "angular=Q(3,2*j+3) if p", "angular=Q(1,2*j+1) if p", "A", ARGON),
}


@pytest.mark.parametrize(("name", "damage"), cases(ERRORS))
def test_a_damaged_projector_error_is_noticed(name, damage):
    run, (owner, old, new, wrong, _) = recorded(name), ERRORS[damage]
    with damaged(owner, old, new):
        out = se.errors(se.model(run.d))
    assert wrong in error_faults(run, out)


MEANS = {
    "moment of v": ("Poly.mean", "(i+3)*(j+2)*(k+1)", "(i+3)*(j+1)*(k+1)", "tr"),
    "moment of p": ("Poly.mean", "(i+3)*(j+2)*(k+1)", "(i+2)*(j+2)*(k+1)", "tr"),
    "sign of Tr F M": ("means", "z.M[i][i].mean()-sum(", "z.M[i][i].mean()+sum(", "tr"),
    "density matrix of one spin": ("means", "lambda i,j:2*sum(crossmean(D[b][i]", "lambda i,j:1*sum(crossmean(D[b][i]", "density matrix"),
    "density matrix without 1 - F": ("means", "D=[[c-sum(z.F[b][j]", "D=[[c-0*sum(z.F[b][j]", "density matrix"),
}


@pytest.mark.parametrize("damage", MEANS)
def test_a_damaged_mean_is_noticed(run, damage):
    owner, old, new, wrong = MEANS[damage]
    with damaged(owner, old, new):
        assert wrong in mean_faults(run, 0, se.means(run.wedge[0]))


RESIDUAL = {
    "cross term dropped": ("T+=2*crossmean(y,py)", "T+=0*crossmean(y,py)"),
    "cross term halved": ("T+=2*crossmean(y,py)", "T+=1*crossmean(y,py)"),
    "off-diagonal projector part once": ("T+=(1 if i==j else 2)*crossmean(g,yy)", "T+=crossmean(g,yy)"),
}


@pytest.mark.xdist_group("second_energy_diamond-a")
@pytest.mark.parametrize("damage", RESIDUAL)
def test_a_damaged_residual_is_noticed(damage):
    """On wedge 1 of diamond-a, which takes 3 s. There the last damage changes R by 9e-12 of itself only."""
    run = recorded("diamond-a")
    with damaged("residual", *RESIDUAL[damage]):
        assert residual_faults(run, 1, se.residual(run.wedge[1], run.fixed[3]).T) == ["R"]


@pytest.mark.xdist_group("second_energy_argon-a")
def test_the_off_diagonal_part_missing_on_argon_is_refused():
    """There the square becomes negative, and the program refuses it."""
    run = recorded("argon-a")
    with damaged("residual", *RESIDUAL["off-diagonal projector part once"]), pytest.raises(ValueError, match="negative squared residual"):
        se.residual(run.wedge[0], run.fixed[3])


DENSITY = {
    "multiplicity missing in a": ("density", "a2+=h*n*(", "a2+=h*(", "a"),
    "sign missing in the average": ("density", "dot(row,col)*sign(u,d.dia)", "dot(row,col)", "a"),
    "sigma + s": ("density", "(sigma-d.s.get(key,0))", "(sigma+d.s.get(key,0))", "a"),
    "multiplicity missing in c_K": ("density", "ck2+=h*n", "ck2+=h", "c_K"),
    "c_K only to K": ("density", "if N<=4*d.nk", "if N<=d.nk", "c_K"),
    "extinction off": ("extinct", "return dia and 0 in m and sum(m)%4==2", "return False", "a"),
    "sign 1": ("sign", "return 1-2*((s//2)%2)", "return 1", "a"),
}


@pytest.mark.parametrize("damage", DENSITY)
def test_a_damaged_density_is_noticed(run, damage):
    """Argon has no signs and no extinctions, so there three of these damages change nothing."""
    owner, old, new, wrong = DENSITY[damage]
    with damaged(owner, old, new):
        faults = density_faults(run, se.density(run.m, run.l, run.matrix))
    assert faults == ([] if run.name == "argon-a" and damage in ("sign missing in the average", "extinction off", "sign 1") else [wrong])


def test_the_density_beyond_the_stored_coefficients_counts(run):
    """In the two files s reaches further than the density of the trial state, so a sum over the stored coefficients only changes nothing.
    Here s is cut at |m|^2 = 24, below the 4 nk = 80 of the trial density."""
    few = SimpleNamespace(**vars(run.d) | {"nq": 24, "s": {key: x for key, x in run.d.s.items() if se.sq(key) <= 24}})
    m, d = SimpleNamespace(**vars(run.m) | {"data": few}), direct(run.name)
    wanted = d.distance(d.matrix, np.where((d.op.m**2).sum(1) <= 24, d.op.s, 0))
    assert same(se.density(m, run.l, run.matrix)[0], wanted)
    with damaged("density", "        N=sq(key)\n", "        N=sq(key)\n        if key not in d.s: continue\n"):
        assert not same(se.density(m, run.l, run.matrix)[0], wanted)


# --- the Bernstein hull, the pivots and the arithmetic on small examples ---------------------------------------------------------------------

def arithmetic_faults():
    """Examples with known answers. A bound has to cover the error that its input declares."""
    good, third = {}, Fr(1, 3) + Fr(1, 8)
    p = se.Poly({0: se.S // 3}, se.S // 8)                                       # a constant that may be as large as 1/3 + 1/8
    low = Fr(1, 10**30)
    good["product"] = span((p * p).at((0, 0, 0)))[1] >= third**2 - low
    good["cross mean"] = span(se.crossmean(p, p))[1] >= third**2 - low
    good["linear combination"] = span(se.lincomb([p], [1]).at((0, 0, 0)))[1] >= third - low
    good["rounding up"] = se.ceilshift(1) == 1
    good["root"] = span(se.root(2))[1] ** 2 >= 2
    x9 = se.Poly({se.pack(0, 0, 9): se.S})
    good["degree 18"] = abs(real((x9 * x9).at((se.iv(1), se.iv(1), se.iv(Fr(1, 2))))) - 2.0**-18) < 1e-15
    good["moments"] = all(abs(real(se.crossmean(se.Poly({se.pack(*e): se.S}), se.constant(1))) - 6 / ((e[0] + 3) * (e[1] + 2) * (e[2] + 1))) < 1e-15
                          for e in itertools.product(range(3), repeat=3))
    zero, half = se.Poly({}), se.S // 2

    def hull(entry):                                                            # the bound of a 4 x 4 matrix with one entry
        return se.controls([[entry if i == j == 0 else zero for j in range(4)] for i in range(4)], 2)[0]
    bump = se.Poly({se.pack(1, 1, 1): se.S})
    for e in ((1, 0, 0), (0, 1, 0), (0, 0, 1)):
        bump = bump * (1 - se.Poly({se.pack(*e): se.S}))
    good["every control point"] = hull(bump * 64) >= se.S * (1 - low)            # 64 p(1-p) v(1-v) w(1-w) is 1 in the centre
    good["rounding loss"] = hull(se.Poly({}, half)) >= half
    eigen = [[[(-half if i != bad else half) if i == j else 0 for j in range(4)] for i in range(4)] for bad in range(5)]
    good["four pivots"] = [se.pd(a, 0) for a in eigen] == [False] * 4 + [True]
    good["shift of the pivots"] = se.pd(eigen[4], half - 1) and not se.pd(eigen[4], half + 1)
    return [name for name, ok in good.items() if not ok]


ARITHMETIC = {
    "product error 0": ("Poly.__mul__", "err=ceilshift(p.err*(q.norm+q.err)+p.norm*q.err)", "err=0", "product"),
    "cross mean error 0": ("crossmean", "err=ceilshift(p.err*(q.norm+q.err)+p.norm*q.err)", "err=0", "cross mean"),
    "cross mean moment": ("crossmean", "(3,2,1)", "(3,1,1)", "moments"),
    "lincomb error 0": ("lincomb", "e+=p.norm*(c.h-m)+p.err*c.mag()", "e+=0", "linear combination"),
    "ceilshift as floor": ("ceilshift", "return -(-x>>BITS)", "return x>>BITS", "rounding up"),
    "root rounded down": ("root", "isqrt(a.h*S)+1", "isqrt(a.h*S)", "root"),
    "every second control point": ("controls", "for j in range((n+1)**3)", "for j in range(0,(n+1)**3,2)", "every control point"),
    "rounding loss 0": ("controls", "loss=max(sum(p.err+1 for p in row) for row in mat)", "loss=0", "rounding loss"),
    "three pivots": ("pd", "    for j in range(4):\n        b=a[j][j]", "    for j in range(3):\n        b=a[j][j]", "four pivots"),
    "sign of the shift": ("pd", "[-x-(t if i==j else 0)", "[-x+(t if i==j else 0)", "shift of the pivots"),
}


def test_the_arithmetic_covers_its_errors():
    assert arithmetic_faults() == []


@pytest.mark.parametrize("damage", ARITHMETIC)
def test_damaged_arithmetic_is_noticed(damage):
    owner, old, new, wrong = ARITHMETIC[damage]
    with damaged(owner, old, new):
        assert wrong in arithmetic_faults()


def test_a_short_stride_is_noticed(monkeypatch):
    monkeypatch.setattr(se, "STRIDE", 16)
    assert "degree 18" in arithmetic_faults()


# --- the three copies of the Taylor centre ---------------------------------------------------------------------------------------------------

CENTRE = {
    "CENTER": (None, None, None, {"geometry", "rho2"}),
    "a literal in geometry": ("geometry", "y-Q(1,4)", "y-Q(1,5)", {"geometry"}),
    "the other literal": ("geometry", "x-Q(1,2)", "x-Q(3,5)", {"geometry"}),
    "rho2": ("errors", "rho2=5*m.u2/16", "rho2=5*m.u2/32", {"rho2"}),
}


@pytest.mark.parametrize("damage", CENTRE)
def test_a_moved_taylor_centre_is_noticed(run, damage, monkeypatch):
    owner, old, new, wrong = CENTRE[damage]
    if owner is None:
        monkeypatch.setattr(se, "CENTER", (Fr(1, 2), Fr(1, 4), Fr(1, 4)))
        assert set(centre_faults(run)) == wrong
        return
    with damaged(owner, old, new):
        try:
            assert set(centre_faults(run)) == wrong
        except ValueError:                                                      # its own check of the radius refuses
            assert owner == "geometry"


# --- the refusals ----------------------------------------------------------------------------------------------------------------------------

def refusal(f, *args, **changes):
    """What the program says when it refuses, or "none"."""
    try:
        f(*args, **changes)
    except Exception as x:
        return str(x)
    return "none"


def scaled_columns(run, w):
    """The wedge with U replaced by 3/2 U: S becomes 9/4 S. Where the columns are orthonormal |S - 1| is then 5/4, so H2 is false."""
    z = run.wedge[w]
    f = [[x * Fr(9, 4) + Fr(5, 4) * (i == j) for j, x in enumerate(row)] for i, row in enumerate(z.F)]
    assert Fr(9, 4) * (1 - Fr(float(direct(run.name).sampled[w][:, 0].min()))) - 1 > 1
    return SimpleNamespace(**vars(z) | {"F": f, "M": [[x * Fr(9, 4) for x in row] for row in z.M]})


def low_level(run, w):
    """The wedge with a smaller nu, below a value that the fourth trial level reaches at a sampled point of this wedge, so H3 is false."""
    less = {"argon-a": Fr(2, 5), "diamond-a": Fr(1, 5)}[run.name]
    z, d = run.wedge[w], direct(run.name).sampled[w]
    assert -d[:, 1].min() + float(less) * (1 - d[:, 0].max()) > 0                # the largest eigenvalue of M + less S at that point
    m = [[x + (z.F[i][j] + int(i == j)) * less for j, x in enumerate(row)] for i, row in enumerate(z.M)]
    return SimpleNamespace(**vars(z) | {"M": m})


@pytest.mark.parametrize("w", range(3))
def test_h2_and_h3_are_refused_when_they_are_false(run, w):
    assert refusal(se.uniform, scaled_columns(run, w)) == "H2 failed"
    assert refusal(se.uniform, low_level(run, w)) == f"H3 failed on wedge {w}"


def test_without_the_checks_h2_and_h3_are_not_refused(run):
    with damaged("uniform", "check(eps<1,'H2 failed')", "pass"):
        assert refusal(se.uniform, scaled_columns(run, 0)) != "H2 failed"
    with damaged("uniform", "raise ValueError('H3 failed on wedge '+str(z.w))", "return eps,Q(1,100),Q(bar,S),deg"):
        assert refusal(se.uniform, low_level(run, 0)) == "none"


HYPOTHESES = "check(0<=eps<1 and mu>0 and bar>=mu and beta>0 and q>=0 and R>=0,'4.15 hypotheses')"
FOURTH = "check(mu/(1+eps)>err,'nu not certified above exact fourth band')"


def energy_refusals(run):
    """What `energy` says about inputs that break one hypothesis each."""
    eps, mu, bar, degree = run.uniform[0]
    out = {name: refusal(run.ends, uniform=(*x, degree)) for name, x in {
        "eps = 3/2": (Fr(3, 2), mu, bar), "mu = 0": (eps, Fr(0), bar), "mbar < mu": (eps, mu, mu / 2), "mu/(1+eps) < e": (eps, run.e.e / 2, bar)}.items()}
    return out | {"beta < 0": refusal(run.ends, bp=run.nu)}                      # beta' = nu, so beta = -e


def test_energy_refuses_false_hypotheses(run):
    honest = {"eps = 3/2": "4.15 hypotheses", "mu = 0": "4.15 hypotheses", "mbar < mu": "4.15 hypotheses", "beta < 0": "4.15 hypotheses",
              "mu/(1+eps) < e": "nu not certified above exact fourth band"}
    assert energy_refusals(run) == honest
    with damaged("energy", HYPOTHESES, "pass"):
        seen = energy_refusals(run)
    assert all(seen[x] != honest[x] for x in honest if honest[x] == "4.15 hypotheses"), seen
    with damaged("energy", FOURTH, "pass"):
        assert energy_refusals(run)["mu/(1+eps) < e"] == "none"


def test_beta_zero_is_refused_on_the_command_line():
    """beta' = nu. The program says so before any long work."""
    out = subprocess.run([sys.executable, "-I", HERE / "second_energy.py", HERE / "cases" / "diamond-a.xz", "21/10", "--nu", "21/10"],
                         capture_output=True, text=True, timeout=120)
    assert out.returncode == 1
    assert "UNKNOWN ValueError beta not positive" in out.stdout.splitlines()
    assert "PROVED" not in out.stdout


def test_without_its_check_beta_zero_goes_on(monkeypatch):
    def stop(*_):
        raise ValueError("went on")
    monkeypatch.setattr(se, "Taylor", stop)
    monkeypatch.setattr(se.os, "nice", lambda _: 10)
    monkeypatch.setattr(se.resource, "setrlimit", lambda *_: None)
    monkeypatch.setattr(sys, "argv", ["second_energy.py", str(HERE / "cases" / "diamond-a.xz"), "21/10", "--nu", "21/10"])
    with contextlib.redirect_stdout(io.StringIO()):
        assert refusal(se.run) == "beta not positive"
        with damaged("run", "check(bp>nu+e.e,'beta not positive')", "pass"):
            assert refusal(se.run) == "went on"
