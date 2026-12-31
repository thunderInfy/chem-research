"""The operator of the gap route (experiments/gaproute/core.py) against operator_from_definition.py, which was written from the definition
alone. README.md says what is compared and what is not.

    uv run python experiments/gaproute_operator/compare.py [fcc] [hcp] [--faults]

The second program runs on its own integer intervals: `flint` cannot be imported while its source is executed. core.py runs on FLINT.
Interval ends are compared as exact fractions, so neither program's comparison operators are used. Exit code 1 if anything disagrees.
"""
import argparse
import contextlib
import hashlib
import json
import sys
import time
import types
from fractions import Fraction as Fr
from functools import lru_cache
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
GAPROUTE = HERE.parent / "gaproute"
BLIND = HERE / "operator_from_definition.py"
UNIT = Fr(1, 2**56)         # v and s of core.py are integers times this; compared with core.V_BITS below


# --- the two programs -------------------------------------------------------------------------------------------------------------------

@contextlib.contextmanager
def clean_imports():
    """Puts sys.modules (plain names), sys.path and the bytecode switch back."""
    names = "check", "core", "flint"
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


def blind_program(change=("", "")):
    """A fresh copy of the second program, without flint. change: (old, new) text, for faults."""
    raw = BLIND.read_bytes()
    want = json.loads(BLIND.with_name(BLIND.name + ".clean.json").read_text())["output_sha256"]
    if hashlib.sha256(raw).hexdigest() != want:
        raise SystemExit("operator_from_definition.py is not the file of the manifest")
    source = raw.decode()
    if change[0]:
        assert source.count(change[0]) == 1
        source = source.replace(*change)
    module = types.ModuleType("operator_from_definition")
    with clean_imports():
        sys.modules["flint"] = None         # makes `from flint import ...` raise ImportError
        exec(compile(source, str(BLIND), "exec"), module.__dict__)
    assert module.ctx is None
    return module


def core_program():
    """Fresh copies of core.py and check.py (for reading certificates). Their import sets the precision of FLINT, which is put back."""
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
    assert Path(core.__file__).parent == GAPROUTE and check.core is core and Fr(1, 2**core.V_BITS) == UNIT
    return core, check


@contextlib.contextmanager
def precision(core, bits=128):
    old, core.ctx.prec = core.ctx.prec, bits
    try:
        yield
    finally:
        core.ctx.prec = old


# --- exact ends -------------------------------------------------------------------------------------------------------------------------

def dyadic(x):
    m, e = x.man_exp()
    return int(m) * Fr(2)**int(e)


def flint_ends(x):
    m, r = dyadic(x.mid()), dyadic(x.rad())
    return m - r, m + r


def blind_ends(x):
    u = Fr(2)**x.e
    return x.lo * u, x.hi * u


def times(a, b):
    p = [x * y for x in a for y in b]
    return min(p), max(p)


def meet(a, b):
    return a[0] <= b[1] and b[0] <= a[1]


def digits(a, b):
    """Decimal digits to which both intervals fix the same number: -log10 of (length of the hull / size). None for the exact number 0."""
    hull = max(a[1], b[1]) - min(a[0], b[0])
    size = max(abs(x) for x in (*a, *b))
    return None if not size else 999.0 if not hull else -float(np.log10(float(hull / size)))


# --- the comparison ---------------------------------------------------------------------------------------------------------------------

class Comparison:
    """One crystal. bad collects every disagreement as text; say prints the table."""

    def __init__(self, core, blind, kind, say=print):
        self.core, self.blind, self.kind, self.cr = core, blind, kind, core.CRYSTALS[kind]
        self.bad, self.numbers, self.out, self.widest = [], {}, say, Fr(0)
        blind.partial = lru_cache(blind.partial)        # tail() calls it with the same arguments; the values are the same

    def fail(self, text):
        self.bad.append(text)
        if len(self.bad) <= 20:
            self.out(f"{self.kind} DISAGREE {text}")

    def say(self, name, value):
        self.numbers[name] = value
        self.out(f"{self.kind} {name}: {value}")

    def cutoff(self, bound):
        """N <= bound in the units of the second program, |G|^2 / pi^2."""
        return self.cr.kappa_pi2 * bound

    def vectors(self, v_bound, h_bound):
        """All vectors with N <= h_bound, V_G for N <= v_bound, h_G for all.

        Both programs compute V_G and h_G from N and an index of the structure factor only (core: potential, tail; the other: _mode).
        So every vector is put into a class (N and index here, N and index there), exactly, and the balls are compared once per class,
        at the first vector of the class."""
        core, blind, kind, cr = self.core, self.blind, self.kind, self.cr
        g, n = core.lattice(cr, h_bound)
        theirs = np.array(list(blind.vectors(kind, self.cutoff(h_bound))), dtype=np.int64)
        reach = int(max(np.abs(g).max(), np.abs(theirs).max()))
        base = 2 * reach + 1

        def code(a):
            return ((a[:, 0] + reach) * base + a[:, 1] + reach) * base + a[:, 2] + reach
        mine, other = code(g), code(theirs)
        for a, text in ((np.sort(mine), "core.py"), (np.sort(other), "second program")):
            if (a[1:] == a[:-1]).any():
                self.fail(f"a vector twice, {text}")
        if not np.array_equal(np.sort(mine), np.sort(other)):
            for a, b, x, text in ((mine, other, g, "core.py only"), (other, mine, theirs, "second program only")):
                for i in np.flatnonzero(~np.isin(a, b))[:5]:
                    self.fail(f"vector {tuple(x[i].tolist())}: {text}")
        self.say("vectors with G != 0, V and h", (int((n <= v_bound).sum()) - 1, len(g) - 1))
        g, n = g[1:], n[1:]                 # lattice() is sorted by N, so the first is 0
        index = (g @ np.array(cr.twelfths)) % 12
        form = blind._form(kind, *g.T)
        phase = np.array([blind._phase(kind, *x) for x in g.tolist()])
        size = int(form.max()) + 1
        assert form.min() > 0 and np.abs(phase).max() <= 3 and int(n.max()) * 12 * size * 8 < 1 << 62
        _, first = np.unique(((n * 12 + index) * size + form) * 8 + phase + 3, return_index=True)
        sf = core.structure(cr)
        self.their_v, self.their_h = {}, {}
        widths, fit = {"V core": 0, "V second": 0, "h core": 0, "h second": 0}, {"V": [], "h": []}
        zeros = 0
        last = None
        for i in first.tolist():
            m, j, x = int(n[i]), int(index[i]), tuple(g[i].tolist())
            if m != last:
                last, h = m, flint_ends(core.coulomb(cr, m))
            if blind.norm2(kind, x) != cr.kappa_pi2 * m:
                self.fail(f"norm at {x}: {cr.kappa_pi2 * m} and {blind.norm2(kind, x)}")
            a, b = h, blind_ends(blind.coulomb(kind, x))
            self.their_h[m] = b
            self.look("h", x, a, b, widths, fit)
            if m <= v_bound:
                a, b = flint_ends(core.radial(cr, m) * sf[j]), blind_ends(blind.potential(kind, x))
                if (m, j) in self.their_v and self.their_v[m, j] != b:
                    self.fail(f"V at {x}: the second program has two values for N = {m}, index {j}")
                self.their_v[m, j], self.widest = b, max(self.widest, a[1] - a[0])
                self.look("V", x, a, b, widths, fit)
                if b == (0, 0):
                    zeros += int(((n == m) & (index == j)).sum())
        self.say("different N, V and h", (len({m for m, _ in self.their_v}), len(self.their_h)))
        self.say("vectors where V is exactly 0 in the second program", zeros)
        self.say("largest width", ", ".join(f"{k} {float(w):.1e}" for k, w in widths.items()))
        self.say("fewest digits in common", ", ".join(f"{k} {min(d, default=0):.1f}" for k, d in fit.items()))

    def look(self, name, x, a, b, widths, fit):
        widths[f"{name} core"] = max(widths[f"{name} core"], a[1] - a[0])
        widths[f"{name} second"] = max(widths[f"{name} second"], b[1] - b[0])
        if not meet(a, b):
            self.fail(f"{name} at {x}: core.py {float(a[0])!r}, second program {float(b[0])!r}, difference {float(a[0] - b[0]):.3e}")
        elif b != (0, 0):
            fit[name].append(digits(a, b))

    def integers(self, pot):
        """|v 2^-56 - (V + h s 2^-56)| <= 2^-57 at every vector of v, with V and h of the second program and the s of the certificate.
        core.py rounds the midpoint of its ball, so 2^-100 is added for the widths; they are smaller. Then the sum of these errors, which is part of tau."""
        index = (pot.g @ np.array(self.cr.twelfths)) % 12
        rows, first, counts = np.unique(np.stack((pot.n, index, pot.s, pot.v)), axis=1, return_index=True, return_counts=True)
        worst, low = Fr(0), Fr(0)
        assert self.widest < Fr(1, 2**110)
        for (m, j, s, v), i, count in zip(rows.T.tolist(), first.tolist(), counts.tolist(), strict=True):
            V, hs = self.their_v[m, j], times(self.their_h[m], (s * UNIT, s * UNIT))
            d = (v * UNIT - V[1] - hs[1], v * UNIT - V[0] - hs[0])
            size = max(abs(d[0]), abs(d[1]))
            worst = max(worst, size)
            if size > UNIT / 2 + Fr(1, 2**100):
                self.fail(f"v at {tuple(pot.g[i].tolist())}: {v} * 2^-56, off by {float(size / UNIT):.4g} units, s = {s}")
            low += max(Fr(0), d[0], -d[1]) * count
        self.say("integers v compared", len(pot.v))
        self.say("largest |v - (V + h s)| in units of 2^-56 (at most 0.5)", f"{float(worst / UNIT):.6f}")
        return low

    def tails(self, inner, outer, far):
        """The sum of |V_G| over N > inner lies between partial(far) and each bound."""
        core, blind, kind, cr = self.core, self.blind, self.kind, self.cr
        a, k = self.cutoff(inner), self.cutoff
        ours = flint_ends(core.tail(cr, inner, outer))[1]
        near, wide = blind_ends(blind.partial(kind, a, k(outer))), blind_ends(blind.partial(kind, a, k(far)))
        theirs, best = (blind_ends(blind.tail(kind, a, k(o)))[1] for o in (outer, far))
        self.low, scale = wide[0], 1 / wide[0]
        self.say(f"sum of |V_G| for {inner} < N <= {far}, second program", f"{float(wide[0]):.15e}")
        for name, x in ((f"core tail, terms to N = {outer}", ours), (f"second tail, terms to N = {outer}", theirs),
                        (f"second tail, terms to N = {far}", best), (f"second partial to N = {outer}", near[1])):
            self.say(name, f"{float(x):.15e}, relative excess over that sum {float((x - wide[0]) * scale):+.1e}")
        for name, x in (("core.py", ours), ("second program", theirs), ("second program, far", best)):
            if x < wide[0]:
                self.fail(f"the tail of {name} is below the sum: {float(x)!r} < {float(wide[0])!r}")
        if ours - near[1] > near[1] * Fr(1, 10**9):
            self.fail(f"the tail of core.py is too large by {float(ours - near[1]):.3e}")

    def edge(self, inner, outer):
        """Vectors with N equal to the inner cutoff belong to v and not to the tail, in both programs."""
        core, blind, kind, cr = self.core, self.blind, self.kind, self.cr
        g, n = core.lattice(cr, inner)
        e = int(n.max())
        shell = [(m, j) for m, j in self.their_v if m == e]
        index = (g[n == e] @ np.array(cr.twelfths)) % 12
        size = sum(max(map(abs, self.their_v[e, j])) * int((index == j).sum()) for _, j in shell)
        ours = [flint_ends(core.tail(cr, x, outer))[1] for x in (e - 1, e)]
        theirs = [blind_ends(blind.partial(kind, self.cutoff(x), self.cutoff(outer)))[0] for x in (e - 1, e)]
        for name, (below, at) in (("core.py", ours), ("second program", theirs)):
            if abs(below - at - size) > size * Fr(1, 10**15):
                self.fail(f"the edge N = {e}: the tail of {name} changes by {float(below - at)!r}, the shell has {float(size)!r}")
        self.say(f"edge: shell N = {e} ({len(index)} vectors, sum of |V| {float(size):.3e})", "in v, not in the tail, both programs")

    def tau(self, pot, low):
        """The bound that check.py uses against the rounding errors and the sum of the second program."""
        have = flint_ends(pot.tau)[1]
        self.say("tau of core.py", f"{float(have):.6e}, lower bound from the second program {float(low + self.low):.6e}")
        if have < low + self.low:
            self.fail("tau is too small")


def certificate(core, check, path):
    data = check.load(path)[0]
    cr, nq, stars, _, n, *_ = check.read(data)
    return cr.name, nq, stars, int(n.max())


def compare(kind, path, say=print):
    """Everything for one certificate. Returns the Comparison; its list bad is empty if all agrees."""
    core, check = core_program()
    c = Comparison(core, blind_program(), kind, say)
    with precision(core):
        name, nq, stars, nmax = certificate(core, check, path)
        assert name == kind
        outer = int(Fr(56**2) / (c.cr.kappa_pi2 * 10)) + 1          # as in core.potential
        h_bound = max(4 * nmax, nq)                                  # as in check.density_distance
        say(f"{kind} v for N <= {nq}, tail to N = {outer}, Coulomb factor for N <= {h_bound}")
        c.vectors(outer, max(h_bound, outer))
        pot = core.potential(c.cr, nq, stars)
        low = c.integers(pot)
        c.tails(nq, outer, int(Fr(64**2) / (c.cr.kappa_pi2 * Fr("9.8"))))
        c.edge(nq, outer)
        c.tau(pot, low)
    say(f"{kind} {'DISAGREE: ' + str(len(c.bad)) if c.bad else 'everything agrees'}")
    return c


# --- faults: a changed copy in memory must be reported ----------------------------------------------------------------------------------

def faults(kind):
    """name -> function that gives (core and check, second program) with one error."""
    def c2_core():
        core, check = core_program()
        core.C2 = Fr("1.69836798")
        return (core, check), blind_program()

    def c2_second():
        return core_program(), blind_program(('_real("1.69836797")', '_real("1.69836798")'))

    def sign_core():
        core, check = core_program()
        old = core.structure
        core.structure = lambda cr: [-x if j == 1 else x for j, x in enumerate(old(cr))]
        return (core, check), blind_program()

    def sign_second():
        blind = blind_program()
        old = blind._phase
        blind._phase = lambda k, *g: -old(k, *g) if g == (1, 0, 1) else old(k, *g)
        return core_program(), blind

    def coulomb_core():
        core, check = core_program()
        old = core.coulomb
        core.coulomb = lambda cr, n: old(cr, n) * (1 + core.ball(Fr(1, 10**12))) if n == cr.metric[0][0] else old(cr, n)
        return (core, check), blind_program()

    def coulomb_second():
        blind = blind_program()
        old = blind.coulomb
        blind.coulomb = lambda k, g: old(k, g) * Fr(10**12 + 1, 10**12) if blind._form(k, *g) == blind._form(k, 1, 0, 0) else old(k, g)
        return core_program(), blind

    def drop_core():
        core, check = core_program()
        old = core.lattice

        def lattice(cr, bound):
            g, n = old(cr, bound)
            keep = ~np.all(g == (1, 1, 1), axis=1)
            return g[keep], n[keep]
        core.lattice = lattice
        return (core, check), blind_program()

    def drop_second():
        blind = blind_program()
        old = blind.vectors
        blind.vectors = lambda k, bound: (g for g in old(k, bound) if g != (1, 1, 1))
        return core_program(), blind

    out = {"C2 in the last digit, core.py": c2_core, "C2 in the last digit, second program": c2_second}
    if kind == "hcp":
        out |= {"sign of one structure factor, core.py": sign_core, "sign at one vector, second program": sign_second}
    return out | {"one Coulomb factor by 1e-12, core.py": coulomb_core, "one Coulomb factor by 1e-12, second program": coulomb_second,
                  "one vector less, core.py": drop_core, "one vector less, second program": drop_second}


def caught(kind, bound, make):
    """The disagreements at the vectors with N <= bound when one program has an error."""
    (core, _), blind = make()
    c = Comparison(core, blind, kind, lambda *_: None)
    with precision(core):
        c.vectors(bound, bound)
    return c.bad


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("kinds", nargs="*", default=[], metavar="fcc|hcp")
    p.add_argument("--faults", action="store_true", help="show that changed copies are reported (vectors up to nq)")
    a = p.parse_args()
    good = True
    for kind in a.kinds or ("fcc", "hcp"):
        start, path = time.perf_counter(), GAPROUTE / "certificates" / f"{kind}.xz"
        if a.faults:
            core, check = core_program()
            bound = certificate(core, check, path)[1]
            for name, make in faults(kind).items():
                bad = caught(kind, bound, make)
                good &= bool(bad)
                print(f"{kind} {name}: {len(bad)} reports, the first: {bad[0]}" if bad else f"{kind} {name}: NOT REPORTED")
        else:
            good &= not compare(kind, path).bad
        print(f"{kind} {time.perf_counter() - start:.0f} s", flush=True)
    sys.exit(0 if good else 1)


if __name__ == "__main__":
    main()
