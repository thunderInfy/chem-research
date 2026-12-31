"""Is the J of experiments/vign1/reactor.py the derivative of its f? Exact arithmetic modulo a large prime, at random points.

    uv run python tests/test_jacobian_identity.py         prints every comparison, the chances and the errors

`reactor.py` works over any number type. Here its numbers are residues modulo a prime p, and exp and log are unknown functions: each
returns a random residue that belongs to the value of its argument, and nothing else is known about it. In particular exp(a + b) =
exp(a) exp(b) and exp(log a) = a are NOT available. Dual numbers over these residues, v + d eps with eps^2 = 0, carry the derivative
through the program's own f, called without its Jacobian; f(x, True) on plain residues gives J. Both have to agree in every entry.
What this shows and what it leaves open: notes/ignition-model.md, section 1.10. It is no formal proof. The bounds for the chance of a
miss hold for ideal random draws. The seeds here are fixed, so a run is the same each time: it is deterministic evidence, and no
probability belongs to it.

The same numbers check the directions of family.py: their sum against f, and each one alone against f of a mechanism with one line.

The primes are drawn too, from the primes between 2^127 and 2^128, so that no number of the mechanism files can be made for them."""
import re
import sys
import types
from collections import Counter
from copy import copy
from fractions import Fraction
from functools import cache
from math import log2
from random import Random

import pytest
from flint import fmpz
from made_up import mechanism_text, thermo_text
from plain_imports import PlainImports
from test_ignition_model import CASES, HERE, needs_files
from test_ignition_model import reactor as published

from chemcert.mechanism import read_mechanism
from chemcert.reader import read_chemkin

LOW, HIGH = 2**127, 2**128


# --- Number types ---

def field(seed):
    """A class of residues modulo a prime that is drawn here, with its own tables for exp and log, and the generator."""
    rng = Random(seed)
    p = rng.randrange(LOW, HIGH)
    while not fmpz(p).is_prime():
        p = rng.randrange(LOW, HIGH)
    tables = {"exp": {}, "log": {}}

    class Residue:
        __slots__ = ("v",)
        modulus, symbols = p, tables

        def __init__(self, v):
            self.v = v % p

        @classmethod
        def of(cls, x):
            """A Fraction. pow raises ValueError if p divides the denominator."""
            return cls(x.numerator * pow(x.denominator, -1, p))

        @classmethod
        def random(cls):
            return cls(rng.randrange(p))

        def __add__(self, o):
            return Residue(self.v + (o if isinstance(o, int) else o.v))

        def __sub__(self, o):
            return Residue(self.v - (o if isinstance(o, int) else o.v))

        def __mul__(self, o):
            return Residue(self.v * (o if isinstance(o, int) else o.v))

        def __neg__(self):
            return Residue(-self.v)

        def __rtruediv__(self, one):
            if not self.v:
                raise ZeroDivisionError("a zero divisor")
            return Residue(one * pow(self.v, -1, p))

        # `log` and `inverse` of reactor.py ask for x > 0 or x < 0. There is no order here: the answer is x != 0, and 0 is refused.
        def __gt__(self, zero):
            assert isinstance(zero, int) and zero == 0
            return self.v != 0

        def __lt__(self, zero):
            assert isinstance(zero, int) and zero == 0
            return False

        def __eq__(self, o):
            return self.v == o.v

        __hash__ = None

        def _symbol(self, name):
            table = tables[name]
            if self.v not in table:
                table[self.v] = rng.randrange(p)
            return Residue(table[self.v])

        def exp(self):
            return self._symbol("exp")

        def log(self):
            return self._symbol("log")

    return Residue


class Dual:
    """v + d eps with eps^2 = 0. The rules of differentiation of this test, apart from those in reactor.py: sum, product, quotient,
    exp and log."""
    __slots__ = ("v", "d")

    def __init__(self, v, d):
        self.v, self.d = v, d

    def __add__(self, o):
        return Dual(self.v + o, self.d) if isinstance(o, int) else Dual(self.v + o.v, self.d + o.d)

    def __sub__(self, o):
        return Dual(self.v - o, self.d) if isinstance(o, int) else Dual(self.v - o.v, self.d - o.d)

    def __mul__(self, o):
        return Dual(self.v * o, self.d * o) if isinstance(o, int) else Dual(self.v * o.v, self.v * o.d + self.d * o.v)

    def __neg__(self):
        return Dual(-self.v, -self.d)

    def __rtruediv__(self, one):
        i = one / self.v
        return Dual(i, -(self.d * i * (1 / self.v)))

    def __gt__(self, zero):
        return self.v > zero

    def __lt__(self, zero):
        return self.v < zero

    def exp(self):
        e = self.v.exp()
        return Dual(e, e * self.d)

    def log(self):
        return Dual(self.v.log(), self.d * (1 / self.v))


def sizes():
    """Bounds for a value written as N/M, with N and M polynomials with integer coefficients in x and in the symbols that exp and log
    return: the degrees of N and M, and log2 of the sums of the absolute values of their coefficients. Such a sum s obeys
    s(AB) <= s(A) s(B) and s(A + B) <= s(A) + s(B). `seen` gets the size of each argument of exp and log."""
    seen = []

    class Size:
        __slots__ = ("n", "m", "bn", "bm")
        arguments = seen

        def __init__(self, n, m, bn, bm):
            self.n, self.m, self.bn, self.bm = n, m, bn, bm

        @classmethod
        def of(cls, x):
            return cls(0, 0, max(abs(x.numerator), 1).bit_length(), x.denominator.bit_length())

        @classmethod
        def variable(cls):
            return cls(1, 0, 0, 0)

        def __add__(self, o):
            o = Size.of(Fraction(o)) if isinstance(o, int) else o
            return Size(max(self.n + o.m, o.n + self.m), self.m + o.m, max(self.bn + o.bm, o.bn + self.bm) + 1, self.bm + o.bm)

        __sub__ = __add__

        def __mul__(self, o):
            o = Size.of(Fraction(o)) if isinstance(o, int) else o
            return Size(self.n + o.n, self.m + o.m, self.bn + o.bn, self.bm + o.bm)

        def __neg__(self):
            return self

        def __rtruediv__(self, one):
            assert one == 1
            return Size(self.m, self.n, self.bm, self.bn)

        def __gt__(self, zero):
            return True

        def exp(self):
            seen.append(self)
            return Size.variable()

        log = exp

    return Size


# --- The comparison ---

def dual(kind):
    """The conversion of constants to dual numbers over kind."""
    zero = kind.of(Fraction(0))
    return lambda x: Dual(kind.of(x), zero)


def entries(module, reactor, seed):
    """One run: every entry of J at one random point. Returns the places (row, variable) where J is not the derivative of f."""
    kind = field(seed)
    x = [kind.random() for _ in reactor.variables]
    zero, one = kind.of(Fraction(0)), kind.of(Fraction(1))
    value, jacobian = module.Evaluator(reactor, kind.of).f(x, True)
    at, wrong = module.Evaluator(reactor, dual(kind)), []
    for j, name in enumerate(reactor.variables):
        out = at.f([Dual(v, one if k == j else zero) for k, v in enumerate(x)])
        assert len(out) == len(value) == len(jacobian) and all(len(row) == len(x) for row in jacobian)
        assert all(a.v == b for a, b in zip(out, value)), "the two calls of f give different values"
        wrong += [(reactor.variables[i], name) for i, a in enumerate(out) if not a.d == jacobian[i][j]]
    return wrong


def rows(module, reactor, seed):
    """All entries at once: J e against the derivative of f in one random direction e. For an ideal draw of e, a row with a wrong
    entry at x still agrees with probability 1/p exactly; that all wrong rows agree has probability at most 1/p. Returns the wrong
    rows, and the values of f."""
    kind = field(seed)
    x, e = ([kind.random() for _ in reactor.variables] for _ in range(2))
    value, jacobian = module.Evaluator(reactor, kind.of).f(x, True)
    out = module.Evaluator(reactor, dual(kind)).f([Dual(v, d) for v, d in zip(x, e)])
    assert all(a.v == b for a, b in zip(out, value)), "the two calls of f give different values"
    products = [sum((a * b for a, b in zip(row, e)), kind.of(Fraction(0))) for row in jacobian]
    return [n for n, a, b in zip(reactor.variables, out, products) if not a.d == b], [v.v for v in value]


def bound(differences, calls):
    """The size of the largest difference, and log2 of a bound for the probability that one run finds 0 for a difference that is not 0;
    the proposition of section 1.10. calls: the sizes of all arguments of exp and log."""
    pairs = len(calls) * (len(calls) - 1) // 2
    # + 1 for the random direction, see `rows`: fix one wrong entry as witness. Its difference has degree at most d and must not
    # vanish at x; then its row must not vanish at e, which has degree 1 in e. Together d + 1, for any number of wrong entries.
    degree, bits = max(a.n for a in differences) + 1, max(a.bn for a in differences)
    pair_degree = max(a.n for a in calls) + max(a.m for a in calls)
    pair_bits = max(a.bn for a in calls) + max(a.bm for a in calls) + 1
    # The point: degree/p. The prime: at most bits/127 primes above 2^127 divide a number that is at most 2^bits, and there are more
    # than 2^119 primes to draw from.
    chance = Fraction(degree + pairs * pair_degree, LOW) + Fraction(bits + pairs * pair_bits, 127 * 2**119)
    return dict(degree=degree, bits=bits, calls=len(calls), pair_degree=pair_degree, pair_bits=pair_bits, log2=log2(chance))


def miss(module, reactor):
    """`bound` for the entries of J minus the derivative of f."""
    kind = sizes()
    zero, x = kind.of(Fraction(0)), [kind.variable() for _ in reactor.variables]
    _, jacobian = module.Evaluator(reactor, kind.of).f(x, True)
    out = module.Evaluator(reactor, dual(kind)).f([Dual(v, zero) for v in x])  # a constant 0 has the size of a constant 1
    return bound([a.d - b for a, row in zip(out, jacobian) for b in row], kind.arguments)


def family_difference(module, reactor, kind, x):
    """The sum over all directions of what family.py says each adds to f, minus f. Errors that cancel in the sum stay unseen here:
    see `direction_differences`."""
    at = PRINTED.Evaluator(reactor, kind.of)
    total = [sum(column, kind.of(Fraction(0))) for column in zip(*module.columns(at, x))]
    value = at.f(x)
    assert len(total) == len(value)
    return [a - b for a, b in zip(total, value)]


def family_rows(module, reactor, seed):
    kind = field(seed)
    difference = family_difference(module, reactor, kind, [kind.random() for _ in reactor.variables])
    return [n for n, d in zip(reactor.variables, difference) if d.v]


def family_miss(module, reactor):
    kind = sizes()
    return bound(family_difference(module, reactor, kind, [kind.variable() for _ in reactor.variables]), kind.arguments)


def one_line(at, y):
    """A copy of the Evaluator `at` whose mechanism has the line y only. Species, thermo data and what is inert stay as they are."""
    alone = copy(at)
    alone.rates = [y]
    return alone


def direction_differences(module, reactor, kind, x):
    """For each direction of family.py its label (line, backward) and its column minus what f of reactor.py gives for it: f of the
    line alone, made one-way, for the forward direction; f of the line alone minus that for the backward one."""
    at = PRINTED.Evaluator(reactor, kind.of)
    expected = []
    for y in at.rates:
        forward = one_line(at, dict(y, thermal=False, reverse=None)).f(x)
        expected.append(((y["line"], False), forward))
        if y["thermal"] or y["reverse"]:
            expected.append(((y["line"], True), [a - b for a, b in zip(one_line(at, y).f(x), forward)]))
    found = [((line, backward), column) for (line, backward, *_), column in zip(module.directions(at, x), module.columns(at, x))]
    assert [label for label, _ in found] == [label for label, _ in expected]
    assert all(len(a) == len(b) == len(x) for (_, a), (_, b) in zip(found, expected))
    return [(label, [v - w for v, w in zip(a, b)]) for (label, a), (_, b) in zip(found, expected)]


def wrong_directions(module, reactor, seed):
    """The number of directions, and those whose column is wrong: {(line, backward): the wrong variables}."""
    kind = field(seed)
    found = direction_differences(module, reactor, kind, [kind.random() for _ in reactor.variables])
    wrong = [(label, [n for n, d in zip(reactor.variables, difference) if d.v]) for label, difference in found]
    return len(found), {label: names for label, names in wrong if names}


def direction_miss(module, reactor):
    kind = sizes()
    found = direction_differences(module, reactor, kind, [kind.variable() for _ in reactor.variables])
    return bound([d for _, difference in found for d in difference], kind.arguments)


# --- Modules and mechanisms ---

VIGN1 = PlainImports(HERE)


def load(name="reactor", *changes):
    """A module of experiments/vign1 from its text, each change (old, new) made at the one place where old stands."""
    text = (HERE / f"{name}.py").read_text()
    for old, new in changes:
        assert text.count(old) == 1, f"{old!r} stands {text.count(old)} times in {name}.py"
        text = text.replace(old, new)
    module = types.ModuleType(f"copy_of_{name}")
    module.__file__ = str(HERE / f"{name}.py")
    with VIGN1:
        exec(compile(text, module.__file__, "exec"), module.__dict__)
    return module


def load_family(*changes):
    module = load("family", *changes)
    module.D = PRINTED.D  # one class D for both, as `*` asks for it by name
    return module


PRINTED = load()
FAMILY = load_family()

# Branches that neither published mechanism takes. C stands on both sides of a line and reacts nowhere: it is inert, with an amount.
MADE_UP = """
A+B=B+B 1e13 0.5 3000
2A+M=D2+M 1e15 -1 100
D2/2.5/ C/0.3/ B/0/
3A=>D2+A 1e16 0 500
A+B+A=D2+B 1e16 -0.2 500
A+C=B+C 2e13 0 1000
B+C+M=A+C+M 3e12 0 700
C/4/
A+M=B+M 1e12 0 2000
REV/ 3e12 0.3 1500/
A/7/
DUPLICATE
B+B=D2 1e12 0 2000
REV/ 0 0 0/
A+M=>B+M 5e11 0 900
A/0/ B/0/ C/0/ D2/0/
DUPLICATE
A(+M)=B(+M) 1e13 0 4000
LOW/ 1e16 0.1 1000/
C/2/
A+A(+M)=D2(+M) 1e13 0.2 0
LOW/ 1e18 -1 200/
TROE/ 0.6 100 2000/
B+B(+M)=>D2(+M) 2e13 0.1 0
LOW/ 2e18 -1 300/
TROE/ 0.7 150 1500 4000/
"""


@cache
def made_up():
    def ranges(a6, a7, k):
        return [2.5 + k / 7, k * 1e-4, -k * 1e-8, k * 1e-12, -k * 1e-16, a6, a7], [2.5, 0, 0, 0, 0, a6, a7]

    thermo = thermo_text(A=("H   1", *ranges(100, 1, 1)), B=("H   1", *ranges(-20000, 2, 2)), C=("H   1", *ranges(-300, 3, 3)),
                         D2=("H   2", *ranges(-40000, 4, 4)))
    return PRINTED.Reactor(read_mechanism(mechanism_text(MADE_UP)), read_chemkin(thermo), Fraction(1100), 101325,
                           {"A": Fraction(2), "B": Fraction(1, 3), "C": Fraction(5)}, ["A", "D2"])


@cache
def case(name):
    return made_up() if name == "made up" else published(name)


def branches(reactor):
    """How many lines take which branch of f and _falloff; a count of 0 is a branch that is not taken."""
    n = Counter()
    for y in PRINTED.Evaluator(reactor, float).rates:
        third, troe = y["third"] is not None, y["troe"]
        form = "irreversible" if not (y["thermal"] or y["reverse"]) else "REV" if y["reverse"] else "equilibrium"
        n[form + (", falloff" if y["low"] else ", +M" if third else "")] += 1
        if y["low"]:
            n["Lindemann" if not troe else f"Troe {len(troe)}"] += 1
        n["dn = 0 in Kc"] += y["thermal"] and not y["kc"]
        n["[M] without a species"] += y["third"] == {}
        n["collider outside [M]"] += third and len(y["third"]) < len(reactor.names)
        both = set(y["left"]) & set(y["right"])
        n["active species on both sides, nu = 0"] += any(s in reactor.active and s not in y["nu"] for s in both)
        n["active species on both sides, nu not 0"] += any(s in y["nu"] for s in both)
        n["inert species on both sides"] += any(s in reactor.inert for s in both)
        n["inert species on both sides, amount not 0"] += any(s in reactor.inert and reactor.start[s] for s in both)
        for order in (1, 2, 3):
            n[f"order {order} in one species"] += order in [*y["left"].values(), *y["right"].values()]
    return n


THREE = "hydrogen", "methane, 1 atm", "made up"  # methane at 10 atm has the same lines

BRANCHES = {
    "irreversible": (0, 16, 2),
    "irreversible, +M": (0, 0, 1),
    "irreversible, falloff": (0, 0, 1),
    "REV": (15, 0, 0),
    "REV, +M": (4, 0, 1),
    "equilibrium": (0, 268, 3),
    "equilibrium, +M": (0, 12, 2),
    "equilibrium, falloff": (2, 29, 2),
    "Lindemann": (0, 3, 1),
    "Troe 3": (0, 0, 1),
    "Troe 4": (2, 26, 1),
    "dn = 0 in Kc": (0, 251, 4),
    "[M] without a species": (0, 0, 1),
    "collider outside [M]": (0, 3, 2),
    "active species on both sides, nu = 0": (0, 14, 1),
    "active species on both sides, nu not 0": (0, 2, 2),
    "inert species on both sides": (0, 2, 2),
    "inert species on both sides, amount not 0": (0, 0, 2),
    "order 1 in one species": (21, 325, 12),
    "order 2 in one species": (7, 24, 6),
    "order 3 in one species": (0, 0, 1),
}
# d, b, m, d' and b' of section 1.10 of the note, and a bound for log2 of the chance that one ideal random run misses a wrong entry.
MISS = {
    "hydrogen": (33829, 32835613, 202, 33, 31024, -96),
    "methane, 1 atm": (776397, 4094611386, 2352, 53, 289948, -86),
    "methane, 10 atm": (776397, 4094611386, 2352, 53, 289948, -86),
    "made up": (16586, 6311467, 106, 23, 8360, -100),
}
# The same for the directions one by one: d, b and m of this comparison, and the bounds that section 1.10 quotes. d' and b' are those of MISS.
SINGLE = {
    "hydrogen": (415, 397210, 291, -95),
    "methane, 1 atm": (645, 3572282, 3943, -84),
    "methane, 10 atm": (645, 3572282, 3943, -84),
    "made up": (259, 97148, 157, -99),
}

# --- Deliberate errors: each leaves f as it is and changes J only ---

ONE = 'rate = rate * D(c[n], {n: q(Fraction(1))})'
ERRORS = {
    "the sign of d ln Kc/dT": [('{"T": -(e * d)}', '{"T": e * d}')],
    "no derivative of [M] by a species that the rate has already": [("rate.d[n] + by_m * e if n in rate.d", "rate.d[n] if n in rate.d")],
    "the efficiency left out in the derivative of [M]": [("+ by_m * e if n in rate.d else by_m * e", "+ by_m if n in rate.d else by_m")],
    "no dn/T in d ln Kc/dT": [('d = d - q(y["kc"]) * i', "pass")],
    "h/(R T^2) without the R T of h = u + R T": [("-(self._u(n, t) + t) * i * i", "-self._u(n, t) * i * i")],
    "no slope of cv": [("bottom = bottom + sum((c[n] * self._cv_slope(n, t) for n in r.names), zero)", "pass")],
    "a factor 3 in the slope of cv is 2": [("a[3] * q(Fraction(3))", "a[3] * q(Fraction(2))")],
    "no cv omega in dT'/dT": [("top = top + sum((cv[n] * omega[n] for n in r.active), zero)", "pass")],
    "order 2 counted once": [("for _ in range(int(order)):", "for again in range(int(order)):"),
                             (ONE, "rate = rate * D(c[n], {} if again else {n: q(Fraction(1))})")],
    "no formation term of the base species": [("self.formation[b] * d - (", "zero - (")],
    "no share of the base species in ds/dc": [("slope[n] = -(u[n] - sum((", "slope[n] = -(u[n] - zero * sum((")],
    "0.67 in F, 0.76 in its derivative": [('x = lp + lf * q(Fraction("-0.67")) + q(Fraction("-0.4"))',
                                            'x = D((lp + lf * q(Fraction("-0.67")) + q(Fraction("-0.4"))).v, '
                                            '(lp + lf * q(Fraction("-0.76"))).d)')],
    "no T-derivative of k_0": [('low = D(value, {"T": value * slope}) * m', "low = D(value) * m")],
    "no T-derivative of exp(-T2/T) in Fcent": [("(td.inv() * q(-t2[0])).exp()", "(td.inv() * q(-t2[0])).exp().v")],
    "Lindemann as if k_0 [M] were small": [('        if not y["troe"]:\n            return k\n',
                                            '        if not y["troe"]:\n            return D(k.v, low.d)\n')],
    "no T-derivative of a REV rate": [('kr = D(value, {"T": value * slope})', "kr = D(value)")],
    "no derivative of [M] in a REV rate": [("kr if m is None else kr * m", "kr if m is None else kr * m.v")],
    "no E/(R T^2) in d ln k/dT": [("(k[1] + k[2] * i) * i", "k[1] * i")],
}
# The errors that not all three notice, with those that do. Every other error is noticed by hydrogen, methane and the made-up one.
NOTICED = {
    "Lindemann as if k_0 [M] were small": ("methane, 1 atm", "made up"),
    "no T-derivative of a REV rate": ("hydrogen", "made up"),
    "no derivative of [M] in a REV rate": ("hydrogen", "made up"),
}
FAMILY_ERRORS = {
    "no (p0/RT)^dn in Kc": [('ln_kc = ln_kc + q(y["kc"]) * (at.ln_c0 - ln_t)', "pass")],
    "net change of a base species left out of the heat": [("for n, v in nu.items()), zero)\n        out", "for n, v in nu.items() if n in at.r.free), zero)\n        out")],
}

# Errors in single directions. The last one moves the same amount from the backward to the forward direction of every reversible
# line, so the sum over the directions stays f.
SIGN = "{n: -v if backward else v for n, v in y[\"nu\"].items()}"
APPEND = f'            out.append((y["line"], backward, {SIGN}, rate))\n'
DIRECTION_ERRORS = {
    "the wrong sign of a backward direction": [(SIGN, 'dict(y["nu"])')],
    "one factor only for A + A": [("for _ in range(int(order)):", "for _ in range(1):")],
    "two opposite errors that cancel in the sum": [(APPEND, APPEND + """        if len(rates) == 2:
            *head, forward = out[-2]
            *tail, back = out[-1]
            out[-2:] = [(*head, forward + back), (*tail, back + back)]
""")],
}
DIRECTIONS = {"hydrogen": 42, "methane, 1 atm": 634, "methane, 10 atm": 634, "made up": 20}


# --- The tests ---

def test_the_numbers_know_nothing_about_exp_and_log():
    kind = field(0)
    a, b = kind.random(), kind.random()
    assert a.exp() == (a + b - b).exp() and a.log() == a.log()  # one value, one answer
    assert not (a + b).exp() == a.exp() * b.exp() and not a.log().exp() == a and not (a * b).log() == a.log() + b.log()
    assert LOW < kind.modulus < HIGH and kind.modulus != field(1).modulus
    zero = kind.of(Fraction(0))
    for refused in (lambda: PRINTED.inverse(zero), lambda: PRINTED.log(zero), lambda: 1 / zero, lambda: kind.of(Fraction(1, kind.modulus))):
        with pytest.raises((ArithmeticError, ValueError)):
            refused()


def test_the_dual_numbers():
    """(log(x) exp(x^2) - x) / x^3, differentiated by hand."""
    kind = field(0)
    v = kind.random()
    x = Dual(v, kind.of(Fraction(1)))
    out = (x.log() * (x * x).exp() - x) * (1 / (x * x * x))
    i, e = 1 / v, (v * v).exp()
    assert out.d == (i * e + v.log() * e * v * 2 - 1) * i * i * i - (v.log() * e - v) * i * i * i * i * 3


@needs_files
@pytest.mark.parametrize("name", ["hydrogen", "methane, 1 atm", "made up"])
def test_j_is_the_derivative_of_f_entry_by_entry(name):
    for seed in (1,) if name.startswith("methane") else (1, 2, 3):  # 10 s for methane
        assert entries(PRINTED, case(name), seed) == []


@needs_files
@pytest.mark.parametrize("name", [*CASES, "made up"])
def test_j_is_the_derivative_of_f_in_a_random_direction(name):
    for seed in (11, 12, 13):
        assert rows(PRINTED, case(name), seed)[0] == []


@needs_files
@pytest.mark.parametrize("name", MISS)
def test_chance_of_a_miss(name):
    found = miss(PRINTED, case(name))
    *sizes_of, log2_miss = MISS[name]
    assert [found[k] for k in ("degree", "bits", "calls", "pair_degree", "pair_bits")] == sizes_of and found["log2"] < log2_miss
    assert family_miss(FAMILY, case(name))["log2"] < log2_miss


@needs_files
def test_branches():
    found = [branches(case(name)) for name in THREE]
    assert {k: tuple(n[k] for n in found) for k in set().union(*found)} == BRANCHES
    assert branches(case("methane, 10 atm")) == found[1]


@needs_files
def test_a_wrong_derivative_is_noticed():
    good = {name: rows(PRINTED, case(name), 7)[1] for name in THREE}
    for error, changes in ERRORS.items():
        module = load("reactor", *changes)
        for name in THREE:
            wrong, value = rows(module, case(name), 7)
            assert value == good[name], error  # f is as it was
            assert bool(wrong) == (name in NOTICED.get(error, THREE)), (error, name)


@needs_files
@pytest.mark.parametrize("name", [*CASES, "made up"])
def test_the_directions_of_the_family_add_up_to_f(name):
    """family.py forms every rate again, with formulas of its own. It has no derivative."""
    for seed in (1, 2, 3):
        assert family_rows(FAMILY, case(name), seed) == []


@needs_files
def test_a_wrong_direction_is_noticed():
    for error, changes in FAMILY_ERRORS.items():
        module = load_family(*changes)
        assert all(family_rows(module, case(name), 7) for name in THREE), error


@needs_files
@pytest.mark.parametrize("name", DIRECTIONS)
def test_each_direction_of_the_family_alone(name):
    for seed in (1, 2, 3):
        assert wrong_directions(FAMILY, case(name), seed) == (DIRECTIONS[name], {})


@needs_files
def test_a_wrong_single_direction_is_noticed():
    for error, changes in {**FAMILY_ERRORS, **DIRECTION_ERRORS}.items():
        module = load_family(*changes)
        for name in THREE:
            assert wrong_directions(module, case(name), 7)[1], (error, name)
            assert bool(family_rows(module, case(name), 7)) == ("cancel" not in error), (error, name)


@needs_files
def test_which_directions_are_noticed():
    """The errors hit the directions they should, T included, and no other."""
    reactor = case("hydrogen")
    rates = PRINTED.Evaluator(reactor, float).rates
    both = {(y["line"], b) for y in rates if y["thermal"] or y["reverse"] for b in (False, True)}
    sign, once, cancel = (wrong_directions(load_family(*c), reactor, 7)[1] for c in DIRECTION_ERRORS.values())
    assert set(sign) == {label for label in both if label[1]} and set(cancel) == both
    assert set(once) == {(y["line"], b) for y in rates for b, side in ((False, "left"), (True, "right"))
                         if (y["line"], b) in both and max(y[side].values()) > 1}
    assert all("T" in names for wrong in (sign, once, cancel) for names in wrong.values())


@needs_files
@pytest.mark.parametrize("name", MISS)
def test_chance_of_a_miss_for_single_directions(name):
    found = direction_miss(FAMILY, case(name))
    *sizes_of, log2_miss = SINGLE[name]
    assert [found[k] for k in ("degree", "bits", "calls")] == sizes_of
    assert (found["pair_degree"], found["pair_bits"]) == MISS[name][3:5]
    assert found["log2"] < log2_miss


def test_the_note_quotes_these_bounds():
    note = (HERE.parents[1] / "notes" / "ignition-model.md").read_text()
    quoted = re.findall(r"in one run is below 2\^(-\d+) for hydrogen, 2\^(-\d+) for methane and 2\^(-\d+) for the made-up mechanism", note)
    hydrogen, methane, other, made_up = (SINGLE[name][-1] for name in SINGLE)
    assert methane == other and quoted == [(str(hydrogen), str(methane), str(made_up))]


def main():
    print("every entry of J at one point: the wrong ones; chance of a miss for J, and for the sum over the directions of family.py")
    for name in (*CASES, "made up"):
        print(f"{name}: {entries(PRINTED, case(name), 1)}\n    {miss(PRINTED, case(name))}\n    {family_miss(FAMILY, case(name))}")
    print("\nnumber of wrong rows of J with a deliberate error:", "; ".join(THREE))
    for error, changes in ERRORS.items():
        print(f"{error}: {[len(rows(load('reactor', *changes), case(name), 7)[0]) for name in THREE]}")
    print("\nnumber of wrong sums with a deliberate error in family.py")
    for error, changes in FAMILY_ERRORS.items():
        print(f"{error}: {[len(family_rows(load_family(*changes), case(name), 7)) for name in THREE]}")
    print("\ndirections of family.py one by one: number, wrong ones, chance of a miss")
    for name in (*CASES, "made up"):
        print(f"{name}: {wrong_directions(FAMILY, case(name), 1)}\n    {direction_miss(FAMILY, case(name))}")
    print("\nnumber of wrong directions, and of wrong sums, with a deliberate error:", "; ".join(THREE))
    for error, changes in {**FAMILY_ERRORS, **DIRECTION_ERRORS}.items():
        module = load_family(*changes)
        print(f"{error}: {[(len(wrong_directions(module, case(n), 7)[1]), len(family_rows(module, case(n), 7))) for n in THREE]}")


if __name__ == "__main__":
    sys.exit(main())
