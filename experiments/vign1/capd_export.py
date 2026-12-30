"""Writes a reactor of notes/validated-ignition.md, section 1, as a C++ vector field for CAPD::DynSys. Untrusted.

    uv run python experiments/vign1/capd_export.py /tmp/model.h [--case {h2,gri30-c2,gri30}] [--scaled [--finer N]] [--shared] [--from-start] [--drop-underflow]

CAPD (https://github.com/CAPDGroup/CAPD) takes a function on `capd::autodiff::Node`. Its nodes hold constants as double, so only
exactly representable constants stand in the formulas. Every other number is a parameter of the map, and its value is a quotient of
two integers, each a sum of exact doubles, evaluated in interval arithmetic: it contains the printed decimal.

The formulas are written from section 1 of the note, not from reactor.py, and take another way where there is one: reduced pressure
and reverse constant as single exponentials. reactor.py is the comparison (tests/test_capd_export.py evaluates the C++ text itself).
The author of this file had read reactor.py before.

There are two ways to write the same function. The plain one follows the note. The one of --shared needs fewer products and
exponentials, which are what CAPD's time goes into (see `shared_body`).

Variables: T in K, then the free species in mol/cm3 divided by `sizes`. With --from-start the first is T - T0 instead. All other
variables start at 0, so this makes the first one small too for most of the way, and with it the rounding error of a sum
x + (change in one step), which in double precision is about 1e-12 K a step for T near 1500 K. Time in units of 2^-20 s, an exact number: CAPD's step control
has a smallest step of 2^-20 time units by default, and in seconds that is about one of our steps."""
import argparse
import dataclasses
import math
import re
from fractions import Fraction

R = Fraction("8.31446261815324")  # J/(mol K)
CALORIE = Fraction("4.184")
ATMOSPHERE = Fraction(101325)
TIME_UNIT = Fraction(1, 2**20)
BASE = "h2", "o2", "h2o"
CHUNK = 50  # bits


def doubles(n):
    """An integer as a list of doubles whose exact sum it is."""
    sign, n, out, shift = (-1 if n < 0 else 1), abs(n), [], 0
    while n:
        part = sign * ((n & (2**CHUNK - 1)) << shift)
        if part:
            value = float(part)
            assert int(value) == part
            out.append(value)
        n, shift = n >> CHUNK, shift + CHUNK
    return out or [0.0]


def quotient(q):
    q = Fraction(q)
    return "number<I>({%s}, {%s})" % tuple(", ".join(v.hex() for v in doubles(n)) for n in (q.numerator, q.denominator))


def representable(q):
    return q.denominator & (q.denominator - 1) == 0 and abs(q.numerator) < 2**53 and q.denominator < 2**200


class Text:
    """Statements of the vector field, and its parameters."""

    def __init__(self):
        self.lines, self.parameters, self.index = [], [], {}

    def number(self, q):
        """C++ text of an exact number: a literal if a double holds it, otherwise a parameter."""
        q = Fraction(q)
        if representable(q):
            return repr(float(q)) if q >= 0 else f"({float(q)!r})"
        return self.parameter(quotient(q))

    def parameter(self, text):
        if text not in self.index:
            self.index[text] = len(self.parameters)
            self.parameters.append(text)
        return f"p[{self.index[text]}]"

    def let(self, name, value):
        """value must contain a Node: a double does not become one by itself."""
        self.lines.append(f"Node {name} = {value};")
        return name

    def times(self, factor, name):
        return name if factor == 1 else f"{self.number(factor)}*{name}"

    def sum(self, terms):
        """Of (factor, name); the factors are exact and not 0."""
        out = ""
        for factor, name in terms:
            if factor:
                out += (" - " if factor < 0 else " + " if out else "") + self.times(abs(factor), name)
        return out.strip() or "0."

    def linear(self, terms):
        """The same with signed factors: one operation less where the first term is negative."""
        out = ""
        for factor, name in sorted(((Fraction(f), name) for f, name in terms if f), key=lambda term: term[0] == -1):
            if abs(factor) == 1:
                out += (" - " if factor < 0 else " + " if out else "") + name
            else:
                out += (" + " if out else "") + self.times(factor, name)
        return out.strip() or "0."

    def horner(self, coefficients):
        """Of T, the constant first."""
        *rest, last = coefficients
        out = self.number(last)
        for c in reversed(rest):
            out = f"({out}*T + {self.number(c)})"
        return out


def negligible(exponent):
    """exp(-exponent) is far below the smallest double, about exp(-745)."""
    return exponent > 10**4


def safe(name):
    """A species name as a part of a C++ name: CH2(S) becomes CH2_S_."""
    return re.sub(r"\W", "_", name)


def solve(matrix, right):
    """The exact solution of a square system, by elimination; right is one column."""
    rows = [[*map(Fraction, row), Fraction(v)] for row, v in zip(matrix, right)]
    for i in range(len(rows)):
        pivot = next((k for k in range(i, len(rows)) if rows[k][i]), None)
        if pivot is None:
            raise ValueError("the base species do not determine the elements")
        rows[i], rows[pivot] = rows[pivot], rows[i]
        rows[i] = [v / rows[i][i] for v in rows[i]]
        rows = [row if k == i else [v - row[i] * w for v, w in zip(row, rows[i])] for k, row in enumerate(rows)]
    return [row[-1] for row in rows]


def at(coefficients, t):
    return sum(c * t**k for k, c in enumerate(coefficients))


class Case:
    """The exact numbers of one reactor. All base species but the last are eliminated by the elements, the last by the energy:

    c_b = amount[b] - sum of share[b][n] c_n over the free species and the last base species."""

    def __init__(self, mechanism, thermo, t0, pressure, moles, base, rise, sizes):
        self.t0, *self.first, self.last = Fraction(t0), *base
        moles = {n: Fraction(v) for n, v in moles.items()}
        self.active = [n for n in mechanism.species if any(n in r.nu for r in mechanism.reactions)]
        self.free = [n for n in self.active if n not in base]
        self.inert = [n for n in moles if n not in self.active]
        self.names = self.active + self.inert
        self.sizes = {n: Fraction((sizes or {}).get(n, 1)) for n in self.free}
        if not set(base) <= set(self.active) or not all(representable(s) and s.numerator == 1 for s in self.sizes.values()):
            raise ValueError("a base species does not react, or a size is not a power of 2")
        if len({safe(n) for n in mechanism.species}) < len(mechanism.species):
            raise ValueError("two species with the same C++ name")
        if mechanism.energy_unit != "cal/mol":
            raise ValueError("energies in cal/mol are expected")
        density = Fraction(pressure) / (R * self.t0) / 10**6
        self.start = {n: v / sum(moles.values()) * density for n, v in moles.items()}
        if set(moles) & set(self.free):
            raise ValueError("the free species start at 0")

        self.nasa, self.low, self.high = {}, Fraction(0), Fraction(10**5)
        for n in self.names:
            s = thermo.species[n]
            upper = s.tmid.value <= self.t0
            self.nasa[n] = [a.value for a in (s.high if upper else s.low)]
            self.low = max(self.low, (s.tmid if upper else s.tlow).value)
            self.high = min(self.high, (s.thigh if upper else s.tmid).value)
        if not self.low <= self.t0 < self.t0 + rise < self.high:
            raise ValueError("the path leaves the range of the polynomials")

        elements = sorted({e for n in self.active for e, v in thermo.species[n].composition.items() if v})
        atoms = {n: [thermo.species[n].composition.get(e, 0) for e in elements] for n in self.active}
        if len(base) != len(elements) + 1:
            raise ValueError("need one base species more than elements")
        rows = range(len(elements))
        matrix = [[atoms[b][i] for b in self.first] for i in rows]
        self.amount = dict(zip(self.first, solve(matrix, [sum(self.start.get(n, 0) * atoms[n][i] for n in self.active) for i in rows])))
        self.others = [*self.free, self.last]
        columns = {n: solve(matrix, atoms[n]) for n in self.others}
        self.share = {b: {n: columns[n][i] for n in self.others} for i, b in enumerate(self.first)}
        self.energy = sum(v * at(self.u(n), self.t0) for n, v in self.start.items())

        # A species that no reaction changes and that is absent at the start stays absent: AR in CH2(S)+AR=CH2+AR
        self.reactions = [r for r in mechanism.reactions if all(n == "M" or n in self.names for n in (*r.left, *r.right))]
        for r in self.reactions:
            if (r.orders or r.falloff and (r.collider != "M" or r.reverse) or r.arrow == "=>" and r.reverse
                    or set(r.keywords) - {"LOW", "TROE"} or any(v != int(v) for v in (*r.left.values(), *r.right.values()))):
                raise ValueError(f"line {r.line}: this rate form is not supported")

    def u(self, n):  # u/R = h/R - T, coefficients of T^0 ... T^5
        a = self.nasa[n]
        return [a[5], a[0] - 1, *(a[k] / (k + 1) for k in range(1, 5))]

    def cv(self, n):  # cv/R
        a = self.nasa[n]
        return [a[0] - 1, *a[1:5]]

    def formation(self, polynomial, n):
        """Of u or cv, for the formation of n from the first base species."""
        return [v - sum(self.share[b][n] * polynomial(b)[k] for b in self.first) for k, v in enumerate(polynomial(n))]


def constants(k):
    return k.a.value, k.n.value, k.e.value * CALORIE / R


def arrhenius(text, a, n, e):
    exponent = text.sum([(n, "lT"), (-e, "iT")])
    return text.parameter(quotient(a)) if exponent == "0." else text.times(a, f"exp({exponent})")


def colliders(case, r):
    return [(r.efficiencies.get(s, Fraction(1)), f"c_{safe(s)}") for s in case.names]


def centre(case, text, data, j, drop_underflow):
    """TROE: lc, the logarithm of F_cent, and w, so that ln F = lc/(1 + w^2). Needs lp, the logarithm of the reduced pressure."""
    weight, t3, t1, *t2 = (Fraction(v) for v in data["TROE"].split())
    terms = [(1 - weight, f"exp({text.sum([(-1 / t3, 'T')])})", case.low / t3),
             (weight, f"exp({text.sum([(-1 / t1, 'T')])})", case.low / t1),
             *((Fraction(1), f"exp({text.sum([(-t, 'iT')])})", t / case.high) for t in t2)]
    kept = [(w, name) for w, name, least in terms if not (drop_underflow and negligible(least))]
    text.let(f"lc{j}", f"log({text.sum(kept)})")
    inverse_ln10 = text.parameter("I(1.)/log(I(10.))")
    text.let(f"lf{j}", f"{inverse_ln10}*lc{j}")
    text.let(f"z{j}", f"{inverse_ln10}*lp{j} - {text.number('0.4')} - {text.number('0.67')}*lf{j}")
    text.let(f"w{j}", f"z{j}/(0.75 - {text.number('1.27')}*lf{j} - {text.number('0.14')}*z{j})")


def plain_body(case, text, drop_underflow):
    """As in section 1 of the note, statement by statement. Returns sum u_n omega_n."""
    c = {n: f"c_{safe(n)}" for n in case.names}
    for n in case.names:
        text.let(f"u_{safe(n)}", text.horner(case.u(n)))
        text.let(f"v_{safe(n)}", text.horner(case.cv(n)))
    for b in case.first:
        text.let(f"r_{safe(b)}", text.sum([(case.amount[b], "1."), *((-case.share[b][m], c[m]) for m in case.free)]))
    last = safe(case.last)
    held = " - ".join([text.number(case.energy), *(f"{c[n]}*u_{safe(n)}" for n in case.free + case.inert),
                       *(f"r_{safe(b)}*u_{safe(b)}" for b in case.first)])
    text.let(f"c_{last}", f"({held})/"
             f"({text.sum([(1, f'u_{last}'), *((-case.share[b][case.last], f'u_{safe(b)}') for b in case.first)])})")
    for b in case.first:
        text.let(c[b], text.sum([(1, f"r_{safe(b)}"), (-case.share[b][case.last], f"c_{last}")]))

    def product(k, side):
        return "*".join([k, *(c[n] for n, v in side.items() if n != "M" for _ in range(int(v)))])

    gibbs = set()
    production = {n: [] for n in case.active}
    for j, r in enumerate(case.reactions):
        a, n, e = constants(r.forward)
        third = r.falloff or "M" in r.left
        text.let(f"f{j}", arrhenius(text, a, n, e))
        if third:
            text.let(f"m{j}", text.sum(colliders(case, r)))
        data = dict(zip(r.keywords, r.data))
        if r.falloff:
            a0, n0, e0 = (Fraction(v) for v in data["LOW"].split())
            text.let(f"pr{j}", f"{arrhenius(text, a0 / a, n0 - n, e0 * CALORIE / R - e)}*m{j}")  # reduced pressure k0 [M]/k_inf
            forward = f"f{j}*pr{j}/(1. + pr{j})"
            if "TROE" in data:
                text.let(f"lp{j}", f"log(pr{j})")
                centre(case, text, data, j, drop_underflow)
                forward += f"*exp(lc{j}/(1. + sqr(w{j})))"
            text.let(f"k{j}", forward)
        else:
            text.let(f"k{j}", f"f{j}*m{j}" if third else f"f{j}")
        net = product(f"k{j}", r.left)
        if r.reverse:
            text.let(f"b{j}", arrhenius(text, *constants(r.reverse)) + (f"*m{j}" if third else ""))
        elif r.arrow != "=>":
            for s in r.nu:
                if s not in gibbs:  # g/RT = h/RT - s/R
                    gibbs.add(s)
                    a = case.nasa[s]
                    text.let(f"g_{safe(s)}", f"{text.number(a[0])}*(1. - lT) + {text.number(a[5])}*iT + "
                             + text.horner([-a[6], *(-a[k] / (k * (k + 1)) for k in range(1, 5))]))
            change = sum(r.nu.values())  # 1/Kc = exp(sum nu g/RT) (R T/P)^change
            inverse = f"exp({text.sum([(v, f'g_{safe(s)}') for s, v in r.nu.items()])})"
            standard = ATMOSPHERE / R / 10**6
            for _ in range(abs(int(change))):
                inverse += f"*({text.number(1 / standard)}*T)" if change > 0 else f"*({text.number(standard)}*iT)"
            text.let(f"b{j}", f"k{j}*{inverse}")
        if r.arrow != "=>":
            net += f" - {product(f'b{j}', r.right)}"
        text.let(f"q{j}", net)
        for s, v in r.nu.items():
            production[s].append((v, f"q{j}"))
    for n in case.active:
        text.let(f"o_{safe(n)}", text.sum(production[n]))
    text.let("heat", " + ".join(f"{c[n]}*v_{safe(n)}" for n in case.names))
    return " + ".join(f"u_{safe(n)}*o_{safe(n)}" for n in case.active)


def shared_body(case, text, drop_underflow):
    """The same function with common terms computed once. Returns sum u_n omega_n.

    With mu_n = g_n/RT + ln(R T/P0) and a_n = c_n exp(mu_n), a reversible reaction has the net rate
        k exp(-sum of mu over the left side) (product of a over the left side - product of a over the right side),
    so it costs one exponential and one product, and the products of a serve many reactions. The energies are polynomials in T
    whose coefficients are linear in the concentrations: a few products with powers of T instead of several per species."""
    c = {n: f"c_{safe(n)}" for n in case.names}
    for k in range(2, 6):
        text.let(f"T{k}", {2: "sqr(T)", 4: "sqr(T2)"}.get(k, f"T{k - 1}*T"))

    def plus(terms, constant):
        return text.linear(terms) + (f" + {text.number(constant)}" if constant else "")

    def polynomial(name, rows, constant):
        """sum_k T^k (constant_k + sum of coefficients_k * species), with rows of (coefficients, species)."""
        for k, v in enumerate(constant):
            text.let(f"{name}{k}", plus([(row[k], species) for row, species in rows], v))
        return " + ".join(f"{name}{k}" + ("" if k == 0 else "*T" if k == 1 else f"*T{k}") for k in range(len(constant)))

    def held(p):
        """The part of sum c u or sum c cv that belongs to the inert species and to the constant amounts."""
        rows = [[v * w for w in p(n)] for n, v in (*((n, case.start[n]) for n in case.inert), *case.amount.items())]
        return [sum(column) for column in zip(*rows)]

    energy = [-v for v in held(case.u)]
    energy[0] += case.energy
    above = polynomial("e", [([-v for v in case.formation(case.u, n)], c[n]) for n in case.free], energy)
    constant, *rest = case.formation(case.u, case.last)
    below = plus([(v, "T" if k == 1 else f"T{k}") for k, v in enumerate(rest, 1)], constant)
    text.let(c[case.last], f"({above})/({below})")
    for b in case.first:
        text.let(c[b], plus([(-case.share[b][m], c[m]) for m in case.others], case.amount[b]))

    done, sums = set(), {}

    def mu(n):
        """Its name; the statement is written at the first use, as for the next function."""
        name = f"mu_{safe(n)}"
        if name not in done:
            done.add(name)
            a = case.nasa[n]
            shift = text.parameter(f"{quotient(a[0] - a[6])} + log({quotient(R * 10**6 / ATMOSPHERE)})")
            text.let(name, text.linear([(1 - a[0], "lT"), (a[5], "iT"), (-a[1] / 2, "T"),
                                        *((-a[k] / (k * (k + 1)), f"T{k}") for k in range(2, 5))]) + f" + {shift}")
        return name

    def activity(names):
        """The product of a over a sorted list."""
        name = "_".join(["a", *map(safe, names)])
        if name not in done:
            done.add(name)
            value = f"{c[names[0]]}*exp({mu(names[0])})" if len(names) == 1 else f"{activity(names[:-1])}*{activity(names[-1:])}"
            text.let(name, value)
        return name

    production = {n: [] for n in case.active}
    for j, r in enumerate(case.reactions):
        a, n, e = constants(r.forward)
        left, right = ({s: int(v) for s, v in side.items() if s != "M"} for side in (r.left, r.right))
        both = {s: min(v, right[s]) for s, v in left.items() if s in right}
        left, right = (sorted(s for s, v in side.items() for _ in range(v - both.get(s, 0))) for side in (left, right))
        exponent = [(n, "lT"), (-e, "iT"), *((-left.count(s), mu(s)) for s in sorted(set(left)))]
        data = dict(zip(r.keywords, r.data))
        divided = ""
        if r.falloff or "M" in r.left:
            total = text.linear(colliders(case, r))
            if total not in sums:
                sums[total] = text.let(f"lm{len(sums)}", f"log({total})")
            exponent.append((1, sums[total]))
        if r.falloff:
            a0, n0, e0 = (Fraction(v) for v in data["LOW"].split())
            ratio = text.parameter(f"log({quotient(a0 / a)})")
            text.let(f"lp{j}", text.linear([(1, sums[total]), (n0 - n, "lT"), (e - e0 * CALORIE / R, "iT")]) + f" + {ratio}")
            exponent[-1] = (1, f"lp{j}")
            divided = f"/(1. + exp(lp{j}))"
            if "TROE" in data:
                centre(case, text, data, j, drop_underflow)
                exponent.append((1, f"lc{j}/(1. + sqr(w{j}))"))
        factor = "".join(f"*{c[s]}" for s, v in both.items() for _ in range(v))
        forward = text.times(a, f"exp({text.linear(exponent)})") + divided
        if r.reverse:
            a, n, e = constants(r.reverse)
            exponent = [(n, "lT"), (-e, "iT"), *((-right.count(s), mu(s)) for s in sorted(set(right))),
                        *([(1, sums[total])] if "M" in r.left else [])]
            net = f"{forward}*{activity(left)}{factor} - {text.times(a, f'exp({text.linear(exponent)})')}*{activity(right)}{factor}"
        elif r.arrow == "=>":
            net = f"{forward}*{activity(left)}{factor}"
        else:
            net = f"{forward}*({activity(left)} - {activity(right)}){factor}"
        text.let(f"q{j}", net)
        for s, v in r.nu.items():
            production[s].append((v, f"q{j}"))
    for n in case.others:
        text.let(f"o_{safe(n)}", text.linear(production[n]))
    text.let("heat", polynomial("h", [(case.formation(case.cv, n), c[n]) for n in case.others], held(case.cv)))
    return polynomial("d", [(case.formation(case.u, n), f"o_{safe(n)}") for n in case.others], [0] * 6)


def export(mechanism, thermo, t0=1100, pressure=ATMOSPHERE, moles=None, base=BASE, rise=400, sizes=None, drop_underflow=False,
           shared=False, from_start=False):
    """The text of a header. The last base species is found from the energy. One range of each NASA polynomial must cover the path.

    drop_underflow leaves out the terms exp(-T/T***) and exp(-T**/T) of TROE where they are below exp(-10^4) at every T in question.
    Then the header is for another equation, though one that differs by less than any double can say. The reason: the enclosure of
    such a term in doubles is [0, 5e-324], and CAPD's recursion for its k-th Taylor coefficient multiplies that by (T'/T***)^k."""
    case = Case(mechanism, thermo, t0, pressure, moles or {"h2": 2, "o2": 1, "n2": "3.76"}, base, rise, sizes)
    text, free, sizes = Text(), case.free, case.sizes
    origin = float(case.t0) if from_start else 0.0
    assert origin == (case.t0 if from_start else 0)
    text.let("T", f"{origin!r} + x[0]" if from_start else "x[0]")
    text.let("iT", "1./T")
    text.let("lT", "log(T)")
    for i, n in enumerate(free):
        text.let(f"c_{safe(n)}", text.times(sizes[n], f"x[{i + 1}]"))
    for n in case.inert:
        text.let(f"c_{safe(n)}", text.parameter(quotient(case.start[n])))
    released = (shared_body if shared else plain_body)(case, text, drop_underflow)
    text.lines.append(f"out[0] = {text.number(-TIME_UNIT)}*({released})/heat;")
    for i, n in enumerate(free):
        text.lines.append(f"out[{i + 1}] = {text.number(TIME_UNIT / sizes[n])}*o_{safe(n)};")

    body = "\n".join("  " + line for line in text.lines)
    values = ",\n".join("    " + v for v in text.parameters)
    names = ", ".join(f'"{n}"' for n in ["T", *free])
    return f"""// Made by experiments/vign1/capd_export.py. Variables: {'T - T0' if from_start else 'T'}, {", ".join(free)}. Sizes: {", ".join(str(sizes[n]) for n in free)} mol/cm3.
// Time in units of 2^-20 s. TROE terms below exp(-10000): {"left out" if drop_underflow else "kept"}. Common terms: {"shared" if shared else "plain"}.
#include <initializer_list>
#include <vector>
namespace model {{
const int dimension = {len(free) + 1}, count = {len(text.parameters)};
const double start_temperature = {float(case.t0) - origin!r}, target = {float(case.t0 + rise) - origin!r}, origin = {origin!r};  // T = origin + x[0]
const char* const names[] = {{{names}}};
const double sizes[] = {{1.0, {", ".join(repr(float(sizes[n])) for n in free)}}};
template <class I> I number(std::initializer_list<double> top, std::initializer_list<double> bottom) {{
  I a(0.), b(0.);
  for (double v : top) a += I(v);
  for (double v : bottom) b += I(v);
  return a/b;
}}
template <class I> std::vector<I> parameters() {{
  return {{
{values}
  }};
}}
template <class Node> void field(Node, Node x[], int, Node out[], int, Node p[], int) {{
{body}
}}
}}
"""


# The powers of 2 nearest to the largest amount of each radical on the way to the target, for the run in rescaled variables
SIZES = {"h": 2.0**-20, "o": 2.0**-23, "oh": 2.0**-23, "ho2": 2.0**-30, "h2o2": 2.0**-34}


def inputs(case):
    """Mechanism, thermodynamic data and options of `export` for a case of the note. gri30-c2 is the one of scaling.py."""
    from chemcert.mechanism import read_mechanism
    from chemcert.reader import read_thermo, thermo_of
    from chemcert.source import Source
    from search import CACHE, H2_FILES
    if case == "h2":
        mechanism, thermo = (Source.read(path) for path in H2_FILES)
        return read_mechanism(mechanism.columns), thermo_of(thermo), {}
    mechanism = read_mechanism((CACHE / "grimech30.dat").read_text(encoding="latin-1"))
    thermo = read_thermo(CACHE / "thermo30.dat", skip_unreadable=True)
    base = ["CH4", "O2", "H2O", "N2", "CO2"]
    if case == "gri30-c2":
        base.remove("N2")
        atoms = {n: thermo.species[n].composition for n in mechanism.species}
        kept = [r for r in mechanism.reactions if not any(atoms[n].get("N") or atoms[n].get("C", 0) > 2 for n in r.nu)]
        mechanism = dataclasses.replace(mechanism, reactions=kept)
    return mechanism, thermo, dict(t0=1500, moles={"CH4": 1, "O2": 2, "N2": "7.52"}, base=base)


def sizes_of(case, finer=0):
    """For methane from a float solution: the largest amount of each species up to the target, rounded to a power of 2, over 2^finer.

    With finer = 10 an amount at its largest is about 1000 in its unit, near the 1500 to 1900 of T in K. That matters for the
    orthogonal frame of the enclosure, which weighs all variables alike.
    """
    if case == "h2":
        return {n: v / 2.0**finer for n, v in SIZES.items()}
    from scaling import case_reactor, trajectory
    reactor = case_reactor(case)
    largest = abs(trajectory(reactor).y).max(1)
    return {n: 2.0 ** (max(round(math.log2(v)), -59) - finer) for n, v in zip(reactor.free, largest[1:])}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("out")
    parser.add_argument("--case", choices=["h2", "gri30-c2", "gri30"], default="h2")
    parser.add_argument("--scaled", action="store_true")
    parser.add_argument("--finer", type=int, default=0, help="with --scaled: units smaller by this power of 2")
    parser.add_argument("--shared", action="store_true")
    parser.add_argument("--from-start", action="store_true", help="the first variable is T - T0")
    parser.add_argument("--drop-underflow", action="store_true")
    args = parser.parse_args()
    mechanism, thermo, options = inputs(args.case)
    text = export(mechanism, thermo, sizes=sizes_of(args.case, args.finer) if args.scaled else None, drop_underflow=args.drop_underflow,
                  shared=args.shared, from_start=args.from_start, **options)
    with open(args.out, "w") as file:
        file.write(text)


if __name__ == "__main__":
    main()
