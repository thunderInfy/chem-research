"""Writes the hydrogen reactor of notes/validated-ignition.md, section 1, as a C++ vector field for CAPD::DynSys. Untrusted.

    uv run python experiments/vign1/capd_export.py /tmp/model.h [--scaled] [--drop-underflow]

CAPD (https://github.com/CAPDGroup/CAPD) takes a function on `capd::autodiff::Node`. Its nodes hold constants as double, so only
exactly representable constants stand in the formulas. Every other number is a parameter of the map, and its value is a quotient of
two integers, each a sum of exact doubles, evaluated in interval arithmetic: it contains the printed decimal.

The formulas are written from section 1 of the note, not from reactor.py, and take another way where there is one: reduced pressure
and reverse constant as single exponentials, elimination by hand for the elements H and O. reactor.py is the comparison
(tests/test_capd_export.py evaluates the C++ text itself). The author of this file had read reactor.py before.

Variables: T in K, then the free species in mol/cm3 divided by `sizes`. Time in units of 2^-20 s, an exact number: CAPD's step control
has a smallest step of 2^-20 time units by default, and in seconds that is about one of our steps."""
import argparse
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
    return "number<I>({%s}, {%s})" % tuple(", ".join(v.hex() for v in doubles(n)) for n in (q.numerator, q.denominator))


def representable(q):
    return q.denominator & (q.denominator - 1) == 0 and abs(q.numerator) < 2**53 and q.denominator < 2**60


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


def export(mechanism, thermo, t0=1100, pressure=ATMOSPHERE, moles=None, rise=400, sizes=None, drop_underflow=False):
    """The text of a header, for a mechanism of H and O (with inert N2) and high-range NASA polynomials up to Tmid <= T0.

    drop_underflow leaves out the terms exp(-T/T***) and exp(-T**/T) of TROE where they are below exp(-10^4) at every T in question.
    Then the header is for another equation, though one that differs by less than any double can say. The reason: the enclosure of
    such a term in doubles is [0, 5e-324], and CAPD's recursion for its k-th Taylor coefficient multiplies that by (T'/T***)^k."""
    t0, pressure = Fraction(t0), Fraction(pressure)
    moles = {n: Fraction(v) for n, v in (moles or {"h2": 2, "o2": 1, "n2": "3.76"}).items()}
    text = Text()
    active = [n for n in mechanism.species if any(n in r.nu for r in mechanism.reactions)]
    free = [n for n in active if n not in BASE]
    inert = [n for n in moles if n not in active]
    sizes = {n: Fraction((sizes or {}).get(n, 1)) for n in free}
    if not set(BASE) <= set(active) or not all(representable(s) and s.numerator == 1 for s in sizes.values()):
        raise ValueError("not a hydrogen mechanism, or a size that is not a power of 2")
    if mechanism.energy_unit != "cal/mol":
        raise ValueError("energies in cal/mol are expected")
    kelvin = CALORIE / R
    density = pressure / (R * t0) / 10**6
    start = {n: v / sum(moles.values()) * density for n, v in moles.items()}
    if set(start) & set(free):
        raise ValueError("the free species start at 0")

    atoms, nasa, low, high = {}, {}, Fraction(0), Fraction(10**5)
    for n in active + inert:
        s = thermo.species[n]
        atoms[n] = [Fraction(s.composition.get(e, 0)) for e in ("H", "O")]
        if n in active and sum(s.composition.values()) != sum(atoms[n]):
            raise ValueError(f"{n} has other elements than H and O")
        upper = s.tmid.value <= t0
        nasa[n] = [a.value for a in (s.high if upper else s.low)]
        low, high = max(low, (s.tmid if upper else s.tlow).value), min(high, (s.thigh if upper else s.tmid).value)
    if atoms["h2"] != [2, 0] or atoms["o2"] != [0, 2] or atoms["h2o"] != [2, 1]:
        raise ValueError("unexpected compositions of h2, o2, h2o")
    if not low <= t0 < t0 + rise < high:
        raise ValueError("the path leaves the range of the polynomials")

    def energy(n):  # u/R = h/R - T, coefficients of T^0 ... T^5
        a = nasa[n]
        return [a[5], a[0] - 1, *(a[k] / (k + 1) for k in range(1, 5))]

    def at(coefficients, t):
        return sum(c * t**k for k, c in enumerate(coefficients))

    text.let("T", "x[0]")
    text.let("iT", "1./T")
    text.let("lT", "log(T)")
    for i, n in enumerate(free):
        text.let(f"c_{n}", text.times(sizes[n], f"x[{i + 1}]"))
    for n in inert:
        text.let(f"c_{n}", text.parameter(quotient(start[n])))
    for n in active + inert:
        text.let(f"u_{n}", text.horner(energy(n)))
        a = nasa[n]
        text.let(f"v_{n}", text.horner([a[0] - 1, *a[1:5]]))  # cv/R

    # atoms: 2 h2 + 2 h2o + ... and 2 o2 + h2o + ... are constant; energy gives h2o
    for e, n in enumerate(("h2", "o2")):
        total = sum(v * atoms[m][e] for m, v in start.items() if m in active)
        text.let(f"r_{n}", text.sum([(total / 2, "1."), *((-atoms[m][e] / 2, f"c_{m}") for m in free)]))
    all_energy = sum(v * at(energy(n), t0) for n, v in start.items())
    held = " - ".join([text.number(all_energy), *(f"c_{n}*u_{n}" for n in free + inert), "r_h2*u_h2", "r_o2*u_o2"])
    text.let("c_h2o", f"({held})/(u_h2o - u_h2 - 0.5*u_o2)")
    text.let("c_h2", "r_h2 - c_h2o")
    text.let("c_o2", "r_o2 - 0.5*c_h2o")

    def arrhenius(a, n, e):
        exponent = text.sum([(n, "lT"), (-e, "iT")])
        return text.parameter(quotient(a)) if exponent == "0." else text.times(a, f"exp({exponent})")

    def constants(k):
        return k.a.value, k.n.value, k.e.value * kelvin

    def product(k, side):
        return "*".join([k, *(f"c_{n}" for n, v in side.items() if n != "M" for _ in range(int(v)))])

    gibbs = set()
    production = {n: [] for n in active}
    for j, r in enumerate(mechanism.reactions):
        a, n, e = constants(r.forward)
        third = r.falloff or "M" in r.left
        if r.orders or r.falloff and (r.collider != "M" or r.reverse) or (r.arrow == "=>"):
            raise ValueError(f"line {r.line}: this rate form is not supported")
        text.let(f"f{j}", arrhenius(a, n, e))
        if third:
            text.let(f"m{j}", text.sum([(r.efficiencies.get(s, Fraction(1)), f"c_{s}") for s in active + inert]))
        data = dict(zip(r.keywords, r.data))
        if r.falloff:
            a0, n0, e0 = (Fraction(v) for v in data["LOW"].split())
            text.let(f"pr{j}", f"{arrhenius(a0 / a, n0 - n, e0 * kelvin - e)}*m{j}")  # reduced pressure k0 [M]/k_inf
            forward = f"f{j}*pr{j}/(1. + pr{j})"
            if "TROE" in data:
                weight, t3, t1, *t2 = (Fraction(v) for v in data["TROE"].split())
                terms = [(1 - weight, f"exp({text.sum([(-1 / t3, 'T')])})", low / t3),
                         (weight, f"exp({text.sum([(-1 / t1, 'T')])})", low / t1),
                         *((Fraction(1), f"exp({text.sum([(-t, 'iT')])})", t / high) for t in t2)]
                kept = [(w, name) for w, name, least in terms if not (drop_underflow and negligible(least))]
                text.let(f"lc{j}", f"log({text.sum(kept)})")
                inverse_ln10 = text.parameter("I(1.)/log(I(10.))")
                text.let(f"lf{j}", f"{inverse_ln10}*lc{j}")
                text.let(f"z{j}", f"{inverse_ln10}*log(pr{j}) - {text.number('0.4')} - {text.number('0.67')}*lf{j}")
                text.let(f"w{j}", f"z{j}/(0.75 - {text.number('1.27')}*lf{j} - {text.number('0.14')}*z{j})")
                forward += f"*exp(lc{j}/(1. + sqr(w{j})))"
            text.let(f"k{j}", forward)
        elif third:
            text.let(f"k{j}", f"f{j}*m{j}")
        else:
            text.let(f"k{j}", f"f{j}")
        if set(data) - {"LOW", "TROE"}:
            raise ValueError(f"line {r.line}: this rate form is not supported")
        if r.reverse:
            text.let(f"b{j}", arrhenius(*constants(r.reverse)) + (f"*m{j}" if third else ""))
        else:
            for s in r.nu:
                if s not in gibbs:  # g/RT = h/RT - s/R
                    gibbs.add(s)
                    a = nasa[s]
                    text.let(f"g_{s}", f"{text.number(a[0])}*(1. - lT) + {text.number(a[5])}*iT + "
                             + text.horner([-a[6], *(-a[k] / (k * (k + 1)) for k in range(1, 5))]))
            change = sum(r.nu.values())  # 1/Kc = exp(sum nu g/RT) (R T/P)^change
            inverse = f"exp({text.sum([(v, f'g_{s}') for s, v in r.nu.items()])})"
            standard = ATMOSPHERE / R / 10**6
            for _ in range(abs(int(change))):
                inverse += f"*({text.number(1 / standard)}*T)" if change > 0 else f"*({text.number(standard)}*iT)"
            text.let(f"b{j}", f"k{j}*{inverse}")
        text.let(f"q{j}", f"{product(f'k{j}', r.left)} - {product(f'b{j}', r.right)}")
        for s, v in r.nu.items():
            production[s].append((v, f"q{j}"))
    for n in active:
        text.let(f"o_{n}", text.sum(production[n]))
    text.let("heat", " + ".join(f"c_{n}*v_{n}" for n in active + inert))
    unit = text.number(TIME_UNIT)
    text.lines.append(f"out[0] = {text.number(-TIME_UNIT)}*({' + '.join(f'u_{n}*o_{n}' for n in active)})/heat;")
    for i, n in enumerate(free):
        text.lines.append(f"out[{i + 1}] = {unit if sizes[n] == 1 else text.number(TIME_UNIT / sizes[n])}*o_{n};")

    body = "\n".join("  " + line for line in text.lines)
    values = ",\n".join("    " + v for v in text.parameters)
    return f"""// Made by experiments/vign1/capd_export.py. Variables: T, {", ".join(free)}. Sizes: {", ".join(str(sizes[n]) for n in free)} mol/cm3.
// Time in units of 2^-20 s. TROE terms below exp(-10000): {"left out" if drop_underflow else "kept"}.
#include <initializer_list>
#include <vector>
namespace model {{
const int dimension = {len(free) + 1}, count = {len(text.parameters)};
const double start_temperature = {float(t0)!r}, target = {float(t0 + rise)!r};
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


def main():
    from chemcert.source import Source
    from search import H2_FILES
    from chemcert.mechanism import read_mechanism
    from chemcert.reader import thermo_of
    parser = argparse.ArgumentParser()
    parser.add_argument("out")
    parser.add_argument("--scaled", action="store_true")
    parser.add_argument("--drop-underflow", action="store_true")
    args = parser.parse_args()
    mechanism, thermo = (Source.read(path) for path in H2_FILES)
    text = export(read_mechanism(mechanism.columns), thermo_of(thermo), sizes=SIZES if args.scaled else None,
                  drop_underflow=args.drop_underflow)
    with open(args.out, "w") as file:
        file.write(text)


if __name__ == "__main__":
    main()
