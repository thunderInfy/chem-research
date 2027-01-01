"""Checks a certificate for an ignition delay. Imports the reactor model and the file readers, never the search.

    uv run python experiments/vign1/check.py CERTIFICATE.json MECHANISM THERMO

Claim: for the mechanism and thermo files with the given SHA-256, read as printed, the reactor model of reactor.py and the
initial state in the certificate, the temperature reaches T0 + rise (rise > 0), and does so for the first time in [a, b].
If the problem has the entry leave_out, the claim is about the mechanism without the reactions which that rule names (`kept`), and the
program says so and prints them. Without the entry it is about all reactions of the file.

The certificate is a chain of polynomials p(t), piece after piece from t = 0, and positive piecewise linear bounds w(t), one per
variable. Checked, with J = df/dx and d = p' - f(p), on every subinterval (J comes from formulas in reactor.py; how we know that they are
the derivative of f is in notes/ignition-model.md, section 1.10):

  1. at t = 0 and at every joint, w after >= w before + |jump of p|;
  2. on the box |x - p| <= w the temperature stays in the NASA range of every declared species and f and J are defined;
  3. w_i' > J_ii w_i + sum over j != i of |J_ij| w_j + |d_i|, with J enclosed over the box and d over the subinterval.

Before that, reactor.py tests in exact fractions that the heat capacity of the gas at the start is positive.

Then |x_i - p_i| <= w_i as far as the pieces go (notes/validated-ignition.md, section 2). With it, T < T0 + rise is checked on
[0, a] if a > 0, and T > T0 + rise at b.

Each file is read once, and its hash, what is checked and what is printed come from the same bytes (chemcert.source). So nothing is
assumed about the files staying as they are during the run.

Trusted: this file, reactor.py, chemcert.mechanism, chemcert.reader, chemcert.source, chemcert.outward (for the printed decimals), some
helpers and constants of chemcert.check and chemcert.balance_check, Python, python-flint.

Exit codes: 0 VERIFIED, 1 UNKNOWN, 2 wrong usage or a file that cannot be opened, 3 internal error."""
import argparse
import dataclasses
import json
import sys
import time
from fractions import Fraction
from pathlib import Path

from chemcert.source import Source, imports, one_line, run, say

sys.path.insert(0, str(Path(__file__).parent))
with imports(__name__):
    from flint import arb, arb_poly, arb_series, ctx, fmpq

    from chemcert.balance_check import CALORIE, GAS_CONSTANT, STANDARD_PRESSURE
    from chemcert.check import Rejected, exact, require
    from chemcert.mechanism import read_mechanism
    from chemcert.outward import above, below
    from chemcert.reader import thermo_of
    from reactor import Reactor, cards

FINE, COARSE = 160, 64  # bits: for the defect, for the Jacobian over the box
GUARD = 40  # w is given in units 2^GUARD times finer than p
# Limits for integers that become exponents, so that a forged one cannot fill the memory. Certificates have tick = 100, a time unit of
# 1e-30 s, and exponents of 141 to 203. Even 2^-1000 s is a float (place() in check_frame.py divides by 2^tick), and 2^-10000 is far
# below anything the 160 bits of the arithmetic can tell from 0 beside another term.
LARGEST_TICK, LARGEST_EXPONENT = 1000, 10_000
# What reading or checking a malformed or oversized certificate can raise: then there is no verdict.
FAILURES = (ArithmeticError, KeyError, TypeError, ValueError, IndexError, AttributeError, MemoryError, RecursionError)


# What each program reads: entries of the certificate, entries of each of its pieces. Those that read more stand first.
ENTRIES = {"check_frame.py": ("problem tick order e size floor tube aim a b pieces frames".split(), "length p cuts".split()),
           "check_family.py": ("problem tick order a b pieces delta".split(), "length p e w".split()),
           "check.py": ("problem tick order a b pieces".split(), "length p e w".split())}


def absent(certificate, program):
    """The entries that `program` reads and that are not there: of the certificate, and of any of its pieces."""
    top, inside = ENTRIES[program]
    pieces = certificate.get("pieces", [])
    return [k for k in top if k not in certificate], [k for k in inside if any(k not in piece for piece in pieces)]


def check_form(certificate, program):
    """Refuses what is not a certificate for `program`, and says which program it fits. Only the names of the entries are looked at. One
    for check_family.py is one for check.py too, which then checks what it says for delta = 0."""
    wrong = f"this is not a certificate for {program}"
    require(type(certificate) is dict, f"{wrong}: it is not a JSON object")
    pieces = certificate.get("pieces", [])
    require(type(pieces) is list and all(type(piece) is dict for piece in pieces), f"{wrong}: its pieces are not a list of JSON objects")
    top, inside = absent(certificate, program)
    if top or inside:
        fits = [name for name in ENTRIES if not any(absent(certificate, name))]
        lacks = [f"{where} no {', '.join(map(repr, names))}" for where, names in (("it has", top), ("its pieces have", inside)) if names]
        raise Rejected(f"{wrong}: {' and '.join(lacks)}" + (f"; it has the form of one for {fits[0]}" if fits else ""))


def ball(x):
    x = Fraction(x)
    return arb(fmpq(x.numerator, x.denominator))


def dyadic(integer, exponent):
    """integer / 2^exponent, exact."""
    require(type(integer) is int and type(exponent) is int, "a number that is not an integer")
    require(abs(exponent) <= LARGEST_EXPONENT, "an exponent that is too large")
    return arb((integer, -exponent))


def check_tick(tick):
    require(type(tick) is int and 0 <= tick <= LARGEST_TICK, "tick")


def kept(problem, reactions, thermo):
    """The reactions that the problem is about: all, or with leave_out = {element: count, ...} those without a species of net change
    (so not a mere collider) that has at least `count` atoms of such an element."""
    if "leave_out" not in problem:
        return reactions.reactions
    rule = problem["leave_out"]
    require(type(rule) is dict and rule and all(type(v) is int and v > 0 for v in rule.values()), "leave_out is not {element: count > 0, ...}")
    data = cards(reactions, thermo)
    atoms = {n: data[n].composition for r in reactions.reactions for n in r.nu}
    require(all(any(e in a for a in atoms.values()) for e in rule), "leave_out has an element that no reacting species has")
    return tuple(r for r in reactions.reactions if not any(atoms[n].get(e, 0) >= v for n in r.nu for e, v in rule.items()))


def reactor_of(problem, mechanism, thermo):
    """mechanism, thermo: each a Source."""
    require(problem["mechanism"] == mechanism.sha256 and problem["thermo"] == thermo.sha256, "not the files of the certificate")
    t0, pressure, base = exact(problem["t0"], "t0"), exact(problem["pressure"], "pressure"), problem["base"]
    moles = {n: exact(v, f"the amount of {n}") for n, v in problem["moles"].items()}
    require(t0 > 0 and pressure > 0, "t0 or pressure is not positive")
    require(all(v >= 0 for v in moles.values()) and any(moles.values()), "a negative amount, or no amounts")
    require(type(base) is list and len(set(base)) == len(base), "base is not a list of different species")
    reactions = read_mechanism(mechanism.columns)
    require(not reactions.unread, "the mechanism file has lines that may belong to the reactions but were not read (outside every section, or "
            f"in THERMO): {', '.join(str(line) for line, _ in reactions.unread[:5])}{' ...' * (len(reactions.unread) > 5)}")
    require(not reactions.thermo_lines or mechanism.sha256 == thermo.sha256, "the mechanism file has data in its THERMO section, which may be meant "
            "to replace those of the thermo file, and we do not use them: take them out, or give this file as the thermo file too")
    data = thermo_of(thermo)
    return Reactor(dataclasses.replace(reactions, reactions=kept(problem, reactions, data)), data, t0, pressure, moles, base)


def check_temperature(model, t):
    require(t > model.t_low and t < model.t_high, f"the temperature may leave the NASA range {getattr(model, 'range', '')}".rstrip())


class Model:
    """The enclosures that one subinterval needs. The search uses them too, to make bounds that will pass."""

    def __init__(self, reactor):
        ctx.prec = FINE
        self.reactor, self.at = reactor, reactor.at(ball)
        self.t_low, self.t_high, self.range = ball(reactor.t_low), ball(reactor.t_high), reactor.range
        self.start = [ball(reactor.t0), *(ball(reactor.start[n]) for n in reactor.free)]

    def values(self, local, half):
        """The polynomials over |s - middle| <= half; local are their expansions about the middle."""
        return [p(arb(0, half)) for p in local]

    def growth(self, values, w):
        """Upper bounds of J_ii and |J_ij| on the box values +- w, as a matrix."""
        box = [v + arb(0, r) for v, r in zip(values, w)]
        check_temperature(self, box[0])
        ctx.prec = COARSE
        try:
            f, jacobian = self.at.f(box, True)
            finite = all(v.is_finite() for row in (f, *jacobian) for v in row)
            require(finite, "f is not bounded on the box")
            return [[(v if i == j else abs(v)).upper() for j, v in enumerate(row)] for i, row in enumerate(jacobian)]
        finally:
            ctx.prec = FINE

    def defect(self, polynomials, local, middle, half, width, order):
        """Upper bounds of |p' - f(p)| for |s - middle| <= half, where t = width s: Taylor's theorem with `order` terms."""
        ctx.cap = order + 1
        near = self._series(local, width)
        everywhere = self._series([p(arb_poly([arb(middle, half), 1])) for p in polynomials], width)
        out = []
        for a, b in zip(near, everywhere):
            total, power = arb(0), arb(1)
            for k in range(order):
                total += abs(a[k]) * power
                power *= half
            out.append((total + abs(b[order]) * power).upper())
        return out

    def _series(self, polynomials, width):
        f = self.at.f([arb_series(p.coeffs()) for p in polynomials])
        out = [arb_series(p.derivative().coeffs()) / width - v for p, v in zip(polynomials, f)]
        require(all(v.prec == ctx.cap for v in out), "a series lost terms")  # flint returns 0 for a term it does not know
        return out


def shifted(polynomials, middle):
    return [p(arb_poly([middle, 1])) for p in polynomials]


def subinterval(j, parts):
    """Middle and half width of part j of [0, 1] in `parts` equal parts, a power of two, so both are exact."""
    return arb(2 * j + 1) / (2 * parts), arb(1) / (2 * parts)


def check(certificate, mechanism, thermo):
    """The interval [a, b] in seconds, as Fractions. mechanism, thermo: each a Source. Raises Rejected."""
    try:
        check_form(certificate, "check.py")
        return _check(certificate, mechanism, thermo)
    except FAILURES as error:
        raise Rejected(f"{type(error).__name__}: {error}") from error


def _check(certificate, mechanism, thermo):
    problem = certificate["problem"]
    model = Model(reactor_of(problem, mechanism, thermo))
    n, tick, order = len(model.start), certificate["tick"], certificate["order"]
    check_tick(tick)
    require(type(order) is int and 1 <= order <= 60, "order")
    a, b = certificate["a"], certificate["b"]
    require(type(a) is int and type(b) is int and 0 <= a <= b, "the interval [a, b]")
    rise = exact(problem["rise"], "rise")
    require(rise > 0, "rise is not positive: T0 + rise is reached at the start")  # with a = 0 nothing below would notice
    target = ball(Fraction(problem["t0"]) + rise)
    now, last, w_last, reached = 0, model.start, [arb(0)] * n, False
    for number, piece in enumerate(certificate["pieces"]):
        length, parts = piece["length"], len(piece["w"])
        require(type(length) is int and length > 0 and parts > 0 and parts & (parts - 1) == 0,
                f"piece {number}: length or parts")
        require(len(piece["p"]) == len(piece["e"]) == n, f"piece {number}: number of variables")
        width = dyadic(length, tick)
        polynomials = [arb_poly([dyadic(c, e) for c in row]) for row, e in zip(piece["p"], piece["e"])]
        w_last = [w + abs(p(arb(0)) - x) for w, p, x in zip(w_last, polynomials, last)]
        for j, pair in enumerate(piece["w"]):
            here = f"piece {number}, part {j}"
            require(len(pair) == 2 and all(len(row) == n for row in pair), f"{here}: number of bounds")
            left, right = [[dyadic(c, e + GUARD) for c, e in zip(row, piece["e"])] for row in pair]
            require(all(v > 0 for v in left + right), f"{here}: a bound that is not positive")
            require(all(v >= u for v, u in zip(left, w_last)), f"{here}: the bound does not cover the one before and the jump")
            widest = [u if u >= v else v for u, v in zip(left, right)]
            middle, half = subinterval(j, parts)
            local = shifted(polynomials, middle)
            values = model.values(local, half)
            matrix = model.growth(values, widest)
            defect = model.defect(polynomials, local, middle, half, width, order)
            for i in range(n):
                slope = (right[i] - left[i]) * parts / width
                for w in (left, right):  # the right-hand side is linear in t, so its largest value is at an end
                    require(slope > sum((m * v for m, v in zip(matrix[i], w)), defect[i]),
                            f"{here}: the bound of {model.reactor.variables[i]} grows too slowly")
            w_last = right
            # the temperature before a and at b; times in units of a tick / parts
            begin, end = now * parts + j * length, now * parts + (j + 1) * length
            if begin < a * parts:
                top = values[0]
                if local[0].derivative()(arb(0, half)) > 0:  # largest at the right end
                    stop = min(end, a * parts)
                    top = polynomials[0](ball(Fraction(stop - now * parts, length * parts)))
                require(top + widest[0] < target, f"{here}: T0 + rise may be reached before a")
            if begin <= b * parts <= end and not reached:
                at_b = polynomials[0](ball(Fraction(b - now, length)))
                require(at_b - widest[0] > target, "T0 + rise may not be reached at b")
                reached = True
        last = [p(arb(1)) for p in polynomials]
        now += length
    require(reached, "the pieces end before b")
    return Fraction(a, 2**tick), Fraction(b, 2**tick)


def reason(error):
    return str(error) if isinstance(error, Rejected) else f"{type(error).__name__}: {error}"


def describe_inputs(certificate, mechanism, thermo):
    """The model, the names, hashes and reader remarks of the three files, each a Source, and how much was read from the mechanism.
    Each of them stays on its line, also if a file name has a line break in it."""
    reactions, data, problem = read_mechanism(mechanism.columns), thermo_of(thermo), json.loads(certificate.text)["problem"]
    stay = {r.line for r in kept(problem, reactions, data)}
    out = [str(r.line) for r in reactions.reactions if r.line not in stay]
    return "\n".join(map(one_line, [
        *([f"  NOT THE WHOLE MECHANISM: {len(out)} reactions are left out and {len(stay)} stay. Left out is each reaction that changes the amount "
           f"of a species with at least {' or '.join(f'{v} {e}' for e, v in problem['leave_out'].items())} atoms.",
           f"  Left out, by line of the mechanism: {' '.join(out)}"] if "leave_out" in problem else []),
        "  Model: adiabatic, constant volume, ideal gas, mass-action kinetics; the files exactly as printed.",
        f"  Constants: R = {float(GAS_CONSTANT):.15g} J/(mol K), 1 cal = {float(CALORIE):.15g} J, "
        f"standard pressure {float(STANDARD_PRESSURE):.15g} Pa",
        *(f"  {name} {source.name}, SHA-256 {source.sha256}"
          for name, source in (("Certificate", certificate), ("Mechanism", mechanism), ("Thermo", thermo))),
        f"  Read from the mechanism: {len(reactions.species)} species, {len(reactions.reactions)} reactions (lines with '=')",
        *(f"  Reader: {remark}" for part in (reactions, data) for remark in part.remarks)]))


def main():
    parser = argparse.ArgumentParser()
    for name in ("certificate", "mechanism", "thermo"):
        parser.add_argument(name)
    args = parser.parse_args()
    begin = time.perf_counter()
    try:
        sources = [Source.read(path) for path in (args.certificate, args.mechanism, args.thermo)]
        certificate = json.loads(sources[0].text)
        a, b = check(certificate, *sources[1:])
    except (Rejected, *FAILURES) as error:
        say(f"UNKNOWN: rejected, {reason(error)}")
        return 1
    problem = certificate["problem"]
    ends = below(a, '.13e'), above(b, '.13e')
    width = Fraction(ends[1]) - Fraction(ends[0])  # of the interval as printed, so not below that of [a, b]
    relative = f", relative {above(width / Fraction(ends[0]), '.2e')}" if a else ""
    # One text, printed when all of it exists: an error on the way must not leave a verdict on stdout. The texts of the certificate and the
    # names of the files go through one_line, so none of them can add a line that looks like a verdict.
    first = one_line(f"VERIFIED: from {problem['t0']} K, {problem['pressure']} Pa, {problem['moles']}, T first reaches T0 + {problem['rise']} K in")
    print(f"{first}\n  [{a.numerator}/{a.denominator}, {b.numerator}/{b.denominator}] s, that is\n  "
          f"[{ends[0]}, {ends[1]}] s, width {above(width, '.2e')} s{relative}\n"
          f"  {len(certificate['pieces'])} pieces, {sum(len(p['w']) for p in certificate['pieces'])} subintervals, "
          f"{time.perf_counter() - begin:.1f} s\n{describe_inputs(*sources)}")
    return 0


if __name__ == "__main__":
    run(main)
