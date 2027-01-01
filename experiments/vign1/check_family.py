"""Checks a certificate for an ignition delay that holds for a family of mechanisms. Never imports the search.

    uv run python experiments/vign1/check_family.py CERTIFICATE.json MECHANISM THERMO

Claim: number the directions of the reactions, forward and backward apart. For every choice of constants theta_r in [1 - delta, 1 + delta],
one per direction, let each directional rate of the reactor model be multiplied by its theta_r. Then the temperature reaches T0 + rise, and
does so for the first time in [a, b], with the same a and b for all choices. The proof is in notes/ignition-family.md.

The certificate is that of check.py with one more entry, "delta", an exact decimal string. The conditions are those of check.py, but for

  3. w_i' > J_ii w_i + sum over j != i of |J_ij| w_j + |d_i| + delta G_i,
     G_i >= sum over the directions r of |F_r,i| |Q_r| on the box |x - p| <= w: gross rates, forward plus backward.

J and d belong to the mechanism as printed. With delta = 0 this is check.py: the same enclosures, the same comparisons, the same interval.
_check is a copy of the one there, so that check.py stays as it is and this file can be read alone; a test compares the two.

Trusted: this file, family.py, and what check.py trusts, with check.py itself.

Exit codes: 0 VERIFIED, 1 UNKNOWN, 2 wrong usage or a file that cannot be opened, 3 internal error."""
import argparse
import json
import sys
import time
from fractions import Fraction
from pathlib import Path

from chemcert.source import Source, imports, one_line, run, say

sys.path.insert(0, str(Path(__file__).parent))
with imports(__name__):
    from flint import arb, arb_poly, ctx

    from check import (COARSE, FAILURES, FINE, GUARD, Model, ball, check_form, check_tick, describe_inputs, dyadic, reactor_of, reason,
                       shifted, subinterval)
    from chemcert.check import Rejected, exact, require
    from chemcert.outward import above, below
    from family import gross


def size_of_family(certificate):
    delta = exact(certificate["delta"], "delta")
    require(0 <= delta < 1, "delta is not in [0, 1)")
    return delta


class FamilyModel(Model):
    def gross(self, values, w):
        """Upper bounds G of the gross rates on the box values +- w."""
        box = [v + arb(0, r) for v, r in zip(values, w)]
        ctx.prec = COARSE
        try:
            out = [v.upper() for v in gross(self.at, box)]
            require(all(v.is_finite() for v in out), "the gross rates are not bounded on the box")
            return out
        finally:
            ctx.prec = FINE


def check(certificate, mechanism, thermo):
    """The interval [a, b] in seconds, as Fractions. mechanism, thermo: each a Source. Raises Rejected."""
    try:
        check_form(certificate, "check_family.py")
        return _check(certificate, mechanism, thermo)
    except FAILURES as error:
        raise Rejected(f"{type(error).__name__}: {error}") from error


def _check(certificate, mechanism, thermo):
    problem = certificate["problem"]
    delta = size_of_family(certificate)
    model = FamilyModel(reactor_of(problem, mechanism, thermo))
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
            if delta > 0:
                defect = [(d + ball(delta) * g).upper() for d, g in zip(defect, model.gross(values, widest))]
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
        delta = size_of_family(certificate)
    except (Rejected, *FAILURES) as error:
        say(f"UNKNOWN: rejected, {reason(error)}")
        return 1
    problem = certificate["problem"]
    ends = below(a, '.13e'), above(b, '.13e')
    width = Fraction(ends[1]) - Fraction(ends[0])  # of the interval as printed, so not below that of [a, b]
    relative = f", relative at most {above(width / Fraction(ends[0]), '.2e')}" if a else ""
    # One text, printed when all of it exists: an error on the way must not leave a verdict on stdout. The texts of the certificate and the
    # names of the files go through one_line, so none of them can add a line that looks like a verdict.
    first = one_line(f"VERIFIED: from {problem['t0']} K, {problem['pressure']} Pa, {problem['moles']}, T first reaches T0 + {problem['rise']} K in")
    print(f"{first}\n  [{a.numerator}/{a.denominator}, {b.numerator}/{b.denominator}] s, which lies in\n  "
          f"[{ends[0]}, {ends[1]}] s, width at most {above(width, '.2e')} s{relative}\n"
          f"  for every mechanism that has the rate of each direction (forward and backward apart) multiplied by a constant of its own\n"
          f"  in [1 - delta, 1 + delta], delta = {one_line(certificate['delta'])} (exactly {delta})\n"
          f"  {len(certificate['pieces'])} pieces, {sum(len(p['w']) for p in certificate['pieces'])} subintervals, "
          f"{time.perf_counter() - begin:.1f} s\n{describe_inputs(*sources)}")
    return 0


if __name__ == "__main__":
    run(main)
