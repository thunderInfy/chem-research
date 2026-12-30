"""Falloff rate constants at a finite pressure, for the two checkers of the collision limit. Part of their trusted base.

A line with LOW, alone or with TROE or SRI, has k = kinf Pr/(1 + Pr) F with Pr = k0 [M]/kinf and x = log10 Pr:

  LOW alone  F = 1
  TROE       log10 F = L/(1 + y^2),  L = log10 Fcent,  y = (x + c)/(n - 0.14 (x + c)),  c = -0.4 - 0.67 L,  n = 0.75 - 1.27 L,
             Fcent = (1 - a) exp(-T/T***) + a exp(-T/T*) + exp(-T**/T), the last term only if a fourth number is printed
  SRI        F = d T^e B^(1/(1 + x^2)),  B = a exp(-b/T) + exp(-T/c),  with d = 1 and e = 0 if they are not printed

`Falloff.share` encloses k/kinf at one T and [M]. y has a pole at d = n - 0.14 (x + c) = 0, so we use 1/(1 + y^2) =
d^2/(d^2 + (x + c)^2). `Falloff.ceiling` bounds k at every [M] >= 0, by Proposition 1 of notes/falloff-pressure.md:
max(0, kinf) for LOW alone, max(0, kinf) max(1, Fcent) for TROE, max(0, kinf d) T^e max(1, B) for SRI.

A printed T** = 0 has two readings, a term exp(0) = 1 and no term. `share` encloses the values of both. `ceiling` takes the
term, which gives the larger bound. `positive` leaves it out, which is the harder case. Every function uses exact rationals
and balls. Where the formula has no value, or we cannot show that it has one, Undefined is raised."""
from fractions import Fraction

from flint import arb

from chemcert.balance_check import ball, log_ball
from chemcert.mechanism import parse_rate_number

COUNTS = {"LOW": (3,), "HIGH": (3,), "PLOG": (4,), "TROE": (3, 4), "SRI": (3, 5)}  # how many numbers a keyword takes
ATMOSPHERE = Fraction(101325)  # Pa
OTHER_FORM = "not one LOW line, alone or with one TROE or SRI line"
SIGNS = "k0/kinf is not positive"
NEGATIVE = "an efficiency is negative"
NO_TROE = "T*** or T* of TROE is 0, so Fcent is not defined"
NO_SRI = "c of SRI is 0"
NOT_POSITIVE = "Fcent of TROE or B of SRI is not positive"


class Unreadable(ValueError):
    """The numbers of an auxiliary line cannot be read. The text names the keyword and the token."""


class Undefined(ValueError):
    """The falloff formula has no value here, or we cannot show that it has one. The text says why."""


def values(key, text):
    """The numbers between the slashes after this keyword, separated by blanks and by nothing else."""
    found = []
    for token in text.split():
        try:
            found.append(parse_rate_number(token).value)
        except ValueError as err:
            raise Unreadable(f"{key}, {err}") from None
    if key in COUNTS and len(found) not in COUNTS[key]:
        raise Unreadable(f"{key}, expected {' or '.join(map(str, COUNTS[key]))} numbers, found {len(found)}")
    return found


def is_positive(function, a, b, depth=30):
    """True only if the function, evaluated on balls, is certainly positive on [a, b]."""
    if function(ball(a).union(ball(b))) > 0:
        return True
    middle = (a + b) / 2
    return depth > 0 and bool(function(ball(middle)) > 0) and all(
        is_positive(function, *half, depth - 1) for half in ((a, middle), (middle, b)))


def efficiency(r, gas):
    """How much one molecule of this gas counts in the [M] of this falloff line. Not printed means 1. A species in (+X) is
    the only one that counts."""
    return r.efficiencies.get(gas, Fraction(1)) if r.collider == "M" else Fraction(r.collider == gas)


def concentration(efficiency, pressure, t, gas_constant):
    """[M] in mol/cm3 in a pure ideal gas with this efficiency. pressure in atm. Exact."""
    return efficiency * pressure * ATMOSPHERE / (gas_constant * t) / 10**6


class Falloff:
    """The falloff data of one reaction line. k0 and kinf are those of the direction as written, also for the reverse."""

    def __init__(self, r, kelvin):
        """r: a chemcert.mechanism.RateLine. kelvin: E/R in K for one energy unit."""
        data = {key: values(key, text) for key, text in zip(r.keywords, r.data)}
        if len(data) != len(r.keywords) or "LOW" not in data or len(data) > 2 or not set(data) <= {"LOW", "TROE", "SRI"}:
            raise Undefined(OTHER_FORM)
        a, n, e = data["LOW"]
        if a * r.forward.a.value <= 0:
            raise Undefined(SIGNS)
        if any(value < 0 for value in r.efficiencies.values()):
            raise Undefined(NEGATIVE)
        self.low = a / r.forward.a.value, n - r.forward.n.value, (e - r.forward.e.value) * kelvin  # k0/kinf
        self.form = "TROE" if "TROE" in data else "SRI" if "SRI" in data else "LOW"
        self.scale, self.power = Fraction(1), Fraction(0)  # d and e of SRI
        terms, self.two_readings = [], False  # Fcent or B = sum w exp(u T + v/T)
        if self.form == "TROE":
            a, t3, t1, *t2 = data["TROE"]
            if not t3 or not t1:
                raise Undefined(NO_TROE)
            terms = [(1 - a, -1 / t3, 0), (a, -1 / t1, 0), *((1, 0, -x) for x in t2 if x)]
            self.two_readings = 0 in t2
        elif self.form == "SRI":
            a, b, c, *more = data["SRI"]
            if not c:
                raise Undefined(NO_SRI)
            terms = [(a, 0, -b), (1, -1 / c, 0)]
            self.scale, self.power = more or (self.scale, self.power)
        self.can_be_positive = r.forward.a.value * self.scale > 0
        self.terms = [tuple(ball(Fraction(x)) for x in term) for term in terms]

    def _centre(self, t):
        """Ball around Fcent or B, without a term for T** = 0."""
        return sum((w * (u * t + v / t).exp() for w, u, v in self.terms), arb(0))

    def positive(self, first, last):
        """True only if Fcent or B is certainly positive on [first, last], in both readings of T** = 0."""
        return self.form == "LOW" or is_positive(self._centre, first, last)

    def nowhere_positive(self, first, last):
        """True only if Fcent or B is certainly negative on [first, last], in the reading of T** = 0 without a term."""
        return self.form != "LOW" and is_positive(lambda t: -self._centre(t), first, last)

    def share(self, t, m):
        """Ball around k/kinf at T = t and [M] = m, both exact, m > 0. For T** = 0 it contains the values of both readings."""
        a, n, e = self.low
        point, log_t, ten = ball(t), log_ball(t), arb(10).log()
        log_pr = ball(a * m).log() + ball(n) * log_t - ball(e / t)
        part, x = 1 / (1 + (-log_pr).exp()), log_pr / ten
        if self.form == "LOW":
            return part
        centre = self._centre(point)
        if not centre > 0:
            raise Undefined(NOT_POSITIVE)
        if self.form == "SRI":
            return part * ball(self.scale) * (ball(self.power) * log_t + centre.log() / (1 + x**2)).exp()
        broad = broadening(x, centre)
        return part * (broad.union(broadening(x, centre + 1)) if self.two_readings else broad)

    def ceiling(self, a, b):
        """(c, e): k <= kinf c T^e at every T in [a, b] and every [M] >= 0, and kinf c >= 0. Holds only where `positive`
        does. c = 0 if k is never positive."""
        if not self.can_be_positive:
            return arb(0), Fraction(0)
        if self.form == "LOW":
            return arb(1), Fraction(0)
        middle, extra = ball((a + b) / 2), int(self.two_readings)
        t = ball(a).union(ball(b))
        slope = sum((w * (u - v / t**2) * (u * t + v / t).exp() for w, u, v in self.terms), arb(0))
        ends = [(self._centre(t) + extra).upper(), (self._centre(middle) + slope * (t - middle) + extra).upper()]
        top = arb(1) if any(end <= 1 for end in ends) else min(ends)
        return top * ball(self.scale), self.power


def broadening(x, centre):
    """F of TROE at x = log10 Pr. centre: Fcent, certainly positive."""
    log_f = centre.log() / arb(10).log()
    shifted = x - ball(Fraction("0.4")) - ball(Fraction("0.67")) * log_f
    d = ball(Fraction("0.75")) - ball(Fraction("1.27")) * log_f - ball(Fraction("0.14")) * shifted
    size = d**2 + shifted**2
    if not size > 0:
        raise Undefined("numerator and denominator of the TROE formula are both 0 as far as we can tell")
    return (centre.log() * d**2 / size).exp()
