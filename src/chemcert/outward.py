"""Numbers for reports, rounded so that a printed bound claims no more than the exact one: a lower bound down, an upper bound up.

`below` and `above` take a format like those of floats (".5g", ".2e", ".6f"; "#.5g" keeps trailing zeros) and give the same
digits and layout. The value is a Fraction, an integer, decimal text or a flint ball; of a ball they take the lower or
upper end. The rounding is exact, with no float before it. Only reports use this, no verdict depends on it.
"""
from fractions import Fraction

from flint import arb, ctx, fmpq


def below(x, spec):
    return _rounded(_end(x, arb.lower), spec, False)


def above(x, spec):
    return _rounded(_end(x, arb.upper), spec, True)


def exp(x):
    """A ball around exp(x)."""
    x = Fraction(x)
    with ctx.workprec(128):
        return arb(fmpq(x.numerator, x.denominator)).exp()


def _end(x, end):
    if not isinstance(x, arb):
        return Fraction(x) if not isinstance(x, fmpq) else Fraction(int(x.p), int(x.q))
    if not x.is_finite():
        raise ValueError(f"no finite bound: {x}")
    mantissa, exponent = end(x).man_exp()  # exact
    return Fraction(int(mantissa)) * Fraction(2)**int(exponent)


def _rounded(x, spec, up):
    digits, kind = int(spec[:-1].lstrip("#.")), spec[-1]
    places = digits  # after the decimal point
    if kind != "f" and x:
        places = digits - (kind == "g") - _exponent(abs(x))
    scaled = x * Fraction(10)**places
    count = -(-scaled // 1) if up else scaled // 1  # in units of the last digit
    if kind == "f":
        text = str(abs(count)).zfill(digits + 1)
        cut = len(text) - digits
        return "-" * (count < 0) + text[:cut] + "." * (digits > 0) + text[cut:]
    value = count / Fraction(10)**places
    text = format(float(value), spec)
    if Fraction(text) != value:  # more than 15 digits, or outside the range of floats
        raise ValueError(f"cannot print {spec} of this number exactly")
    return text


def _exponent(x):
    """The e with 10^e <= x < 10^(e+1), for x > 0."""
    e = len(str(x.numerator)) - len(str(x.denominator))
    return e if x >= Fraction(10)**e else e - 1
