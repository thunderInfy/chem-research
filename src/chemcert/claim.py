"""What the commands for claimed energies share: reading the fields of a claim, the units, and the decision between two intervals.

A claim is untrusted text: `parse`, `fields`, `number` and `choice` accept only what they know, and `shown` puts any value on one line. `decide`
compares two closed intervals of fractions. Used by energy_claim.py (crystals) and molecule_claim.py (He, Li+, H2, HeH+).
"""
import json
import re
from fractions import Fraction

from chemcert.outward import above, below

HARTREE_EV = "27.211386245981"  # CODATA 2022, https://physics.nist.gov/cgi-bin/cuu/Value?hrev, read 2026-12-29
UNITS = {"Ry": Fraction(1), "Ha": Fraction(1, 2), "eV": Fraction(HARTREE_EV) / 2}  # one Rydberg in this unit
DIGITS, EXPONENT = 50, 50
DECIMAL = re.compile(r"[+-]?([0-9]+)(?:\.([0-9]+))?(?:[eE]([+-]?[0-9]+))?")
RATIO = re.compile(r"[+-]?([0-9]+)/([0-9]+)")
VERIFIED, REFUTED, UNKNOWN = "VERIFIED", "REFUTED", "UNKNOWN"


class Unusable(ValueError):
    """The claim cannot be used as it is written. One line."""


class DifferentModel(Exception):
    """The claim is well formed, but its model is not one of ours."""


class Broken(Exception):
    """Something on our side is broken. One line."""


def require(condition, message):
    if not condition:
        raise Unusable(message)


def shown(x):
    """An untrusted value on one printable line."""
    try:
        text = ascii(x)
    except RecursionError:
        return "a value nested too deeply to print"
    return text if len(text) <= 80 else text[:77] + "..."


def number(text, where, ratio=False):
    """The text of a decimal number, or also of a ratio p/q, small enough to compute with."""
    require(isinstance(text, str), f"{where} must be a number in quotes, not {shown(text)}")
    kind = "a decimal number or a ratio p/q" if ratio else "a decimal number"
    match = DECIMAL.fullmatch(text) or (ratio and RATIO.fullmatch(text))
    require(match, f"{where} must be {kind}, not {shown(text)}")
    if match.re is RATIO:
        require(max(map(len, match.groups())) <= DIGITS, f"{where} has more than {DIGITS} digits above or below the line")
        require(int(match[2]), f"{where} has the denominator zero")
        return text
    require(len(match[1] + (match[2] or "")) <= DIGITS, f"{where} has more than {DIGITS} digits")
    exponent = match[3] or "0"
    require(len(exponent) <= 5 and abs(int(exponent)) <= EXPONENT, f"{where} has an exponent outside -{EXPONENT} ... {EXPONENT}")
    return text


def fields(x, names, where, optional=()):
    require(isinstance(x, dict), f"{where} must be an object with the fields {', '.join(names)}")
    for name in x:
        require(name in names or name in optional, f"{where} has the unknown field {shown(name)}")
    for name in names:
        require(name in x, f"{where} has no field {name!r}")
    return x


def choice(x, options, where):
    require(isinstance(x, str) and x in options, f"{where} must be {' or '.join(map(repr, options))}, not {shown(x)}")
    return x


def parse(text):
    """JSON, but a field given twice, NaN and Infinity are errors."""
    def pairs(items):
        seen = {}
        for name, value in items:
            require(name not in seen, f"the field {shown(name)} is given twice")
            seen[name] = value
        return seen

    def constant(name):
        raise Unusable(f"{name} is not a number")

    def integer(digits):
        require(len(digits) <= DIGITS, f"an integer has more than {DIGITS} digits")
        return int(digits)
    try:
        return json.loads(text, object_pairs_hook=pairs, parse_constant=constant, parse_int=integer)
    except json.JSONDecodeError as err:
        raise Unusable(f"not JSON: {err}") from None
    except RecursionError:
        raise Unusable("not usable JSON: nested too deeply") from None


def decide(ours, claimed):
    """Of two closed intervals. The exact energy is somewhere in ours."""
    if claimed[0] <= ours[0] and ours[1] <= claimed[1]:
        return VERIFIED
    if ours[1] < claimed[0] or claimed[1] < ours[0]:
        return REFUTED
    return UNKNOWN


def bounds(interval, spec):
    return f"[{below(interval[0], spec)}, {above(interval[1], spec)}]"
