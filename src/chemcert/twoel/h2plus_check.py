"""Checks a certificate for the lowest even and the lowest odd level of H2+, in rational arithmetic. Trusted; no package but ours.

    h = -Laplace/2 - 1/rA - 1/rB,   nuclei A and B fixed at the rational distance R, no nuclear repulsion, hartree and bohr

    uv run python -m chemcert.twoel.h2plus_check src/chemcert/twoel/certificates/h2plus-R1.4.json

The proof is in notes/h2plus-exact.md; its steps have the numbers used here.
Coordinates: xi = (rA + rB)/R = 1 + t, y = (rA - rB)/R, D = xi^2 - y^2. Inversion changes the sign of y only.
The trial function is f = exp(-a t) p(t, y). A polynomial is a dict {(power of t, power of y): Fraction}.

Certificate: {"format": "h2plus-1", "R": "7/5", "even": LEVEL, "odd": LEVEL} with
LEVEL = {"exponent": "11/10", "terms": [[i, j, c], ...]} for p = sum of c t^i y^j, c integer, j even in "even", odd in "odd".

Exit code 0: both levels enclosed. 1: UNKNOWN for at least one level. 2: certificate refused, or wrong usage.
3: internal error, see the last line on stderr; nothing proven."""
import json
import re
import sys
from fractions import Fraction
from math import factorial, floor, isqrt

from chemcert.source import imports, one_line, run

FORMAT = "h2plus-1"
SEPARATOR = Fraction(-1, 2)             # step 1: every level of one parity but the lowest is >= -1/2, for every R
MAX_BYTES, MAX_TERMS, MAX_POWER, MAX_COEFFICIENT = 10**6, 400, 60, 10**80
RATIONAL = re.compile(r"[1-9][0-9]{0,11}(/[1-9][0-9]{0,11})?")
ASSUMPTIONS = """Assumed: nuclei are fixed points, the electron is nonrelativistic, the interaction is Coulomb's.
Used as mathematics, proved in notes/h2plus-exact.md and not by this program: all levels of one parity but the lowest are
>= -1/2 (Liu, arXiv:2608.25760, Lemma 6), Temple's inequality, and the formulas for the integrals."""


class Refused(Exception):
    """The certificate is not of the form described above."""


# ---------------------------------------------------------------- reading

def need(condition, message):
    if not condition:
        raise Refused(message)


def unique(pairs):
    need(len({k for k, _ in pairs}) == len(pairs), "a key occurs twice")
    return dict(pairs)


def no_float(text):
    raise Refused(f"not an integer: {text[:40]}")


def rational(value, name):
    need(type(value) is str and RATIONAL.fullmatch(value), f'{name} must be a positive rational as a string, like "7/5", at most 12 digits each')
    return Fraction(value)


def keys(value, names, where):
    need(type(value) is dict and set(value) == set(names), f"{where} must have exactly the keys {', '.join(names)}")


def read_level(level, parity, name):
    keys(level, ("exponent", "terms"), name)
    a, terms, p = rational(level["exponent"], f"exponent of {name}"), level["terms"], {}
    need(type(terms) is list and 0 < len(terms) <= MAX_TERMS, f"{name}: terms must be a list of 1 to {MAX_TERMS} entries")
    for term in terms:
        need(type(term) is list and len(term) == 3 and all(type(x) is int for x in term), f"{name}: a term must be three integers")
        i, j, c = term
        need(0 <= i <= MAX_POWER and 0 <= j <= MAX_POWER and abs(c) <= MAX_COEFFICIENT, f"{name}: power or coefficient out of range")
        need(j % 2 == parity, f"{name}: power {j} of y has the wrong parity")
        need((i, j) not in p, f"{name}: the powers {i}, {j} occur twice")
        p[i, j] = Fraction(c)
    need(any(p.values()), f"{name}: the vector is zero")
    return a, p


def read(data):
    """bytes -> R, (a, p) of the even level, (a, p) of the odd level."""
    need(len(data) <= MAX_BYTES, f"more than {MAX_BYTES} bytes")
    try:
        cert = json.loads(data.decode("utf-8"), object_pairs_hook=unique, parse_float=no_float, parse_constant=no_float)
    except (ValueError, RecursionError) as error:
        raise Refused(f"not valid JSON: {error}") from None
    keys(cert, ("format", "R", "even", "odd"), "the certificate")
    need(cert["format"] == FORMAT, f"format must be {FORMAT}")
    return rational(cert["R"], "R"), read_level(cert["even"], 0, "even"), read_level(cert["odd"], 1, "odd")


# ---------------------------------------------------------------- polynomials

def add(*polynomials):
    out = {}
    for p in polynomials:
        for k, v in p.items():
            out[k] = out.get(k, 0) + v
    return {k: v for k, v in out.items() if v}


def mul(p, q):
    out = {}
    for (i, j), v in p.items():
        for (k, m), w in q.items():
            out[i + k, j + m] = out.get((i + k, j + m), 0) + v * w
    return out


def times(c, p):
    return {k: c * v for k, v in p.items()}


def d_dt(p, a):
    """Polynomial of the t-derivative of exp(-a t) p."""
    return add({(i - 1, j): i * v for (i, j), v in p.items() if i}, times(-a, p))


def d_dy(p):
    return {(i, j - 1): j * v for (i, j), v in p.items() if j}


with imports(__name__):                                         # a failure here is an internal error too
    ONE = Fraction(1)
    T, XI = {(1, 0): ONE}, {(0, 0): ONE, (1, 0): ONE}
    XI2_1 = {(1, 0): 2 * ONE, (2, 0): ONE}                      # xi^2 - 1
    Y2 = {(0, 0): ONE, (0, 2): -ONE}                            # 1 - y^2
    D = add(XI2_1, Y2)


def integral(p, a):
    """Integral of exp(-2 a t) p over t >= 0, 0 <= y <= 1."""
    return sum((v * factorial(i) / (2 * a) ** (i + 1) / (j + 1) for (i, j), v in p.items()), Fraction(0))


# ---------------------------------------------------------------- the bounds

def apply_h(p, a, R):
    """Step 2: the polynomial P with h f = exp(-a t) P / D."""
    laplace = add(d_dt(mul(XI2_1, d_dt(p, a)), a), d_dy(mul(Y2, d_dy(p))))      # Laplace f = 4/(R^2 D) exp(-a t) laplace
    return add(times(-2 / R**2, laplace), times(-4 / R, mul(XI, p)))            # 1/rA + 1/rB = 4 xi/(R D)


def split(q, parity):
    """Step 4: q = c y^parity + t B + (1 - y^2) G, checked as an identity."""
    c = sum((v for (i, _), v in q.items() if i == 0), Fraction(0))
    B = {(i - 1, j): v for (i, j), v in q.items() if i}
    G = {}
    for (i, j), v in q.items():
        for k in range(parity, j, 2) if i == 0 else ():                         # y^j - y^b = -(1 - y^2)(y^b + ... + y^(j-2))
            G[0, k] = G.get((0, k), 0) - v
    if add(q, times(-1, add({(0, parity): c}, mul(T, B), mul(Y2, G)))):
        raise ArithmeticError("the decomposition of the residual is not an identity")
    return c, B, G


def inverse_d(a):
    """Step 5: a rational >= pi^(3/2)/(8 sqrt(a)) >= integral of exp(-2 a t)/D. Uses pi < 22/7."""
    return Fraction(isqrt(floor(Fraction(22, 7) ** 3 / (64 * a) * 10**12)) + 1, 10**6)


def energy_and_variance(p, a, R, parity):
    """Steps 3 to 5: E = <f, h f>/<f, f> exactly, and an upper bound of |(h - E) f|^2/<f, f>."""
    hp, dp = apply_h(p, a, R), mul(D, p)
    norm = integral(mul(p, dp), a)                                              # the volume element is a constant times D
    energy = integral(mul(p, hp), a) / norm
    c, B, G = split(add(hp, times(-energy, dp)), parity)
    rest = integral(add(mul(T, mul(B, B)), times(2, mul(Y2, mul(G, G)))), a)
    return energy, (2 * c * c * inverse_d(a) + rest) / norm


def enclose(p, a, R, parity):
    """Step 6: (lower, upper) bound of the lowest level of this parity, or None if the energy is not below the separator."""
    energy, variance = energy_and_variance(p, a, R, parity)
    if energy >= SEPARATOR:
        return None
    return energy - variance / (SEPARATOR - energy), energy


def shifts(R, even, odd):
    """Step 7: e0 and rho for H2 from the lower ends g of `even` and o of `odd`; None where a bound is missing. Each is a true lower bound,
    not always the largest that follows: the odd level is not below the even one, so max(o, g) could replace o in rho."""
    e0 = 2 * even[0] + 1 / R if even else None
    rho = 1 / R + min(even[0] + SEPARATOR, 2 * odd[0]) if even and odd else None
    return e0, rho


def down(x, digits):
    """x rounded down to a decimal number, as text."""
    n = floor(x * 10**digits)
    return f"{'-' if n < 0 else ''}{abs(n) // 10**digits}.{abs(n) % 10**digits:0{digits}d}"


def up(x, digits):
    text = down(-x, digits)
    return text[1:] if text[0] == "-" else "-" + text


def intervals(certificate):
    """The proven (lower, upper) of the lowest even and of the lowest odd level, exact Fractions; None for a level without a proof."""
    R, *levels = certificate
    return [enclose(p, a, R, parity) for parity, (a, p) in enumerate(levels)]


def report(arguments):
    """(exit code, text). Prints nothing, so that no bound appears before every number is computed and formatted."""
    if len(arguments) != 1:
        return 2, "usage: h2plus_check.py CERTIFICATE"
    try:
        with open(arguments[0], "rb") as file:
            certificate = read(file.read(MAX_BYTES + 1))
    except (Refused, OSError) as error:
        return 2, one_line(f"REFUSED: {error}")
    R, bounds = certificate[0], intervals(certificate)
    rows = [f"H2+ at R = {R} bohr, electronic energy without 1/R, hartree"]
    for name, bound in zip(("even", "odd"), bounds):
        rows.append(f"{down(bound[0], 14)} <= lowest {name} level <= {up(bound[1], 14)}" if bound else
                    f"lowest {name} level: UNKNOWN, the energy of the vector is not below {SEPARATOR}")
    for name, value in zip(("e0", "rho"), shifts(R, *bounds)):
        rows.append(f"{name}: any number <= {down(value, 10)} is allowed" if value is not None else f"{name}: UNKNOWN")
    return 0 if all(bounds) else 1, "\n".join([*rows, ASSUMPTIONS])


def main(arguments):
    code, text = report(arguments)
    print(text)
    return code


if __name__ == "__main__":
    run(lambda: main(sys.argv[1:]))
