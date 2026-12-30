"""Proves L <= E(Z) <= U for the ground state of two electrons and one fixed nucleus of charge Z.

    uv run python -m chemcert.twoel.he_check src/chemcert/twoel/certificates/he-2.json

This file is trusted; the certificate and the program that made it are not. The section numbers refer to the proof, in
notes/two-electron-helium.md. All numbers are rational (fmpq) until the last step, where log 2 and pi^2 become balls (arb).

s = r1 + r2, t = r2 - r1, u = r12. A trial function is f = F exp(-a s) with F a polynomial in s, t, u, even in t. A polynomial is
a dictionary {(i, j, k): coefficient of s^i t^j u^k}.
Exit code 0: PROVEN, with the interval. 1: UNKNOWN, no bound. 2: certificate refused, or wrong usage. 3: internal error,
see the last line on stderr. The interval is proven only if the code is 0 and the report is complete, down to its last line.
"""
import json
import re
import sys
from fractions import Fraction
from math import factorial
from chemcert.source import imports, one_line, run

with imports(__name__):                                       # a failure here is an internal error too
    from flint import arb, ctx, fmpq
    S2_T2 = {(2, 0, 0): fmpq(1), (0, 2, 0): fmpq(-1)}         # s^2 - t^2 = 4 r1 r2
    W = {(2, 0, 1): fmpq(1), (0, 2, 1): fmpq(-1)}             # u (s^2 - t^2), the volume element without 2 pi^2

MAX_BYTES, MAX_TERMS, MAX_DEGREE, MAX_LENGTH, MAX_Z = 1_000_000, 1000, 30, 200, 100
FORMAT = "two-electron-atom-1"
PREC, DIGITS = 1000, 9                                        # bits for log 2 and pi^2; decimals printed


class Refused(Exception):
    """The certificate is not of the required form."""


def total(*parts):
    """Sum of number * polynomial over the pairs (number, polynomial)."""
    out = {}
    for number, p in parts:
        for key, c in p.items():
            out[key] = out.get(key, fmpq(0)) + number * c
    return {key: c for key, c in out.items() if c != 0}


def times(p, q):
    out = {}
    for (i, j, k), c in p.items():
        for (l, m, n), d in q.items():
            out[i + l, j + m, k + n] = out.get((i + l, j + m, k + n), fmpq(0)) + c * d
    return {key: c for key, c in out.items() if c != 0}


def derivative(p, axis):
    return {key[:axis] + (key[axis] - 1,) + key[axis + 1:]: c * key[axis] for key, c in p.items() if key[axis]}

# ---- H f, section 2 ----
def hamiltonian(F, a, Z, repulsion=1):
    """The polynomial N with H f = N exp(-a s) / (u (s^2 - t^2)). Only tests change `repulsion`, the factor of 1/r12."""
    def ds(p):                                                # d/ds of p exp(-a s), without the exponential
        return total((1, derivative(p, 0)), (-a, p))

    fs, ft, fu = ds(F), derivative(F, 1), derivative(F, 2)
    second = total((1, ds(fs)), (1, derivative(ft, 1)), (1, derivative(fu, 2)))
    return total(
        (-1, times(W, second)),                               # -(f_ss + f_tt + f_uu)
        (-2, times(S2_T2, fu)),                               # -(2/u) f_u
        (-4, times({(1, 0, 1): 1}, fs)),                      # -4 s f_s / (s^2 - t^2)
        (4, times({(0, 1, 1): 1}, ft)),                       # +4 t f_t / (s^2 - t^2)
        (-2, times({(1, 0, 2): 1, (1, 2, 0): -1}, derivative(fs, 2))),   # -2 s (u^2-t^2) f_su / (u (s^2-t^2))
        (-2, times({(2, 1, 0): 1, (0, 1, 2): -1}, derivative(ft, 2))),   # -2 t (s^2-u^2) f_tu / (u (s^2-t^2))
        (-4 * Z, times({(1, 0, 1): 1}, F)),                   # -Z/r1 - Z/r2 = -4 Z s / (s^2 - t^2)
        (repulsion, times(S2_T2, F)))                         # +1/u

# ---- integrals over 0 <= t <= u <= s, section 3 ----
def regular_angle(j, k):
    """Integral of x^j y^k over 0 <= x <= y <= 1."""
    return fmpq(1, (j + 1) * (j + k + 2))


def singular_angle(j, k):
    """Integral of x^j y^(k-1) / (1 - x^2) over 0 <= x <= y <= 1, j even, as (c0, c1, c2) = c0 + c1 log 2 + c2 pi^2."""
    if j % 2 or j < 0 or k < 0:
        raise ArithmeticError("integral outside the proven cases")
    if k == 0:
        return -sum((fmpq(1, m * m) for m in range(1, j, 2)), fmpq(0)), fmpq(0), fmpq(1, 8)
    c0, c1 = sum((fmpq(1, j + 2 * q + 1) for q in range(k // 2)), fmpq(0)), fmpq(0)
    if k % 2:                                                 # plus the integral of x^m / (1 + x), m = j + k - 1 even
        c0 -= sum((fmpq((-1) ** (n + 1), n) for n in range(1, j + k)), fmpq(0))
        c1 = fmpq(1)
    return c0 / k, c1 / k, fmpq(0)


def regular(p, a):
    """Integral of p exp(-2 a s) ds dt du."""
    out = fmpq(0)
    for (i, j, k), c in p.items():
        n = i + j + k + 2
        out += c * factorial(n) / (2 * a) ** (n + 1) * regular_angle(j, k)
    return out


def singular(p, a):
    """Integral of p exp(-2 a s) / (u (s^2 - t^2)) ds dt du, as (c0, c1, c2)."""
    out = [fmpq(0)] * 3
    for (i, j, k), c in p.items():
        n = i + j + k - 1
        if n < 0:
            raise ArithmeticError("integral outside the proven cases")
        out = [x + c * factorial(n) / (2 * a) ** (n + 1) * y for x, y in zip(out, singular_angle(j, k))]
    return tuple(out)


def forms(F, a, Z, repulsion=1):
    """<f|f>, <f|Hf> (rational) and <Hf|Hf> (as (c0, c1, c2)), all divided by 2 pi^2."""
    N = hamiltonian(F, a, Z, repulsion)
    return regular(times(times(F, F), W), a), regular(times(F, N), a), singular(times(N, N), a)

# ---- the two bounds, sections 4 and 5 ----
def separator(Z):
    """rho: H has at most one eigenvalue below it, and no other spectrum."""
    return -fmpq(5, 8) * Z * Z


def ball(triple):
    return arb(triple[0]) + arb(triple[1]) * arb(2).log() + arb(triple[2]) * arb.pi() ** 2


def bounds(certificate):
    """(L, U) as (arb, fmpq), or None if the trial energy is not below rho."""
    Z, (F, a), (G, b) = certificate
    norm, energy, _ = forms(F, a, Z)
    norm_t, energy_t, square_t = forms(G, b, Z)
    if not (norm > 0 and norm_t > 0):
        raise ArithmeticError("norm not positive")            # cannot happen for a nonzero polynomial
    rho = separator(Z)
    gap = rho * norm_t - energy_t                             # <g|(rho - H)g>
    if not gap > 0:
        return None
    residual = (square_t[0] - 2 * rho * energy_t + rho * rho * norm_t, *square_t[1:])      # |(H - rho) g|^2
    with ctx.workprec(PREC):
        return arb(rho) - ball(residual) / arb(gap), energy / norm

# ---- the certificate ----
def rational(text, what):
    if type(text) is not str or not re.fullmatch(r"-?[0-9]+(/[0-9]+)?", text) or len(text) > MAX_LENGTH:
        raise Refused(f"{what}: must be a string like \"-3/7\" of at most {MAX_LENGTH} characters")
    top, _, bottom = text.partition("/")
    if int(bottom or 1) == 0:
        raise Refused(f"{what}: denominator zero")
    return fmpq(int(top), int(bottom or 1))


def fields(value, names, what):
    if type(value) is not dict or set(value) != set(names):
        raise Refused(f"{what}: must be an object with exactly the keys {', '.join(names)}")
    return [value[name] for name in names]


def trial(value, what):
    exponent, terms = fields(value, ("exponent", "terms"), what)
    a = rational(exponent, f"{what} exponent")
    if not a > 0:
        raise Refused(f"{what} exponent: must be positive")
    if type(terms) is not list or not 0 < len(terms) <= MAX_TERMS:
        raise Refused(f"{what} terms: must be a list of 1 to {MAX_TERMS} terms")
    F = {}
    for term in terms:
        if type(term) is not list or len(term) != 4 or any(type(n) is not int for n in term[:3]):
            raise Refused(f"{what}: a term must be [i, j, k, coefficient] with integers i, j, k")
        key = tuple(term[:3])
        if min(key) < 0 or sum(key) > MAX_DEGREE:
            raise Refused(f"{what}: powers must be at least 0 and add up to at most {MAX_DEGREE}")
        if key[1] % 2:
            raise Refused(f"{what}: the power of t must be even")
        if key in F:
            raise Refused(f"{what}: powers {list(key)} given twice")
        F[key] = rational(term[3], f"{what} coefficient")
    if all(c == 0 for c in F.values()):
        raise Refused(f"{what}: the trial function is zero")
    return F, a


def no_duplicates(pairs):
    if len({key for key, _ in pairs}) != len(pairs):
        raise Refused("a key is given twice")
    return dict(pairs)


def read(data):
    """(Z, (F, a), (G, b)) from the bytes of a certificate: F for the upper bound, G for the lower one."""
    if len(data) > MAX_BYTES:
        raise Refused(f"more than {MAX_BYTES} bytes")
    try:
        value = json.loads(data.decode("ascii"), object_pairs_hook=no_duplicates)
    except (ValueError, RecursionError) as error:
        raise Refused(f"not JSON: {error}") from None
    name, Z, upper, lower = fields(value, ("format", "Z", "upper", "temple"), "certificate")
    if name != FORMAT:
        raise Refused(f"format: must be {FORMAT}")
    if type(Z) is not int or not 1 <= Z <= MAX_Z:
        raise Refused(f"Z: must be an integer from 1 to {MAX_Z}")
    return Z, trial(upper, "upper"), trial(lower, "temple")

# ---- output ----
def decimal(x, up):
    """x (fmpq) rounded up or down to DIGITS decimals."""
    n = int((x * 10 ** DIGITS).ceil() if up else (x * 10 ** DIGITS).floor())
    return f"{'-' if n < 0 else ''}{abs(n) // 10 ** DIGITS}.{abs(n) % 10 ** DIGITS:0{DIGITS}d}"


def below(x):
    """A rational number that is at most every number in the ball x."""
    if not x.is_finite():
        raise ArithmeticError("no finite enclosure")
    middle, radius, exponent = map(int, x.mid_rad_10exp(DIGITS + 20))
    return (middle - radius) * fmpq(10) ** exponent


def interval(certificate):
    """The proven (L, U) as printed: Fractions with DIGITS decimals, rounded outwards. None if nothing is proven."""
    result = bounds(certificate)
    return result and (Fraction(decimal(below(result[0]), False)), Fraction(decimal(result[1], True)))


def report(arguments):
    """(exit code, text). Prints nothing, so that no verdict appears before every number is formatted."""
    if len(arguments) != 1:
        return 2, "usage: he_check.py CERTIFICATE"
    try:
        with open(arguments[0], "rb") as file:
            certificate = read(file.read(MAX_BYTES + 1))
    except (Refused, OSError) as error:
        return 2, one_line(f"REFUSED: {error}")
    Z, result = certificate[0], interval(certificate)
    if result is None:
        return 1, f"UNKNOWN: Z = {Z}: the trial energy is not below rho = -5 Z^2/8, so Temple's inequality does not apply"
    L, U, ion = *(fmpq(x.numerator, x.denominator) for x in result), -fmpq(Z * Z, 2)
    return 0, f"""PROVEN, Z = {Z}, in hartree, rounded outwards:
  ground state energy  {decimal(L, False)} <= E <= {decimal(U, True)}
  ionisation energy    {decimal(ion - U, False)} <= I <= {decimal(ion - L, True)}      (I = -Z^2/2 - E)
Assumptions: two electrons, one point nucleus that does not move, Coulomb forces, no relativity, no radiation;
the proof in notes/two-electron-helium.md; this program, Python and python-flint (FLINT) are correct."""


def main(arguments):
    code, text = report(arguments)
    print(text)
    return code


if __name__ == "__main__":
    run(lambda: main(sys.argv[1:]))
