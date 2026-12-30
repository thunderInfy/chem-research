"""Checks a certificate for the two lowest levels g <= g2 of one electron and two nuclei, HeH2+ for example, in rational arithmetic.
Trusted, with the parts of h2plus_check.py imported below; no package but ours.

    h = -Laplace/2 - ZA/rA - ZB/rB,   nuclei A and B fixed at the rational distance R, no nuclear repulsion, hartree and bohr

    uv run python -m chemcert.twoel.heh2plus_check src/chemcert/twoel/certificates/heh2plus-R1.46.json

The proof is in notes/heh2plus-exact.md; its steps have the numbers used here.
Coordinates: xi = (rA + rB)/R = 1 + t, y = (rA - rB)/R, D = xi^2 - y^2; t >= 0, -1 <= y <= 1.
The two trial functions are f = exp(-a t) p(t, y), with the same a. A polynomial is a dict {(power of t, power of y): Fraction}, a
symmetric 2x2 matrix a tuple (entry 11, entry 12, entry 22).

Certificate: {"format": "heh2plus-1", "ZA": "2", "ZB": "1", "R": "73/50", "exponent": "8/5", "vectors": [TERMS, TERMS]} with
TERMS = [[i, j, c], ...] for p = sum of c t^i y^j, c integer. It holds no bound and no hypothesis: both are computed here.

Exit code 0: both levels enclosed. 1: UNKNOWN. 2: certificate refused, or wrong usage.
3: internal error, see the last line on stderr; nothing proven."""
import json
import sys
from fractions import Fraction
from math import factorial, floor, isqrt

from chemcert.source import imports, one_line, run

with imports(__name__):                                         # a failure here is an internal error too
    from chemcert.twoel.h2plus_check import (MAX_BYTES, MAX_COEFFICIENT, MAX_POWER, MAX_TERMS, XI, XI2_1, Y2, D, Refused, T, add, d_dt, d_dy, down,
                                             inverse_d, keys, mul, need, no_float, rational, split, times, unique, up)

FORMAT = "heh2plus-1"
ROOT_DIGITS = 30                        # step 7: absolute accuracy of a square root
ASSUMPTIONS = """Assumed: nuclei are fixed points, the electron is nonrelativistic, the interaction is Coulomb's.
Used as mathematics, proved in notes/heh2plus-exact.md and not by this program: all levels but the two lowest are
>= -(ZA + ZB)^2/8, the Lehmann-Maehly bound, and the formulas for the integrals."""


# ---------------------------------------------------------------- reading

def read_vector(terms, name):
    need(type(terms) is list and 0 < len(terms) <= MAX_TERMS, f"{name} must be a list of 1 to {MAX_TERMS} terms")
    p = {}
    for term in terms:
        need(type(term) is list and len(term) == 3 and all(type(x) is int for x in term), f"{name}: a term must be three integers")
        i, j, c = term
        need(0 <= i <= MAX_POWER and 0 <= j <= MAX_POWER and abs(c) <= MAX_COEFFICIENT, f"{name}: power or coefficient out of range")
        need((i, j) not in p, f"{name}: the powers {i}, {j} occur twice")
        p[i, j] = Fraction(c)
    need(any(p.values()), f"{name} is zero")
    return p


def read(data):
    """bytes -> ZA, ZB, R, a, [p1, p2]."""
    need(len(data) <= MAX_BYTES, f"more than {MAX_BYTES} bytes")
    try:
        cert = json.loads(data.decode("utf-8"), object_pairs_hook=unique, parse_float=no_float, parse_constant=no_float)
    except (ValueError, RecursionError) as error:
        raise Refused(f"not valid JSON: {error}") from None
    keys(cert, ("format", "ZA", "ZB", "R", "exponent", "vectors"), "the certificate")
    need(cert["format"] == FORMAT, f"format must be {FORMAT}")
    numbers = [rational(cert[name], name) for name in ("ZA", "ZB", "R", "exponent")]          # each > 0
    need(type(cert["vectors"]) is list and len(cert["vectors"]) == 2, "vectors must be a list of two vectors")
    return *numbers, [read_vector(terms, f"vector {k}") for k, terms in enumerate(cert["vectors"], 1)]


# ---------------------------------------------------------------- the matrices

def separator(ZA, ZB):
    """Step 1: every level but the two lowest is >= this number, for every R."""
    return -(ZA + ZB) ** 2 / 8


def apply_h(p, a, ZA, ZB, R):
    """Step 2: the polynomial P with h f = exp(-a t) P / D."""
    laplace = add(d_dt(mul(XI2_1, d_dt(p, a)), a), d_dy(mul(Y2, d_dy(p))))      # Laplace f = 4/(R^2 D) exp(-a t) laplace
    charges = add(times(ZA + ZB, XI), {(0, 1): ZB - ZA})                        # ZA/rA + ZB/rB = 2/(R D) charges
    return add(times(-2 / R**2, laplace), times(-2 / R, mul(charges, p)))


def integral(p, a):
    """Integral of exp(-2 a t) p over t >= 0, -1 <= y <= 1."""
    return sum((v * factorial(i) / (2 * a) ** (i + 1) * 2 / (j + 1) for (i, j), v in p.items() if j % 2 == 0), Fraction(0))


def symmetric(entry):
    """The 2x2 matrix of entry(i, j)."""
    return entry(0, 0), entry(0, 1), entry(1, 1)


def norm_and_energy(p, hp, a):
    """Step 3: N = (<fi, fj>) and H = (<fi, h fj>), exactly. The volume element is a constant times D; the constant is left out."""
    if integral(mul(p[0], hp[1]), a) != integral(mul(p[1], hp[0]), a):
        raise ArithmeticError("the matrix of h is not symmetric")
    return symmetric(lambda i, j: integral(mul(D, mul(p[i], p[j])), a)), symmetric(lambda i, j: integral(mul(p[i], hp[j]), a))


def pieces(q):
    """Step 4: c, d, B, G with q = c + d y + t B + (1 - y^2) G. `split` does one parity in y and checks the identity."""
    (c, B0, G0), (d, B1, G1) = (split({k: v for k, v in q.items() if k[1] % 2 == parity}, parity) for parity in (0, 1))
    return c, d, add(B0, B1), add(G0, G1)


def residual_bound(q, a):
    """Step 5: a matrix W >= (integral of exp(-2 a t) qi qj / D)."""
    parts = [pieces(x) for x in q]
    ends = 2 * inverse_d(a)                                                     # >= integral of exp(-2 a t)/D; inverse_d is for y >= 0

    def entry(i, j):
        (c, d, B, G), (c2, d2, B2, G2) = parts[i], parts[j]
        return 2 * ends * (c * c2 + d * d2) + integral(add(mul(T, mul(B, B2)), times(2, mul(Y2, mul(G, G2)))), a)
    return symmetric(entry)


def matrices(certificate):
    """Steps 3 to 6: N, H and an upper bound of the matrix (<(h - s) fi, (h - s) fj>), s the separator."""
    ZA, ZB, R, a, p = certificate
    s, hp = separator(ZA, ZB), [apply_h(x, a, ZA, ZB, R) for x in p]
    N, H = norm_and_energy(p, hp, a)
    E = H[0] / N[0], H[2] / N[2]
    W = residual_bound([add(hp[i], times(-E[i], mul(D, p[i]))) for i in (0, 1)], a)            # of (h - Ei) fi
    index = {(0, 0): 0, (0, 1): 1, (1, 1): 2}
    square = symmetric(lambda i, j: (E[i] + E[j] - 2 * s) * H[index[i, j]] + (s * s - E[i] * E[j]) * N[index[i, j]] + W[index[i, j]])
    return N, H, square


# ---------------------------------------------------------------- the bounds

def determinant(M):
    return M[0] * M[2] - M[1] ** 2


def positive(M):
    """Is the matrix positive definite?"""
    return M[0] > 0 and determinant(M) > 0


def eigenvalues(P, Q):
    """Step 7: enclosures (low, high) of the smaller and of the larger x with det(P - x Q) = 0. P and Q must be positive definite."""
    if not (positive(P) and positive(Q)):
        raise ArithmeticError("a matrix is not positive definite")
    half = (P[0] * Q[2] + P[2] * Q[0] - 2 * P[1] * Q[1]) / (2 * determinant(Q))                # half the sum of the two; > 0
    square = 1 - determinant(P) / (determinant(Q) * half**2)                                   # x = half (1 -+ sqrt(square))
    root, step = Fraction(isqrt(floor(square * 100**ROOT_DIGITS)), 10**ROOT_DIGITS), Fraction(1, 10**ROOT_DIGITS)
    return (half * (1 - root - step), half * (1 - root)), (half * (1 + root), half * (1 + root + step))


def enclose(N, H, square, s):
    """Step 8: ((lower, upper) of g, (lower, upper) of g2), or the reason, a text, why nothing is proven."""
    minus_a = tuple(s * n - h for n, h in zip(N, H))                            # -A = (<fi, (s - h) fj>)
    if not positive(N):
        return "the two functions are linearly dependent"
    if not positive(minus_a):
        return f"the two Ritz values are not both below the separator {s}"
    if not positive(square):
        return "the matrix of (h - separator)^2 is not positive definite"
    (_, near), (_, far) = eigenvalues(square, minus_a)                          # near >= s - g2, far >= s - g
    (near_ritz, _), (far_ritz, _) = eigenvalues(minus_a, N)                     # s minus the Ritz values
    return (s - far, s - far_ritz), (s - near, s - near_ritz)


def intervals(certificate):
    """The proven (lower, upper) of g and of g2, exact Fractions, or a text: UNKNOWN for this reason."""
    ZA, ZB, *_ = certificate
    return enclose(*matrices(certificate), separator(ZA, ZB))


def shifts(ZA, ZB, R, bounds):
    """Step 9: the largest e0 and rho that the bounds allow for two electrons with these nuclei, ZA ZB/R included: lower bounds of the
    first and second min-max value (spatial functions, no spin). These need not be eigenvalues."""
    (g, _), (g2, _) = bounds
    return 2 * g + ZA * ZB / R, g + g2 + ZA * ZB / R


def for_two_electrons(certificate):
    """For a checker of two electrons: what `read` returns -> (ZA, ZB, R, e0, rho), exact Fractions, or None for UNKNOWN."""
    ZA, ZB, R, *_ = certificate
    bounds = intervals(certificate)
    return None if isinstance(bounds, str) else (ZA, ZB, R, *shifts(ZA, ZB, R, bounds))


def report(arguments):
    """(exit code, text). Prints nothing, so that no bound appears before every number is computed and formatted."""
    if len(arguments) != 1:
        return 2, "usage: heh2plus_check.py CERTIFICATE"
    try:
        with open(arguments[0], "rb") as file:
            certificate = read(file.read(MAX_BYTES + 1))
    except (Refused, OSError) as error:
        return 2, one_line(f"REFUSED: {error}")
    ZA, ZB, R, *_ = certificate
    rows = [f"One electron, fixed nuclei of charges ZA = {ZA} and ZB = {ZB} at R = {R} bohr, hartree",
            "g <= g2: the two lowest levels of -Laplace/2 - ZA/rA - ZB/rB, without the repulsion ZA ZB/R",
            f"separator -(ZA + ZB)^2/8 = {separator(ZA, ZB)}"]
    bounds = intervals(certificate)
    if isinstance(bounds, str):
        return 1, "\n".join([*rows, f"g, g2, e0, rho: UNKNOWN, {bounds}", ASSUMPTIONS])
    for name, (low, high) in zip(("g", "g2"), bounds):
        rows.append(f"{down(low, 10)} <= {name} <= {up(high, 10)}")
    for name, value, meaning in zip(("e0", "rho"), shifts(ZA, ZB, R, bounds), ("first", "second")):
        rows.append(f"{name}: any number <= {down(value, 10)} is allowed (not above the {meaning} min-max value of two electrons, ZA ZB/R included)")
    rows.append("A min-max value of two electrons need not be an eigenvalue; spatial functions are counted, not spin copies.")
    return 0, "\n".join([*rows, ASSUMPTIONS])


def main(arguments):
    code, text = report(arguments)
    print(text)
    return code


if __name__ == "__main__":
    run(lambda: main(sys.argv[1:]))
