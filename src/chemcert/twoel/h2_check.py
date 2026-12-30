"""Proves lower <= E0 <= upper, or lower <= E0 alone if s < 1 (below), for the ground state of H2 with its nuclei fixed at the rational
distance R (bohr, hartree, 1/R included).

    uv run python -m chemcert.twoel.h2_check src/chemcert/twoel/certificates/h2-R1.4.json

This file and h2plus_check.py are trusted; the certificate and the program that made it are not. The section numbers refer to the
proof, in notes/h2-exact.md. All algebra is rational. Balls (arb) enter in `enclose`, the last integration.

Units: lengths in h = R/2. x = (rA + rB)/R and y = (rA - rB)/R for each electron, D = x^2 - y^2, rho = r12/h.
The trial function is u = exp(-a (x1 + x2)) U. U, and everything else before the angle is integrated out, is a dictionary
{q: polynomial in x1, y1, x2, y2}, the sum over q of polynomial * rho^q.

Certificate: {"format": "h2-1", "R": "7/5", "exponent": a, "denominator": d, "terms": [[m, n, j, k, p, c], ...], "h2plus": {...}}.
A term is c/d (x1^m x2^n y1^j y2^k + x2^m x1^n y2^j y1^k) r12^p, r12 in bohr, c and d integers, j + k even, (m, j) >= (n, k).
"h2plus" is a complete certificate for h2plus_check.py at the same R. It proves e0 and rho.
Format "h2-2" has one more field, "s": a rational, 0 < s <= 1. The repulsion is then s/r12 (P5 in notes/h2-well-depth.md). For s < 1
only lower <= E0 is proven: the energy of the vector lacks a part of the repulsion and is no upper bound.

Exit code 0: PROVEN, with the interval, or with the lower end alone if s < 1. 1: UNKNOWN, no bound. 2: certificate refused, or wrong
usage. 3: internal error, see the last line on stderr. What is printed is proven only if the code is 0 and the report is complete, down
to its last line."""
import json
import sys
from fractions import Fraction
from functools import lru_cache
from math import factorial

from chemcert.source import imports, one_line, run

with imports(__name__):
    from flint import Ordering, acb, acb_poly, arb, arb_poly, ctx, fmpq, fmpq_mpoly_ctx, fmpq_poly
    from chemcert.twoel import h2plus_check as h2plus
    from chemcert.twoel.h2plus_check import Refused, down, keys, need, no_float, rational, unique, up

FORMAT, WEAK_FORMAT = "h2-1", "h2-2"    # the second one with s
MAX_BYTES, MAX_TERMS, MAX_DEGREE, MAX_COEFFICIENT = 10**6, 200, 12, 10**80
PREC = 256                              # bits of the balls
TOLERANCE = 100                         # the quadrature aims at an error of 2^-TOLERANCE; the ball says what it reached
LOW, HIGH = 110, 5                      # the quadrature covers exp(-LOW) <= x1 - 1 <= exp(HIGH); the rest is bounded in `ends`

with imports(__name__):                                              # a failure here is an internal error too
    RING = fmpq_mpoly_ctx.get(("x1", "y1", "x2", "y2"), Ordering.lex)
    X1, Y1, X2, Y2 = RING.gens()
    D1, D2 = X1**2 - Y1**2, X2**2 - Y2**2
    S = X1**2 + Y1**2 + X2**2 + Y2**2 - 2 - 2 * X1 * Y1 * X2 * Y2    # rho^2 = S - 2 w cos(phi), phi the angle between the electrons
    V = (X1**2 - 1) * (1 - Y1**2) * (X2**2 - 1) * (1 - Y2**2)        # w^2
    X = fmpq_poly([0, 1])


# ---- sums of polynomial * rho^q ----

def put(f, q, polynomial):
    """f[q] += polynomial"""
    f[q] = f.get(q, RING.constant(0)) + polynomial


def times(f, g):
    out = {}
    for p, a in f.items():
        for q, b in g.items():
            put(out, p + q, a * b)
    return out


def scaled(f, factor, shift=0):
    """factor * rho^shift * f, factor a polynomial or a number"""
    return {q + shift: a * factor for q, a in f.items()}


def swap(f):
    """The electrons exchanged."""
    return {q: RING.from_dict({(c, d, a, b): v for (a, b, c, d), v in p.to_dict().items()}) for q, p in f.items()}


# ---- u and H u, section 2 ----

def trial(terms, h):
    """U from {(m, n, j, k, p): coefficient}, symmetric under exchange of the electrons."""
    U = {}
    for (m, n, j, k, p), c in terms.items():
        put(U, p, c * h**p * (X1**m * X2**n * Y1**j * Y2**k + X2**m * X1**n * Y2**j * Y1**k))
    return U


def hamiltonian(U, a, h, repulsion=1):
    """P with H u = exp(-a (x1 + x2)) (P/D1 + P'/D2), P' = swap(P). `repulsion` is s, the factor of 1/r12."""
    P = {}
    r2 = X2**2 + Y2**2
    for p, g in U.items():
        gx, gy = g.derivative("x1") - a * g, g.derivative("y1")
        flow_x, flow_y = (X1**2 - 1) * gx, (1 - Y1**2) * gy
        laplace = flow_x.derivative("x1") - a * flow_x + flow_y.derivative("y1")                    # D1 * Laplace g
        # 2 D1 (r1 - r2).grad g = mixed + rho^2 mixed2
        mixed = (X1 * (D1 - r2) + 2 * Y1 * X2 * Y2) * gx + (Y1 * (D1 + r2) - 2 * X1 * X2 * Y2) * gy
        mixed2 = X1 * gx - Y1 * gy
        put(P, p, -(laplace + p * mixed2) / (2 * h**2))                                             # kinetic energy
        if p:
            put(P, p - 2, -(p * mixed + p * (p + 1) * D1 * g) / (2 * h**2))
        put(P, p, -2 * X1 * g / h)                                                                  # -1/rA - 1/rB
        put(P, p, D1 * g / (4 * h))                                                                 # half of 1/R
        put(P, p - 1, repulsion * D1 * g / (2 * h))                                                 # half of 1/r12
    return {q: v for q, v in P.items() if v != 0}


# ---- the angle, section 3 ----

def times_rho2(H):
    """rho^2 * sum H[m] w^m cos(m phi), written as such a sum again."""
    out = {}
    for m, c in H.items():
        put(out, m, S * c)
        put(out, m + 1, -c if m else -2 * c)                          # 2 cos(phi) cos(m phi) = cos((m+1) phi) + cos((m-1) phi)
        if m:
            put(out, m - 1, -V * c)
    return out


def modes(F, lowest):
    """H with (the part of F with q = lowest, lowest + 2, ...) = rho^lowest * sum H[m] w^m cos(m phi)."""
    H = {}
    for q in range(max(F) + (max(F) - lowest) % 2, lowest - 1, -2):
        H = times_rho2(H)
        put(H, 0, F.get(q, RING.constant(0)))
    return {m: p for m, p in H.items() if p != 0}


# ---- one electron, section 5 ----

def moment(f):
    """Integral of f over -1 <= y <= 1."""
    return sum((2 * c / (k + 1) for k, c in enumerate(f.coeffs()) if k % 2 == 0), fmpq(0))


@lru_cache(None)
def radial(n, m):
    """p = (x^2-1)^m P_n^(m) and w, polynomials, with (x^2-1)^m Q_n^(m) = p L/2 - w, L = log((x+1)/(x-1)); (m): m-th derivative."""
    P = (X**2 - 1)**n / fmpq(2**n * factorial(n))
    for _ in range(n):
        P = P.derivative()
    w = fmpq_poly([0])                                                # half the integral of (P(x) - P(v))/(x - v) over v
    for k, c in enumerate(P.coeffs()):
        for i in range(0, k, 2):
            w += c * X**(k - 1 - i) / (i + 1)
    p = P
    for j in range(m):                                                # with L' = -2/(x^2 - 1)
        w = p + (X**2 - 1) * w.derivative() - 2 * j * X * w
        P = P.derivative()
        p = (X**2 - 1)**(j + 1) * P
    return p, w


def kappa(n, m):
    return (-1)**m * (2 * n + 1) * fmpq(factorial(n - m), factorial(n + m))**2


def first(f, over_D1):
    """(c0, c1) with x * (integral of f(y) [or f(y)/(x^2 - y^2)] over -1 <= y <= 1) = c0 + c1 L, for an even polynomial f."""
    if not over_D1:
        return X * moment(f), fmpq_poly([0])
    c0 = fmpq_poly([0])
    for k, c in enumerate(f.coeffs()):
        if k % 2 and c != 0:
            raise ArithmeticError("odd power of y1 over D1")
        for i in range(0, k, 2):
            c0 -= 2 * c * X**(k - 1 - i) / (i + 1)
    return c0, f


def tail(f, B):
    """g with (integral of f(s) exp(-B s) over s > x) = exp(-B x) g(x)."""
    g = fmpq_poly([0])
    while f != 0:
        g, f = g + f / B, f.derivative() / B
    return g


@lru_cache(None)
def second(n, m, c, B):
    """exp(B) times the integral over x2 > 1 of x2^c p(smaller) (p L/2 - w)(larger) exp(-B x2), as the factors of FUNCTIONS."""
    p, w = radial(n, m)
    g = tail(X**c * p, B)
    plus, minus = g(fmpq(1)), g(fmpq(-1))
    r = tail((g - minus) // (X + 1) - (g - plus) // (X - 1), B)
    return {"near": plus * p / 2, "one": -plus * w, "far": minus * p / 2, "decay": w * g + p * (r / 2 - tail(X**c * w, B))}


# ---- from six dimensions to one, sections 4 and 5 ----

FUNCTIONS = ("near", "one", "far", "decay")     # of t = x1 - 1: L - E1(B t),  1,  exp(2B) E1(B (t + 2)),  exp(-B t)


def collect(table, monomials, n, m, over_D1, B, weight, x2_factor):
    """Adds the integral of the monomials x1^a y1^b x2^c y2^d, y1 and y2 with the further factor f = (1-y^2)^m P_n^(m)(y)."""
    f = (-1)**m * radial(n, m)[0]
    of_y2, rows, by_c = {}, {}, {}
    for (a, b, c, d), v in monomials.items():
        if (b + d) % 2:
            raise ArithmeticError("the integrand is not even in (y1, y2)")
        if (n + m + d) % 2 == 0:                                      # otherwise both integrals over y vanish
            if d not in of_y2:
                of_y2[d] = moment(f * X**d)
            row = rows.setdefault((b, c), {})
            row[a] = row.get(a, fmpq(0)) + v * of_y2[d]
    for (b, c), row in rows.items():
        of_x1 = fmpq_poly([row.get(a, 0) for a in range(max(row) + 1)])
        old = by_c.get(c, (fmpq_poly([0]),) * 2)
        by_c[c] = [o + of_x1 * new for o, new in zip(old, first(f * X**b, over_D1))]
    for c, pair in by_c.items():
        for name, factor in x2_factor(c).items():
            for i in (0, 1):
                table[i, name] += weight * factor * pair[i]


def reduce(parts, B):
    """The table {(i, name): polynomial in x1} of formula (*) for the integral of the sum of the parts (F, over_D1)."""
    table = {(i, name): fmpq_poly([0]) for i in (0, 1) for name in FUNCTIONS}
    for F, over_D1 in parts:
        if min(F) < -1:
            raise ArithmeticError("a power below 1/rho")
        average = modes(F, 0).get(0)                                  # even powers of rho: only m = 0 survives the angle
        if average is not None:
            collect(table, average.to_dict(), 0, 0, over_D1, B, fmpq(1), lambda c: {"one": tail(X**c, B)(fmpq(1))})
        for m, H in modes(F, -1).items():                             # odd powers: Neumann's series, which stops
            for n in range(m, m + H.degrees()[3] + 1):
                collect(table, H.to_dict(), n, m, over_D1, B, kappa(n, m), lambda c: second(n, m, c, B))
    return table


# ---- the last integral, section 6 ----

def ends(size, B, low, high):
    """Bounds for the absolute value of (*) over 0 < t < exp(-low) and over t > exp(high)."""
    delta, T, b = arb(-low).exp(), arb(high).exp(), arb(B)
    if not (delta <= 1 and b * delta <= 1 and B >= fmpq(2, 3) and T >= 2 and b * T >= 1):
        raise ArithmeticError("the bounds for the ends do not apply")
    near = size(delta) * delta * (((3 / delta).log() + 1)**2 + 1)
    far, term = arb_poly([0]), size
    while term.degree() >= 0:                                         # as in `tail`
        far, term = far + term * (1 / b), term.derivative() * (1 / b)
    return near, far(T) * (-b * T).exp()


def enclose(table, B, low=None, high=None):
    """A ball around (*), which is exp(2B) times the integral."""
    low, high = LOW if low is None else low, HIGH if high is None else high
    shifted = {key: p(X + 1) for key, p in table.items()}                                           # polynomials in t
    length = max(p.length() for p in shifted.values())
    size = arb_poly([sum((abs(arb(p[i])) for p in shifted.values()), arb(0)) for i in range(length)])
    balls = {key: acb_poly(p) for key, p in shifted.items()}
    b, e2B = arb(B), (2 * arb(B)).exp()

    def integrand(y, analytic):
        t = (-y).exp()
        if analytic and not t.real > 0:                               # not certainly holomorphic on this ball
            return acb("nan")
        L, decay = (2 + t).log() + y, (-b * t).exp()
        value = {"near": L - (b * t).expint(1), "one": acb(1), "far": e2B * (b * (t + 2)).expint(1), "decay": decay}
        bracket = sum(((balls[0, name](t) + L * balls[1, name](t)) * value[name] for name in FUNCTIONS), acb(0))
        return bracket * decay / (1 + t) * t                          # dt = -t dy

    goal = arb(2)**-TOLERANCE
    middle = acb.integral(integrand, arb(-high), arb(low), rel_tol=goal, abs_tol=goal, eval_limit=10**6)
    return finite(middle.real + sum((arb(0, end.upper()) for end in ends(size, B, low, high)), arb(0)))


def finite(ball):
    if not ball.is_finite():
        raise ArithmeticError("no finite enclosure")
    return ball


# ---- the bounds, section 7 ----

def integrands(U, P):
    """The five integrands as lists of (F, over_D1). r12-weighted integrals are in units of h."""
    UU, UP = scaled(times(U, U), D1 * D2), scaled(times(U, P), 2 * D2)
    return {"uu": [(UU, False)], "uHu": [(UP, False)], "r uu": [(scaled(UU, 1, 1), False)], "r uHu": [(scaled(UP, 1, 1), False)],
            "r HuHu": [(scaled(times(P, P), 2 * D2, 1), True), (scaled(times(P, swap(P)), 2, 1), False)]}


def energy_and_tau(U, P, a, h):
    """J, E and tau as balls: the norm is 4 pi^2 h^6 J; E = <u, H u>/<u, u>; tau = integral of r12 |(H - E) u|^2 / <u, u>."""
    I = {name: enclose(reduce(parts, 2 * a), 2 * a) for name, parts in integrands(U, P).items()}
    if not I["uu"] > 0:
        raise ArithmeticError("the norm is not certainly positive")
    E = I["uHu"] / I["uu"]                                            # exp(2B) cancels in E and tau
    tau = arb(h) * (I["r HuHu"] - 2 * E * I["r uHu"] + E**2 * I["r uu"]) / I["uu"]
    return finite(I["uu"] * (-4 * arb(a)).exp()), finite(E), finite(tau)


def weighted_bound(E, tau, e0, rho):
    """The lower bound, or None if its hypothesis e0 < E < rho is not certain."""
    a, nu = E - arb(e0), arb(rho - e0)
    if not (a > 0 and a < nu):
        return None
    return finite(arb(e0) + a**2 * (nu - a) / (a * (nu - a) + nu * tau))


# ---- the certificate ----

def read(data):
    """bytes -> R, a, {(m, n, j, k, p): coefficient}, what h2plus_check.read returns, s."""
    need(len(data) <= MAX_BYTES, f"more than {MAX_BYTES} bytes")
    try:
        cert = json.loads(data.decode("ascii"), object_pairs_hook=unique, parse_float=no_float, parse_constant=no_float)
    except (ValueError, RecursionError) as error:
        raise Refused(f"not valid JSON: {error}") from None
    weak = type(cert) is dict and cert.get("format") == WEAK_FORMAT
    keys(cert, ("format", "R", "exponent", "denominator", "terms", "h2plus") + ("s",) * weak, "the certificate")
    need(weak or cert["format"] == FORMAT, f"format must be {FORMAT} or {WEAK_FORMAT}")
    s = rational(cert["s"], "s") if weak else Fraction(1)
    need(0 < s <= 1, "s must be in (0, 1]")
    R, a, d, terms = rational(cert["R"], "R"), rational(cert["exponent"], "exponent"), cert["denominator"], cert["terms"]
    need(a >= Fraction(1, 3), "the exponent must be at least 1/3")    # so that B = 2a >= 2/3
    need(type(d) is int and 0 < d <= MAX_COEFFICIENT, "denominator must be a positive integer")
    need(type(terms) is list and 0 < len(terms) <= MAX_TERMS, f"terms must be a list of 1 to {MAX_TERMS} entries")
    vector = {}
    for term in terms:
        need(type(term) is list and len(term) == 6 and all(type(x) is int for x in term), "a term must be six integers")
        (m, n, j, k, p), c = key, _ = tuple(term[:5]), term[5]
        need(min(key) >= 0 and sum(key) <= MAX_DEGREE and abs(c) <= MAX_COEFFICIENT, f"{term}: power or coefficient out of range")
        need((j + k) % 2 == 0, f"{term}: j + k must be even")
        need((m, j) >= (n, k), f"{term}: write the electrons in the other order")
        need(key not in vector, f"the powers {key} occur twice")
        vector[key] = fmpq(c, d)
    need(any(c != 0 for c in vector.values()), "the vector is zero")
    need(type(cert["h2plus"]) is dict, "h2plus must be an object")
    ion = h2plus.read(json.dumps(cert["h2plus"]).encode())
    need(ion[0] == R, "the H2+ certificate is for another R")
    return R, a, vector, ion, s


# ---- output ----

def exact(x):
    return fmpq(x.numerator, x.denominator)


def between(x, digits):
    """Decimal numbers below and above every number in the ball x."""
    middle, radius, exponent = map(int, finite(x).mid_rad_10exp(digits + 10))
    unit = Fraction(10)**exponent
    return down((middle - radius) * unit, digits), up((middle + radius) * unit, digits)


def interval(certificate, lines=None):
    """The proven (lower, upper) as printed: Fractions with 9 decimals, rounded outwards; upper is None if s < 1.
    None if nothing is proven.
    The list `lines` gets what else the report prints: the reason for None, or the numbers behind the interval."""
    lines = [] if lines is None else lines
    R, a, vector, (_, *levels), s = certificate
    e0, rho = h2plus.shifts(R, *(h2plus.enclose(p, b, R, parity) for parity, (b, p) in enumerate(levels)))
    if e0 is None or rho is None:
        lines.append("the H2+ vectors do not give e0 and rho")
        return None
    a, h = exact(a), exact(R / 2)
    with ctx.workprec(PREC):
        U = trial(vector, h)
        J, E, tau = energy_and_tau(U, hamiltonian(U, a, h, exact(s)), a, h)
        lower = weighted_bound(E, tau / exact(s), exact(e0), exact(rho))
        if lower is None:
            lines.append("the energy of the vector is not certainly between e0 and rho")
            return None
        N = 4 * arb.pi()**2 * arb(h)**6 * J
        rows = [f"  {between(value, 20)[0]} <= {name} <= {between(value, 20)[1]}"
                for name, value in (("<u,u>/(4 pi^2 h^6)", J), ("<u,u>", N), ("E" if s == 1 else "E_s", E), ("tau", tau))]
        lines += [f"from {len(vector)} functions, e0 = {down(e0, 10)} and rho = {down(rho, 10)} (both rounded down), and", *rows]
        return Fraction(between(lower, 9)[0]), Fraction(between(E, 9)[1]) if s == 1 else None


def report(arguments):
    """(exit code, text). Prints nothing, so that no verdict appears before every number is formatted."""
    if len(arguments) != 1:
        return 2, "usage: h2_check.py CERTIFICATE"
    try:
        with open(arguments[0], "rb") as file:
            certificate = read(file.read(MAX_BYTES + 1))
    except (Refused, OSError) as error:
        return 2, one_line(f"REFUSED: {error}")
    lines = []
    ends = interval(certificate, lines)
    if ends is None:
        return 1, f"UNKNOWN: {lines[0]}"
    upper, weak, proofs = (f" <= {up(ends[1], 9)}", [], "notes/h2-exact.md and notes/h2plus-exact.md") if ends[1] is not None else (
        "", [f"  no upper bound, because the repulsion is s/r12 with s = {certificate[4]} (P5 in notes/h2-well-depth.md)"],
        "notes/h2-exact.md, notes/h2plus-exact.md and notes/h2-well-depth.md (P5)")
    return 0, "\n".join([
        f"PROVEN for H2 at R = {certificate[0]} bohr, in hartree, 1/R included, rounded outwards:",
        f"  {down(ends[0], 9)} <= E0{upper}", *weak, *lines,
        f"""Assumptions: two electrons, two protons as fixed points, Coulomb forces, no relativity, no radiation; the proofs in
{proofs}; this program, h2plus_check.py, Python and python-flint (FLINT) are correct."""])


def main(arguments):
    code, text = report(arguments)
    print(text)
    return code


if __name__ == "__main__":
    run(lambda: main(sys.argv[1:]))
