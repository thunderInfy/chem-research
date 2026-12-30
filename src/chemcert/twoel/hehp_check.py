"""Proves lower <= E0 <= upper for the ground state of two electrons and two fixed nuclei of charges ZA, ZB at the distance R (HeH+: 2, 1).

    uv run python -m chemcert.twoel.hehp_check src/chemcert/twoel/certificates/hehp-R1.46.json [src/chemcert/twoel/certificates/he-2.json]

With the certificate of he_check.py for the nuclear charge ZA it also proves an interval for the reaction A + B -> AB, B a bare
nucleus: E0 - E(A), for HeH+ the reaction He + H+ -> HeH+. In hartree and bohr, ZA ZB/R included.

Trusted: this file, h2_check.py (the integrals), heh2plus_check.py with h2plus_check.py (one electron) and he_check.py. Not trusted: the
certificates and the programs that made them. The proof is in notes/hehp-exact.md; the section numbers refer to it. Notation as in
h2_check.py: h = R/2, x = (rA + rB)/R, y = (rA - rB)/R, D = x^2 - y^2, rho = r12/h, u = exp(-a (x1 + x2)) U, U = {q: polynomial},
the sum over q of polynomial * rho^q.

Certificate: {"format": "hehp-1", "ZA": "2", "ZB": "1", "R": "73/50", "exponent": a, "denominator": d,
"terms": [[m, n, j, k, p, c], ...], "heh2plus": {...}}. A term is c/d (x1^m x2^n y1^j y2^k + x2^m x1^n y2^j y1^k) r12^p, r12 in bohr,
c and d integers, (m, j) >= (n, k), j + k even or odd. "heh2plus" is a complete certificate for heh2plus_check.py with the same
charges and R. e0 and rho are what that checker proves from it, in the same call.

Exit code 0: PROVEN, with every interval asked for. 1: UNKNOWN, no bound. 2: a certificate refused, or wrong usage. 3: internal error,
see the last line on stderr. The intervals are proven only if the code is 0 and the report is complete, down to its last line."""
import json
import sys
from fractions import Fraction

from chemcert.source import imports, one_line, run

with imports(__name__):                                              # a failure here is an internal error too
    from flint import arb, ctx, fmpq
    from chemcert.twoel import he_check as atom
    from chemcert.twoel import heh2plus_check as ion
    from chemcert.twoel.h2_check import (D1, MAX_BYTES, MAX_COEFFICIENT, MAX_DEGREE, PREC, RING, X1, X2, Y1, Y2, between, enclose, exact,
                                         finite, integrands, put, reduce, trial, weighted_bound)
    from chemcert.twoel.h2plus_check import Refused, down, keys, need, no_float, rational, unique, up

FORMAT = "hehp-1"
MAX_TERMS = 500


# ---- H u and the integrals ----

def hamiltonian(U, a, h, ZA, ZB, repulsion=1):
    """P with H u = exp(-a (x1 + x2)) (P/D1 + P'/D2), P' = swap(P), section 2. Only tests change `repulsion`, the factor of 1/r12."""
    P, r2 = {}, X2**2 + Y2**2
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
        put(P, p, -((ZA + ZB) * X1 - (ZA - ZB) * Y1) * g / h)                                       # -ZA/rA - ZB/rB
        put(P, p, ZA * ZB * D1 * g / (4 * h))                                                       # half of ZA ZB/R
        put(P, p - 1, repulsion * D1 * g / (2 * h))                                                 # half of 1/r12
    return {q: v for q, v in P.items() if v != 0}


def even(F):
    """F without the monomials odd in (y1, y2), whose integrals are 0 (section 3). For finished integrands: odd times odd is even."""
    return {q: RING.from_dict({key: c for key, c in p.to_dict().items() if (key[1] + key[3]) % 2 == 0}) for q, p in F.items()}


def energy_and_tau(U, P, a, h):
    """J, E and tau as balls: the norm is 4 pi^2 h^6 J; E = <u, H u>/<u, u>; tau = integral of r12 |(H - E) u|^2 / <u, u>."""
    I = {name: enclose(reduce([(even(F), over_D1) for F, over_D1 in parts], 2 * a), 2 * a) for name, parts in integrands(U, P).items()}
    if not I["uu"] > 0:
        raise ArithmeticError("the norm is not certainly positive")
    E = I["uHu"] / I["uu"]                                            # exp(2B), B = 2a, cancels in E and tau
    tau = arb(h) * (I["r HuHu"] - 2 * E * I["r uHu"] + E**2 * I["r uu"]) / I["uu"]
    return finite(I["uu"] * (-4 * arb(a)).exp()), finite(E), finite(tau)


# ---- the certificate ----

def read(data):
    """bytes -> ZA, ZB, R, a, {(m, n, j, k, p): coefficient}, what heh2plus_check.read returns."""
    need(len(data) <= MAX_BYTES, f"more than {MAX_BYTES} bytes")
    try:
        cert = json.loads(data.decode("ascii"), object_pairs_hook=unique, parse_float=no_float, parse_constant=no_float)
    except (ValueError, RecursionError) as error:
        raise Refused(f"not valid JSON: {error}") from None
    keys(cert, ("format", "ZA", "ZB", "R", "exponent", "denominator", "terms", "heh2plus"), "the certificate")
    need(cert["format"] == FORMAT, f"format must be {FORMAT}")
    ZA, ZB, R, a = (rational(cert[name], name) for name in ("ZA", "ZB", "R", "exponent"))            # each > 0
    d, terms = cert["denominator"], cert["terms"]
    need(a >= Fraction(1, 3), "the exponent must be at least 1/3")    # so that B = 2a >= 2/3
    need(type(d) is int and 0 < d <= MAX_COEFFICIENT, "denominator must be a positive integer")
    need(type(terms) is list and 0 < len(terms) <= MAX_TERMS, f"terms must be a list of 1 to {MAX_TERMS} entries")
    vector = {}
    for term in terms:
        need(type(term) is list and len(term) == 6 and all(type(x) is int for x in term), "a term must be six integers")
        (m, n, j, k, _), c = key, _ = tuple(term[:5]), term[5]
        need(min(key) >= 0 and sum(key) <= MAX_DEGREE and abs(c) <= MAX_COEFFICIENT, f"{term}: power or coefficient out of range")
        need((m, j) >= (n, k), f"{term}: write the electrons in the other order")
        need(key not in vector, f"the powers {key} occur twice")
        vector[key] = fmpq(c, d)
    need(any(c != 0 for c in vector.values()), "the vector is zero")
    need(type(cert["heh2plus"]) is dict, "heh2plus must be an object")
    one = ion.read(json.dumps(cert["heh2plus"]).encode())
    need(one[:3] == (ZA, ZB, R), "the one-electron certificate is for other charges or another R")
    return ZA, ZB, R, a, vector, one


# ---- the bounds, section 5 ----

def interval(certificate, lines=None):
    """The proven (lower, upper) as printed: Fractions with 9 decimals, rounded outwards. None if nothing is proven.
    The list `lines` gets what else the report prints: the reason for None, or the numbers behind the interval."""
    lines = [] if lines is None else lines
    ZA, ZB, R, a, vector, one = certificate
    levels = ion.for_two_electrons(one)
    if levels is None:
        lines.append("the one-electron vectors do not give e0 and rho")
        return None
    e0, rho = levels[3:]
    a, h = exact(a), exact(R / 2)
    with ctx.workprec(PREC):
        U = trial(vector, h)
        J, E, tau = energy_and_tau(U, hamiltonian(U, a, h, exact(ZA), exact(ZB)), a, h)
        lower = weighted_bound(E, tau, exact(e0), exact(rho))
        if lower is None:
            lines.append("the energy of the vector is not certainly between e0 and rho")
            return None
        rows = [f"  {between(value, 20)[0]} <= {name} <= {between(value, 20)[1]}"
                for name, value in (("<u,u>/(4 pi^2 h^6)", J), ("E", E), ("tau", tau))]
        lines += [f"from {len(vector)} functions, e0 = {down(e0, 10)} and rho = {down(rho, 10)} (both rounded down), and", *rows]
        return Fraction(between(lower, 9)[0]), Fraction(between(E, 9)[1])


def reaction(molecule, separate):
    """The interval for E(AB) - E(A) from the intervals for both. The bare nucleus B has energy 0."""
    return molecule[0] - separate[1], molecule[1] - separate[0]


# ---- output ----

def report(arguments):
    """(exit code, text). Prints nothing, so that no verdict appears before every number is formatted."""
    if len(arguments) not in (1, 2):
        return 2, "usage: hehp_check.py CERTIFICATE [CERTIFICATE OF THE ATOM A]"
    try:
        with open(arguments[0], "rb") as file:
            certificate = read(file.read(MAX_BYTES + 1))
        ZA, ZB, R, *_ = certificate
        for name in arguments[1:]:
            with open(name, "rb") as file:
                helium = atom.read(file.read(atom.MAX_BYTES + 1))
            need(helium[0] == ZA, f"the atom has nuclear charge {helium[0]}, not ZA = {ZA}")
    except (Refused, atom.Refused, OSError) as error:
        return 2, one_line(f"REFUSED: {error}")
    lines = []
    ends = interval(certificate, lines)
    if ends is None:
        return 1, f"UNKNOWN: {lines[0]}"
    if arguments[1:]:
        separate = atom.interval(helium)
        if separate is None:
            return 1, "UNKNOWN: he_check.py proves no interval for the atom: the `temple` vector fails its gap test"
        low, high = reaction(ends, separate)
        lines += [f"PROVEN for the reaction A + B -> AB, A with two electrons and the nuclear charge {ZA}, B a bare nucleus of charge {ZB}:",
                  f"  {down(separate[0], 9)} <= E(A) <= {up(separate[1], 9)}",
                  f"  {down(low, 9)} <= E0 - E(A) <= {up(high, 9)}",
                  "  This is for the nuclei at rest at this R: no zero-point energy, no motion of the nuclei. It is not a measured proton affinity."]
    return 0, "\n".join([
        f"PROVEN for two electrons and nuclei of charges ZA = {ZA}, ZB = {ZB} at R = {R} bohr, in hartree, ZA ZB/R included, rounded outwards:",
        f"  {down(ends[0], 9)} <= E0 <= {up(ends[1], 9)}", *lines,
        """Assumptions: two electrons, nuclei as fixed points, Coulomb forces, no relativity, no radiation; the proofs in notes/hehp-exact.md,
notes/h2-exact.md, notes/heh2plus-exact.md and, for the atom, notes/two-electron-helium.md; this program, h2_check.py,
heh2plus_check.py, h2plus_check.py, he_check.py, Python and python-flint (FLINT) are correct."""])


def main(arguments):
    code, text = report(arguments)
    print(text)
    return code


if __name__ == "__main__":
    run(lambda: main(sys.argv[1:]))
