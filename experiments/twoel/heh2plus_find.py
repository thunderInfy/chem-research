"""Searches the two trial vectors for heh2plus_check.py. Untrusted: whatever it writes is judged by the checker alone.

    uv run python experiments/twoel/heh2plus_find.py 2 1 73/50 src/chemcert/twoel/certificates/heh2plus-R1.46.json

For every exponent a on a grid the two lowest Ritz vectors of the functions exp(-a t) t^i y^j, i <= M, j <= K, are found by inverse
iteration with 400 bits and rounded to integers of at most 16 digits. The exponent with the best lower bound for rho wins. The bounds are
computed with the functions of the checker."""
import argparse
import json
from fractions import Fraction
from math import factorial
from pathlib import Path

from flint import arb, arb_mat, ctx, fmpq

from chemcert.twoel import heh2plus_check as check

BITS, DIGITS = 400, 16


def real(x):
    return arb(fmpq(x.numerator, x.denominator))


def ritz_vectors(ZA, ZB, R, a, M, K):
    """Two dicts {(i, j): integer}: the Ritz vectors of the two lowest values."""
    powers = [(i, j) for i in range(M + 1) for j in range(K + 1)]
    moment = [real(Fraction(factorial(n)) / (2 * a) ** (n + 1)) for n in range(2 * M + 4)]

    def matrix(images):
        return arb_mat([[sum((real(v) * moment[i + k] * 2 / (j + m + 1) for (k, m), v in image.items() if (j + m) % 2 == 0), arb(0))
                         for image in images] for i, j in powers])

    one = [{power: Fraction(1)} for power in powers]
    N, H = matrix([check.mul(check.D, p) for p in one]), matrix([check.apply_h(p, a, ZA, ZB, R) for p in one])
    dot = lambda x, y: (x.transpose() * y)[0, 0]
    exact = lambda x: arb_mat([[v.mid()] for v in x.entries()])
    found = []
    shift = -real((ZA + ZB) ** 2) / 2                                          # below the united atom, so below every level
    start = [arb_mat([[1 + (k * n * n) % 7] for n in range(len(powers))]) for k in (0, 1)]
    for x in start:
        solve = H - shift * N
        for step in range(60):                                                 # fixed shift, then once the Rayleigh quotient
            if step == 40:
                solve = H - (dot(x, H * x) / dot(x, N * x)).mid() * N - real(Fraction(1, 10**8)) * N
            x = solve.solve(N * x)
            for y in found:
                x = x - y * (dot(y, N * x) / dot(y, N * y))
            x = exact(x * (1 / max(x.entries(), key=lambda v: abs(float(v)))))
        found.append(x)
    return [{power: c for power, v in zip(powers, x.entries()) if (c := int((v * 10**DIGITS).mid().floor().unique_fmpz()))} for x in found]


def search(ZA, ZB, R, M, K, grid):
    """The certificate with the best rho, and its bounds."""
    best = None
    for a in grid:
        vectors = ritz_vectors(ZA, ZB, R, a, M, K)
        p = [{k: Fraction(c) for k, c in v.items()} for v in vectors]
        bounds = check.intervals((ZA, ZB, R, a, p))
        if isinstance(bounds, str):
            print(f"  a = {a}: {bounds}", flush=True)
            continue
        e0, rho = check.shifts(ZA, ZB, R, bounds)
        print(f"  a = {a}: " + ", ".join(f"{float(low):.10f} .. {float(high):.10f}" for low, high in bounds)
              + f"; e0 {float(e0):.8f}, rho {float(rho):.8f}", flush=True)
        if best is None or rho > best[0]:
            best = rho, {"format": check.FORMAT, "ZA": str(ZA), "ZB": str(ZB), "R": str(R), "exponent": str(a),
                         "vectors": [[[i, j, c] for (i, j), c in sorted(v.items())] for v in vectors]}
    if best is None:
        raise SystemExit("no exponent gives a bound")
    return best[1]


def text(certificate):
    """JSON with one term per line."""
    head = ",\n".join(f' "{k}": {json.dumps(v)}' for k, v in certificate.items() if k != "vectors")
    vectors = ",\n".join("  [\n" + ",\n".join(f"   {json.dumps(term)}" for term in terms) + "\n  ]" for terms in certificate["vectors"])
    return f'{{\n{head},\n "vectors": [\n{vectors}\n ]\n}}\n'


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for name in ("ZA", "ZB", "R"):
        parser.add_argument(name, type=Fraction)
    parser.add_argument("output", type=Path)
    parser.add_argument("-M", type=int, default=7, help="largest power of t")
    parser.add_argument("-K", type=int, default=11, help="largest power of y")
    parser.add_argument("--grid", type=Fraction, nargs="+", help="exponents to try", default=[Fraction(3, 2), Fraction(8, 5), Fraction(17, 10)])
    options = parser.parse_args()
    before, ctx.prec = ctx.prec, BITS
    try:
        certificate = search(options.ZA, options.ZB, options.R, options.M, options.K, options.grid)
    finally:
        ctx.prec = before
    options.output.write_text(text(certificate))


if __name__ == "__main__":
    main()
