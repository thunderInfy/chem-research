"""Searches the trial vectors for h2plus_check.py. Untrusted: whatever it writes is judged by the checker alone.

    uv run python experiments/twoel/h2plus_find.py 7/5 src/chemcert/twoel/certificates/h2plus-R1.4.json

For every exponent a on a grid the lowest Ritz vector of the functions exp(-a t) t^i y^(2k+b), i <= M, k <= K, is found by inverse
iteration with 400 bits. The coefficients are rounded to integers, the largest having 24 digits. The exponent with the best lower
bound wins. The bounds are computed with the functions of the checker."""
import argparse
import json
from fractions import Fraction
from math import factorial
from pathlib import Path

from flint import arb, arb_mat, ctx, fmpq

from chemcert.twoel import h2plus_check as check

ctx.prec = 400
DIGITS = 24


def real(x):
    return arb(fmpq(x.numerator, x.denominator))


def ritz_vector(a, R, parity, M, K, shift):
    """Integer coefficients {(i, j): c} of the Ritz vector whose value is closest to `shift`."""
    powers = [(i, parity + 2 * k) for i in range(M + 1) for k in range(K + 1)]
    moment = [real(Fraction(factorial(n)) / (2 * a) ** (n + 1)) for n in range(2 * M + 4)]

    def matrix(images):
        return arb_mat([[sum((real(v) * moment[i + k] / (j + m + 1) for (k, m), v in image.items()), arb(0)) for image in images]
                        for i, j in powers])

    one = [{power: Fraction(1)} for power in powers]
    N = matrix([check.mul(check.D, p) for p in one])
    H = matrix([check.apply_h(p, a, R) for p in one])
    A, x = H - real(shift) * N, arb_mat([[1] for _ in powers])
    for _ in range(12):
        x = A.solve(N * x)
        x = arb_mat([[v.mid()] for v in x.entries()])
        largest = max(x.entries(), key=lambda v: abs(float(v)))
        x = x * (1 / largest)
        x = arb_mat([[v.mid()] for v in x.entries()])
    return {power: int((v * 10**DIGITS).mid().floor().unique_fmpz()) for power, v in zip(powers, x.entries())}


def search(R, parity, M, K, grid):
    best = None
    for a in grid:
        shift = Fraction(-2) if parity == 0 else Fraction(-1)
        for _ in range(2):                                      # the second time with a shift just below the first energy
            p = {k: Fraction(c) for k, c in ritz_vector(a, R, parity, M, K, shift).items() if c}
            energy, _ = check.energy_and_variance(p, a, R, parity)
            shift = Fraction(round(energy * 10**6) - 1000, 10**6)
        bound = check.enclose(p, a, R, parity)
        print(f"  a = {a}: " + (f"{float(bound[0]):.14f} {float(bound[1]):.14f} width {float(bound[1] - bound[0]):.1e}" if bound
                                else "not below the separator"), flush=True)
        if bound and (best is None or bound[0] > best[0]):
            best = bound[0], a, p
    if best is None:
        raise SystemExit("no vector with an energy below the separator")
    return {"exponent": str(best[1]), "terms": [[i, j, int(c)] for (i, j), c in sorted(best[2].items())]}


def text(certificate):
    """JSON with one term per line."""
    out = json.dumps(certificate, indent=1)
    for level in ("even", "odd"):
        for term in certificate[level]["terms"]:
            out = out.replace(json.dumps(term, indent=1).replace("\n", "\n   "), json.dumps(term))
    return out + "\n"


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("R", type=Fraction)
    parser.add_argument("output", type=Path)
    parser.add_argument("-M", type=int, default=11, help="largest power of t")
    parser.add_argument("-K", type=int, default=5, help="largest power of y is 2K, or 2K + 1")
    parser.add_argument("--grid", type=Fraction, nargs="+", help="exponents to try")
    options = parser.parse_args()
    grid = options.grid or [options.R * n / 20 for n in range(10, 25, 2)]
    certificate = {"format": check.FORMAT, "R": str(options.R)}
    for parity, name in enumerate(("even", "odd")):
        print(name)
        certificate[name] = search(options.R, parity, options.M, options.K, grid)
    options.output.parent.mkdir(exist_ok=True)
    options.output.write_text(text(certificate))


if __name__ == "__main__":
    main()
