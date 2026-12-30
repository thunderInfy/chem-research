"""What would one exact lower bound cost at another distance? Times the search and the ball arithmetic of the checkers in src/.

The float fit of scan.py is rounded to rational coefficients; E and tau then come from h2_check.py in ball arithmetic, with the
repulsion s/r12, and e0 and rho from h2plus_check.py. h2_check.py refuses such a certificate today (s < 1), so this is a
measurement of cost and a test of the floats, not a certificate.

    uv run python experiments/h2_depth/cost.py h2 R,size,s ...   (R and s as fractions or decimals; size as in scan.py)
    uv run python experiments/h2_depth/cost.py ion M K R ...     (only H2+; ion_large.txt has M = 5, K = 14)
"""
import sys
import time
from fractions import Fraction
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "twoel"))
import h2plus_find
import scan
from flint import ctx, fmpq
from ion import bounds

from chemcert.twoel import h2_check, h2plus_check


def seconds(work, name):
    start = time.process_time()
    out = work()
    print(f"  {name}: CPU {time.process_time() - start:.1f} s", flush=True)
    return out


def ion_vectors(R, M, K):
    """Trial vectors for both parities, with the exponent that the decay of the exact function suggests. The search starts just
    below the float energy: h2plus_find.search starts at -2 and then finds a wrong level at R = 5.5."""
    out = []
    levels = bounds(float(R))[:2] if R <= 14 else [-0.5 - 1 / float(R)] * 2          # the float basis fails at large R
    for parity, energy in enumerate(levels):
        a, shift = Fraction(round(20 * float(R) * (-energy / 2) ** 0.5), 20), Fraction(round(energy * 1000) - 2, 1000)
        p = h2plus_find.ritz_vector(a, R, parity, M, K, shift)
        out.append((dict((k, Fraction(c)) for k, c in p.items() if c), a))
    return out


def ion(R, M=11, K=5):
    levels = seconds(lambda: ion_vectors(R, M, K), "H2+ search, one exponent for each parity")
    boxes = seconds(lambda: [h2plus_check.enclose(p, a, R, parity) for parity, (p, a) in enumerate(levels)], "H2+ check")
    e0, rho = h2plus_check.shifts(R, *boxes)
    print(f"  from these vectors: e0 = {h2plus_check.down(e0, 9)}, rho = {h2plus_check.down(rho, 9)}", flush=True)
    return e0, rho


def pair(R, size, s):
    e0, rho = ion(R)
    terms, best = seconds(lambda: scan.main(float(R), size, [float(s)]), "search for the vector")
    a, c = best[float(s)]
    a, h, s = h2_check.exact(Fraction(a).limit_denominator(1000)), h2_check.exact(R / 2), h2_check.exact(s)
    vector = {tuple(t): fmpq(round(x / max(abs(c)) * 10**15), 10**15) for t, x in zip(terms, c)}

    def check():
        U = h2_check.trial(vector, h)
        return h2_check.energy_and_tau(U, h2_check.hamiltonian(U, a, h, s), a, h)

    with ctx.workprec(h2_check.PREC):
        _, E, tau = seconds(check, "E and tau in ball arithmetic")
        bound = h2_check.weighted_bound(E, tau / s, h2_check.exact(e0), h2_check.exact(rho))
        print(f"  E = {float(E.mid()):.9f}, tau = {float(tau.mid()):.4e}, radii {float(E.rad()):.0e} and {float(tau.rad()):.0e}, "
              f"lower bound {bound if bound is None else round(float(bound.mid()), 9)}")


if __name__ == "__main__":
    print(" ".join(sys.argv[1:]), flush=True)
    if sys.argv[1] == "ion":
        for R in sys.argv[4:]:
            print(f"R = {R}")
            ion(Fraction(R), *map(int, sys.argv[2:4]))
    else:
        for job in sys.argv[2:]:
            R, size, s = job.split(",")
            print(f"R = {R}, size {size}, s = {s}")
            pair(Fraction(R), size, Fraction(s))
