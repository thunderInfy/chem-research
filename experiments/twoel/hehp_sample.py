"""Float estimate of E and tau for the vector in a certificate of hehp_check.py, by sampling in Cartesian coordinates (h2.py, heh_two.py).

    uv run python experiments/twoel/hehp_sample.py src/chemcert/twoel/certificates/hehp-R1.46.json 16 10

The numbers: log2 of the points in one sample, and the number of independent samples. +- is one standard error of their mean. Nothing of
h2_check.py or hehp_check.py is used, but heh_two.py was written by the authors of the checker and shares the formula of the trial function.
"""
import json
import sys
from fractions import Fraction

from heh_two import sampler


def estimate(certificate, log2n, samples, seed=100):
    """((E, tau), their standard errors)"""
    with open(certificate) as file:
        cert = json.load(file)
    za, zb, r, a = (float(Fraction(cert[name])) for name in ("ZA", "ZB", "R", "exponent"))
    terms, c = [tuple(t[:5]) for t in cert["terms"]], [t[5] / cert["denominator"] for t in cert["terms"]]
    (E, _, tau), (dE, _, dtau) = sampler(r, za, zb, 0.0).test(c, a, terms, log2n, range(seed, seed + samples))
    return (E, tau), (dE, dtau)


if __name__ == "__main__":
    (E, tau), (dE, dtau) = estimate(sys.argv[1], int(sys.argv[2]), int(sys.argv[3]))
    print(f"E = {E:.8f} +- {dE:.1e}, tau = {tau:.4e} +- {dtau:.1e}")
