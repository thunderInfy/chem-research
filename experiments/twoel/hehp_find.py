"""Search for the certificate of hehp_check.py: fits the vector for HeH+ in floats by sampling (heh_two.py) and writes it as integers.
Not trusted. The one-electron certificate is copied into the new one and fixes the charges and R.

    uv run python experiments/twoel/hehp_find.py 7 src/chemcert/twoel/certificates/heh2plus-R1.46.json \\
        src/chemcert/twoel/certificates/hehp-R1.46.json

The first number is the largest total power omega; 7 gives 416 functions. The points are fixed, but the vector is not repeated
digit by digit: a second run on the same machine changed the coefficients by up to 6e-4 (relative), E by 1e-16 and tau by 4e-15, and gave
the same printed interval.
"""
import json
import sys
from fractions import Fraction

from heh_two import EXPONENTS, basis, fit, sampler

DENOMINATOR = 10**12


def write(omega, ion, out):
    with open(ion) as file:
        ion = json.load(file)
    za, zb, r = (float(Fraction(ion[name])) for name in ("ZA", "ZB", "R"))
    terms = basis(omega)
    a, c = fit(sampler(r, za, zb, -2.98), terms, EXPONENTS[omega > 4], 15 if omega < 5 else 16)
    lines = ["  " + json.dumps([*term, round(x * DENOMINATOR)]) for term, x in zip(terms, c, strict=True)]
    head = {"format": "hehp-1", "ZA": ion["ZA"], "ZB": ion["ZB"], "R": ion["R"], "exponent": str(Fraction(round(10 * a), 10)),
            "denominator": DENOMINATOR}
    with open(out, "w") as file:
        file.write("{" + ",\n ".join(f"{json.dumps(name)}: {json.dumps(value)}" for name, value in head.items())
                   + ',\n "terms": [\n' + ",\n".join(lines) + f'\n ],\n "heh2plus": {json.dumps(ion)}\n}}\n')


if __name__ == "__main__":
    write(int(sys.argv[1]), *sys.argv[2:])
